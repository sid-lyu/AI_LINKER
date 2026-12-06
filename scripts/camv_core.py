#!/usr/bin/env python3
"""CAMV-Net core: featurization, fragment decomposition, sparse GNN, fusion model.

Design
------
Conjugate-Aware Multi-View Network (CAMV-Net) combines three views:

1. whole-molecule graph (atom/bond message passing);
2. fragment graphs (BRICS decomposition) encoded by a shared fragment GNN and
   attention-pooled per molecule;
3. global physicochemical descriptors (RDKit + PEG-aware features).

The three view embeddings are fused by learned attention weights. Heads predict
logS (mean + log-variance) and a binary solubility logit (multi-task).

Nothing here uses pseudo-labels. Virtual conjugates are used only by the
masked-atom self-supervised pretraining script.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors, rdmolops

RDLogger.DisableLog("rdApp.*")

# ---------------------------------------------------------------------------
# Featurization
# ---------------------------------------------------------------------------

# Atomic numbers seen in AqSolDB + conjugates. 0 = dummy / unknown.
ELEMENTS = [
    0, 1, 6, 7, 8, 9, 15, 16, 17, 35, 53, 14, 5, 34, 11, 19, 20, 12, 30, 26,
]
ELEMENT_INDEX = {z: i for i, z in enumerate(ELEMENTS)}
N_ELEMENTS = len(ELEMENTS)


def _one_hot(value: int, choices: Sequence[int]) -> list[float]:
    vec = [0.0] * len(choices)
    if value in choices:
        vec[choices.index(value)] = 1.0
    return vec


def atom_features(atom: Chem.Atom) -> list[float]:
    z = atom.GetAtomicNum()
    feats: list[float] = []
    # element one-hot; unknown -> "other" slot (last)
    elem = _one_hot(z, ELEMENTS)
    if sum(elem) == 0:
        elem[-1] = 1.0
    feats += elem
    feats += _one_hot(atom.GetDegree(), [0, 1, 2, 3, 4, 5])
    feats += _one_hot(atom.GetFormalCharge(), [-2, -1, 0, 1, 2])
    feats += _one_hot(
        int(atom.GetHybridization()),
        [
            int(Chem.HybridizationType.S),
            int(Chem.HybridizationType.SP),
            int(Chem.HybridizationType.SP2),
            int(Chem.HybridizationType.SP3),
            int(Chem.HybridizationType.SP3D),
            int(Chem.HybridizationType.SP3D2),
        ],
    )
    feats.append(1.0 if atom.GetIsAromatic() else 0.0)
    feats += _one_hot(atom.GetTotalNumHs(), [0, 1, 2, 3, 4])
    feats.append(1.0 if atom.IsInRing() else 0.0)
    feats += _one_hot(int(atom.GetChiralTag()), [0, 1, 2, 3])
    # Is the atom a potential attachment/dummy (BRICS fragment)?
    feats.append(1.0 if z == 0 else 0.0)
    return feats


ATOM_DIM = len(atom_features(Chem.MolFromSmiles("C").GetAtomWithIdx(0)))

BOND_TYPES = [
    Chem.BondType.SINGLE,
    Chem.BondType.DOUBLE,
    Chem.BondType.TRIPLE,
    Chem.BondType.AROMATIC,
]


def bond_features(bond: Chem.Bond) -> list[float]:
    feats: list[float] = []
    feats += _one_hot(bond.GetBondType(), BOND_TYPES)
    feats.append(1.0 if bond.GetIsConjugated() else 0.0)
    feats.append(1.0 if bond.IsInRing() else 0.0)
    feats += _one_hot(int(bond.GetStereo()), [0, 1, 2, 3])
    return feats


BOND_DIM = len(bond_features(Chem.MolFromSmiles("CC").GetBondWithIdx(0)))

# 30 RDKit descriptors (reuse the project baseline definitions) + PEG-aware.
DESC_NAMES = [
    "MolWt", "MolLogP", "MolMR", "TPSA", "HBD", "HBA", "RotBonds", "Rings",
    "AromaticRings", "AliphaticRings", "SaturatedRings", "FractionCSP3",
    "HeavyAtoms", "Heteroatoms", "ValenceElectrons", "BalabanJ", "BertzCT",
    "LabuteASA", "Chi0v", "Chi1v", "Kappa1", "Kappa2", "Kappa3",
    "HallKierAlpha", "MaxPartialCharge", "MinPartialCharge",
    "MaxAbsPartialCharge", "MinAbsPartialCharge", "NHOHCount", "NOCount",
    "n_PEG_like", "n_ether", "n_amide", "n_ester", "n_carboxyl",
    "n_sulfonamide", "n_hydroxyl", "formal_charge",
]


def descriptor_vector(mol: Chem.Mol) -> list[float]:
    vals = [
        Descriptors.MolWt(mol),
        Crippen.MolLogP(mol),
        Crippen.MolMR(mol),
        rdMolDescriptors.CalcTPSA(mol),
        Lipinski.NumHDonors(mol),
        Lipinski.NumHAcceptors(mol),
        Lipinski.NumRotatableBonds(mol),
        rdMolDescriptors.CalcNumRings(mol),
        rdMolDescriptors.CalcNumAromaticRings(mol),
        rdMolDescriptors.CalcNumAliphaticRings(mol),
        rdMolDescriptors.CalcNumSaturatedRings(mol),
        rdMolDescriptors.CalcFractionCSP3(mol),
        mol.GetNumHeavyAtoms(),
        sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() not in (6, 1)),
        Descriptors.NumValenceElectrons(mol),
        Descriptors.BalabanJ(mol),
        Descriptors.BertzCT(mol),
        Descriptors.LabuteASA(mol),
        Descriptors.Chi0v(mol),
        Descriptors.Chi1v(mol),
        Descriptors.Kappa1(mol),
        Descriptors.Kappa2(mol),
        Descriptors.Kappa3(mol),
        Descriptors.HallKierAlpha(mol),
        Descriptors.MaxPartialCharge(mol),
        Descriptors.MinPartialCharge(mol),
        Descriptors.MaxAbsPartialCharge(mol),
        Descriptors.MinAbsPartialCharge(mol),
        Lipinski.NHOHCount(mol),
        Lipinski.NOCount(mol),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H0]-[CH2]-[CH2]-[OX2H0]"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OD2]([#6])[#6]"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=[OX1])"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=[OX1])"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])[NX3]"))),
        len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H]"))),
        Chem.GetFormalCharge(mol),
    ]
    return [float(v) for v in vals]


DESC_DIM = len(DESC_NAMES)
FP_DIM = 300  # Chemprop ensemble fingerprint width (optional view)


def _mol_graph(mol: Chem.Mol):
    x = np.asarray([atom_features(a) for a in mol.GetAtoms()], dtype=np.float32)
    src, dst, eattr = [], [], []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        bf = bond_features(bond)
        src += [i, j]
        dst += [j, i]
        eattr += [bf, bf]
    if src:
        edge_index = np.asarray([src, dst], dtype=np.int64)
        edge_attr = np.asarray(eattr, dtype=np.float32)
    else:
        edge_index = np.zeros((2, 0), dtype=np.int64)
        edge_attr = np.zeros((0, BOND_DIM), dtype=np.float32)
    return x, edge_index, edge_attr


# Bonds that define modular payload/linker boundaries.  The LAST atom in each
# SMARTS is the one bonded to the carbonyl/phosphorus/sulfur center; breaking
# the first-last bond (not the C=O double bond) is essential.
CLEAVABLE_PATTERNS = [
    "[CX3](=[OX1])-[OX2]",                 # ester / carbonate
    "[CX3](=[OX1])-[NX3]",                 # amide / carbamate
    "[SX2]-[SX2]",                         # disulfide
    "[PX4](=[OX1])-[OX2]",                 # phosphate ester
    "[SX4](=[OX1])(=[OX1])-[NX3]",         # sulfonamide
]


def cleavable_bonds(mol: Chem.Mol) -> list[int]:
    bonds: set[int] = set()
    for smarts in CLEAVABLE_PATTERNS:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            continue
        for match in mol.GetSubstructMatches(patt):
            a, b = match[0], match[-1]
            bond = mol.GetBondBetweenAtoms(a, b)
            if bond is not None:
                bonds.add(bond.GetIdx())
    return sorted(bonds)


def fragment_mols(mol: Chem.Mol, max_frags: int = 16) -> list[Chem.Mol]:
    """Split at modular cleavable bonds; fall back to the whole molecule."""
    bonds = cleavable_bonds(mol)
    if not bonds:
        return [mol]
    try:
        frag = rdmolops.FragmentOnBonds(mol, bonds, addDummies=True)
        frags = list(Chem.GetMolFrags(frag, asMols=True, sanitizeFrags=True))
    except Exception:  # noqa: BLE001
        return [mol]
    out = [f for f in frags if f is not None and f.GetNumHeavyAtoms() > 0]
    out = sorted(out, key=lambda m: m.GetNumHeavyAtoms(), reverse=True)
    if not out:
        return [mol]
    return out[:max_frags]


@dataclass
class MoleculeGraph:
    smiles: str
    x: np.ndarray
    edge_index: np.ndarray
    edge_attr: np.ndarray
    frag_x: np.ndarray
    frag_edge_index: np.ndarray
    frag_edge_attr: np.ndarray
    frag_batch: np.ndarray
    desc: np.ndarray
    fp: np.ndarray | None = None
    y: float = float("nan")
    y_bin: float = float("nan")


def build_molecule_graph(
    smiles: str,
    y: float = float("nan"),
    y_bin: float = float("nan"),
    desc: np.ndarray | None = None,
    fp: np.ndarray | None = None,
) -> MoleculeGraph | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    x, edge_index, edge_attr = _mol_graph(mol)
    if desc is None:
        desc = np.asarray(descriptor_vector(mol), dtype=np.float32)
    desc = np.nan_to_num(desc, nan=0.0, posinf=0.0, neginf=0.0)

    frags = fragment_mols(mol)
    fx, fe, fa, fb = [], [], [], []
    for fi, f in enumerate(frags):
        gx, ge, ga = _mol_graph(f)
        fx.append(gx)
        fe.append(ge)
        fa.append(ga)
        fb.append(np.full(gx.shape[0], fi, dtype=np.int64))
    return MoleculeGraph(
        smiles=smiles,
        x=x,
        edge_index=edge_index,
        edge_attr=edge_attr,
        frag_x=np.concatenate(fx, axis=0),
        frag_edge_index=np.concatenate(fe, axis=1),
        frag_edge_attr=np.concatenate(fa, axis=0),
        frag_batch=np.concatenate(fb, axis=0),
        desc=np.asarray(desc, dtype=np.float32),
        fp=np.zeros(FP_DIM, dtype=np.float32) if fp is None else np.asarray(fp, dtype=np.float32),
        y=float(y),
        y_bin=float(y_bin),
    )


# ---------------------------------------------------------------------------
# Batching
# ---------------------------------------------------------------------------

def collate_graphs(items: Sequence[MoleculeGraph]) -> dict:
    # Whole graphs.
    xs, eis, eas, batch = [], [], [], []
    atom_offset = 0
    for i, g in enumerate(items):
        xs.append(g.x)
        eis.append(g.edge_index + atom_offset)
        eas.append(g.edge_attr)
        batch.append(np.full(g.x.shape[0], i, dtype=np.int64))
        atom_offset += g.x.shape[0]

    # Fragment graphs.
    fxs, feis, feas, frag_batch = [], [], [], []
    mol_frag_index = []
    frag_offset = 0
    atom_offset_f = 0
    for i, g in enumerate(items):
        n_frags = int(g.frag_batch.max()) + 1 if g.frag_batch.size else 0
        mol_frag_index.extend([i] * n_frags)
        fxs.append(g.frag_x)
        feis.append(g.frag_edge_index + atom_offset_f)
        feas.append(g.frag_edge_attr)
        frag_batch.append(g.frag_batch + frag_offset)
        atom_offset_f += g.frag_x.shape[0]
        frag_offset += n_frags

    desc = np.stack([g.desc for g in items])
    fp = np.stack([
        g.fp if g.fp is not None else np.zeros(FP_DIM, dtype=np.float32)
        for g in items
    ])
    y = np.asarray([g.y for g in items], dtype=np.float32)
    y_bin = np.asarray([g.y_bin for g in items], dtype=np.float32)

    return {
        "x": torch.from_numpy(np.concatenate(xs, 0)),
        "edge_index": torch.from_numpy(np.concatenate(eis, 1)),
        "edge_attr": torch.from_numpy(np.concatenate(eas, 0)),
        "batch": torch.from_numpy(np.concatenate(batch, 0)),
        "frag_x": torch.from_numpy(np.concatenate(fxs, 0)),
        "frag_edge_index": torch.from_numpy(np.concatenate(feis, 1)),
        "frag_edge_attr": torch.from_numpy(np.concatenate(feas, 0)),
        "frag_batch": torch.from_numpy(np.concatenate(frag_batch, 0)),
        "mol_frag_index": torch.from_numpy(np.asarray(mol_frag_index, dtype=np.int64)),
        "desc": torch.from_numpy(desc),
        "fp": torch.from_numpy(fp),
        "y": torch.from_numpy(y),
        "y_bin": torch.from_numpy(y_bin),
        "n_mols": len(items),
    }


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

def scatter_softmax(scores: torch.Tensor, index: torch.Tensor, n: int) -> torch.Tensor:
    if scores.numel() == 0:
        return scores
    max_per = torch.full((n,), -1e30, device=scores.device, dtype=scores.dtype)
    max_per = max_per.scatter_reduce(0, index, scores, reduce="amax", include_self=True)
    exp = torch.exp(scores - max_per[index])
    denom = torch.zeros(n, device=scores.device, dtype=scores.dtype).index_add_(0, index, exp)
    return exp / denom[index].clamp_min(1e-9)


class AttentionPool(nn.Module):
    def __init__(self, hidden: int):
        super().__init__()
        self.score = nn.Sequential(nn.Linear(hidden, hidden), nn.Tanh(), nn.Linear(hidden, 1))

    def forward(self, h: torch.Tensor, index: torch.Tensor, n: int) -> torch.Tensor:
        s = self.score(h).squeeze(-1)
        w = scatter_softmax(s, index, n).unsqueeze(-1)
        out = torch.zeros(n, h.size(-1), device=h.device, dtype=h.dtype)
        return out.index_add_(0, index, h * w)


class GNNLayer(nn.Module):
    def __init__(self, hidden: int, edge_dim: int, dropout: float = 0.1):
        super().__init__()
        self.msg = nn.Sequential(
            nn.Linear(hidden + edge_dim, hidden),
            nn.SiLU(),
            nn.Linear(hidden, hidden),
        )
        self.update = nn.Sequential(
            nn.Linear(hidden * 2, hidden),
            nn.SiLU(),
            nn.Linear(hidden, hidden),
        )
        self.gate = nn.Linear(hidden * 2, hidden)
        self.norm = nn.LayerNorm(hidden)
        self.dropout = nn.Dropout(dropout)

    def forward(self, h, edge_index, edge_attr):
        src, dst = edge_index
        if src.numel() == 0:
            return h
        msg = self.msg(torch.cat([h[src], edge_attr], dim=-1))
        agg = torch.zeros_like(h).index_add_(0, dst, msg)
        deg = torch.zeros(h.size(0), device=h.device, dtype=h.dtype)
        deg = deg.index_add_(0, dst, torch.ones_like(msg[:, 0]))
        agg = agg / deg.clamp_min(1.0).unsqueeze(-1)
        gate = torch.sigmoid(self.gate(torch.cat([h, agg], dim=-1)))
        upd = self.update(torch.cat([h, agg], dim=-1))
        h = self.norm(h + gate * self.dropout(upd))
        return h


class GraphEncoder(nn.Module):
    def __init__(self, hidden: int = 192, layers: int = 4, dropout: float = 0.1):
        super().__init__()
        self.atom_in = nn.Linear(ATOM_DIM, hidden)
        self.layers = nn.ModuleList(
            [GNNLayer(hidden, BOND_DIM, dropout) for _ in range(layers)]
        )
        self.pool = AttentionPool(hidden)
        self.mask_embed = nn.Parameter(torch.zeros(hidden))

    def forward(self, x, edge_index, edge_attr, batch, n_graphs, masked=None):
        h = self.atom_in(x)
        if masked is not None and masked.any():
            h = h + masked.unsqueeze(-1) * self.mask_embed
        for layer in self.layers:
            h = layer(h, edge_index, edge_attr)
        return self.pool(h, batch, n_graphs), h


class CAMVNet(nn.Module):
    def __init__(
        self,
        hidden: int = 192,
        layers: int = 4,
        desc_dim: int = DESC_DIM,
        dropout: float = 0.1,
        use_frag: bool = True,
        use_desc: bool = True,
        use_fp: bool = False,
    ):
        super().__init__()
        self.use_frag = use_frag
        self.use_desc = use_desc
        self.use_fp = use_fp
        self.whole = GraphEncoder(hidden, layers, dropout)
        if use_frag:
            self.frag = GraphEncoder(hidden, layers, dropout)
            self.frag_pool = AttentionPool(hidden)
        if use_desc:
            self.desc_mlp = nn.Sequential(
                nn.Linear(desc_dim, hidden),
                nn.SiLU(),
                nn.Dropout(dropout),
                nn.Linear(hidden, hidden),
            )
        if use_fp:
            self.fp_mlp = nn.Sequential(
                nn.Linear(FP_DIM, hidden),
                nn.SiLU(),
                nn.Dropout(dropout),
                nn.Linear(hidden, hidden),
            )
        self.register_buffer("desc_mean", torch.zeros(desc_dim))
        self.register_buffer("desc_std", torch.ones(desc_dim))
        n_views = 1 + int(use_frag) + int(use_desc) + int(use_fp)
        self.view_gate = nn.Sequential(
            nn.Linear(hidden, hidden),
            nn.Tanh(),
            nn.Linear(hidden, 1),
        )
        self.dropout = nn.Dropout(dropout)
        self.reg_mean = nn.Linear(hidden, 1)
        self.reg_logvar = nn.Linear(hidden, 1)
        self.bin_head = nn.Linear(hidden, 1)
        self.n_views = n_views

    def encode(self, batch: dict):
        B = batch["n_mols"]
        z_whole, _ = self.whole(
            batch["x"], batch["edge_index"], batch["edge_attr"], batch["batch"], B
        )
        views = [z_whole]
        if self.use_frag:
            n_frags = int(batch["mol_frag_index"].numel())
            # Encode fragment atoms, pool to fragments, then pool fragments to molecules.
            h_frag, _ = self.frag(
                batch["frag_x"],
                batch["frag_edge_index"],
                batch["frag_edge_attr"],
                batch["frag_batch"],
                n_frags,
            )
            # h_frag is already pooled per fragment by self.frag.
            z_frag = self.frag_pool(h_frag, batch["mol_frag_index"], B)
            views.append(z_frag)
        if self.use_desc:
            desc = (batch["desc"] - self.desc_mean) / self.desc_std.clamp_min(1e-6)
            desc = desc.clamp(-8.0, 8.0)
            views.append(self.desc_mlp(desc))
        if self.use_fp:
            views.append(self.fp_mlp(batch["fp"]))
        V = torch.stack(views, dim=1)  # B, n_views, H
        scores = self.view_gate(V).squeeze(-1)  # B, n_views
        weights = torch.softmax(scores, dim=-1)
        z = (weights.unsqueeze(-1) * V).sum(dim=1)
        return z, weights

    def forward(self, batch: dict):
        z, weights = self.encode(batch)
        z = self.dropout(z)
        mean = self.reg_mean(z).squeeze(-1)
        logvar = self.reg_logvar(z).squeeze(-1).clamp(-8.0, 6.0)
        logit = self.bin_head(z).squeeze(-1)
        return {"mean": mean, "logvar": logvar, "logit": logit, "weights": weights}


class MaskedAtomPretrainer(nn.Module):
    """GNN encoder + per-atom element classifier for masked-atom modeling."""

    def __init__(self, hidden: int = 192, layers: int = 4, dropout: float = 0.1):
        super().__init__()
        self.encoder = GraphEncoder(hidden, layers, dropout)
        self.atom_head = nn.Linear(hidden, N_ELEMENTS)

    def forward(self, x, edge_index, edge_attr, batch, n_graphs, masked):
        _, h_nodes = self.encoder(x, edge_index, edge_attr, batch, n_graphs, masked=masked)
        return self.atom_head(h_nodes)


# ---------------------------------------------------------------------------
# Datasets
# ---------------------------------------------------------------------------

class PretrainDataset(torch.utils.data.Dataset):
    """Whole-molecule graphs only; no descriptors or fragments."""

    def __init__(self, smiles: Iterable[str]):
        self.smiles = [s for s in smiles if isinstance(s, str) and s]

    def __len__(self) -> int:
        return len(self.smiles)

    def __getitem__(self, idx: int):
        mol = Chem.MolFromSmiles(self.smiles[idx])
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        x, edge_index, edge_attr = _mol_graph(mol)
        return {"x": x, "edge_index": edge_index, "edge_attr": edge_attr}


def collate_pretrain(items: Sequence[dict]) -> dict:
    items = [it for it in items if it is not None]
    xs, eis, eas, batch = [], [], [], []
    offset = 0
    for i, it in enumerate(items):
        xs.append(it["x"])
        eis.append(it["edge_index"] + offset)
        eas.append(it["edge_attr"])
        batch.append(np.full(it["x"].shape[0], i, dtype=np.int64))
        offset += it["x"].shape[0]
    return {
        "x": torch.from_numpy(np.concatenate(xs, 0)),
        "edge_index": torch.from_numpy(np.concatenate(eis, 1)),
        "edge_attr": torch.from_numpy(np.concatenate(eas, 0)),
        "batch": torch.from_numpy(np.concatenate(batch, 0)),
        "n_mols": len(items),
    }


class CAMVDataset(torch.utils.data.Dataset):
    def __init__(
        self,
        smiles: Sequence[str],
        y: Sequence[float],
        y_bin: Sequence[float],
        fp_map: dict[str, np.ndarray] | None = None,
    ):
        self.items: list[MoleculeGraph] = []
        for s, yy, yb in zip(smiles, y, y_bin):
            s = str(s)
            g = build_molecule_graph(
                s, float(yy), float(yb), fp=(fp_map.get(s) if fp_map else None)
            )
            if g is not None:
                self.items.append(g)

    def __len__(self) -> int:
        return len(self.items)

    def __getitem__(self, idx: int) -> MoleculeGraph:
        return self.items[idx]
