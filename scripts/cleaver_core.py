#!/usr/bin/env python3
"""CLEAVER prototype core: cleavage-aware assembly graph.

Tokens: whole graph, up to 4 module graphs, up to 8 cleavage-site tokens,
chemistry prior, descriptor vector. A transformer mixes them; heads predict
solubility, release, stability and cleavage-site type.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import (  # noqa: E402
    ATOM_DIM, BOND_DIM, DESC_DIM, GraphEncoder, _mol_graph,
    atom_features, bond_features, cleavable_bonds, descriptor_vector,
    fragment_mols, CLEAVABLE_PATTERNS,
)
from mosaic_core import MAX_MODULES, CHEM_DIM, chemistry_vector  # noqa: E402

MAX_CLEAV = 8
TOKEN_DIM = 2 * ATOM_DIM + BOND_DIM
CLEAV_TYPES = len(CLEAVABLE_PATTERNS) + 1  # 0=negative, 1..5=pattern
_PATT = [Chem.MolFromSmarts(x) for x in CLEAVABLE_PATTERNS]


@dataclass
class CleaverGraph:
    smiles: str
    x: np.ndarray
    edge_index: np.ndarray
    edge_attr: np.ndarray
    mod_x: np.ndarray
    mod_edge_index: np.ndarray
    mod_edge_attr: np.ndarray
    mod_batch: np.ndarray
    mod_type: np.ndarray
    cleav: np.ndarray          # [MAX_CLEAV, TOKEN_DIM]
    cleav_label: np.ndarray    # [MAX_CLEAV], -1 = pad
    desc: np.ndarray
    chem: np.ndarray
    y_logS: float = float("nan")
    y_release: float = float("nan")
    y_stability: float = float("nan")


def _pattern_type_map(mol) -> dict:
    out = {}
    for k, patt in enumerate(_PATT, 1):
        if patt is None:
            continue
        for m in mol.GetSubstructMatches(patt):
            out[frozenset((m[0], m[-1]))] = k
    return out


def build_cleaver_graph(smiles: str, row: dict | None = None) -> CleaverGraph | None:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    row = row or {}
    x, edge_index, edge_attr = _mol_graph(mol)
    desc = np.nan_to_num(np.asarray(descriptor_vector(mol), dtype=np.float32),
                         nan=0.0, posinf=0.0, neginf=0.0)
    chem = np.nan_to_num(np.asarray(chemistry_vector(mol, row), dtype=np.float32),
                         nan=0.0, posinf=0.0, neginf=0.0)

    frags = fragment_mols(mol, max_frags=MAX_MODULES)
    frags = sorted(frags, key=lambda m: m.GetNumHeavyAtoms(), reverse=True)[:MAX_MODULES]
    mx, me, ma, mb, mt = [], [], [], [], []
    for i, f in enumerate(frags):
        gx, ge, ga = _mol_graph(f)
        mx.append(gx); me.append(ge); ma.append(ga)
        mb.append(np.full(gx.shape[0], i, dtype=np.int64)); mt.append(i)
    while len(mx) < MAX_MODULES:
        mx.append(np.zeros((1, ATOM_DIM), dtype=np.float32))
        me.append(np.zeros((2, 0), dtype=np.int64))
        ma.append(np.zeros((0, BOND_DIM), dtype=np.float32))
        mb.append(np.full(1, len(mx) - 1, dtype=np.int64)); mt.append(len(mx) - 1)

    # cleavage tokens: all pattern bonds + up to 2 negative single bonds
    pos = cleavable_bonds(mol)
    type_map = _pattern_type_map(mol)
    tokens, labels = [], []
    for bi in pos:
        bond = mol.GetBondWithIdx(bi)
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        feat = np.concatenate([
            atom_features(mol.GetAtomWithIdx(a)),
            atom_features(mol.GetAtomWithIdx(b)),
            bond_features(bond),
        ]).astype(np.float32)
        tokens.append(feat); labels.append(type_map.get(frozenset((a, b)), 0))
    negs = []
    for bond in mol.GetBonds():
        if bond.GetIdx() in set(pos):
            continue
        if bond.GetBondTypeAsDouble() != 1.0:
            continue
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        feat = np.concatenate([
            atom_features(mol.GetAtomWithIdx(a)),
            atom_features(mol.GetAtomWithIdx(b)),
            bond_features(bond),
        ]).astype(np.float32)
        negs.append((feat, 0))
    rng = np.random.default_rng(abs(hash(smiles)) % (2**32))
    if negs:
        idx = rng.choice(len(negs), size=min(2, len(negs)), replace=False)
        for i in idx:
            tokens.append(negs[i][0]); labels.append(0)
    if len(tokens) > MAX_CLEAV:
        keep = rng.choice(len(tokens), size=MAX_CLEAV, replace=False)
        tokens = [tokens[i] for i in keep]; labels = [labels[i] for i in keep]
    while len(tokens) < MAX_CLEAV:
        tokens.append(np.zeros(TOKEN_DIM, dtype=np.float32)); labels.append(-1)

    y_logS = row.get("logS", float("nan"))
    y_rel = row.get("release_class", float("nan"))
    y_stab = row.get("stability_label", float("nan"))
    return CleaverGraph(
        smiles=str(smiles), x=x, edge_index=edge_index, edge_attr=edge_attr,
        mod_x=np.concatenate(mx, 0), mod_edge_index=np.concatenate(me, 1),
        mod_edge_attr=np.concatenate(ma, 0), mod_batch=np.concatenate(mb, 0),
        mod_type=np.asarray(mt, dtype=np.int64),
        cleav=np.stack(tokens).astype(np.float32),
        cleav_label=np.asarray(labels, dtype=np.int64),
        desc=desc, chem=chem,
        y_logS=float(y_logS) if y_logS is not None else float("nan"),
        y_release=float(y_rel) if y_rel is not None else float("nan"),
        y_stability=float(y_stab) if y_stab is not None else float("nan"),
    )


def collate_cleaver(items):
    xs, eis, eas, batch = [], [], [], []
    off = 0
    for i, g in enumerate(items):
        xs.append(g.x); eis.append(g.edge_index + off); eas.append(g.edge_attr)
        batch.append(np.full(g.x.shape[0], i, dtype=np.int64)); off += g.x.shape[0]
    mxs, meis, meas, mbatch, mtype = [], [], [], [], []
    moff, aoff = 0, 0
    for i, g in enumerate(items):
        mxs.append(g.mod_x); meis.append(g.mod_edge_index + aoff)
        meas.append(g.mod_edge_attr); mbatch.append(g.mod_batch + moff)
        mtype.append(g.mod_type); moff += MAX_MODULES; aoff += g.mod_x.shape[0]
    return {
        "x": torch.from_numpy(np.concatenate(xs, 0)),
        "edge_index": torch.from_numpy(np.concatenate(eis, 1)),
        "edge_attr": torch.from_numpy(np.concatenate(eas, 0)),
        "batch": torch.from_numpy(np.concatenate(batch, 0)),
        "mod_x": torch.from_numpy(np.concatenate(mxs, 0)),
        "mod_edge_index": torch.from_numpy(np.concatenate(meis, 1)),
        "mod_edge_attr": torch.from_numpy(np.concatenate(meas, 0)),
        "mod_batch": torch.from_numpy(np.concatenate(mbatch, 0)),
        "mod_type": torch.from_numpy(np.concatenate(mtype, 0)),
        "cleav": torch.from_numpy(np.stack([g.cleav for g in items])),
        "cleav_label": torch.from_numpy(np.stack([g.cleav_label for g in items])),
        "desc": torch.from_numpy(np.stack([g.desc for g in items])),
        "chem": torch.from_numpy(np.stack([g.chem for g in items])),
        "y_logS": torch.tensor([g.y_logS for g in items], dtype=torch.float32),
        "y_release": torch.tensor([g.y_release for g in items], dtype=torch.float32),
        "y_stability": torch.tensor([g.y_stability for g in items], dtype=torch.float32),
        "n_mols": len(items),
    }


class CleaverNet(nn.Module):
    def __init__(self, hidden=128, layers=3, n_heads=4, n_transformer=1,
                 dropout=0.1):
        super().__init__()
        self.hidden = hidden
        self.whole = GraphEncoder(hidden, layers, dropout)
        self.module = GraphEncoder(hidden, layers, dropout)
        self.token_mlp = nn.Sequential(
            nn.Linear(TOKEN_DIM, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
        )
        self.desc_mlp = nn.Sequential(
            nn.Linear(DESC_DIM, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
        )
        self.chem_mlp = nn.Sequential(
            nn.Linear(CHEM_DIM, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
        )
        # token types: 0 whole, 1..4 modules, 5 cleavage, 6 chem, 7 desc
        self.token_type = nn.Embedding(8, hidden)
        enc = nn.TransformerEncoderLayer(
            d_model=hidden, nhead=n_heads, dim_feedforward=hidden * 2,
            dropout=dropout, batch_first=True, activation="gelu", norm_first=True,
        )
        self.interaction = nn.TransformerEncoder(enc, num_layers=n_transformer)
        self.fusion = nn.Sequential(
            nn.Linear(hidden * 2, hidden), nn.SiLU(), nn.Dropout(dropout),
        )
        self.sol_mean = nn.Linear(hidden, 1)
        self.sol_logvar = nn.Linear(hidden, 1)
        self.release_head = nn.Linear(hidden, 3)
        self.stability_head = nn.Linear(hidden, 1)
        self.cleav_head = nn.Linear(hidden, CLEAV_TYPES)

    def forward(self, batch):
        B = batch["n_mols"]
        z_whole, _ = self.whole(batch["x"], batch["edge_index"],
                                batch["edge_attr"], batch["batch"], B)
        n_mods = B * MAX_MODULES
        z_mod, _ = self.module(batch["mod_x"], batch["mod_edge_index"],
                               batch["mod_edge_attr"], batch["mod_batch"], n_mods)
        z_mod = z_mod.view(B, MAX_MODULES, self.hidden)
        z_cleav = self.token_mlp(batch["cleav"].view(B, MAX_CLEAV, TOKEN_DIM))
        z_desc = self.desc_mlp(batch["desc"])
        z_chem = self.chem_mlp(batch["chem"])

        toks = [z_whole.unsqueeze(1)]
        tids = [torch.zeros(B, 1, dtype=torch.long, device=z_whole.device)]
        for k in range(MAX_MODULES):
            toks.append(z_mod[:, k, :].unsqueeze(1))
            tids.append(torch.full((B, 1), k + 1, dtype=torch.long, device=z_whole.device))
        toks.append(z_cleav)
        tids.append(torch.full((B, MAX_CLEAV), 5, dtype=torch.long, device=z_whole.device))
        toks += [z_chem.unsqueeze(1), z_desc.unsqueeze(1)]
        tids += [torch.full((B, 1), 6, dtype=torch.long, device=z_whole.device),
                 torch.full((B, 1), 7, dtype=torch.long, device=z_whole.device)]
        tok = torch.cat(toks, dim=1) + self.token_type(torch.cat(tids, dim=1))
        ctx = self.interaction(tok)
        pooled = torch.cat([ctx[:, 0, :], ctx.mean(dim=1)], dim=-1)
        z = self.fusion(pooled)
        cleav_ctx = ctx[:, 1 + MAX_MODULES:1 + MAX_MODULES + MAX_CLEAV, :]
        return {
            "sol_mean": self.sol_mean(z).squeeze(-1),
            "sol_logvar": self.sol_logvar(z).squeeze(-1).clamp(-8.0, 6.0),
            "release_logits": self.release_head(z),
            "stability_logit": self.stability_head(z).squeeze(-1),
            "cleav_logits": self.cleav_head(cleav_ctx),
        }
