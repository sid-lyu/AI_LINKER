#!/usr/bin/env python3
"""MOSAIC-Net: Multi-Objective Structural Assembly with Interaction and Chemistry.

A from-scratch multi-objective model for conjugates. It does NOT use Chemprop,
Uni-Mol, MolFormer, or CAMV heads. It predicts four objectives jointly:

    1. solubility   : logS (regression + log-variance)
    2. release      : fast / medium / slow (3-class logits)
    3. stability    : lactonization/lability risk (2-class logit)
    4. synthesis    : SAscore (regression)

Architecture
------------
- Whole-molecule graph encoder.
- Module encoder: the conjugate is split at cleavable bonds into up to four
  modules (payload A, payload B, linker, small fragments), each encoded by a
  shared GNN with a module-type embedding.
- Chemistry-prior encoder: explicit linker/linkage/PEG/lactonization features.
- Interaction transformer: [whole, module_1..4, chemistry] tokens with type
  embeddings and self-attention.
- Multi-task heads + preference-conditioned Pareto ranking at inference.

Label sources
-------------
- solubility: AqSolDB experimental logS (real labels).
- release/stability: rule-informed weak labels from linker chemistry on the
  virtual library (ester -> fast, carbonate -> medium, carbamate -> slow;
  lactonization risk from MSA-2 ester). These are chemistry priors, NOT
  experimental kinetics.
- synthesis: RDKit SAscore (computed for every molecule).

The model is a multi-objective predictor; the release/stability heads distill
chemical rules and must be reported as such.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass
from typing import Sequence

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, RDConfig

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
try:
    import sascorer  # type: ignore
except Exception:  # noqa: BLE001
    sascorer = None

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from camv_core import (  # noqa: E402
    ATOM_DIM,
    BOND_DIM,
    DESC_DIM,
    GraphEncoder,
    _mol_graph,
    descriptor_vector,
    fragment_mols,
)


# ---------------------------------------------------------------------------
# Chemistry-prior features
# ---------------------------------------------------------------------------

MSA2_TYPES = ["amide", "ester", "unknown"]
SN38_TYPES = ["carbamate", "carbonate", "ester", "unknown"]
ARCH_TYPES = ["A", "B", "C", "D", "E", "F", "unknown"]
CHEM_NUM = 10
CHEM_DIM = len(MSA2_TYPES) + len(SN38_TYPES) + len(ARCH_TYPES) + 3 + CHEM_NUM


def _onehot(value, choices) -> list[float]:
    v = [0.0] * len(choices)
    if value in choices:
        v[choices.index(value)] = 1.0
    else:
        v[-1] = 1.0
    return v


def chemistry_vector(mol: Chem.Mol, row: dict | None = None) -> np.ndarray:
    row = row or {}
    msa2 = str(row.get("msa2_linkage", "unknown"))
    sn38 = str(row.get("sn38_linkage", "unknown"))
    arch = str(row.get("architecture", "unknown")).split("_")[0]
    lact = row.get("lactonization_risk", None)
    lact_vals = [0.0, 0.0, 0.0]
    if lact is True or str(lact).lower() == "true":
        lact_vals = [1.0, 0.0, 0.0]
    elif lact is False or str(lact).lower() == "false":
        lact_vals = [0.0, 1.0, 0.0]
    else:
        lact_vals = [0.0, 0.0, 1.0]
    nums = [
        math.log1p(Descriptors.MolWt(mol)),
        Crippen.MolLogP(mol),
        rdMolDescriptors.CalcTPSA(mol),
        float(Lipinski_num_rot(mol)),
        float(len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2H0]-[CH2]-[CH2]-[OX2H0]")))),
        float(len(mol.GetSubstructMatches(Chem.MolFromSmarts("[OX2][CX3](=[OX1])")))),
        float(len(mol.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX3](=[OX1])")))),
        float(len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1]")))),
        float(mol.GetNumHeavyAtoms()),
        float(Chem.GetFormalCharge(mol)),
    ]
    vec = (
        _onehot(msa2, MSA2_TYPES)
        + _onehot(sn38, SN38_TYPES)
        + _onehot(arch, ARCH_TYPES)
        + lact_vals
        + nums
    )
    return np.asarray(vec, dtype=np.float32)


def Lipinski_num_rot(mol: Chem.Mol) -> int:
    from rdkit.Chem import Lipinski

    return Lipinski.NumRotatableBonds(mol)


# ---------------------------------------------------------------------------
# Graph container
# ---------------------------------------------------------------------------


@dataclass
class MosaicGraph:
    smiles: str
    x: np.ndarray
    edge_index: np.ndarray
    edge_attr: np.ndarray
    mod_x: np.ndarray
    mod_edge_index: np.ndarray
    mod_edge_attr: np.ndarray
    mod_batch: np.ndarray
    mod_type: np.ndarray
    desc: np.ndarray
    chem: np.ndarray
    y_logS: float = float("nan")
    y_release: float = float("nan")
    y_stability: float = float("nan")
    y_sa: float = float("nan")


MAX_MODULES = 4


def build_mosaic_graph(smiles: str, row: dict | None = None) -> MosaicGraph | None:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    x, edge_index, edge_attr = _mol_graph(mol)
    desc = np.nan_to_num(
        np.asarray(descriptor_vector(mol), dtype=np.float32),
        nan=0.0, posinf=0.0, neginf=0.0,
    )
    chem = np.nan_to_num(
        chemistry_vector(mol, row), nan=0.0, posinf=0.0, neginf=0.0
    )
    frags = fragment_mols(mol, max_frags=MAX_MODULES)
    frags = sorted(frags, key=lambda m: m.GetNumHeavyAtoms(), reverse=True)[:MAX_MODULES]
    mx, me, ma, mb, mt = [], [], [], [], []
    for i, f in enumerate(frags):
        gx, ge, ga = _mol_graph(f)
        mx.append(gx)
        me.append(ge)
        ma.append(ga)
        mb.append(np.full(gx.shape[0], i, dtype=np.int64))
        mt.append(i)  # 0 = largest payload, 1 = second, 2/3 = linker/small
    # Pad to MAX_MODULES with a single dummy atom.
    while len(mx) < MAX_MODULES:
        mx.append(np.zeros((1, ATOM_DIM), dtype=np.float32))
        me.append(np.zeros((2, 0), dtype=np.int64))
        ma.append(np.zeros((0, BOND_DIM), dtype=np.float32))
        mb.append(np.full(1, len(mx) - 1, dtype=np.int64))
        mt.append(len(mx) - 1)
    row = row or {}
    y_logS = row.get("logS", float("nan"))
    y_rel = row.get("release_class", float("nan"))
    y_stab = row.get("stability_label", float("nan"))
    y_sa = row.get("SAscore", float("nan"))
    if (y_sa is None or (isinstance(y_sa, float) and math.isnan(y_sa))) and sascorer is not None:
        try:
            y_sa = float(sascorer.calculateScore(mol))
        except Exception:  # noqa: BLE001
            y_sa = float("nan")
    return MosaicGraph(
        smiles=str(smiles),
        x=x, edge_index=edge_index, edge_attr=edge_attr,
        mod_x=np.concatenate(mx, axis=0),
        mod_edge_index=np.concatenate(me, axis=1),
        mod_edge_attr=np.concatenate(ma, axis=0),
        mod_batch=np.concatenate(mb, axis=0),
        mod_type=np.asarray(mt, dtype=np.int64),
        desc=desc, chem=chem,
        y_logS=float(y_logS) if y_logS is not None else float("nan"),
        y_release=float(y_rel) if y_rel is not None else float("nan"),
        y_stability=float(y_stab) if y_stab is not None else float("nan"),
        y_sa=float(y_sa) if y_sa is not None else float("nan"),
    )


def collate_mosaic(items: Sequence[MosaicGraph]) -> dict:
    xs, eis, eas, batch = [], [], [], []
    offset = 0
    for i, g in enumerate(items):
        xs.append(g.x)
        eis.append(g.edge_index + offset)
        eas.append(g.edge_attr)
        batch.append(np.full(g.x.shape[0], i, dtype=np.int64))
        offset += g.x.shape[0]
    mxs, meis, meas, mbatch, mtype, mol_mod = [], [], [], [], [], []
    moff, aoff = 0, 0
    for i, g in enumerate(items):
        mxs.append(g.mod_x)
        meis.append(g.mod_edge_index + aoff)
        meas.append(g.mod_edge_attr)
        local = g.mod_batch + moff
        mbatch.append(local)
        mtype.append(g.mod_type)
        mol_mod.extend([i] * MAX_MODULES)
        aoff += g.mod_x.shape[0]
        moff += MAX_MODULES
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
        "mol_mod_index": torch.from_numpy(np.asarray(mol_mod, dtype=np.int64)),
        "desc": torch.from_numpy(np.stack([g.desc for g in items])),
        "chem": torch.from_numpy(np.stack([g.chem for g in items])),
        "y_logS": torch.tensor([g.y_logS for g in items], dtype=torch.float32),
        "y_release": torch.tensor([g.y_release for g in items], dtype=torch.float32),
        "y_stability": torch.tensor([g.y_stability for g in items], dtype=torch.float32),
        "y_sa": torch.tensor([g.y_sa for g in items], dtype=torch.float32),
        "n_mols": len(items),
    }


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------


class MosaicNet(nn.Module):
    def __init__(
        self,
        hidden: int = 192,
        layers: int = 3,
        desc_dim: int = DESC_DIM,
        chem_dim: int = CHEM_DIM,
        n_heads: int = 4,
        n_transformer: int = 2,
        dropout: float = 0.1,
    ):
        super().__init__()
        self.hidden = hidden
        self.whole = GraphEncoder(hidden, layers, dropout)
        self.module = GraphEncoder(hidden, layers, dropout)
        self.desc_mlp = nn.Sequential(
            nn.Linear(desc_dim, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
        )
        self.chem_mlp = nn.Sequential(
            nn.Linear(chem_dim, hidden), nn.SiLU(), nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
        )
        # Token types: 0 whole, 1..4 module type, 5 chemistry
        self.token_type = nn.Embedding(6, hidden)
        enc_layer = nn.TransformerEncoderLayer(
            d_model=hidden, nhead=n_heads, dim_feedforward=hidden * 2,
            dropout=dropout, batch_first=True, activation="gelu", norm_first=True,
        )
        self.interaction = nn.TransformerEncoder(enc_layer, num_layers=n_transformer)
        self.fusion = nn.Sequential(
            nn.Linear(hidden * 2, hidden), nn.SiLU(), nn.Dropout(dropout),
        )
        self.sol_mean = nn.Linear(hidden, 1)
        self.sol_logvar = nn.Linear(hidden, 1)
        self.release_head = nn.Linear(hidden, 3)
        self.stability_head = nn.Linear(hidden, 1)
        self.sa_head = nn.Linear(hidden, 1)

    def encode(self, batch: dict):
        B = batch["n_mols"]
        z_whole, _ = self.whole(
            batch["x"], batch["edge_index"], batch["edge_attr"], batch["batch"], B
        )
        n_mods = B * MAX_MODULES
        z_mod, _ = self.module(
            batch["mod_x"], batch["mod_edge_index"], batch["mod_edge_attr"],
            batch["mod_batch"], n_mods,
        )
        z_mod = z_mod.view(B, MAX_MODULES, self.hidden)
        z_desc = self.desc_mlp(batch["desc"])
        z_chem = self.chem_mlp(batch["chem"])

        tokens = [z_whole.unsqueeze(1)]
        type_ids = [torch.zeros(B, 1, dtype=torch.long, device=z_whole.device)]
        for k in range(MAX_MODULES):
            tokens.append(z_mod[:, k, :].unsqueeze(1))
            type_ids.append(torch.full((B, 1), k + 1, dtype=torch.long, device=z_whole.device))
        tokens.append(z_chem.unsqueeze(1))
        type_ids.append(torch.full((B, 1), 5, dtype=torch.long, device=z_whole.device))
        tok = torch.cat(tokens, dim=1)
        tid = torch.cat(type_ids, dim=1)
        tok = tok + self.token_type(tid)
        ctx = self.interaction(tok)
        pooled = torch.cat([ctx[:, 0, :], ctx.mean(dim=1)], dim=-1)
        z = self.fusion(pooled)
        return z

    def forward(self, batch: dict):
        z = self.encode(batch)
        mean = self.sol_mean(z).squeeze(-1)
        logvar = self.sol_logvar(z).squeeze(-1).clamp(-8.0, 6.0)
        release = self.release_head(z)
        stability = self.stability_head(z).squeeze(-1)
        sa = self.sa_head(z).squeeze(-1)
        return {
            "sol_mean": mean,
            "sol_logvar": logvar,
            "release_logits": release,
            "stability_logit": stability,
            "sa_pred": sa,
        }


# ---------------------------------------------------------------------------
# Pareto utilities
# ---------------------------------------------------------------------------


def objective_matrix(pred: dict) -> np.ndarray:
    """Return [solubility, expected release speed, stability-prob, -SAscore].

    Release classes: 0=slow, 1=medium, 2=fast. Expected speed is normalized to
    [0, 1] as (P(medium) + 2*P(fast)) / 2, so medium release is not treated as
    equivalent to slow release.
    """
    probs = torch.softmax(pred["release_logits"], dim=-1).detach().cpu().numpy()
    rel = (probs[:, 1] + 2.0 * probs[:, 2]) / 2.0
    stab = torch.sigmoid(pred["stability_logit"]).detach().cpu().numpy()
    sa = pred["sa_pred"].detach().cpu().numpy()
    return np.stack([pred["sol_mean"].detach().cpu().numpy(), rel, stab, -sa], axis=1)


def pareto_front(obj: np.ndarray) -> np.ndarray:
    """Boolean mask of non-dominated rows (all objectives maximized)."""
    n = len(obj)
    keep = np.ones(n, dtype=bool)
    for i in range(n):
        if not keep[i]:
            continue
        dominated = np.all(obj >= obj[i], axis=1) & np.any(obj > obj[i], axis=1)
        if dominated.any():
            keep[i] = False
    return keep


def preference_score(obj: np.ndarray, weights: Sequence[float]) -> np.ndarray:
    """Weighted sum of min-max-normalized objectives (all maximized).

    Min-max is used instead of rank normalization because rank transforms turn
    numerically identical values (e.g. sigmoid saturating at 0.999998 vs 1.0)
    into large arbitrary gaps.
    """
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    lo = obj.min(axis=0)
    hi = obj.max(axis=0)
    span = np.where(hi > lo, hi - lo, 1.0)
    z = (obj - lo) / span
    return z @ w


def rankdata_col(v: np.ndarray) -> np.ndarray:
    order = np.argsort(np.argsort(v))
    return order.astype(float)
