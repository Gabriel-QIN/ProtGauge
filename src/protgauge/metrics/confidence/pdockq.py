"""
pDockQ / pDockQ2 metrics, ported from Bryant et al. 2022 & Zhu et al. 2023.

pDockQ formula (Bryant, Pozzati & Elofsson 2022, Nature Comm 13:1265):
    x = mean_pLDDT_inter * log10(n_contacts + 1)
    pDockQ = L / (1 + exp(-k * (x - x0))) + b
    with L=0.724, x0=152.611, k=0.052, b=0.018

pDockQ2 formula (Zhu, Shenoy, Kundrotas & Elofsson 2023, Bioinformatics 39:btad424):
    x = mean_pLDDT_inter * mean_ptm_pae
    pDockQ2 = L / (1 + exp(-k * (x - x0))) + b
    with L=1.31, x0=84.733, k=0.075, b=0.005
    where mean_ptm_pae = 1 / (1 + (mean_pae_inter / 10.0)^2) (or ipTM fallback).
"""

from __future__ import annotations

import math

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _plddt_100(raw_plddt) -> np.ndarray:
    arr = np.asarray(raw_plddt, dtype=float)
    if arr.size > 0 and float(np.nanmax(arr)) <= 1.0:
        arr = arr * 100.0
    return arr


def _interface_plddt_and_contacts(
    ctx: EvaluationContext,
    contact_threshold: float = 5.0,
    struct_cutoff: float = 8.0,
) -> tuple[float, int]:
    """Return ``(mean_plddt_inter_0_100, n_contacts)``."""
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r or not ctx.binder_chains or not ctx.target_chains:
        raise ValueError(
            "pDockQ requires chain_to_residue_indices, binder_chains and target_chains"
        )
    plddt = _plddt_100(ctx.confidence.plddt)
    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r[ch])
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r[ch])

    # 1. Structure-based CB/CA contacts (preferred when structure is present)
    if ctx.structure is not None and binder_idx and target_idx:
        from scipy.spatial.distance import cdist

        model = (
            next(ctx.structure.get_models(), None)
            if hasattr(ctx.structure, "get_models")
            else ctx.structure
        )
        if model is not None:
            b_coords, b_pos = [], []
            t_coords, t_pos = [], []
            for ch in ctx.binder_chains:
                if ch not in model:
                    continue
                res_list = [r for r in model[ch].get_residues() if r.id[0] == " "]
                for local_i, r in enumerate(res_list):
                    if local_i >= len(c2r[ch]):
                        break
                    atom = r["CB"] if "CB" in r else (r["CA"] if "CA" in r else None)
                    if atom is not None:
                        b_coords.append(np.asarray(atom.coord, dtype=float))
                        b_pos.append(c2r[ch][local_i])
            for ch in ctx.target_chains:
                if ch not in model:
                    continue
                res_list = [r for r in model[ch].get_residues() if r.id[0] == " "]
                for local_i, r in enumerate(res_list):
                    if local_i >= len(c2r[ch]):
                        break
                    atom = r["CB"] if "CB" in r else (r["CA"] if "CA" in r else None)
                    if atom is not None:
                        t_coords.append(np.asarray(atom.coord, dtype=float))
                        t_pos.append(c2r[ch][local_i])
            if b_coords and t_coords:
                dists = cdist(np.asarray(b_coords), np.asarray(t_coords))
                mask = dists <= struct_cutoff
                n_contacts = int(mask.sum())
                if n_contacts > 0:
                    sel_b = [b_pos[i] for i in np.where(mask.any(axis=1))[0]]
                    sel_t = [t_pos[j] for j in np.where(mask.any(axis=0))[0]]
                    idx = [i for i in set(sel_b + sel_t) if i < len(plddt)]
                    if idx:
                        return float(np.nanmean(plddt[idx])), n_contacts

    # 2. PAE-based cross-chain contact proxy
    pae = getattr(ctx.confidence, "pae", None)
    if pae is not None and binder_idx and target_idx:
        pae_arr = np.asarray(pae, dtype=float)
        block = pae_arr[np.ix_(binder_idx, target_idx)]
        mask = block < contact_threshold
        n_contacts = int(mask.sum())
        if n_contacts > 0:
            sel_b = [binder_idx[i] for i in np.where(mask.any(axis=1))[0]]
            sel_t = [target_idx[j] for j in np.where(mask.any(axis=0))[0]]
            idx = [i for i in set(sel_b + sel_t) if i < len(plddt)]
            if idx:
                return float(np.nanmean(plddt[idx])), n_contacts

    # 3. Pre-injected interface residue sets in ctx.properties
    injected = ctx.properties.get("_interface_residues")
    if isinstance(injected, tuple) and len(injected) == 2:
        set_a, set_b = injected
        idx = [int(i) for i in (set(set_a) | set(set_b)) if int(i) < len(plddt)]
        if idx:
            return float(np.nanmean(plddt[idx])), max(1, len(set_a) + len(set_b))

    # 4. Fallback: all residues on binder + target chains
    idx = [i for i in set(binder_idx + target_idx) if i < len(plddt)]
    return float(np.nanmean(plddt[idx])), 1


def _interface_mean_plddt(ctx: EvaluationContext, contact_threshold: float = 5.0) -> float:
    mean_plddt, _ = _interface_plddt_and_contacts(ctx, contact_threshold=contact_threshold)
    return mean_plddt


def _mean_ptm_pae(ctx: EvaluationContext, pae_cutoff: float = 10.0) -> float:
    pae = getattr(ctx.confidence, "pae", None)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if pae is not None and c2r and ctx.binder_chains and ctx.target_chains:
        pae_arr = np.asarray(pae, dtype=float)
        binder_idx = [i for ch in ctx.binder_chains for i in c2r.get(ch, [])]
        target_idx = [i for ch in ctx.target_chains for i in c2r.get(ch, [])]
        if binder_idx and target_idx:
            block_bt = pae_arr[np.ix_(binder_idx, target_idx)]
            block_tb = pae_arr[np.ix_(target_idx, binder_idx)]
            cross = np.concatenate([block_bt.ravel(), block_tb.ravel()])
            hits = cross[cross < pae_cutoff]
            mean_pae = float(np.mean(hits)) if hits.size > 0 else float(np.mean(cross))
            return float(1.0 / (1.0 + (mean_pae / 10.0) ** 2))

    iptm = getattr(ctx.confidence, "iptm", None)
    if iptm is not None:
        return float(np.clip(float(iptm), 0.0, 1.0))

    raise ValueError("pDockQ2 requires PAE matrix or ipTM value on ConfidenceRecord")


@register_metric(
    MetricSpec(
        name="confidence.pdockq",
        category="confidence",
        description="pDockQ: sigmoid docking confidence from interface pLDDT and contact count",
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="sample",
        source="Bryant, Pozzati & Elofsson 2022 (10.1038/s41467-022-28865-w)",
        tags=("interface",),
    )
)
def pdockq(ctx: EvaluationContext) -> float:
    mean_plddt_inter, n_contacts = _interface_plddt_and_contacts(ctx)
    x = mean_plddt_inter * math.log10(max(1, n_contacts) + 1.0)
    L, x0, k, b = 0.724, 152.611, 0.052, 0.018
    score = L / (1.0 + math.exp(-k * (x - x0))) + b
    return float(np.clip(score, 0.0, 1.0))


@register_metric(
    MetricSpec(
        name="confidence.pdockq2",
        category="confidence",
        description="pDockQ2: sigmoid docking confidence combining interface pLDDT and PAE/ipTM",
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="sample",
        source="Zhu, Shenoy, Kundrotas & Elofsson 2023 (10.1093/bioinformatics/btad424)",
        tags=("interface",),
    )
)
def pdockq2(ctx: EvaluationContext) -> float:
    mean_plddt_inter = _interface_mean_plddt(ctx)
    ptm_pae = _mean_ptm_pae(ctx)
    x = mean_plddt_inter * ptm_pae
    L, x0, k, b = 1.31, 84.733, 0.075, 0.005
    score = L / (1.0 + math.exp(-k * (x - x0))) + b
    return float(np.clip(score, 0.0, 1.0))
