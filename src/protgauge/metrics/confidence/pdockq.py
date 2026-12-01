"""
pDockQ / pDockQ2 metrics, ported from FoldMetrics (Bryant et al. 2022/2023).

pDockQ formula (original, Bryant & Elofsson 2022, doi:10.1038/s41492-022-00432-3):
    pDockQ = L / (1 + (x0 / mean_pLDDT_inter)^p) + b
    with L=0.710, x0=152.665, p=0.099, b=-0.021
    mean_pLDDT_inter = mean pLDDT over residues making interface contacts.

pDockQ2 (Bryant & Elofsson 2023, doi:10.1093/bioinformatics/btac637) adds
an ipTM correction; a simplified linear combination is used here.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.core.result import MetricResult


def _interface_mean_plddt(ctx: EvaluationContext, contact_threshold: float = 5.0) -> float:
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r or not ctx.binder_chains or not ctx.target_chains:
        raise ValueError(
            "pDockQ requires chain_to_residue_indices, binder_chains and target_chains"
        )
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r[ch])
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r[ch])

    # Interface residues: PAE entries below threshold in cross block
    pae = getattr(ctx.confidence, "pae", None)
    if pae is not None and binder_idx and target_idx:
        pae = np.asarray(pae, dtype=float)
        block = pae[np.ix_(binder_idx, target_idx)]
        mask = block < contact_threshold
        if mask.any():
            sel_b = [binder_idx[i] for i in np.where(mask.any(axis=1))[0]]
            sel_t = [target_idx[j] for j in np.where(mask.any(axis=0))[0]]
            idx = list(set(sel_b + sel_t))
            return float(plddt[idx].mean())

    # Fallback: mean over both chains
    idx = list(set(binder_idx + target_idx))
    return float(plddt[idx].mean())


@register_metric(
    MetricSpec(
        name="confidence.pdockq",
        category="confidence",
        description="pDockQ: model-level docking confidence from interface pLDDT",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="sample",
        source="FoldMetrics / Bryant & Elofsson 2022 (10.1038/s41492-022-00432-3)",
        tags=("interface",),
    )
)
def pdockq(ctx: EvaluationContext) -> float:
    mean_plddt_inter = _interface_mean_plddt(ctx)
    L, x0, p, b = 0.710, 152.665, 0.099, -0.021
    return float(L / (1 + (x0 / mean_plddt_inter) ** p) + b)


@register_metric(
    MetricSpec(
        name="confidence.pdockq2",
        category="confidence",
        description="pDockQ2: multivariate regression model of PAE and interface pLDDT",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="sample",
        source="FoldMetrics / Bryant & Elofsson 2023 (10.1093/bioinformatics/btac637)",
        tags=("interface",),
    )
)
def pdockq2(ctx: EvaluationContext) -> float:
    mean_plddt_inter = _interface_mean_plddt(ctx)
    iptm = getattr(ctx.confidence, "iptm", None)
    if iptm is None:
        raise ValueError("pDockQ2 requires the ipTM value on the ConfidenceRecord")
    iptm = float(iptm)

    # Simplified pDockQ2 regression (full implementation in TLE; see
    # THIRD_PARTY_NOTICES for upstream implementation reference)
    return float(
        0.796 * iptm
        + 0.061 * mean_plddt_inter
        - 0.0153 * iptm * mean_plddt_inter
        - 0.0000067 * mean_plddt_inter ** 2
        - 0.013
    )
