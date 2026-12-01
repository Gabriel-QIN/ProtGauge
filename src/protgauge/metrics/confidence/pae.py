"""
PAE (predicted aligned error) metrics, ported from FoldMetrics.

confidence.mean_pae – mean over full PAE matrix
confidence.pae_interaction – mean off-diagonal binder/target block
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.core.result import MetricResult


def _pae(ctx: EvaluationContext) -> np.ndarray:
    pae = getattr(ctx.confidence, "pae", None)
    if pae is None:
        raise ValueError("ConfidenceRecord has no pae matrix")
    return np.asarray(pae, dtype=float)


@register_metric(
    MetricSpec(
        name="confidence.mean_pae",
        category="confidence",
        description="Mean predicted aligned error over all residue pairs",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
    )
)
def mean_pae(ctx: EvaluationContext) -> float:
    return float(_pae(ctx).mean())


def _residue_index_lists(ctx: EvaluationContext) -> tuple[list[int], list[int]]:
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r:
        raise ValueError("chain_to_residue_indices missing on ConfidenceRecord")
    if not ctx.binder_chains or not ctx.target_chains:
        raise ValueError("binder_chains and target_chains must be set")

    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r[ch])
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r[ch])
    if not binder_idx or not target_idx:
        raise ValueError("empty binder or target residue index list")
    return binder_idx, target_idx


@register_metric(
    MetricSpec(
        name="confidence.pae_interaction",
        category="confidence",
        description="Mean PAE over the binder–target interface block",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / AlphaFold2",
        tags=("interface", "confidence"),
    )
)
def pae_interaction(ctx: EvaluationContext) -> float:
    pae = _pae(ctx)
    binder_idx, target_idx = _residue_index_lists(ctx)
    block = pae[np.ix_(binder_idx, target_idx)]
    return float(block.mean())


@register_metric(
    MetricSpec(
        name="confidence.pae_interaction_symmetric",
        category="confidence",
        description="Mean PAE over both interface blocks (binder→target + target→binder)",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / AlphaFold2",
    )
)
def pae_interaction_symmetric(ctx: EvaluationContext) -> float:
    pae = _pae(ctx)
    binder_idx, target_idx = _residue_index_lists(ctx)
    b1 = pae[np.ix_(binder_idx, target_idx)]
    b2 = pae[np.ix_(target_idx, binder_idx)]
    return float((b1.mean() + b2.mean()) / 2.0)
