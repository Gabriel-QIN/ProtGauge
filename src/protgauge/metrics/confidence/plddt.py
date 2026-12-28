"""
pLDDT confidence metrics, ported from FoldMetrics (BSD-3-Clause).

confidence.mean_plddt – mean predicted local distance difference test
confidence.per_residue_plddt – one value per residue
confidence.min_plddt – minimum over a sliding window (default: whole chain)
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _plddt(ctx: EvaluationContext) -> np.ndarray:
    plddt = getattr(ctx.confidence, "plddt", None)
    if plddt is None:
        raise ValueError("ConfidenceRecord has no pldddt array")
    arr = np.asarray(plddt, dtype=float)
    if arr.ndim == 0:
        raise ValueError("plddt must be an array")
    return arr


@register_metric(
    MetricSpec(
        name="confidence.mean_plddt",
        category="confidence",
        description="Mean pLDDT over all residues",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
        tags=("confidence", "lddt"),
    )
)
def mean_plddt(ctx: EvaluationContext) -> float:
    return float(_plddt(ctx).mean())


@register_metric(
    MetricSpec(
        name="confidence.per_residue_plddt",
        category="confidence",
        description="Per-residue pLDDT values",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="residue",
        source="FoldMetrics / AlphaFold2",
        tags=("confidence",),
    )
)
def per_residue_plddt(ctx: EvaluationContext) -> list[float]:
    return [float(v) for v in _plddt(ctx)]


@register_metric(
    MetricSpec(
        name="confidence.min_plddt",
        category="confidence",
        description="Minimum pLDDT (weakest residue confidence)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
    )
)
def min_plddt(ctx: EvaluationContext) -> float:
    return float(_plddt(ctx).min())


@register_metric(
    MetricSpec(
        name="confidence.plddt_below_50_fraction",
        category="confidence",
        description="Fraction of residues with pLDDT < 50 (disordered)",
        version="1.0.0",
        unit="fraction",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
    )
)
def fraction_below_50(ctx: EvaluationContext) -> float:
    arr = _plddt(ctx)
    return float((arr < 50.0).sum() / arr.size)
