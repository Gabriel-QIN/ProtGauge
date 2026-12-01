"""
pTM / ipTM metrics, ported from FoldMetrics.

These read directly off the ConfidenceRecord (parsed by adapters).
"""
from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="confidence.ptm",
        category="confidence",
        description="Predicted TM-score (whole-chain)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
    )
)
def ptm(ctx: EvaluationContext) -> float:
    v = getattr(ctx.confidence, "ptm", None)
    if v is None:
        raise ValueError("ConfidenceRecord has no ptm value")
    return float(v)


@register_metric(
    MetricSpec(
        name="confidence.iptm",
        category="confidence",
        description="Interface-predicted TM-score (inter-chain confidence)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
        tags=("interface",),
    )
)
def iptm(ctx: EvaluationContext) -> float:
    v = getattr(ctx.confidence, "iptm", None)
    if v is None:
        raise ValueError("ConfidenceRecord has no iptm value")
    return float(v)


@register_metric(
    MetricSpec(
        name="confidence.ranking_confidence",
        category="confidence",
        description="AlphaFold-Multimer ranking confidence: 0.8*ipTM + 0.2*pTM (AF-Multimer only)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2-Multimer (Evans et al. 2022)",
        tags=("confidence", "ranking"),
    )
)
def ranking_confidence(ctx: EvaluationContext) -> float:
    """AlphaFold-Multimer ranking confidence: 0.8*ipTM + 0.2*pTM."""
    ptm_val = getattr(ctx.confidence, "ptm", None)
    iptm_val = getattr(ctx.confidence, "iptm", None)
    
    if iptm_val is not None and ptm_val is not None:
        return float(0.8 * iptm_val + 0.2 * ptm_val)
    elif ptm_val is not None:
        return float(ptm_val)
    else:
        raise ValueError("ConfidenceRecord has neither ptm nor iptm")
