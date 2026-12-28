"""Specificity metrics: multi-target discrimination scoring.

These metrics require additional data attached to the EvaluationContext
(typically a multi-target alignment or a set of off-target structures)
and will return `missing_input` when that data is absent.

Approach ported from: PXDesignBench (Apache-2.0) multi-state design scoring.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


@register_metric(
    MetricSpec(
        name="specificity.selectivity",
        category="specificity",
        description=(
            "Selectivity score: on-target interface score minus the mean "
            "off-target interface score. Requires ctx.properties['specificity.off_targets'] "
            "as a list of EvaluationContext-like objects with interface scores."
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
    )
)
def selectivity(ctx: EvaluationContext) -> float:
    """On-target minus mean off-target interface score."""
    off_targets = ctx.properties.get("specificity.off_targets")
    if not off_targets:
        raise MissingInputError("specificity.off_targets (list of off-target scores)")

    on_score = ctx.properties.get("specificity.on_target_score")
    if on_score is None:
        raise MissingInputError("specificity.on_target_score")

    off_scores = [float(o) for o in off_targets]
    return float(on_score) - sum(off_scores) / len(off_scores)


@register_metric(
    MetricSpec(
        name="specificity.interface_gap",
        category="specificity",
        description="Gap between best on-target and best off-target interface score",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
    )
)
def interface_gap(ctx: EvaluationContext) -> float:
    off_targets = ctx.properties.get("specificity.off_targets")
    if not off_targets:
        raise MissingInputError("specificity.off_targets (list of off-target scores)")

    on_score = ctx.properties.get("specificity.on_target_score")
    if on_score is None:
        raise MissingInputError("specificity.on_target_score")

    best_off = max(float(o) for o in off_targets)
    return float(on_score) - best_off
