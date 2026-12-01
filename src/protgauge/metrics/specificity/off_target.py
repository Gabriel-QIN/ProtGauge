"""
Specificity metrics: off-target binding and promiscuity assessment.

Evaluates whether a binder is specific to its target.
Requires binding prediction models (e.g., AlphaFold, docking scores).

License: Adapter code MIT.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="specificity.off_target_score",
        category="specificity",
        description="Off-target binding risk: max predicted affinity to non-targets",
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Multi-target docking/prediction",
        tags=("specificity", "off-target"),
    )
)
def off_target_score(ctx: EvaluationContext) -> float:
    """
    Off-target binding score.
    
    Requires ctx.metadata['off_target_scores'] as list of predicted
    binding scores to non-target proteins.
    
    Returns maximum off-target score (normalized 0-1).
    Lower is better (indicates high specificity).
    """
    off_target_scores = ctx.metadata.get("off_target_scores")
    
    if off_target_scores is None or len(off_target_scores) == 0:
        raise ValueError(
            "specificity.off_target_score requires metadata['off_target_scores'] "
            "(list of predicted binding scores to non-target proteins)"
        )
    
    # Return max off-target score (worst case)
    max_score = float(np.max(off_target_scores))
    return max_score


@register_metric(
    MetricSpec(
        name="specificity.specificity_ratio",
        category="specificity",
        description="Specificity ratio: target affinity / max off-target affinity",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Binding selectivity assessment",
        tags=("specificity", "selectivity"),
    )
)
def specificity_ratio(ctx: EvaluationContext) -> float:
    """
    Specificity ratio: target_score / max_off_target_score.
    
    Requires:
    - ctx.metadata['target_binding_score']: predicted affinity to target
    - ctx.metadata['off_target_scores']: list of off-target affinities
    
    High ratio (>10) indicates good specificity.
    """
    target_score = ctx.metadata.get("target_binding_score")
    off_target_scores = ctx.metadata.get("off_target_scores")
    
    if target_score is None:
        raise ValueError(
            "specificity.specificity_ratio requires metadata['target_binding_score']"
        )
    
    if off_target_scores is None or len(off_target_scores) == 0:
        raise ValueError(
            "specificity.specificity_ratio requires metadata['off_target_scores']"
        )
    
    target_score = float(target_score)
    max_off_target = float(np.max(off_target_scores))
    
    if max_off_target == 0:
        return float('inf')
    
    ratio = target_score / max_off_target
    return float(ratio)


@register_metric(
    MetricSpec(
        name="specificity.promiscuity_index",
        category="specificity",
        description="Promiscuity index: number of significant off-target interactions",
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Promiscuity assessment",
        tags=("specificity", "promiscuity"),
    )
)
def promiscuity_index(ctx: EvaluationContext) -> float:
    """
    Promiscuity index: count of significant off-target binders.
    
    Requires ctx.metadata['off_target_scores'] and optional 'promiscuity_threshold'.
    Counts how many off-targets score above threshold (default: 0.5).
    
    Low count (0-2) indicates high specificity.
    """
    off_target_scores = ctx.metadata.get("off_target_scores")
    threshold = ctx.metadata.get("promiscuity_threshold", 0.5)
    
    if off_target_scores is None or len(off_target_scores) == 0:
        raise ValueError(
            "specificity.promiscuity_index requires metadata['off_target_scores']"
        )
    
    off_target_scores = np.array(off_target_scores, dtype=float)
    n_promiscuous = int((off_target_scores > threshold).sum())
    
    return float(n_promiscuous)
