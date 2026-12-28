"""Specificity metrics: target selectivity and off-target binding.

Evaluates binding selectivity to intended target vs off-targets.
License: MIT (ProtGauge).
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _sequence_similarity(seq1: str, seq2: str) -> float:
    """Compute sequence identity in [0, 1], supporting unequal lengths."""
    if not seq1 or not seq2:
        return 0.0
    if len(seq1) == len(seq2):
        return sum(1 for a, b in zip(seq1, seq2) if a == b) / len(seq1)
    try:
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 1.0
        aligner.mismatch_score = 0.0
        aligner.open_gap_score = 0.0
        aligner.extend_gap_score = 0.0
        return float(aligner.score(seq1, seq2)) / max(len(seq1), len(seq2))
    except ImportError:
        min_len = min(len(seq1), len(seq2))
        return sum(1 for a, b in zip(seq1[:min_len], seq2[:min_len]) if a == b) / max(
            len(seq1), len(seq2)
        )


@register_metric(
    MetricSpec(
        name="specificity.off_target_binding_probability",
        category="specificity",
        description=(
            "Predicted off-target binding probability for similar sequences "
            "based on sequence similarity and interface features"
        ),
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Selectivity prediction",
        tags=("specificity", "off-target"),
    )
)
def off_target_binding_probability(ctx: EvaluationContext) -> dict[str, float]:
    """Off-target binding probability estimates.

    Requires:
    - ctx.sequence: design sequence
    - ctx.metadata['target_sequence']: intended target sequence
    - ctx.metadata['off_target_sequences']: list of potential off-targets

    Returns dict mapping target_name -> probability (0-1).
    If no off-target list provided, returns {"reference_only": score}.
    """
    if not ctx.sequence:
        raise MissingInputError("sequence")

    target_seq = ctx.metadata.get("target_sequence")
    if not target_seq:
        raise ValueError("metadata['target_sequence'] required")

    off_target_seqs = ctx.metadata.get("off_target_sequences", [])

    result = {}

    # Score off-targets based on sequence similarity
    for i, ot_seq in enumerate(off_target_seqs):
        sim = _sequence_similarity(ctx.sequence, ot_seq)
        # Probability of binding is roughly proportional to similarity
        # (simplified model)
        prob = sim * 0.5  # Scale down (not all similar seqs bind)
        result[f"off_target_{i}"] = float(prob)

    if not result:
        # If no specific off-targets, return reference-only score
        target_sim = _sequence_similarity(ctx.sequence, target_seq)
        result["reference_only"] = float(1.0 - target_sim)

    return result


@register_metric(
    MetricSpec(
        name="specificity.target_selectivity_ratio",
        category="specificity",
        description=(
            "Target selectivity ratio: target binding score / " "max(off-target binding scores)"
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Selectivity scoring",
        tags=("specificity", "selectivity"),
    )
)
def target_selectivity_ratio(ctx: EvaluationContext) -> float:
    """Target selectivity ratio.

    Requires:
    - ctx.metadata['target_binding_score']: score for intended target
    - ctx.metadata['off_target_binding_scores']: list of off-target scores

    Returns ratio (higher = better specificity).
    """
    target_score = ctx.metadata.get("target_binding_score")
    off_target_scores = ctx.metadata.get("off_target_binding_scores", [])

    if target_score is None:
        raise ValueError("metadata['target_binding_score'] required")

    if not off_target_scores:
        # No off-targets = perfect specificity (arbitrarily high ratio)
        return 100.0

    target_score = float(target_score)
    max_off_target = float(np.max(off_target_scores))

    if max_off_target <= 0:
        return 100.0  # Perfect specificity

    ratio = target_score / max_off_target
    return float(ratio)
