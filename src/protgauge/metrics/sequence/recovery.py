"""
Sequence recovery and identity metrics.

sequence.recovery: percentage of correctly designed residues (designed vs reference)
sequence.identity: pairwise sequence identity
sequence.blosum_similarity: BLOSUM62-weighted similarity score

Ported from PXDesignBench and standard bioinformatics practice.
License: Adapter code MIT; upstream PXDesignBench Apache-2.0.
"""
from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

# Full BLOSUM62 substitution matrix for the 20 standard amino acids,
# in the canonical NCBI row/column order.
_AA_ORDER = "ARNDCQEGHILKMFPSTWYV"

_BLOSUM62_ROWS = (
    ( 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0),  # A
    (-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3),  # R
    (-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3),  # N
    (-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3),  # D
    ( 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1),  # C
    (-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2),  # Q
    (-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2),  # E
    ( 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3),  # G
    (-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3),  # H
    (-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3),  # I
    (-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1),  # L
    (-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2),  # K
    (-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1),  # M
    (-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1),  # F
    (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2),  # P
    ( 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2),  # S
    ( 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0),  # T
    (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3),  # W
    (-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1),  # Y
    ( 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4),  # V
)

_BLOSUM62: dict[str, dict[str, int]] = {
    aa: {other: _BLOSUM62_ROWS[i][j] for j, other in enumerate(_AA_ORDER)}
    for i, aa in enumerate(_AA_ORDER)
}

# Score used when either residue is outside the 20 standard amino acids
# (gaps, X, B, Z, non-canonical codes).
_UNKNOWN_SCORE = -4


def _blosum_score(aa1: str, aa2: str) -> int:
    """BLOSUM62 score for two amino acids; -4 for non-standard residues."""
    row = _BLOSUM62.get(aa1.upper())
    if row is None:
        return _UNKNOWN_SCORE
    return row.get(aa2.upper(), _UNKNOWN_SCORE)


def _aligned_pair(ctx: EvaluationContext, metric_name: str) -> tuple[str, str]:
    """
    Fetch the designed and reference sequences for ``metric_name``.

    Error messages name the calling metric so a failure in the result table
    points at the metric the user actually requested.
    """
    designed = ctx.sequence
    reference = ctx.metadata.get("reference_sequence")

    if reference is None:
        raise ValueError(f"{metric_name} requires metadata['reference_sequence']")

    if len(designed) != len(reference):
        raise ValueError(
            f"{metric_name}: length mismatch: designed={len(designed)}, "
            f"reference={len(reference)}"
        )
    return designed, reference


def _percent_identity(ctx: EvaluationContext, metric_name: str) -> float:
    designed, reference = _aligned_pair(ctx, metric_name)
    matches = sum(1 for d, r in zip(designed, reference) if d == r)
    return float(100.0 * matches / len(designed))


@register_metric(
    MetricSpec(
        name="sequence.recovery",
        category="sequence",
        description="Sequence recovery: percentage of correctly designed residues",
        version="1.0.0",
        unit="%",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench / Standard practice",
        tags=("sequence", "design"),
    )
)
def recovery(ctx: EvaluationContext) -> float:
    """
    Sequence recovery percentage.

    Requires ctx.metadata['reference_sequence'] to compare against.
    Returns percentage of positions with identical residues.
    """
    return _percent_identity(ctx, "sequence.recovery")


@register_metric(
    MetricSpec(
        name="sequence.identity",
        category="sequence",
        description="Pairwise sequence identity percentage",
        version="1.0.0",
        unit="%",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench / Standard practice",
        tags=("sequence",),
    )
)
def identity(ctx: EvaluationContext) -> float:
    """
    Sequence identity: same calculation as recovery, more general naming.

    Requires ctx.metadata['reference_sequence'].
    """
    return _percent_identity(ctx, "sequence.identity")


@register_metric(
    MetricSpec(
        name="sequence.blosum_similarity",
        category="sequence",
        description="BLOSUM62-weighted sequence similarity score",
        version="1.1.0",
        unit="score",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench / BLOSUM62 matrix",
        tags=("sequence", "similarity"),
    )
)
def blosum_similarity(ctx: EvaluationContext) -> float:
    """
    BLOSUM62 similarity score.

    Sum of BLOSUM62 scores over aligned positions, divided by length.
    """
    designed, reference = _aligned_pair(ctx, "sequence.blosum_similarity")
    total_score = sum(_blosum_score(d, r) for d, r in zip(designed, reference))
    return float(total_score / len(designed))
