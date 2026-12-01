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


# BLOSUM62 matrix (simplified, most common substitutions)
_BLOSUM62 = {
    'A': {'A': 4, 'R': -1, 'N': -2, 'D': -2, 'C': 0, 'Q': -1, 'E': -1, 'G': 0, 'H': -2, 'I': -1, 'L': -1, 'K': -1, 'M': -1, 'F': -2, 'P': -1, 'S': 1, 'T': 0, 'W': -3, 'Y': -2, 'V': 0},
    'R': {'A': -1, 'R': 5, 'N': 0, 'D': -2, 'C': -3, 'Q': 1, 'E': 0, 'G': -2, 'H': 0, 'I': -3, 'L': -2, 'K': 2, 'M': -1, 'F': -3, 'P': -2, 'S': -1, 'T': -1, 'W': -3, 'Y': -2, 'V': -3},
    'N': {'A': -2, 'R': 0, 'N': 6, 'D': 1, 'C': -3, 'Q': 0, 'E': 0, 'G': 0, 'H': 1, 'I': -3, 'L': -3, 'K': 0, 'M': -2, 'F': -3, 'P': -2, 'S': 1, 'T': 0, 'W': -4, 'Y': -2, 'V': -3},
    'D': {'A': -2, 'R': -2, 'N': 1, 'D': 6, 'C': -3, 'Q': 0, 'E': 2, 'G': -1, 'H': -1, 'I': -3, 'L': -4, 'K': -1, 'M': -3, 'F': -3, 'P': -1, 'S': 0, 'T': -1, 'W': -4, 'Y': -3, 'V': -3},
    'C': {'A': 0, 'R': -3, 'N': -3, 'D': -3, 'C': 9, 'Q': -3, 'E': -4, 'G': -3, 'H': -3, 'I': -1, 'L': -1, 'K': -3, 'M': -1, 'F': -2, 'P': -3, 'S': -1, 'T': -1, 'W': -2, 'Y': -2, 'V': -1},
}

def _blosum_score(aa1: str, aa2: str) -> int:
    """Get BLOSUM62 score for two amino acids."""
    if aa1 not in _BLOSUM62 or aa2 not in _BLOSUM62.get(aa1, {}):
        return -4  # Unknown/gap penalty
    return _BLOSUM62[aa1][aa2]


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
    designed = ctx.sequence
    reference = ctx.metadata.get("reference_sequence")
    
    if reference is None:
        raise ValueError("sequence.recovery requires metadata['reference_sequence']")
    
    if len(designed) != len(reference):
        raise ValueError(f"Length mismatch: designed={len(designed)}, reference={len(reference)}")
    
    matches = sum(1 for d, r in zip(designed, reference) if d == r)
    return float(100.0 * matches / len(designed))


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
    Sequence identity: same as recovery, but more general naming.
    
    Requires ctx.metadata['reference_sequence'].
    """
    return recovery(ctx)


@register_metric(
    MetricSpec(
        name="sequence.blosum_similarity",
        category="sequence",
        description="BLOSUM62-weighted sequence similarity score",
        version="1.0.0",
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
    
    Sum of BLOSUM62 scores for all aligned positions,
    normalized by sequence length.
    """
    designed = ctx.sequence
    reference = ctx.metadata.get("reference_sequence")
    
    if reference is None:
        raise ValueError("sequence.blosum_similarity requires metadata['reference_sequence']")
    
    if len(designed) != len(reference):
        raise ValueError(f"Length mismatch: designed={len(designed)}, reference={len(reference)}")
    
    total_score = sum(_blosum_score(d, r) for d, r in zip(designed, reference))
    return float(total_score / len(designed))
