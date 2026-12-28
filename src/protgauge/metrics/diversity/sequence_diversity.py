"""Sequence diversity metrics for ensembles / multi-sample batches.

Ported from: Scaffold-Lab (MIT) diversity evaluation.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _pairwise_identity(seqs: list[str]) -> np.ndarray:
    """Return upper-triangle pairwise identity matrix for a list of sequences."""
    n = len(seqs)
    mat = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = seqs[i].upper(), seqs[j].upper()
            L = min(len(a), len(b))
            if L == 0:
                continue
            matches = sum(x == y for x, y in zip(a, b))
            mat[i, j] = matches / L
            mat[j, i] = mat[i, j]
    return mat


@register_metric(
    MetricSpec(
        name="diversity.mean_pairwise_identity",
        category="diversity",
        description=(
            "Mean pairwise sequence identity across all designs in an ensemble. "
            "Requires ctx.properties['diversity.sequences'] as list[str]."
        ),
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Scaffold-Lab (MIT)",
        tags=("design", "diversity"),
    )
)
def mean_pairwise_identity(ctx: EvaluationContext) -> float:
    """Mean pairwise sequence identity across ensemble."""
    seqs: list[str] | None = ctx.properties.get("diversity.sequences")
    if not seqs or len(seqs) < 2:
        # single sequence context — return 0 (identity with itself is 1 but
        # that's a degenerate case; diversity of a singleton ensemble is 0)
        if ctx.sequence:
            return 0.0
        raise MissingInputError("diversity.sequences (list of >=2 sequences)")

    mat = _pairwise_identity(seqs)
    n = len(seqs)
    total = mat.sum()
    pairs = n * (n - 1)
    return float(total / pairs) if pairs > 0 else 0.0


@register_metric(
    MetricSpec(
        name="diversity.sequence_entropy",
        category="diversity",
        description=(
            "Mean per-position Shannon entropy across a sequence ensemble. "
            "Requires ctx.properties['diversity.sequences'] as list[str]."
        ),
        version="1.0.0",
        unit="bits",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="Scaffold-Lab (MIT)",
        tags=("design", "diversity"),
    )
)
def sequence_entropy(ctx: EvaluationContext) -> float:
    """Mean per-column Shannon entropy over sequence ensemble."""
    seqs: list[str] | None = ctx.properties.get("diversity.sequences")
    if not seqs or len(seqs) < 2:
        if ctx.sequence:
            return 0.0
        raise MissingInputError("diversity.sequences (list of >=2 sequences)")

    max_len = max(len(s) for s in seqs)
    # pad shorter sequences with gap character
    padded = [s.upper().ljust(max_len, "-") for s in seqs]

    entropies = []
    for col in range(max_len):
        aa_counts: dict[str, int] = {}
        for s in padded:
            aa = s[col]
            aa_counts[aa] = aa_counts.get(aa, 0) + 1
        total = sum(aa_counts.values())
        H = 0.0
        for count in aa_counts.values():
            p = count / total
            if p > 0:
                H -= p * np.log2(p)
        entropies.append(H)

    return float(np.mean(entropies)) if entropies else 0.0


@register_metric(
    MetricSpec(
        name="diversity.unique_sequences",
        category="diversity",
        description=(
            "Number of unique sequences in ensemble. "
            "Requires ctx.properties['diversity.sequences'] as list[str]."
        ),
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="Scaffold-Lab (MIT)",
        tags=("design", "diversity"),
    )
)
def unique_sequences(ctx: EvaluationContext) -> float:
    seqs: list[str] | None = ctx.properties.get("diversity.sequences")
    if not seqs:
        if ctx.sequence:
            return 1.0
        raise MissingInputError("diversity.sequences")
    return float(len(set(s.upper() for s in seqs)))
