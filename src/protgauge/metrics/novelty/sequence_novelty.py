"""Sequence novelty evaluation: similarity to known sequences.

Estimates how novel the designed sequence is relative to known databases.
Uses ``Bio.Align.PairwiseAligner`` for unequal-length sequence comparisons and
cosine / Jaccard k-mer similarity for fold fingerprints.
License: MIT (ProtGauge).
"""

from __future__ import annotations

from collections import Counter

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

_AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def _basic_sequence_identity(query: str, target: str) -> float:
    """Sequence identity in [0, 1] supporting both equal and unequal lengths."""
    if not query or not target:
        return 0.0
    if len(query) == len(target):
        return sum(1 for a, b in zip(query, target) if a == b) / len(query)
    try:
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 1.0
        aligner.mismatch_score = 0.0
        aligner.open_gap_score = 0.0
        aligner.extend_gap_score = 0.0
        score = float(aligner.score(query, target))
        return score / max(len(query), len(target))
    except ImportError:
        min_len = min(len(query), len(target))
        return sum(1 for a, b in zip(query[:min_len], target[:min_len]) if a == b) / max(
            len(query), len(target)
        )


def _max_identity_in_database(query: str, db_sequences: list[str]) -> float:
    """Find maximum sequence identity to any sequence in database."""
    if not db_sequences:
        return 0.0
    return max(_basic_sequence_identity(query, db_seq) for db_seq in db_sequences)


def _aa_composition_vector(seq: str) -> np.ndarray:
    counts = Counter(seq.upper())
    vec = np.asarray([counts.get(aa, 0) for aa in _AA_ALPHABET], dtype=float)
    total = float(vec.sum())
    return vec / total if total > 0 else vec


def _cosine_similarity(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if na < 1e-12 or nb < 1e-12:
        return 0.0
    return float(np.clip(np.dot(a, b) / (na * nb), 0.0, 1.0))


def _kmer_set(text: str, k: int = 3) -> set[str]:
    t = text.upper()
    if len(t) < k:
        return {t} if t else set()
    return {t[i : i + k] for i in range(len(t) - k + 1)}


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


@register_metric(
    MetricSpec(
        name="novelty.sequence_identity_to_pdb",
        category="novelty",
        description=(
            "Maximum sequence identity to any sequence in reference database "
            "(lower = more novel)"
        ),
        version="2.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Sequence novelty",
        tags=("novelty", "sequence"),
    )
)
def sequence_identity_to_pdb(ctx: EvaluationContext) -> float:
    """Max sequence identity (0-1) to ``ctx.metadata['pdb_reference_sequences']``."""
    if not ctx.sequence:
        raise MissingInputError("sequence")
    pdb_seqs = ctx.metadata.get("pdb_reference_sequences")
    if not pdb_seqs:
        raise ValueError(
            "novelty.sequence_identity_to_pdb requires metadata['pdb_reference_sequences']"
        )
    return float(_max_identity_in_database(ctx.sequence, pdb_seqs))


@register_metric(
    MetricSpec(
        name="novelty.fold_novelty_score",
        category="novelty",
        description="Fold novelty: 1 - (structural/fingerprint similarity to known folds)",
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Structural novelty",
        tags=("novelty", "structure"),
    )
)
def fold_novelty_score(ctx: EvaluationContext) -> float:
    """Compute fold novelty in [0, 1] using vector cosine or k-mer Jaccard similarity.

    If ``ctx.metadata['known_fold_fingerprints']`` contains numeric vectors,
    compares against ``ctx.metadata['query_fold_fingerprint']`` (or the 20-AA
    composition vector of ``ctx.sequence``). If it contains strings, computes
    3-mer Jaccard similarity against ``query_fold_fingerprint`` or ``ctx.sequence``.
    Falls back to normalized Shannon sequence entropy when no fingerprints are given.
    """
    if not ctx.sequence:
        raise MissingInputError("sequence")

    known_folds = ctx.metadata.get("known_fold_fingerprints")
    if not known_folds:
        aa_counts = Counter(ctx.sequence)
        total = len(ctx.sequence)
        entropy = -sum(
            (count / total) * np.log2(count / total) for count in aa_counts.values() if count > 0
        )
        return float(min(1.0, entropy / 4.32))

    query_fp = ctx.metadata.get("query_fold_fingerprint")
    sims: list[float] = []
    for fp in known_folds:
        if isinstance(fp, (list, tuple, np.ndarray)):
            ref_vec = np.asarray(fp, dtype=float)
            q_vec = (
                np.asarray(query_fp, dtype=float)
                if isinstance(query_fp, (list, tuple, np.ndarray))
                else _aa_composition_vector(ctx.sequence)
            )
            if ref_vec.shape == q_vec.shape:
                sims.append(_cosine_similarity(q_vec, ref_vec))
        else:
            q_str = query_fp if isinstance(query_fp, str) else ctx.sequence
            sims.append(_jaccard(_kmer_set(q_str), _kmer_set(str(fp))))

    max_sim = max(sims) if sims else 0.0
    return float(np.clip(1.0 - max_sim, 0.0, 1.0))
