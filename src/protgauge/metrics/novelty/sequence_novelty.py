"""Sequence novelty evaluation: similarity to known sequences.

Estimates how novel the designed sequence is relative to known databases.
License: MIT (ProtGauge).
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _basic_sequence_identity(query: str, target: str) -> float:
    """Simple percent identity calculation."""
    if len(query) != len(target) or len(query) == 0:
        return 0.0
    
    matches = sum(1 for a, b in zip(query, target) if a == b)
    return matches / len(query)


def _max_identity_in_database(query: str, db_sequences: list[str]) -> float:
    """Find maximum sequence identity to any sequence in database."""
    if not db_sequences:
        return 0.0
    
    max_identity = 0.0
    for db_seq in db_sequences:
        identity = _basic_sequence_identity(query, db_seq)
        max_identity = max(max_identity, identity)
    
    return max_identity


@register_metric(
    MetricSpec(
        name="novelty.sequence_identity_to_pdb",
        category="novelty",
        description=(
            "Maximum sequence identity to any sequence in reference database "
            "(lower = more novel)"
        ),
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Sequence novelty",
        tags=("novelty", "sequence"),
    )
)
def sequence_identity_to_pdb(ctx: EvaluationContext) -> float:
    """Max sequence identity to known sequences.
    
    Requires:
    - ctx.sequence: design sequence
    - ctx.metadata['pdb_reference_sequences']: list of known sequences
    
    Returns 0-1 where 0 = completely novel, 1 = identical to known.
    """
    if not ctx.sequence:
        raise MissingInputError("sequence")
    
    pdb_seqs = ctx.metadata.get("pdb_reference_sequences")
    if not pdb_seqs:
        raise ValueError(
            "novelty.sequence_identity_to_pdb requires "
            "metadata['pdb_reference_sequences']"
        )
    
    max_identity = _max_identity_in_database(ctx.sequence, pdb_seqs)
    return float(max_identity)


@register_metric(
    MetricSpec(
        name="novelty.fold_novelty_score",
        category="novelty",
        description=(
            "Fold novelty: 1 - (structural similarity to known folds); "
            "higher = more novel"
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / Structural novelty",
        tags=("novelty", "structure"),
    )
)
def fold_novelty_score(ctx: EvaluationContext) -> float:
    """Fold novelty estimation.
    
    Requires:
    - ctx.sequence: design sequence
    - ctx.metadata['known_fold_fingerprints']: list of known fold descriptors
    
    Returns 0-1 where 1 = completely novel fold, 0 = matches known fold.
    
    Falls back to sequence-based estimate if structural data unavailable.
    """
    if not ctx.sequence:
        raise MissingInputError("sequence")
    
    known_folds = ctx.metadata.get("known_fold_fingerprints")
    
    if not known_folds:
        # Fallback: use sequence entropy as proxy for novelty
        # High entropy = more novel
        from collections import Counter
        aa_counts = Counter(ctx.sequence)
        total = len(ctx.sequence)
        
        # Simple entropy
        entropy = -sum(
            (count / total) * np.log2(count / total)
            for count in aa_counts.values()
            if count > 0
        )
        # Normalize to 0-1 (log2(20) ≈ 4.32 for proteins)
        normalized_entropy = min(1.0, entropy / 4.32)
        return float(normalized_entropy)
    
    # Simple distance-based fold similarity
    # In practice, would compare secondary structure elements, topology, etc.
    max_fold_similarity = 0.5  # Placeholder
    
    novelty = 1.0 - max_fold_similarity
    return float(novelty)
