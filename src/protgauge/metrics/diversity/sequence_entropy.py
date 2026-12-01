"""Position-wise sequence entropy from multiple sequence alignment.

Computes Shannon entropy at each residue position.
License: MIT (ProtGauge).
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _shannon_entropy(frequencies: list[float]) -> float:
    """Compute Shannon entropy from frequency distribution.
    
    Args:
        frequencies: list of amino acid frequencies (0-1), sum ~= 1
    
    Returns:
        Shannon entropy (bits), range 0 to log2(20) for proteins
    """
    freqs = np.array(frequencies, dtype=float)
    freqs = freqs[freqs > 0]  # Remove zero entries
    
    return float(-np.sum(freqs * np.log2(freqs)))


@register_metric(
    MetricSpec(
        name="diversity.sequence_entropy_per_position",
        category="diversity",
        description=(
            "Shannon entropy of amino acid distribution at each position "
            "in multiple sequence alignment"
        ),
        version="1.0.0",
        unit="bits",
        direction="none",
        requires=("sequence",),
        scope="residue",
        source="ProtGauge / MSA analysis",
        tags=("diversity", "sequence"),
    )
)
def sequence_entropy_per_position(ctx: EvaluationContext) -> list[float]:
    """Position-wise Shannon entropy.
    
    Requires ctx.metadata['sequence_alignment'] with aligned sequences.
    
    Returns list of entropy values, one per residue position.
    Length = alignment length.
    """
    alignment = ctx.metadata.get("sequence_alignment")
    if not alignment or len(alignment) < 2:
        raise ValueError(
            "diversity.sequence_entropy_per_position requires "
            "metadata['sequence_alignment'] with ≥2 aligned sequences"
        )
    
    # Validate alignment lengths match
    lengths = set(len(seq) for seq in alignment)
    if len(lengths) > 1:
        raise ValueError(
            "sequence_alignment has variable lengths; "
            "all sequences must be aligned to same length"
        )
    
    aln_length = len(alignment[0])
    n_seqs = len(alignment)
    
    # 20 amino acids (or 21 with gap)
    aa_letters = "ACDEFGHIKLMNPQRSTVWY-"
    
    entropies = []
    
    for pos in range(aln_length):
        # Count amino acids at this position
        counts = {aa: 0 for aa in aa_letters}
        
        for seq in alignment:
            aa = seq[pos].upper()
            if aa in counts:
                counts[aa] += 1
            else:
                counts[aa] = 1  # Unknown residue
        
        # Compute frequencies
        frequencies = [counts[aa] / n_seqs for aa in aa_letters]
        
        # Shannon entropy
        entropy = _shannon_entropy(frequencies)
        entropies.append(entropy)
    
    return entropies
