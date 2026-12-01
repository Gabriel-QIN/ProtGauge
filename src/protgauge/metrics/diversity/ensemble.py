"""
Diversity metrics for ensemble evaluation.

Measures sequence and structural diversity across multiple designs.
Ported from Scaffold-Lab and design community practice.

License: Adapter code MIT; upstream Scaffold-Lab MIT.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="diversity.pairwise_sequence_diversity",
        category="diversity",
        description="Mean pairwise sequence diversity (1 - identity) across ensemble",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="ensemble",
        source="Scaffold-Lab / Standard practice",
        tags=("diversity", "sequence"),
    )
)
def pairwise_sequence_diversity(ctx: EvaluationContext) -> float:
    """
    Pairwise sequence diversity.
    
    Requires ctx.metadata['ensemble_sequences'] as list of sequences.
    Returns mean (1 - identity) across all pairs.
    
    High diversity (>0.3) indicates exploration of sequence space.
    """
    ensemble = ctx.metadata.get("ensemble_sequences")
    if not ensemble or len(ensemble) < 2:
        raise ValueError("diversity.pairwise_sequence_diversity requires metadata['ensemble_sequences'] with ≥2 sequences")
    
    n = len(ensemble)
    diversities = []
    
    for i in range(n):
        for j in range(i + 1, n):
            seq1, seq2 = ensemble[i], ensemble[j]
            if len(seq1) != len(seq2):
                continue
            
            matches = sum(1 for a, b in zip(seq1, seq2) if a == b)
            identity = matches / len(seq1)
            diversities.append(1.0 - identity)
    
    if not diversities:
        return 0.0
    
    return float(np.mean(diversities))


@register_metric(
    MetricSpec(
        name="diversity.pairwise_structure_diversity",
        category="diversity",
        description="Mean pairwise Cα RMSD across ensemble",
        version="1.0.0",
        unit="A",
        direction="higher_better",
        requires=("structure",),
        scope="ensemble",
        source="Scaffold-Lab / Standard practice",
        tags=("diversity", "structure"),
    )
)
def pairwise_structure_diversity(ctx: EvaluationContext) -> float:
    """
    Pairwise structural diversity (mean RMSD).
    
    Requires ctx.metadata['ensemble_structures'] as list of structures.
    Returns mean Cα RMSD across all pairs.
    
    High RMSD (>3Å) indicates diverse backbone conformations.
    """
    ensemble = ctx.metadata.get("ensemble_structures")
    if not ensemble or len(ensemble) < 2:
        raise ValueError("diversity.pairwise_structure_diversity requires metadata['ensemble_structures'] with ≥2 structures")
    
    from protgauge.geometry.alignment import rmsd_after_superpose
    
    def _get_ca(struct):
        coords = []
        for res in struct.get_residues():
            if res.id[0] == " " and "CA" in res:
                coords.append(res["CA"].coord)
        return np.asarray(coords, dtype=float)
    
    n = len(ensemble)
    rmsds = []
    
    for i in range(n):
        for j in range(i + 1, n):
            ca1 = _get_ca(ensemble[i])
            ca2 = _get_ca(ensemble[j])
            
            if ca1.shape == ca2.shape and len(ca1) > 0:
                rmsds.append(rmsd_after_superpose(ca1, ca2))
    
    if not rmsds:
        return 0.0
    
    return float(np.mean(rmsds))


@register_metric(
    MetricSpec(
        name="diversity.cluster_coverage",
        category="diversity",
        description="Number of distinct sequence clusters in ensemble",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("sequence",),
        scope="ensemble",
        source="Scaffold-Lab / Clustering-based diversity",
        tags=("diversity", "clustering"),
    )
)
def cluster_coverage(ctx: EvaluationContext) -> float:
    """
    Number of distinct clusters (identity < 70%).
    
    Requires ctx.metadata['ensemble_sequences'].
    Uses single-linkage clustering at 70% identity threshold.
    
    More clusters = better coverage of sequence space.
    """
    ensemble = ctx.metadata.get("ensemble_sequences")
    if not ensemble or len(ensemble) < 2:
        raise ValueError("diversity.cluster_coverage requires metadata['ensemble_sequences'] with ≥2 sequences")
    
    n = len(ensemble)
    
    # Compute pairwise identity matrix
    identity_matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                identity_matrix[i, j] = 1.0
            elif len(ensemble[i]) == len(ensemble[j]):
                matches = sum(1 for a, b in zip(ensemble[i], ensemble[j]) if a == b)
                identity_matrix[i, j] = matches / len(ensemble[i])
    
    # Simple clustering: find connected components at 70% identity
    threshold = 0.70
    visited = set()
    n_clusters = 0
    
    def dfs(node):
        visited.add(node)
        for neighbor in range(n):
            if neighbor not in visited and identity_matrix[node, neighbor] >= threshold:
                dfs(neighbor)
    
    for i in range(n):
        if i not in visited:
            dfs(i)
            n_clusters += 1
    
    return float(n_clusters)
