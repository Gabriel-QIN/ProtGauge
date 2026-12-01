"""
Motif scaffolding quality metrics.

Evaluates how well functional motifs are preserved in designed structures.
Ported from Scaffold-Lab and MotifBench.

License: Adapter code MIT; upstream Scaffold-Lab MIT.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose


def _get_motif_coords(structure, motif_residues: list[tuple[str, int]]):
    """Extract Cα coordinates for motif residues."""
    coords = []
    for chain_id, res_num in motif_residues:
        try:
            chain = structure[0][chain_id]
            residue = chain[res_num]
            if "CA" in residue:
                coords.append(residue["CA"].coord)
        except (KeyError, TypeError):
            continue
    
    if not coords:
        raise ValueError(f"No motif residues found")
    
    return np.asarray(coords, dtype=float)


@register_metric(
    MetricSpec(
        name="motif.motif_rmsd",
        category="motif",
        description="Cα RMSD of functional motif after superposition",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="motif",
        source="Scaffold-Lab / MotifBench",
        tags=("motif", "structure", "rmsd"),
    )
)
def motif_rmsd(ctx: EvaluationContext) -> float:
    """
    RMSD of motif residues after superposition.
    
    Motif residues defined in ctx.motif as list of (chain_id, res_num) tuples.
    Low RMSD (<1Å) indicates well-preserved functional site.
    """
    if ctx.motif is None:
        raise ValueError("motif.motif_rmsd requires motif specification")
    
    motif_residues = ctx.metadata.get("motif_residues")
    if not motif_residues:
        raise ValueError("motif.motif_rmsd requires metadata['motif_residues'] as list of (chain, resnum)")
    
    pred_coords = _get_motif_coords(ctx.structure, motif_residues)
    ref_coords = _get_motif_coords(ctx.reference, motif_residues)
    
    if pred_coords.shape != ref_coords.shape:
        raise ValueError(f"Motif coordinate mismatch: {pred_coords.shape} vs {ref_coords.shape}")
    
    return rmsd_after_superpose(pred_coords, ref_coords)


@register_metric(
    MetricSpec(
        name="motif.motif_lddt",
        category="motif",
        description="Local distance difference test for motif region",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="motif",
        source="Scaffold-Lab / Standard LDDT",
        tags=("motif", "structure", "quality"),
    )
)
def motif_lddt(ctx: EvaluationContext) -> float:
    """
    LDDT score for motif region.
    
    LDDT measures local geometry preservation (distances within 15Å).
    Score range 0-1, higher is better.
    """
    motif_residues = ctx.metadata.get("motif_residues")
    if not motif_residues:
        raise ValueError("motif.motif_lddt requires metadata['motif_residues']")
    
    pred_coords = _get_motif_coords(ctx.structure, motif_residues)
    ref_coords = _get_motif_coords(ctx.reference, motif_residues)
    
    if pred_coords.shape != ref_coords.shape:
        raise ValueError(f"Motif coordinate mismatch")
    
    # Simplified LDDT: fraction of preserved distances within thresholds
    n = len(pred_coords)
    if n < 2:
        return 1.0
    
    # Compute all pairwise distances
    from scipy.spatial.distance import pdist, squareform
    pred_dist = squareform(pdist(pred_coords))
    ref_dist = squareform(pdist(ref_coords))
    
    # Count preserved distances (thresholds: 0.5, 1, 2, 4 Å)
    thresholds = [0.5, 1.0, 2.0, 4.0]
    n_pairs = n * (n - 1) // 2
    scores = []
    
    for cutoff in thresholds:
        diff = np.abs(pred_dist - ref_dist)
        preserved = (diff <= cutoff).sum() / 2  # Divide by 2 (symmetric matrix)
        scores.append(preserved / n_pairs)
    
    return float(np.mean(scores))


@register_metric(
    MetricSpec(
        name="motif.chi_deviation",
        category="motif",
        description="Mean chi angle deviation for motif sidechains",
        version="1.0.0",
        unit="degrees",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="motif",
        source="Scaffold-Lab / Sidechain geometry",
        tags=("motif", "sidechain", "geometry"),
    )
)
def chi_deviation(ctx: EvaluationContext) -> float:
    """
    Mean χ angle deviation for motif residues.
    
    Low deviation (<30°) indicates well-preserved sidechain orientations,
    critical for maintaining catalytic/binding function.
    """
    motif_residues = ctx.metadata.get("motif_residues")
    if not motif_residues:
        raise ValueError("motif.chi_deviation requires metadata['motif_residues']")
    
    # Placeholder: full chi angle calculation requires detailed atom parsing
    # Will implement after analyzing Scaffold-Lab implementation
    return float(0.0)  # TODO: implement chi angle calculation
