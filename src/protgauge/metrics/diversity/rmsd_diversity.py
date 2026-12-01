"""Structural diversity metric: RMSD distribution across ensemble.

Measures spread in Cα backbone conformations.
License: MIT (ProtGauge).
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _get_ca_coords(structure) -> np.ndarray:
    """Extract Cα atom coordinates from structure."""
    coords = []
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                if "CA" in residue:
                    coords.append(residue["CA"].get_vector().get_array())
    
    return np.array(coords) if coords else np.empty((0, 3))


def _rmsd_between(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """Compute RMSD between two Cα coordinate arrays."""
    if len(ca1) != len(ca2) or len(ca1) == 0:
        return 0.0
    
    return float(np.sqrt(np.mean(np.sum((ca1 - ca2) ** 2, axis=1))))


@register_metric(
    MetricSpec(
        name="diversity.structural_rmsd_distribution",
        category="diversity",
        description=(
            "Structural diversity: mean, std, max pairwise Cα RMSD "
            "across ensemble of models"
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge / Ensemble diversity",
        tags=("diversity", "structure"),
    )
)
def structural_rmsd_distribution(ctx: EvaluationContext) -> dict[str, float]:
    """Pairwise structural diversity statistics.
    
    Requires ctx.metadata['ensemble_structures'] with ≥2 structures.
    
    Returns dict with keys:
    - mean: mean pairwise RMSD
    - std: standard deviation
    - max: maximum pairwise RMSD
    """
    ensemble = ctx.metadata.get("ensemble_structures")
    if not ensemble or len(ensemble) < 2:
        raise ValueError(
            "diversity.structural_rmsd_distribution requires "
            "metadata['ensemble_structures'] with ≥2 structures"
        )
    
    # Extract Cα coordinates
    ca_coords = []
    for struct in ensemble:
        ca = _get_ca_coords(struct)
        if len(ca) > 0:
            ca_coords.append(ca)
    
    if len(ca_coords) < 2:
        raise ValueError("Could not extract Cα coordinates from structures")
    
    # Compute pairwise RMSDs
    rmsds = []
    n = len(ca_coords)
    
    for i in range(n):
        for j in range(i + 1, n):
            rmsd = _rmsd_between(ca_coords[i], ca_coords[j])
            if rmsd > 0:
                rmsds.append(rmsd)
    
    if not rmsds:
        return {"mean": 0.0, "std": 0.0, "max": 0.0}
    
    rmsds_array = np.array(rmsds)
    
    return {
        "mean": float(np.mean(rmsds_array)),
        "std": float(np.std(rmsds_array)),
        "max": float(np.max(rmsds_array)),
    }
