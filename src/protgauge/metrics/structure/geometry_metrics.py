"""
Geometric structure metrics: radius of gyration, compactness, etc.

Requires Biotite for coordinate array operations.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _extract_ca_coords(structure) -> np.ndarray:
    """Extract Cα coordinates from Bio.PDB structure."""
    coords = []
    for model in structure.get_models():
        for chain in model.get_chains():
            for residue in chain.get_residues():
                if residue.id[0] != " ":
                    continue  # skip HETATM
                if "CA" in residue:
                    coords.append(residue["CA"].coord)
    if not coords:
        raise ValueError("No Cα atoms found in structure")
    return np.asarray(coords, dtype=float)


@register_metric(
    MetricSpec(
        name="structure.radius_of_gyration",
        category="structure",
        description="Radius of gyration: measure of protein compactness",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge",
        tags=("geometry", "compactness"),
    )
)
def radius_of_gyration(ctx: EvaluationContext) -> float:
    """
    Calculate radius of gyration from Cα coordinates.

    Formula: Rg = sqrt(sum((r_i - r_cm)^2) / N)

    Returns
    -------
    float
        Radius of gyration in Ångströms
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    coords = _extract_ca_coords(ctx.structure)
    
    # Calculate center of mass
    r_cm = coords.mean(axis=0)
    
    # Calculate distances from center
    distances = coords - r_cm
    squared_distances = (distances ** 2).sum(axis=1)
    
    # Rg = sqrt(mean(squared_distances))
    rg = float(np.sqrt(squared_distances.mean()))
    
    return rg
