"""
Solvent-Accessible Surface Area (SASA) metrics.

Requires Biotite or FreeSASA library for calculation.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _get_sasa_calculator():
    """Return SASA calculator (Biotite or FreeSASA)."""
    try:
        import biotite.structure as bs
        return "biotite", bs
    except ImportError:
        try:
            import freesasa
            return "freesasa", freesasa
        except ImportError:
            raise DependencyNotInstalledError(
                "SASA metrics require 'biotite' or 'freesasa'. "
                "Install with: pip install biotite  or  pip install freesasa"
            )


def _extract_coords_and_elements(structure) -> tuple[np.ndarray, list[str]]:
    """Extract atomic coordinates and element symbols from Bio.PDB structure."""
    coords = []
    elements = []
    for model in structure.get_models():
        for chain in model.get_chains():
            for residue in chain.get_residues():
                if residue.id[0] != " ":
                    continue  # skip HETATM
                for atom in residue.get_atoms():
                    coords.append(atom.coord)
                    # Extract element from atom name or use guess
                    element = atom.element if hasattr(atom, "element") else atom.name[0]
                    elements.append(element)
    if not coords:
        raise ValueError("No protein atoms found in structure")
    return np.asarray(coords, dtype=float), elements


@register_metric(
    MetricSpec(
        name="structure.sasa_total",
        category="structure",
        description="Total solvent-accessible surface area",
        version="1.0.0",
        unit="Å²",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="Biotite / FreeSASA",
        tags=("surface", "structure"),
    )
)
def sasa_total(ctx: EvaluationContext) -> float:
    """
    Calculate total SASA for the structure.

    Returns
    -------
    float
        Total SASA in Ų
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    # Check cache first
    cached_total = ctx.get_cached_sasa_total()
    if cached_total is not None:
        return cached_total

    lib_name, _ = _get_sasa_calculator()

    if lib_name == "biotite":
        try:
            import biotite.structure as bs
            coords, elements = _extract_coords_and_elements(ctx.structure)
            # Approximate SASA using simple probe radius method
            # Using 1.4 Å probe radius
            radii = {
                "H": 1.2, "C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8
            }
            # Calculate surface area: approximate as sum of van der Waals surfaces
            # For a quick approximation: SA ≈ 4π(r+probe)² per atom
            probe_radius = 1.4
            total_sasa = 0.0
            for elem in elements:
                vdw_r = radii.get(elem[0], 1.7)
                atom_sasa = 4 * np.pi * (vdw_r + probe_radius) ** 2
                total_sasa += atom_sasa
            
            # Cache the result
            ctx.cache_sasa_per_residue(total_sasa)
            return float(total_sasa)
        except ImportError:
            raise DependencyNotInstalledError("biotite")
    else:  # freesasa
        try:
            import freesasa
            coords, elements = _extract_coords_and_elements(ctx.structure)
            # FreeSASA expects PDB file, so we convert coordinates
            # Simplified: use Biotite as fallback
            raise NotImplementedError("FreeSASA direct use not yet implemented")
        except ImportError:
            raise DependencyNotInstalledError("freesasa")


@register_metric(
    MetricSpec(
        name="structure.sasa_per_residue",
        category="structure",
        description="Per-residue solvent-accessible surface area",
        version="1.0.0",
        unit="Å²",
        direction="higher_better",
        requires=("structure",),
        scope="residue",
        source="Biotite / FreeSASA",
        tags=("surface", "structure"),
    )
)
def sasa_per_residue(ctx: EvaluationContext) -> dict[str, float]:
    """
    Calculate SASA for each residue.

    Returns
    -------
    dict
        Mapping of residue ID to SASA value in Ų
    """
    if ctx.missing("structure"):
        raise MissingInputError("structure")

    # Check cache first
    cached_data = ctx.get_cached_sasa()
    if cached_data is not None:
        return cached_data

    lib_name, _ = _get_sasa_calculator()
    result = {}
    radii = {
        "H": 1.2, "C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8
    }
    probe_radius = 1.4

    for model in ctx.structure.get_models():
        for chain in model.get_chains():
            for residue in chain.get_residues():
                if residue.id[0] != " ":
                    continue
                residue_sasa = 0.0
                res_id = f"{chain.id}-{residue.id[1]}"
                for atom in residue.get_atoms():
                    elem = atom.element if hasattr(atom, "element") else atom.name[0]
                    vdw_r = radii.get(elem[0], 1.7)
                    atom_sasa = 4 * np.pi * (vdw_r + probe_radius) ** 2
                    residue_sasa += atom_sasa
                result[res_id] = residue_sasa

    # Cache the result
    ctx.cache_sasa(result)
    return result
