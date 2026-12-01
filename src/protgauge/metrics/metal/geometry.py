"""Metal coordination geometry classification and scoring.

Implements geometry type prediction (tetrahedral, octahedral, square planar, etc.)
and compares against ideal geometric angles.

Ported from: CheckMyMetal, PDB validation reports.
License: BSD-3-Clause.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError
from protgauge.geometry.functional import FunctionalGeometry

# Ideal angles for common geometries
_IDEAL_ANGLES: dict[str, list[float]] = {
    "linear": [180.0],
    "trigonal_planar": [120.0],
    "tetrahedral": [109.47],
    "square_planar": [90.0, 180.0],
    "trigonal_bipyramidal": [90.0, 120.0, 180.0],
    "octahedral": [90.0, 180.0],
}

_METAL_ELEMENTS = frozenset("ZN MG CA FE MN CO CU NI MO W".split())
_COORDINATION_DISTANCES: dict[str, float] = {
    "ZN": 2.3, "MG": 2.4, "CA": 2.8, "FE": 2.4,
    "MN": 2.4, "CO": 2.3, "CU": 2.3, "NI": 2.3,
    "MO": 2.5, "W": 2.5,
}
_DEFAULT_COORD_DIST = 2.5


def _get_metal_atoms(structure) -> list:
    """Return all HETATM metal atoms from a Bio.PDB structure."""
    metals = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0].startswith("H_"):
                    for atom in residue:
                        if atom.element and atom.element.upper() in _METAL_ELEMENTS:
                            metals.append(atom)
    return metals


def _coordinating_atoms(structure, metal_atom, cutoff: float) -> list:
    """Return protein atoms within *cutoff* Å of *metal_atom*."""
    metal_coord = metal_atom.get_vector().get_array()
    coordinating = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue  # skip HETATM
                for atom in residue:
                    if atom.element and atom.element.upper() in ("H",):
                        continue
                    d = float(np.linalg.norm(atom.get_vector().get_array() - metal_coord))
                    if d <= cutoff:
                        coordinating.append(atom)
    return coordinating


def classify_geometry(n_ligands: int, angles: list[float]) -> str:
    """Classify coordination geometry by ligand count and angles."""
    if n_ligands == 2:
        return "linear"
    elif n_ligands == 3:
        return "trigonal_planar"
    elif n_ligands == 4:
        # Distinguish tetrahedral vs square planar
        ideal_tet = 109.47
        ideal_sq = 90.0
        
        avg_angle = np.mean(angles)
        dist_tet = abs(avg_angle - ideal_tet)
        dist_sq = abs(avg_angle - ideal_sq)
        
        return "tetrahedral" if dist_tet < dist_sq else "square_planar"
    elif n_ligands == 5:
        return "trigonal_bipyramidal"
    elif n_ligands == 6:
        return "octahedral"
    else:
        return "undefined"


def geometry_score(geometry: str, angles: list[float]) -> float:
    """
    Compute geometry score (0-1) comparing measured angles to ideal.
    
    1.0 = perfect match to ideal geometry
    0.0 = very different from ideal
    """
    if not angles or geometry not in _IDEAL_ANGLES:
        return 0.0
    
    ideal_angles = _IDEAL_ANGLES[geometry]
    
    # For square planar, distinguish 90° angles from 180° angles
    if geometry == "square_planar":
        angles_90 = [a for a in angles if 80 < a < 100]
        angles_180 = [a for a in angles if 170 < a < 190]
        
        expected_90 = 4  # 4 edges (90° angles)
        expected_180 = 2  # 2 diagonals (180° angles)
        
        score_90 = min(1.0, len(angles_90) / expected_90) if expected_90 > 0 else 0.5
        score_180 = min(1.0, len(angles_180) / expected_180) if expected_180 > 0 else 0.5
        
        return float((score_90 + score_180) / 2.0)
    
    elif geometry == "octahedral":
        angles_90 = [a for a in angles if 80 < a < 100]
        angles_180 = [a for a in angles if 170 < a < 190]
        
        expected_90 = 12  # 12 edges (90° angles)
        expected_180 = 3   # 3 diagonals (180° angles)
        
        score_90 = min(1.0, len(angles_90) / expected_90) if expected_90 > 0 else 0.5
        score_180 = min(1.0, len(angles_180) / expected_180) if expected_180 > 0 else 0.5
        
        return float((score_90 + score_180) / 2.0)
    
    # For other geometries, compare deviation from ideal
    ideal = ideal_angles[0]
    deviations = [abs(a - ideal) for a in angles]
    mean_deviation = np.mean(deviations) if deviations else 0.0
    
    # Score: 1 - (normalized deviation)
    # Normalize to 60° max deviation
    score = 1.0 - min(1.0, mean_deviation / 60.0)
    return float(max(0.0, score))


@register_metric(
    MetricSpec(
        name="metal.geometry_type",
        category="metal",
        description="Classification of metal coordination geometry (tetrahedral, octahedral, etc.)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("structure",),
        scope="residue",
        source="CheckMyMetal / PDB validation",
        tags=("metal", "geometry"),
    )
)
def geometry_type(ctx: EvaluationContext) -> dict[str, str]:
    """Return {metal_id: geometry_type} for each metal in structure."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    
    metals = _get_metal_atoms(ctx.structure)
    if not metals:
        return {}
    
    result: dict[str, str] = {}
    for metal_atom in metals:
        elem = (metal_atom.element or "").upper()
        cutoff = _COORDINATION_DISTANCES.get(elem, _DEFAULT_COORD_DIST)
        
        ligands = _coordinating_atoms(ctx.structure, metal_atom, cutoff)
        n_ligands = len(ligands)
        
        # Compute angles between ligand pairs
        angles = []
        metal_pos = metal_atom.get_vector().get_array()
        ligand_coords = np.array([a.get_vector().get_array() for a in ligands])
        
        for i in range(n_ligands):
            for j in range(i + 1, n_ligands):
                v1 = ligand_coords[i] - metal_pos
                v2 = ligand_coords[j] - metal_pos
                cos_a = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12)
                cos_a = float(np.clip(cos_a, -1.0, 1.0))
                angle_deg = float(np.degrees(np.arccos(cos_a)))
                angles.append(angle_deg)
        
        geom = classify_geometry(n_ligands, angles)
        
        res = metal_atom.get_parent()
        chain = res.get_parent().id
        key = f"{chain}/{res.resname}{res.id[1]}"
        result[key] = geom
    
    return result


@register_metric(
    MetricSpec(
        name="metal.geometry_score",
        category="metal",
        description="Match score (0-1) of metal coordination geometry vs ideal",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="residue",
        source="CheckMyMetal / PDB validation",
        tags=("metal", "geometry"),
    )
)
def geometry_score_metric(ctx: EvaluationContext) -> dict[str, float]:
    """Return {metal_id: score} for each metal in structure."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    
    metals = _get_metal_atoms(ctx.structure)
    if not metals:
        return {}
    
    result: dict[str, float] = {}
    for metal_atom in metals:
        elem = (metal_atom.element or "").upper()
        cutoff = _COORDINATION_DISTANCES.get(elem, _DEFAULT_COORD_DIST)
        
        ligands = _coordinating_atoms(ctx.structure, metal_atom, cutoff)
        n_ligands = len(ligands)
        
        # Compute angles
        angles = []
        metal_pos = metal_atom.get_vector().get_array()
        ligand_coords = np.array([a.get_vector().get_array() for a in ligands])
        
        for i in range(n_ligands):
            for j in range(i + 1, n_ligands):
                v1 = ligand_coords[i] - metal_pos
                v2 = ligand_coords[j] - metal_pos
                cos_a = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12)
                cos_a = float(np.clip(cos_a, -1.0, 1.0))
                angle_deg = float(np.degrees(np.arccos(cos_a)))
                angles.append(angle_deg)
        
        geom = classify_geometry(n_ligands, angles)
        score = geometry_score(geom, angles)
        
        res = metal_atom.get_parent()
        chain = res.get_parent().id
        key = f"{chain}/{res.resname}{res.id[1]}"
        result[key] = score
    
    return result
