"""Catalytic mechanism constraint metrics.

Implements constraint satisfaction and mechanism coverage metrics.

Ported from: RFdiffusion2 constraint system.
License: BSD-3-Clause; see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError
from protgauge.geometry.functional import FunctionalGeometry


@register_metric(
    MetricSpec(
        name="catalysis.constraint_satisfaction",
        category="catalysis",
        description=(
            "Fraction of satisfied geometric constraints (distance/angle/dihedral ranges). "
            "Requires ctx.motif.constraints with format: "
            "[{'type': 'distance'|'angle'|'dihedral', 'atoms': [...], 'min': X, 'max': Y}, ...]"
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "motif"),
        scope="sample",
        source="RFdiffusion2 constraint system",
        tags=("catalysis", "constraints", "geometry"),
    )
)
def constraint_satisfaction(ctx: EvaluationContext) -> float:
    """
    Fraction of geometric constraints satisfied.
    
    Returns
    -------
    float
        Satisfaction rate from 0.0 (no constraints met) to 1.0 (all met)
    """
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    constraints: list[dict] = getattr(ctx.motif, "constraints", None)
    if not constraints:
        raise MissingInputError("motif.constraints")
    
    n_satisfied = 0
    n_total = len(constraints)
    
    for constraint in constraints:
        ctype = constraint.get("type")
        atoms_spec = constraint.get("atoms", [])
        min_val = constraint.get("min")
        max_val = constraint.get("max")
        
        try:
            # Extract atom objects from structure
            atoms = []
            for chain, resseq, atom_name in atoms_spec:
                residue = ctx.structure[0][chain][resseq]
                atoms.append(residue[atom_name])
            
            if ctype == "distance" and len(atoms) == 2:
                dist = FunctionalGeometry.distance(atoms)
                if min_val <= dist <= max_val:
                    n_satisfied += 1
            
            elif ctype == "angle" and len(atoms) == 3:
                angle = FunctionalGeometry.angle(atoms[0], atoms[1], atoms[2])
                if min_val <= angle <= max_val:
                    n_satisfied += 1
            
            elif ctype == "dihedral" and len(atoms) == 4:
                dihedral = FunctionalGeometry.dihedral(atoms[0], atoms[1], atoms[2], atoms[3])
                # Normalize dihedral to [-180, 180]
                if dihedral > 180:
                    dihedral -= 360
                elif dihedral < -180:
                    dihedral += 360
                
                # Check range (may wrap around -180/180)
                if min_val <= max_val:
                    # Normal range
                    if min_val <= dihedral <= max_val:
                        n_satisfied += 1
                else:
                    # Wrapping range (e.g., [-170, 170] wraps around)
                    if dihedral >= min_val or dihedral <= max_val:
                        n_satisfied += 1
        
        except Exception:
            # Atom not found or other error; constraint not satisfied
            pass
    
    satisfaction = float(n_satisfied / n_total) if n_total > 0 else 0.0
    return satisfaction


@register_metric(
    MetricSpec(
        name="catalysis.mechanism_coverage",
        category="catalysis",
        description=(
            "Fraction of known catalytic mechanism steps that are implemented. "
            "Requires ctx.motif.mechanism_steps (list of step descriptors). "
            "Each step is validated based on presence of required atoms/residues."
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "motif"),
        scope="sample",
        source="M-CSA / RFdiffusion2",
        tags=("catalysis", "mechanism"),
    )
)
def mechanism_coverage(ctx: EvaluationContext) -> float:
    """
    Fraction of known catalytic mechanism steps present in design.
    
    Each step is marked as present if all required residues/atoms are found
    in the structure.
    
    Returns
    -------
    float
        Coverage from 0.0 (no steps) to 1.0 (all steps present)
    """
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    mechanism_steps: list[dict] = getattr(ctx.motif, "mechanism_steps", None)
    if not mechanism_steps:
        raise MissingInputError("motif.mechanism_steps")
    
    n_implemented = 0
    n_total = len(mechanism_steps)
    
    for step in mechanism_steps:
        # step format: {"name": str, "residues": [(chain, resseq), ...]}
        required_residues: list[tuple[str, int]] = step.get("residues", [])
        
        # Check if all required residues exist
        all_present = True
        for chain, resseq in required_residues:
            try:
                residue = ctx.structure[0][chain][resseq]
            except (KeyError, IndexError):
                all_present = False
                break
        
        if all_present:
            n_implemented += 1
    
    coverage = float(n_implemented / n_total) if n_total > 0 else 0.0
    return coverage
