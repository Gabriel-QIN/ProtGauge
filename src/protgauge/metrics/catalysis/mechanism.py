"""Catalytic mechanism metrics: residue recovery, geometry alignment, confidence.

Implements metrics for validating catalytic site geometry and conservation.

Ported from: RFdiffusion2, M-CSA (Mechanism and Catalytic Site Atlas).
License: BSD-3-Clause (RFdiffusion2); see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError
from protgauge.geometry.functional import FunctionalGeometry


def _extract_residue_coords(
    structure,
    residue_ids: Sequence[tuple[str, int]],
    atom_names: Sequence[str] | None = None,
) -> np.ndarray:
    """
    Extract atom coordinates for specified (chain, resseq) pairs.
    
    Parameters
    ----------
    residue_ids
        List of (chain_id, residue_sequence_number) tuples
    atom_names
        If given, only return these atom names (e.g., ["CA", "CB"])
        If None, return all heavy atoms
    
    Returns
    -------
    np.ndarray
        Coordinate array (N, 3) in Ångströms
    """
    coords: list[np.ndarray] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                cid = chain.id
                rseq = residue.id[1]
                if (cid, rseq) not in residue_ids:
                    continue
                for atom in residue:
                    if atom.element and atom.element.upper() == "H":
                        continue
                    if atom_names and atom.name not in atom_names:
                        continue
                    coords.append(atom.get_vector().get_array())
    return np.array(coords) if coords else np.empty((0, 3))


@register_metric(
    MetricSpec(
        name="catalysis.residue_recovery",
        category="catalysis",
        description=(
            "Fraction of reference catalytic residues preserved in design. "
            "Requires ctx.motif.catalytic_residues (list of (chain, resseq) tuples) "
            "and ctx.reference."
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="RFdiffusion2 / M-CSA",
        tags=("catalysis", "mechanism"),
    )
)
def residue_recovery(ctx: EvaluationContext) -> float:
    """
    Fraction of reference catalytic residues found in predicted structure.
    
    Returns 1.0 if all residues present, 0.0 if none found.
    """
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    catalytic_residues: list[tuple[str, int]] = getattr(
        ctx.motif, "catalytic_residues", None
    )
    if not catalytic_residues:
        raise MissingInputError("motif.catalytic_residues")
    
    # Count which residues exist in both structures
    pred_residues = set()
    for model in ctx.structure:
        for chain in model:
            for residue in chain:
                cid = chain.id
                rseq = residue.id[1]
                pred_residues.add((cid, rseq))
    
    ref_residues = set()
    for model in ctx.reference:
        for chain in model:
            for residue in chain:
                cid = chain.id
                rseq = residue.id[1]
                ref_residues.add((cid, rseq))
    
    # Find catalytic residues in both
    n_total = len(catalytic_residues)
    n_found = sum(1 for res_id in catalytic_residues if res_id in pred_residues and res_id in ref_residues)
    
    return float(n_found / n_total) if n_total > 0 else 0.0


@register_metric(
    MetricSpec(
        name="catalysis.functional_atom_rmsd",
        category="catalysis",
        description=(
            "RMSD of catalytic site key atoms (e.g., Ser-OG, His-NE2). "
            "Requires ctx.motif.catalytic_residues and ctx.motif.atom_names."
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="RFdiffusion2 / PXDesignBench",
        tags=("catalysis", "mechanism", "geometry"),
    )
)
def functional_atom_rmsd(ctx: EvaluationContext) -> float:
    """RMSD of catalytic functional atoms vs reference."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    catalytic_residues: list[tuple[str, int]] = getattr(
        ctx.motif, "catalytic_residues", None
    )
    if not catalytic_residues:
        raise MissingInputError("motif.catalytic_residues")
    
    atom_names: list[str] | None = getattr(ctx.motif, "atom_names", None)
    
    pred_coords = _extract_residue_coords(ctx.structure, catalytic_residues, atom_names)
    ref_coords = _extract_residue_coords(ctx.reference, catalytic_residues, atom_names)
    
    if len(pred_coords) == 0 or len(ref_coords) == 0:
        raise MissingInputError("catalytic atoms not found")
    
    n = min(len(pred_coords), len(ref_coords))
    rmsd = float(np.sqrt(np.mean(np.sum((pred_coords[:n] - ref_coords[:n]) ** 2, axis=1))))
    return rmsd


@register_metric(
    MetricSpec(
        name="catalysis.angle_deviation",
        category="catalysis",
        description=(
            "Mean absolute deviation of catalytic angles from reference. "
            "Example: Ser-His-Asp catalytic triad angles. "
            "Requires ctx.motif.catalytic_angle_specs."
        ),
        version="1.0.0",
        unit="°",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="RFdiffusion2 / M-CSA",
        tags=("catalysis", "mechanism", "geometry"),
    )
)
def angle_deviation(ctx: EvaluationContext) -> float:
    """Mean absolute deviation of catalytic angles from reference structure."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    angle_specs: list[dict] = getattr(ctx.motif, "catalytic_angle_specs", None)
    if not angle_specs:
        raise MissingInputError("motif.catalytic_angle_specs")
    
    deviations = []
    
    for spec in angle_specs:
        # spec format: {"atoms": [(chain, resseq, atom_name), ...], "ideal": degrees}
        atoms_spec = spec.get("atoms", [])
        
        if len(atoms_spec) != 3:
            continue  # Skip non-triplet angles
        
        try:
            # Extract atoms from both structures
            pred_atoms = []
            for chain, resseq, atom_name in atoms_spec:
                residue = ctx.structure[0][chain][resseq]
                pred_atoms.append(residue[atom_name])
            
            ref_atoms = []
            for chain, resseq, atom_name in atoms_spec:
                residue = ctx.reference[0][chain][resseq]
                ref_atoms.append(residue[atom_name])
            
            # Compute angles
            pred_angle = FunctionalGeometry.angle(pred_atoms[0], pred_atoms[1], pred_atoms[2])
            ref_angle = FunctionalGeometry.angle(ref_atoms[0], ref_atoms[1], ref_atoms[2])
            
            deviation = abs(pred_angle - ref_angle)
            deviations.append(deviation)
        
        except Exception:
            # Skip atoms not found
            continue
    
    if not deviations:
        raise MissingInputError("Could not compute any catalytic angles")
    
    mad = float(np.mean(deviations))
    return mad


@register_metric(
    MetricSpec(
        name="catalysis.active_site_plddt",
        category="catalysis",
        description=(
            "Mean pLDDT confidence for catalytic site residues. "
            "Requires ctx.confidence.plddt and ctx.motif.catalytic_residues."
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "confidence", "motif"),
        scope="sample",
        source="ProtGauge / AlphaFold confidence",
        tags=("catalysis", "confidence"),
    )
)
def active_site_plddt(ctx: EvaluationContext) -> float:
    """Mean pLDDT confidence score for catalytic residues."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.confidence is None:
        raise MissingInputError("confidence")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    catalytic_residues: list[tuple[str, int]] = getattr(
        ctx.motif, "catalytic_residues", None
    )
    if not catalytic_residues:
        raise MissingInputError("motif.catalytic_residues")
    
    plddt = getattr(ctx.confidence, "plddt", None)
    if plddt is None:
        raise MissingInputError("confidence.plddt")
    
    # plddt shape: (L,) where L is number of residues in sequence
    # Map (chain, resseq) to indices in plddt array
    scores = []
    residue_index = 0
    
    for model in ctx.structure:
        for chain in model:
            for residue in chain:
                cid = chain.id
                rseq = residue.id[1]
                
                if (cid, rseq) in catalytic_residues:
                    if 0 <= residue_index < len(plddt):
                        scores.append(float(plddt[residue_index]))
                
                residue_index += 1
    
    if not scores:
        raise MissingInputError("No pLDDT values found for catalytic residues")
    
    mean_plddt = float(np.mean(scores))
    return mean_plddt
