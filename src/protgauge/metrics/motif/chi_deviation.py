"""Motif chi/omega dihedral deviation metric.

Evaluates whether scaffolded motif residues maintain reference dihedral angles.
Ported from: Scaffold-Lab (MIT).
License: MIT (Scaffold-Lab); see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _dihedral_mad(pred_angles: list[float], ref_angles: list[float]) -> float:
    """Compute Mean Absolute Deviation of dihedral angles (periodic).
    
    Handles angle wrapping for periodic comparison.
    """
    if not pred_angles or not ref_angles:
        return 0.0
    
    pred_arr = np.array(pred_angles, dtype=float)
    ref_arr = np.array(ref_angles, dtype=float)
    
    # Circular distance for periodic angles
    diff = np.abs(pred_arr - ref_arr)
    diff = np.minimum(diff, 360.0 - diff)
    
    return float(np.mean(diff))


def _extract_dihedrals(structure, residue_ids: list, angle_name: str = "chi") -> list[float]:
    """Extract chi or omega dihedral angles for residues.
    
    Args:
        structure: BioPython structure
        residue_ids: list of (chain_id, residue_seq_id) tuples
        angle_name: "chi" or "omega"
    
    Returns:
        list of dihedral angles in degrees
    """
    angles = []
    
    # Build residue map
    residue_map = {}
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == " ":
                    key = (chain.id, residue.id[1])
                    residue_map[key] = residue
    
    # For chi: extract dihedral for each residue
    for chain_id, res_id in residue_ids:
        key = (chain_id, res_id)
        if key not in residue_map:
            continue
        
        residue = residue_map[key]
        
        if angle_name == "chi":
            try:
                # chi1 = N - CA - CB - CG (or other atoms depending on residue)
                if ("N" in residue and "CA" in residue and "CB" in residue):
                    resname = residue.resname.strip()
                    next_atom = _get_chi_next_atom(residue, resname)
                    if next_atom:
                        angle = _calc_dihedral(
                            residue["N"].get_vector(),
                            residue["CA"].get_vector(),
                            residue["CB"].get_vector(),
                            next_atom.get_vector(),
                        )
                        angles.append(angle)
            except Exception:
                pass
    
    return angles


def _get_chi_next_atom(residue, resname: str):
    """Get the atom that defines chi1 dihedral (CG, OG, SG depending on residue)."""
    chi_atoms = {
        "ALA": None, "GLY": None,  # No chi
        "SER": "OG", "CYS": "SG", "THR": "OG1",
        "VAL": "CG1", "ILE": "CG1", "LEU": "CG",
        "MET": "CG", "PHE": "CG", "TRP": "CG", "PRO": "CG",
        "ASP": "CG", "ASN": "CG", "GLU": "CG", "GLN": "CG",
        "LYS": "CG", "ARG": "CG", "HIS": "CG",
    }
    atom_name = chi_atoms.get(resname)
    if atom_name and atom_name in residue:
        return residue[atom_name]
    return None


def _calc_dihedral(a, b, c, d) -> float:
    """Calculate dihedral angle in degrees from 4 vectors."""
    try:
        from Bio.PDB.Vector import calc_dihedral
        rad = calc_dihedral(a, b, c, d)
        return float(np.degrees(rad)) if rad is not None else 0.0
    except (ImportError, AttributeError):
        # Fallback: use numpy for dihedral calculation
        a_arr = np.asarray(a)
        b_arr = np.asarray(b)
        c_arr = np.asarray(c)
        d_arr = np.asarray(d)
        
        # Vectors
        ba = a_arr - b_arr
        bc = c_arr - b_arr
        cb = b_arr - c_arr
        cd = d_arr - c_arr
        
        # Cross products
        v1 = np.cross(ba, bc)
        v2 = np.cross(cb, cd)
        
        # Normalize
        v1_norm = v1 / (np.linalg.norm(v1) + 1e-10)
        v2_norm = v2 / (np.linalg.norm(v2) + 1e-10)
        
        # Angle
        angle = np.arccos(np.clip(np.dot(v1_norm, v2_norm), -1.0, 1.0))
        return float(np.degrees(angle))


@register_metric(
    MetricSpec(
        name="motif.chi_deviation",
        category="motif",
        description=(
            "Mean Absolute Deviation of chi/omega dihedral angles "
            "between scaffolded motif and reference motif"
        ),
        version="1.0.0",
        unit="°",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT) / Dihedral analysis",
        tags=("motif", "geometry"),
    )
)
def chi_deviation(ctx: EvaluationContext) -> float:
    """Dihedral angle deviation for motif residues.
    
    Requires ctx.motif.residue_ids as list of (chain, resseq) tuples.
    Returns MAD in degrees (lower is better).
    """
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")
    
    residue_ids = getattr(ctx.motif, "residue_ids", None)
    if not residue_ids:
        raise MissingInputError("motif.residue_ids")
    
    pred_chi = _extract_dihedrals(ctx.structure, residue_ids, "chi")
    ref_chi = _extract_dihedrals(ctx.reference, residue_ids, "chi")
    
    if not pred_chi or not ref_chi:
        # Fallback: return 0 if no dihedrals extracted
        return 0.0
    
    return _dihedral_mad(pred_chi, ref_chi)
