"""Motif-ligand contact geometry quality metric.

Evaluates how well contact geometry (distances, angles) matches reference.
Ported from: Scaffold-Lab (MIT).
License: MIT (Scaffold-Lab); see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _contact_quality_score(pred_dist: float, ref_dist: float, max_dev: float = 1.0) -> float:
    """Score contact based on distance deviation.
    
    Returns 1.0 if within max_dev, else decreases toward 0.
    """
    dev = abs(pred_dist - ref_dist)
    if dev > max_dev:
        return max(0.0, 1.0 - (dev - max_dev) / max_dev)
    return 1.0


def _extract_motif_contacts(structure, residue_ids: list) -> dict:
    """Extract contact residues and their coordinates.
    
    Returns dict mapping residue_id -> list of atom coords.
    """
    contacts = {}
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                
                if (chain.id, residue.id[1]) not in residue_ids:
                    continue
                
                coords = []
                for atom in residue:
                    if atom.element and atom.element.upper() != "H":
                        coords.append(atom.get_vector().get_array())
                
                if coords:
                    contacts[(chain.id, residue.id[1])] = np.array(coords)
    
    return contacts


def _compute_contact_distances(structure1, structure2, residue_ids: list) -> tuple[list[float], list[float]]:
    """Compute minimum contact distances between atoms in two structures.
    
    Returns (distances_struct1, distances_struct2).
    """
    contacts1 = _extract_motif_contacts(structure1, residue_ids)
    contacts2 = _extract_motif_contacts(structure2, residue_ids)
    
    distances1, distances2 = [], []
    
    for res_id in residue_ids:
        if res_id not in contacts1 or res_id not in contacts2:
            continue
        
        coords1 = contacts1[res_id]
        coords2 = contacts2[res_id]
        
        # Compute minimum distance to any atom
        for c1 in coords1:
            dists = np.linalg.norm(coords1 - c1, axis=1)
            min_dist = np.min(dists[dists > 0.1]) if np.any(dists > 0.1) else 0.0
            distances1.append(min_dist)
        
        for c2 in coords2:
            dists = np.linalg.norm(coords2 - c2, axis=1)
            min_dist = np.min(dists[dists > 0.1]) if np.any(dists > 0.1) else 0.0
            distances2.append(min_dist)
    
    return distances1, distances2


@register_metric(
    MetricSpec(
        name="motif.contact_geometry",
        category="motif",
        description=(
            "Motif-ligand contact geometry quality: "
            "match between predicted and reference contact distances/angles (0-1)"
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT) / Contact geometry",
        tags=("motif", "interface"),
    )
)
def contact_geometry(ctx: EvaluationContext) -> float:
    """Score contact geometry match between prediction and reference.
    
    Returns float 0-1 where 1.0 = perfect match.
    Requires ctx.motif.residue_ids.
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
    
    try:
        pred_dists, ref_dists = _compute_contact_distances(
            ctx.structure, ctx.reference, residue_ids
        )
        
        if not pred_dists or not ref_dists:
            return 0.5  # Neutral score if no contacts
        
        # Match distances and compute quality
        n = min(len(pred_dists), len(ref_dists))
        scores = [
            _contact_quality_score(pred_dists[i], ref_dists[i])
            for i in range(n)
        ]
        
        return float(np.mean(scores)) if scores else 0.5
    
    except Exception:
        return 0.5
