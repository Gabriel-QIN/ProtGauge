"""Motif consensus interaction fingerprint metric.

Evaluates consistency of interaction patterns across aligned motifs.
Ported from: Scaffold-Lab (MIT).
License: MIT (Scaffold-Lab); see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _hbond_fingerprint(structure, residue_ids: list) -> dict[int, bool]:
    """Detect H-bond donors/acceptors in motif residues.
    
    Returns dict mapping residue index -> has_hbond_potential.
    """
    hbond_residues = {}
    hbond_atoms = {"N", "O", "S"}  # Donor/acceptor atoms
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                
                if (chain.id, residue.id[1]) not in residue_ids:
                    continue
                
                has_hbond = any(atom.element in hbond_atoms for atom in residue)
                hbond_residues[(chain.id, residue.id[1])] = has_hbond
    
    return hbond_residues


def _hydrophobic_fingerprint(structure, residue_ids: list) -> dict[int, bool]:
    """Detect hydrophobic residues in motif.
    
    Returns dict mapping residue index -> is_hydrophobic.
    """
    hydrophobic = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO"}
    hydro_residues = {}
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                
                if (chain.id, residue.id[1]) not in residue_ids:
                    continue
                
                is_hydro = residue.resname.strip().upper() in hydrophobic
                hydro_residues[(chain.id, residue.id[1])] = is_hydro
    
    return hydro_residues


@register_metric(
    MetricSpec(
        name="motif.consensus_fingerprint",
        category="motif",
        description=(
            "Motif interaction fingerprint consensus: "
            "coverage of interaction types (hbond, hydrophobic, etc.) by design"
        ),
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT) / Fingerprint analysis",
        tags=("motif", "interactions"),
    )
)
def consensus_fingerprint(ctx: EvaluationContext) -> dict[str, float]:
    """Consensus interaction fingerprint across motif.
    
    Returns dict with keys:
    - 'hbond': fraction of H-bond residues preserved
    - 'hydrophobic': fraction of hydrophobic residues preserved
    
    Each value is 0-1 (1.0 = all preserved).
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
    
    # H-bond fingerprint
    pred_hbond = _hbond_fingerprint(ctx.structure, residue_ids)
    ref_hbond = _hbond_fingerprint(ctx.reference, residue_ids)
    
    hbond_coverage = 0.0
    if ref_hbond:
        matches = sum(
            1 for res_id in ref_hbond
            if res_id in pred_hbond and pred_hbond[res_id] == ref_hbond[res_id]
        )
        hbond_coverage = matches / len(ref_hbond)
    
    # Hydrophobic fingerprint
    pred_hydro = _hydrophobic_fingerprint(ctx.structure, residue_ids)
    ref_hydro = _hydrophobic_fingerprint(ctx.reference, residue_ids)
    
    hydro_coverage = 0.0
    if ref_hydro:
        matches = sum(
            1 for res_id in ref_hydro
            if res_id in pred_hydro and pred_hydro[res_id] == ref_hydro[res_id]
        )
        hydro_coverage = matches / len(ref_hydro)
    
    return {
        "hbond": float(hbond_coverage),
        "hydrophobic": float(hydro_coverage),
    }
