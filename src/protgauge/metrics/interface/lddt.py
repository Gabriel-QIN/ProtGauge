"""
Local Distance Difference Test (lDDT) for interface residues.

lDDT measures the fraction of local distances preserved between model and reference.
High lDDT indicates good local structural preservation.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _lddt_interface(
    model_structure,
    reference_structure,
    chains_a: tuple[str, ...],
    chains_b: tuple[str, ...],
    distance_threshold: float = 15.0,
    threshold_set: tuple[float, ...] = (0.5, 1.0, 2.0, 4.0),
) -> float:
    """
    Compute lDDT score on interface residues only.
    
    lDDT = (sum of preserved distances) / (total distance pairs) in [0, 1].
    
    Parameters
    ----------
    model_structure, reference_structure : Bio.PDB.Structure
    chains_a, chains_b : tuple[str, ...]
        Chain IDs for interface
    distance_threshold : float
        Max reference distance to consider (default 15 Å)
    threshold_set : tuple[float, ...]
        Error thresholds for binary judgement (default: 0.5, 1.0, 2.0, 4.0 Å)
    
    Returns
    -------
    float
        lDDT in [0, 1]; higher is better
    """
    # Collect interface Cα atoms in both structures
    int_res_model = []
    int_res_ref = []
    
    for chain in model_structure.get_chains():
        if chain.id in (chains_a + chains_b):
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    int_res_model.append(r)
    
    for chain in reference_structure.get_chains():
        if chain.id in (chains_a + chains_b):
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    int_res_ref.append(r)
    
    if len(int_res_model) < 2 or len(int_res_ref) < 2:
        return 0.0
    
    # Align lengths
    n = min(len(int_res_model), len(int_res_ref))
    int_res_model = int_res_model[:n]
    int_res_ref = int_res_ref[:n]
    
    coords_model = np.array([r["CA"].coord for r in int_res_model])
    coords_ref = np.array([r["CA"].coord for r in int_res_ref])
    
    # Compute pairwise distances in reference
    n_atoms = len(coords_ref)
    if n_atoms < 2:
        return 0.0
    
    dist_ref = np.zeros((n_atoms, n_atoms))
    dist_model = np.zeros((n_atoms, n_atoms))
    
    for i in range(n_atoms):
        for j in range(i + 1, n_atoms):
            d_ref = np.linalg.norm(coords_ref[i] - coords_ref[j])
            d_model = np.linalg.norm(coords_model[i] - coords_model[j])
            dist_ref[i, j] = d_ref
            dist_ref[j, i] = d_ref
            dist_model[i, j] = d_model
            dist_model[j, i] = d_model
    
    # Count preserved distances
    n_valid = 0
    n_preserved = 0
    
    for i in range(n_atoms):
        for j in range(i + 1, n_atoms):
            d_ref = dist_ref[i, j]
            if d_ref > distance_threshold:
                continue
            
            d_model = dist_model[i, j]
            error = abs(d_ref - d_model)
            
            # Check if error is within any threshold
            is_preserved = any(error <= t for t in threshold_set)
            if is_preserved:
                n_preserved += 1
            
            n_valid += 1
    
    if n_valid == 0:
        return 0.0
    
    lddt = n_preserved / n_valid
    return float(lddt)


@register_metric(
    MetricSpec(
        name="interface.lddt",
        category="interface",
        description="Local Distance Difference Test (lDDT) on interface residues",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge (Mariani et al. 2013 Bioinformatics)",
        tags=("interface", "validation", "quality"),
    )
)
def lddt(ctx: EvaluationContext) -> float:
    """
    Local Distance Difference Test on interface residues.
    
    lDDT measures the fraction of pairwise Cα distances in the interface
    that are preserved between model and reference (within error thresholds).
    
    Returns value in [0, 1]; higher indicates better local structural preservation.
    """
    cache_key = "lddt_interface"
    if cache_key in ctx.properties:
        return ctx.properties[cache_key]
    
    score = _lddt_interface(
        ctx.structure,
        ctx.reference,
        ctx.binder_chains,
        ctx.target_chains,
    )
    ctx.properties[cache_key] = score
    return score
