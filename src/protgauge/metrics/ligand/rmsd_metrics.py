"""
Ligand RMSD and quality metrics.

Implements:
- ligand.rmsd: Ligand RMSD after protein alignment
- ligand.lddt_pli: Protein-ligand lDDT (distance agreement)
- ligand.pocket_volume: Binding pocket volume estimation
"""
from __future__ import annotations

import numpy as np
from typing import Optional

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.geometry.alignment import superpose


@register_metric(
    MetricSpec(
        name="ligand.rmsd",
        category="ligand",
        description="Ligand RMSD after protein CA alignment",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("ligand", "reference"),
        scope="ligand",
        source="ProtGauge / PXMeter",
        tags=("ligand", "rmsd", "accuracy"),
    )
)
def rmsd(ctx: EvaluationContext) -> float:
    """
    Compute ligand RMSD after superposing protein CA atoms.
    
    Protocol:
    1. Extract CA coordinates from predicted and reference protein structures
    2. Compute optimal superposition via Kabsch algorithm
    3. Apply rotation/translation to ligand atoms
    4. Compute RMSD between transformed predicted and reference ligand
    
    Requires:
    - ctx.ligand: RDKit Mol with predicted pose (conformer)
    - ctx.reference: Reference structure (Bio.PDB or gemmi)
    - ctx.structure: Predicted structure
    - ctx.metadata['reference_ligand']: Reference ligand RDKit Mol
    
    Returns: float, RMSD in Ångströms
    """
    try:
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise DependencyNotInstalledError("rdkit", "ligand.rmsd") from exc
    
    if ctx.ligand is None or ctx.reference is None or ctx.structure is None:
        raise ValueError("ligand.rmsd requires ligand, structure, and reference")
    
    ref_ligand = ctx.metadata.get("reference_ligand")
    if ref_ligand is None:
        raise ValueError("ligand.rmsd requires reference_ligand in metadata")
    
    # Extract CA atoms
    ca_pred = _extract_ca_coords(ctx.structure)
    ca_ref = _extract_ca_coords(ctx.reference)
    
    if ca_pred is None or ca_ref is None or len(ca_pred) == 0 or len(ca_ref) == 0:
        raise ValueError("Could not extract CA atoms from structures")
    
    if ca_pred.shape != ca_ref.shape:
        raise ValueError(
            f"CA atom count mismatch: pred {len(ca_pred)}, ref {len(ca_ref)}"
        )
    
    # Superpose protein CA
    R, t, _ = superpose(ca_pred, ca_ref)
    
    # Transform ligand coordinates
    conf_pred = ctx.ligand.GetConformer()
    conf_ref = ref_ligand.GetConformer()
    
    pred_coords = conf_pred.GetPositions()
    ref_coords = conf_ref.GetPositions()
    
    if pred_coords.shape != ref_coords.shape:
        raise ValueError(
            f"Ligand atom count mismatch: pred {len(pred_coords)}, ref {len(ref_coords)}"
        )
    
    # Apply protein superposition to ligand
    pred_transformed = pred_coords @ R.T + t
    
    # Compute ligand RMSD
    diff = pred_transformed - ref_coords
    rmsd_val = float(np.sqrt((diff ** 2).mean()))
    
    return rmsd_val


@register_metric(
    MetricSpec(
        name="ligand.lddt_pli",
        category="ligand",
        description="Protein-ligand lDDT (local distance difference test)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("ligand", "reference"),
        scope="ligand",
        source="ProtGauge / lDDT inspired",
        tags=("ligand", "validation"),
    )
)
def lddt_pli(ctx: EvaluationContext) -> float:
    """
    Compute local distance difference test (lDDT) for ligand atoms.
    
    Measures the fraction of ligand atom distances that are preserved
    within tolerance thresholds compared to reference structure.
    
    Thresholds: 0.5, 1.0, 2.0, 4.0 Å
    
    Returns: float, score 0-1 (1=perfect, 0=poor)
    """
    try:
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise DependencyNotInstalledError("rdkit", "ligand.lddt_pli") from exc
    
    if ctx.ligand is None or ctx.reference is None:
        raise ValueError("ligand.lddt_pli requires ligand and reference")
    
    ref_ligand = ctx.metadata.get("reference_ligand")
    if ref_ligand is None:
        raise ValueError("ligand.lddt_pli requires reference_ligand in metadata")
    
    conf_pred = ctx.ligand.GetConformer()
    conf_ref = ref_ligand.GetConformer()
    
    pred_coords = conf_pred.GetPositions()
    ref_coords = conf_ref.GetPositions()
    
    if pred_coords.shape != ref_coords.shape:
        raise ValueError(f"Atom count mismatch in lDDT calculation")
    
    # Compute pairwise distances
    n_atoms = len(pred_coords)
    
    pred_dists = np.zeros((n_atoms, n_atoms))
    ref_dists = np.zeros((n_atoms, n_atoms))
    
    for i in range(n_atoms):
        for j in range(i + 1, n_atoms):
            pred_dists[i, j] = np.linalg.norm(pred_coords[i] - pred_coords[j])
            ref_dists[i, j] = np.linalg.norm(ref_coords[i] - ref_coords[j])
            pred_dists[j, i] = pred_dists[i, j]
            ref_dists[j, i] = ref_dists[i, j]
    
    # Count conserved distances within thresholds
    thresholds = [0.5, 1.0, 2.0, 4.0]
    conserved = 0
    total = 0
    
    for i in range(n_atoms):
        for j in range(i + 1, n_atoms):
            ref_dist = ref_dists[i, j]
            if ref_dist < 15.0:  # Only consider distances < 15 Å
                total += 1
                pred_dist = pred_dists[i, j]
                diff = abs(pred_dist - ref_dist)
                
                for threshold in thresholds:
                    if diff < threshold:
                        conserved += 1
                        break
    
    if total == 0:
        return 0.0
    
    lddt_score = conserved / (total * len(thresholds))
    return float(np.clip(lddt_score, 0.0, 1.0))


@register_metric(
    MetricSpec(
        name="ligand.pocket_volume",
        category="ligand",
        description="Binding pocket volume (geometric estimate)",
        version="1.0.0",
        unit="Ų",
        direction="higher_better",
        requires=("ligand", "structure"),
        scope="ligand",
        source="ProtGauge / geometric calculation",
        tags=("ligand", "pocket"),
    )
)
def pocket_volume(ctx: EvaluationContext) -> float:
    """
    Estimate binding pocket volume using convex hull of ligand-surrounding atoms.
    
    Protocol:
    1. Extract all protein atoms within 4.5 Å of ligand centroid
    2. Compute convex hull of these atoms
    3. Return convex hull volume
    
    Returns: float, volume in Ų
    """
    try:
        from scipy.spatial import ConvexHull
    except ImportError as exc:
        raise DependencyNotInstalledError("scipy", "ligand.pocket_volume") from exc
    
    if ctx.ligand is None or ctx.structure is None:
        raise ValueError("ligand.pocket_volume requires ligand and structure")
    
    conf = ctx.ligand.GetConformer()
    lig_coords = conf.GetPositions()
    lig_centroid = lig_coords.mean(axis=0)
    
    # Extract protein atoms near ligand
    pocket_atoms = _extract_nearby_protein_atoms(ctx.structure, lig_centroid, cutoff=4.5)
    
    if len(pocket_atoms) < 4:
        # Need at least 4 points for 3D convex hull
        return 0.0
    
    # Combine ligand and pocket atoms for convex hull
    all_points = np.vstack([lig_coords, pocket_atoms])
    
    try:
        hull = ConvexHull(all_points)
        volume = float(hull.volume)
        return max(volume, 0.0)  # Ensure non-negative
    except Exception:
        return 0.0


def _extract_ca_coords(structure) -> Optional[np.ndarray]:
    """Extract CA atom coordinates from structure."""
    coords = []
    
    # Try Bio.PDB first
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    if "CA" in residue:
                        atom = residue["CA"]
                        coords.append(atom.coord)
        if coords:
            return np.array(coords)
    except (AttributeError, TypeError, KeyError):
        pass
    
    # Try gemmi structure
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.name == "CA":
                            coords.append(np.array([atom.pos.x, atom.pos.y, atom.pos.z]))
        if coords:
            return np.array(coords)
    except (AttributeError, TypeError, KeyError):
        pass
    
    return None if not coords else np.array(coords)


def _extract_nearby_protein_atoms(structure, center: np.ndarray, cutoff: float = 4.5):
    """Extract protein heavy atoms within cutoff distance of center."""
    atoms = []
    
    # Try Bio.PDB first
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element != "H":
                            dist = np.linalg.norm(atom.coord - center)
                            if dist < cutoff:
                                atoms.append(atom.coord)
        if atoms:
            return np.array(atoms)
    except (AttributeError, TypeError):
        pass
    
    # Try gemmi structure
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element.name != "H":
                            pos = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                            dist = np.linalg.norm(pos - center)
                            if dist < cutoff:
                                atoms.append(pos)
        if atoms:
            return np.array(atoms)
    except (AttributeError, TypeError):
        pass
    
    return np.array(atoms) if atoms else np.empty((0, 3))
