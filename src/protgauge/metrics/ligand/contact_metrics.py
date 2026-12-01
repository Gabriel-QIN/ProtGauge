"""
Ligand-protein contact and clash metrics.

Implements:
- ligand.contact_residue_count: Number of protein residues contacting ligand
- ligand.clash_count: Number of steric clashes (atom pairs within vdW sum)
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


# Van der Waals radii (Å)
VDW_RADII = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "F": 1.47,
    "Cl": 1.75,
    "Br": 1.85,
    "I": 1.98,
    "P": 1.80,
}


@register_metric(
    MetricSpec(
        name="ligand.contact_residue_count",
        category="ligand",
        description="Number of protein residues contacting ligand",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("ligand", "structure"),
        scope="ligand",
        source="ProtGauge",
        tags=("ligand", "contact"),
    )
)
def contact_residue_count(ctx: EvaluationContext) -> float:
    """
    Count protein residues with atoms within 4.5 Å of any ligand atom.
    
    Returns: int, number of contacting residues
    """
    if ctx.ligand is None or ctx.structure is None:
        raise ValueError("ligand.contact_residue_count requires ligand and structure")
    
    conf = ctx.ligand.GetConformer()
    lig_coords = conf.GetPositions()
    
    # Extract protein residues and their atom coordinates
    contacted_residues = set()
    cutoff = 4.5
    
    # Try Bio.PDB first
    try:
        for model in ctx.structure:
            for chain in model:
                for residue in chain:
                    residue_key = f"{chain.id}:{residue.id[1]}"
                    for atom in residue:
                        if atom.element != "H":
                            for lig_coord in lig_coords:
                                dist = np.linalg.norm(atom.coord - lig_coord)
                                if dist < cutoff:
                                    contacted_residues.add(residue_key)
                                    break
        return float(len(contacted_residues))
    except (AttributeError, TypeError):
        pass
    
    # Try gemmi structure
    try:
        for model in ctx.structure:
            for chain in model:
                for residue in chain:
                    residue_key = f"{chain.name}:{residue.seqid.num}"
                    for atom in residue:
                        if atom.element.name != "H":
                            pos = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                            for lig_coord in lig_coords:
                                dist = np.linalg.norm(pos - lig_coord)
                                if dist < cutoff:
                                    contacted_residues.add(residue_key)
                                    break
        return float(len(contacted_residues))
    except (AttributeError, TypeError):
        pass
    
    return 0.0


@register_metric(
    MetricSpec(
        name="ligand.clash_count",
        category="ligand",
        description="Number of steric clashes between ligand and protein",
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("ligand", "structure"),
        scope="ligand",
        source="ProtGauge",
        tags=("ligand", "clash"),
    )
)
def clash_count(ctx: EvaluationContext) -> float:
    """
    Count atom pairs with distance < (vdW_radius_sum - 0.4 Å).
    
    A clash indicates atoms are closer than their van der Waals surfaces allow,
    with 0.4 Å tolerance for minor overlaps.
    
    Returns: int, number of clashing pairs
    """
    try:
        from rdkit import Chem
    except ImportError as exc:
        from protgauge.core.exceptions import DependencyNotInstalledError
        raise DependencyNotInstalledError("rdkit", "ligand.clash_count") from exc
    
    if ctx.ligand is None or ctx.structure is None:
        raise ValueError("ligand.clash_count requires ligand and structure")
    
    conf = ctx.ligand.GetConformer()
    lig_coords = conf.GetPositions()
    
    # Get ligand atom types
    lig_atoms = []
    for atom in ctx.ligand.GetAtoms():
        idx = atom.GetIdx()
        if idx < len(lig_coords):
            lig_atoms.append((atom.GetSymbol(), lig_coords[idx]))
    
    # Extract protein atoms
    prot_atoms = []
    
    # Try Bio.PDB first
    try:
        for model in ctx.structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element != "H":
                            prot_atoms.append((atom.element, atom.coord))
    except (AttributeError, TypeError):
        pass
    
    # Try gemmi structure if Bio.PDB failed
    if not prot_atoms:
        try:
            for model in ctx.structure:
                for chain in model:
                    for residue in chain:
                        for atom in residue:
                            if atom.element.name != "H":
                                pos = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                                prot_atoms.append((atom.element.name, pos))
        except (AttributeError, TypeError):
            pass
    
    # Count clashes
    clash_count_val = 0
    tolerance = 0.4
    
    for lig_elem, lig_coord in lig_atoms:
        lig_vdw = VDW_RADII.get(lig_elem, 1.70)
        for prot_elem, prot_coord in prot_atoms:
            prot_vdw = VDW_RADII.get(prot_elem, 1.70)
            vdw_sum = lig_vdw + prot_vdw
            
            dist = np.linalg.norm(lig_coord - prot_coord)
            if dist < (vdw_sum - tolerance):
                clash_count_val += 1
    
    return float(clash_count_val)
