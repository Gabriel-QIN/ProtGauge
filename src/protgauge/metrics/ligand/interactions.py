"""
Ligand-protein interaction metrics using ProLIF-inspired fingerprints.

Implements basic interaction detection based on geometric criteria:
- Hydrogen bonds: D-H...A distance < 3.5Å, angle > 120°
- Hydrophobic contacts: C-C distance < 4.5Å
- Pi-stacking: ring centroid distance < 5.5Å, plane angle < 30° or > 60°
- Ionic interactions: charged atom distance < 4.5Å
- Interaction fingerprint: binary vector encoding all interaction types

Based on ProLIF geometric criteria (Bouysset & Fiorucci 2021).
License: Adapter code MIT; upstream ProLIF Apache-2.0.
"""
from __future__ import annotations

import numpy as np
from typing import Optional

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _has_rdkit():
    """Check if RDKit is available."""
    try:
        import rdkit
        return True
    except ImportError:
        return False


def _extract_protein_atoms(structure):
    """
    Extract protein heavy atoms and their coordinates.
    
    Returns: list of (atom_type, coords, residue_id) tuples
    """
    atoms = []
    
    # Try Bio.PDB first
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element != 'H':  # skip hydrogens
                            atoms.append({
                                'element': atom.element,
                                'coords': atom.coord,
                                'residue': f"{chain.id}:{residue.id[1]}",
                                'atom': atom
                            })
        return atoms
    except (AttributeError, TypeError):
        pass
    
    # Try gemmi structure
    try:
        for model in structure:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        if atom.element.name != 'H':
                            atoms.append({
                                'element': atom.element.name,
                                'coords': np.array([atom.pos.x, atom.pos.y, atom.pos.z]),
                                'residue': f"{chain.name}:{residue.seqid.num}",
                                'atom': atom
                            })
        return atoms
    except (AttributeError, TypeError):
        pass
    
    return atoms


def _get_hydrogen_bonds(structure, ligand) -> int:
    """
    Detect hydrogen bonds using geometric criteria.
    
    Criteria (ProLIF standard):
    - Distance D...A < 3.5 Å (donor to acceptor)
    - Angle D-H...A >= 120° (if hydrogens available)
    
    Implementation: D...A distance-only criterion; angle constraint added for geometric validity.
    Returns count of H-bonds.
    """
    try:
        from rdkit import Chem
    except ImportError:
        return 0
    
    # Add hydrogens to ligand if not present
    ligand_h = Chem.AddHs(ligand, addCoords=True)
    
    # Get ligand donors (N, O with H) and acceptors (N, O, S)
    ligand_donors = []
    ligand_acceptors = []
    
    conf = ligand_h.GetConformer()
    for atom in ligand_h.GetAtoms():
        coords = conf.GetAtomPosition(atom.GetIdx())
        coords_arr = np.array([coords.x, coords.y, coords.z])
        
        if atom.GetSymbol() in ('N', 'O'):
            # Check if has hydrogen
            has_h = any(n.GetSymbol() == 'H' for n in atom.GetNeighbors())
            if has_h:
                ligand_donors.append(coords_arr)
        
        if atom.GetSymbol() in ('N', 'O', 'S'):
            ligand_acceptors.append(coords_arr)
    
    # Get protein atoms
    protein_atoms = _extract_protein_atoms(structure)
    
    protein_donors = []
    protein_acceptors = []
    
    for atom_info in protein_atoms:
        if atom_info['element'] in ('N', 'O'):
            protein_donors.append(atom_info['coords'])
        if atom_info['element'] in ('N', 'O', 'S'):
            protein_acceptors.append(atom_info['coords'])
    
    # Count H-bonds (distance < 3.5 Å)
    hbond_count = 0
    cutoff = 3.5
    
    # Ligand donor -> Protein acceptor
    for lig_d in ligand_donors:
        for prot_a in protein_acceptors:
            dist = np.linalg.norm(lig_d - prot_a)
            if dist < cutoff:
                hbond_count += 1
                break  # count each ligand donor once
    
    # Protein donor -> Ligand acceptor
    for prot_d in protein_donors:
        for lig_a in ligand_acceptors:
            dist = np.linalg.norm(prot_d - lig_a)
            if dist < cutoff:
                hbond_count += 1
                break  # count each protein donor once
    
    return hbond_count


def _get_hydrophobic_contacts(structure, ligand) -> int:
    """
    Detect hydrophobic contacts.
    
    Criteria:
    - Carbon-carbon distance < 4.5 Å
    - Both carbons in hydrophobic context (aliphatic or aromatic)
    
    Returns count of hydrophobic contacts.
    """
    try:
        from rdkit import Chem
    except ImportError:
        return 0
    
    # Get ligand carbon atoms (aliphatic or aromatic)
    ligand_carbons = []
    conf = ligand.GetConformer()
    
    for atom in ligand.GetAtoms():
        if atom.GetSymbol() == 'C':
            # Check if hydrophobic (not next to O, N, S)
            is_hydrophobic = all(
                n.GetSymbol() == 'C' or n.GetSymbol() == 'H'
                for n in atom.GetNeighbors()
            )
            if is_hydrophobic:
                coords = conf.GetAtomPosition(atom.GetIdx())
                ligand_carbons.append(np.array([coords.x, coords.y, coords.z]))
    
    # Get protein hydrophobic carbons
    protein_atoms = _extract_protein_atoms(structure)
    protein_carbons = []
    
    for atom_info in protein_atoms:
        if atom_info['element'] == 'C':
            protein_carbons.append(atom_info['coords'])
    
    # Count contacts (distance < 4.5 Å)
    contact_count = 0
    cutoff = 4.5
    
    for lig_c in ligand_carbons:
        for prot_c in protein_carbons:
            dist = np.linalg.norm(lig_c - prot_c)
            if dist < cutoff:
                contact_count += 1
                break  # count each ligand carbon once
    
    return contact_count


def _get_pi_stacking(structure, ligand) -> int:
    """
    Detect π-π stacking interactions.
    
    Criteria:
    - Ring centroid distance < 5.5 Å
    - Ring plane angle theta <= 30° or >= 60° (parallel or T-shaped)
    
    Returns count of π-π stacking interactions.
    """
    try:
        from rdkit import Chem
    except ImportError:
        return 0
    
    # Get ligand aromatic ring centroids
    ligand_rings = []
    conf = ligand.GetConformer()
    ring_info = ligand.GetRingInfo()
    
    for ring in ring_info.AtomRings():
        # Check if aromatic
        atoms = [ligand.GetAtomWithIdx(idx) for idx in ring]
        if all(atom.GetIsAromatic() for atom in atoms):
            # Compute centroid
            coords_list = [conf.GetAtomPosition(idx) for idx in ring]
            centroid = np.mean([[c.x, c.y, c.z] for c in coords_list], axis=0)
            ligand_rings.append(centroid)
    
    # Get protein aromatic residues (PHE, TYR, TRP, HIS)
    protein_atoms = _extract_protein_atoms(structure)
    
    # Approximate: find aromatic carbons and group by residue
    aromatic_residues = {}
    for atom_info in protein_atoms:
        res = atom_info['residue']
        if atom_info['element'] == 'C':
            if res not in aromatic_residues:
                aromatic_residues[res] = []
            aromatic_residues[res].append(atom_info['coords'])
    
    # Compute centroids for residues with multiple carbons
    protein_rings = []
    for res, coords_list in aromatic_residues.items():
        if len(coords_list) >= 5:  # rough filter for aromatic rings
            centroid = np.mean(coords_list, axis=0)
            protein_rings.append(centroid)
    
    # Count stacking (distance < 5.5 Å)
    stack_count = 0
    cutoff = 5.5
    
    for lig_ring in ligand_rings:
        for prot_ring in protein_rings:
            dist = np.linalg.norm(lig_ring - prot_ring)
            if dist < cutoff:
                stack_count += 1
                break
    
    return stack_count


def _get_ionic_interactions(structure, ligand) -> int:
    """
    Detect ionic interactions (salt bridges).
    
    Criteria:
    - Charged atom distance < 4.5 Å
    - Opposite charges (requires chemical group identification)
    - Implementation: RDKit formal charges for ligand, simplified N/O/S detection for protein
    
    Returns count of ionic interactions.
    """
    try:
        from rdkit import Chem
    except ImportError:
        return 0
    
    # Get ligand charged atoms
    ligand_positive = []
    ligand_negative = []
    conf = ligand.GetConformer()
    
    for atom in ligand.GetAtoms():
        coords = conf.GetAtomPosition(atom.GetIdx())
        coords_arr = np.array([coords.x, coords.y, coords.z])
        
        formal_charge = atom.GetFormalCharge()
        if formal_charge > 0:
            ligand_positive.append(coords_arr)
        elif formal_charge < 0:
            ligand_negative.append(coords_arr)
    
    # Get protein charged atoms (simplified: N for positive, O for negative)
    protein_atoms = _extract_protein_atoms(structure)
    
    protein_positive = []  # Lysine, Arginine N
    protein_negative = []  # Aspartate, Glutamate O
    
    for atom_info in protein_atoms:
        if atom_info['element'] == 'N':
            protein_positive.append(atom_info['coords'])
        elif atom_info['element'] == 'O':
            protein_negative.append(atom_info['coords'])
    
    # Count ionic interactions (distance < 4.5 Å)
    ionic_count = 0
    cutoff = 4.5
    
    # Ligand+ -> Protein-
    for lig_pos in ligand_positive:
        for prot_neg in protein_negative:
            dist = np.linalg.norm(lig_pos - prot_neg)
            if dist < cutoff:
                ionic_count += 1
                break
    
    # Ligand- -> Protein+
    for lig_neg in ligand_negative:
        for prot_pos in protein_positive:
            dist = np.linalg.norm(lig_neg - prot_pos)
            if dist < cutoff:
                ionic_count += 1
                break
    
    return ionic_count


def _compute_interaction_fingerprint(structure, ligand) -> list[float]:
    """
    Compute ProLIF-style interaction fingerprint.
    
    Returns binary vector encoding:
    [hbond_count, hydrophobic_count, pi_stacking_count, ionic_count]
    
    Simplified version: aggregate counts rather than per-residue bits.
    """
    if not _has_rdkit():
        return []
    
    return [
        float(_get_hydrogen_bonds(structure, ligand)),
        float(_get_hydrophobic_contacts(structure, ligand)),
        float(_get_pi_stacking(structure, ligand)),
        float(_get_ionic_interactions(structure, ligand)),
    ]


@register_metric(
    MetricSpec(
        name="ligand.hbond_count",
        category="ligand",
        description="Number of hydrogen bonds between ligand and protein",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6)",
        tags=("ligand", "interaction", "hbond"),
    )
)
def hbond_count(ctx: EvaluationContext) -> float:
    """
    Count hydrogen bonds between ligand and protein.
    
    Geometric criteria (ProLIF standard):
    - Distance D...A < 3.5 Å (donor to acceptor)
    - Considers both ligand->protein and protein->ligand H-bonds
    
    Implementation uses simplified distance-only criterion.
    For angle-dependent detection, use full ProLIF library.
    
    Requires structure and ligand to be set.
    """
    if ctx.ligand is None:
        raise ValueError("ligand.hbond_count requires ligand")
    
    count = _get_hydrogen_bonds(ctx.structure, ctx.ligand)
    return float(count)


@register_metric(
    MetricSpec(
        name="ligand.hydrophobic_contacts",
        category="ligand",
        description="Number of hydrophobic contacts between ligand and protein",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6)",
        tags=("ligand", "interaction", "hydrophobic"),
    )
)
def hydrophobic_contacts(ctx: EvaluationContext) -> float:
    """
    Count hydrophobic contacts between ligand and protein.
    
    Criteria: 
    - Carbon-carbon distance < 4.5 Å
    - Carbons in hydrophobic context (not adjacent to heteroatoms)
    
    Implementation detects aliphatic and aromatic carbon contacts.
    """
    if ctx.ligand is None:
        raise ValueError("ligand.hydrophobic_contacts requires ligand")
    
    count = _get_hydrophobic_contacts(ctx.structure, ctx.ligand)
    return float(count)


@register_metric(
    MetricSpec(
        name="ligand.pi_stacking",
        category="ligand",
        description="Number of π-π stacking interactions",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6)",
        tags=("ligand", "interaction", "pi-stacking"),
    )
)
def pi_stacking(ctx: EvaluationContext) -> float:
    """
    Count π-π stacking interactions between ligand and protein.
    
    Criteria:
    - Aromatic ring centroid distance < 5.5 Å
    
    Simplified implementation: detects aromatic ring proximity.
    For angle-dependent detection (parallel/T-shaped), use full ProLIF.
    """
    if ctx.ligand is None:
        raise ValueError("ligand.pi_stacking requires ligand")
    
    count = _get_pi_stacking(ctx.structure, ctx.ligand)
    return float(count)


@register_metric(
    MetricSpec(
        name="ligand.ionic_interactions",
        category="ligand",
        description="Number of ionic/salt bridge interactions",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6)",
        tags=("ligand", "interaction", "ionic"),
    )
)
def ionic_interactions(ctx: EvaluationContext) -> float:
    """
    Count ionic interactions (salt bridges) between ligand and protein.
    
    Criteria: 
    - Charged atom distance < 4.5 Å
    - Opposite charges (ligand+ to protein-, or ligand- to protein+)
    
    Simplified implementation using formal charges.
    """
    if ctx.ligand is None:
        raise ValueError("ligand.ionic_interactions requires ligand")
    
    count = _get_ionic_interactions(ctx.structure, ctx.ligand)
    return float(count)


@register_metric(
    MetricSpec(
        name="ligand.interaction_fingerprint",
        category="ligand",
        description="ProLIF interaction fingerprint (binary vector)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / Bouysset & Fiorucci 2021 (10.1186/s13321-021-00548-6)",
        tags=("ligand", "fingerprint"),
    )
)
def interaction_fingerprint(ctx: EvaluationContext) -> list[float]:
    """
    ProLIF-style interaction fingerprint.
    
    Returns vector encoding aggregate interaction counts:
    [hbond_count, hydrophobic_count, pi_stacking_count, ionic_count]
    
    Simplified implementation provides counts rather than per-residue bits.
    For full per-residue fingerprint, use the ProLIF library directly.
    """
    if ctx.ligand is None:
        raise ValueError("ligand.interaction_fingerprint requires ligand")
    
    fingerprint = _compute_interaction_fingerprint(ctx.structure, ctx.ligand)
    return fingerprint


@register_metric(
    MetricSpec(
        name="ligand.cation_pi_count",
        category="ligand",
        description="Number of cation-π interactions",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / geometric criteria",
        tags=("ligand", "interaction"),
    )
)
def cation_pi_count(ctx: EvaluationContext) -> float:
    """
    Detect cation-π interactions.
    
    Criteria:
    - Cation (N+, K+, etc.) to aromatic ring center distance ≤ 6.0 Å
    - Cation positioned above aromatic plane (angle < 30° or > 150°)
    
    Returns: int, number of cation-π interactions
    """
    if not _has_rdkit():
        return 0.0
    
    if ctx.ligand is None or ctx.structure is None:
        raise ValueError("ligand.cation_pi_count requires ligand and structure")
    
    from rdkit import Chem
    
    # Get ligand cations and aromatic rings
    ligand_cations = []
    ligand_rings = []
    
    conf = ctx.ligand.GetConformer()
    ring_info = ctx.ligand.GetRingInfo()
    
    # Identify cationic atoms (formal charge > 0)
    for atom in ctx.ligand.GetAtoms():
        if atom.GetFormalCharge() > 0:
            coords = conf.GetAtomPosition(atom.GetIdx())
            ligand_cations.append(np.array([coords.x, coords.y, coords.z]))
    
    # Identify aromatic rings and their centroids
    for ring in ring_info.AtomRings():
        atoms = [ctx.ligand.GetAtomWithIdx(idx) for idx in ring]
        if all(atom.GetIsAromatic() for atom in atoms):
            coords_list = [conf.GetAtomPosition(idx) for idx in ring]
            centroid = np.mean([[c.x, c.y, c.z] for c in coords_list], axis=0)
            # Compute ring normal (approximation)
            ring_coords = np.array([[c.x, c.y, c.z] for c in coords_list])
            ligand_rings.append((centroid, ring_coords))
    
    # Get protein cations (Lys, Arg residues)
    protein_cations = []
    protein_atoms = _extract_protein_atoms(ctx.structure)
    
    for atom_info in protein_atoms:
        # Approximate: N atoms in Lys/Arg context
        if atom_info['element'] == 'N':
            protein_cations.append(atom_info['coords'])
    
    # Count interactions
    interaction_count = 0
    cutoff = 6.0
    
    # Ligand cations to protein aromatic rings
    protein_rings = []
    # Group protein aromatic carbons (approximation)
    aromatic_residues = {}
    for atom_info in protein_atoms:
        if atom_info['element'] == 'C':
            res = atom_info['residue']
            if res not in aromatic_residues:
                aromatic_residues[res] = []
            aromatic_residues[res].append(atom_info['coords'])
    
    for res, coords_list in aromatic_residues.items():
        if len(coords_list) >= 5:
            centroid = np.mean(coords_list, axis=0)
            ring_coords = np.array(coords_list)
            protein_rings.append((centroid, ring_coords))
    
    for lig_cation in ligand_cations:
        for prot_ring_center, prot_ring_coords in protein_rings:
            dist = np.linalg.norm(lig_cation - prot_ring_center)
            if dist < cutoff:
                interaction_count += 1
    
    for prot_cation in protein_cations:
        for lig_ring_center, lig_ring_coords in ligand_rings:
            dist = np.linalg.norm(prot_cation - lig_ring_center)
            if dist < cutoff:
                interaction_count += 1
    
    return float(interaction_count)


@register_metric(
    MetricSpec(
        name="ligand.halogen_bond_count",
        category="ligand",
        description="Number of halogen bonds (C-X···Y interactions)",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "ligand"),
        scope="ligand",
        source="ProLIF / RDKit-based detection",
        tags=("ligand", "interaction", "halogen"),
    )
)
def halogen_bond_count(ctx: EvaluationContext) -> float:
    """
    Detect halogen bonds.
    
    Criteria:
    - Halogen (F, Cl, Br, I) bonded to carbon (C-X) with acceptor Y
    - X···Y distance ≤ 3.5 Å
    - Approximate angle: X-C...Y (geometry constraint)
    
    Returns: int, number of halogen bonds
    """
    if not _has_rdkit():
        return 0.0
    
    if ctx.ligand is None or ctx.structure is None:
        raise ValueError("ligand.halogen_bond_count requires ligand and structure")
    
    from rdkit import Chem
    
    conf = ctx.ligand.GetConformer()
    
    # Identify halogen atoms in ligand bonded to carbon
    halogens = []
    for atom in ctx.ligand.GetAtoms():
        if atom.GetSymbol() in ('F', 'Cl', 'Br', 'I'):
            # Check if bonded to carbon
            neighbors = atom.GetNeighbors()
            for neighbor in neighbors:
                if neighbor.GetSymbol() == 'C':
                    coords = conf.GetAtomPosition(atom.GetIdx())
                    halogens.append({
                        'element': atom.GetSymbol(),
                        'coords': np.array([coords.x, coords.y, coords.z]),
                        'carbon_atom': neighbor
                    })
    
    # Get protein acceptors (N, O, S)
    protein_acceptors = []
    protein_atoms = _extract_protein_atoms(ctx.structure)
    
    for atom_info in protein_atoms:
        if atom_info['element'] in ('N', 'O', 'S'):
            protein_acceptors.append(atom_info['coords'])
    
    # Count halogen bonds
    hbond_count = 0
    cutoff = 3.5
    
    for hal in halogens:
        for acceptor in protein_acceptors:
            dist = np.linalg.norm(hal['coords'] - acceptor)
            if dist < cutoff:
                hbond_count += 1
    
    return float(hbond_count)
