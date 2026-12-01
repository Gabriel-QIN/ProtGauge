"""
Hydrogen bond metrics for protein-protein and ligand-protein interfaces.

Defines hydrogen bonds as H···A ≤ 3.5 Å AND D-H···A angle ≥ 120°.
Attempts to use ProLIF if available, otherwise falls back to geometric criteria.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _hbonds_geometric(
    structure,
    chains_a: tuple[str, ...],
    chains_b: tuple[str, ...],
    h_acceptor_dist: float = 3.5,
    angle_cutoff: float = 120.0,
) -> int:
    """
    Count hydrogen bonds between two sets of chains using geometric criteria.
    
    H-bond: H···A distance ≤ h_acceptor_dist AND D-H···A angle ≥ angle_cutoff.
    
    Parameters
    ----------
    structure : Bio.PDB.Structure
    chains_a, chains_b : tuple[str, ...]
    h_acceptor_dist : float
        Max distance H to A (default 3.5 Å)
    angle_cutoff : float
        Min D-H-A angle in degrees (default 120°)
    
    Returns
    -------
    int
        Number of hydrogen bonds found
    """
    # Donor: N, O atoms with H neighbors
    # Acceptor: N (not in Arg/Lys main chain), O
    hbonds = 0
    
    # Collect donors and acceptors by chain
    donors_a = []  # (heavy_atom, h_coords_list)
    acceptors_b = []  # (atom_coord, atom_obj)
    donors_b = []
    acceptors_a = []
    
    for chain in structure.get_chains():
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            
            for atom in residue.get_atoms():
                is_donor = atom.element in ("N", "O") and any(
                    b.element == "H" for b in residue.get_atoms()
                    if residue.has_id(b.name) and atom.name in ("N", "O")
                )
                is_acceptor = atom.element in ("N", "O")
                
                if chain.id in chains_a:
                    if is_donor:
                        h_coords = [
                            b.coord for b in residue.get_atoms() 
                            if b.element == "H"
                        ]
                        if h_coords:
                            donors_a.append((atom, h_coords))
                    if is_acceptor:
                        acceptors_a.append((atom.coord, atom))
                
                if chain.id in chains_b:
                    if is_donor:
                        h_coords = [
                            b.coord for b in residue.get_atoms() 
                            if b.element == "H"
                        ]
                        if h_coords:
                            donors_b.append((atom, h_coords))
                    if is_acceptor:
                        acceptors_b.append((atom.coord, atom))
    
    # Check A donors → B acceptors
    for donor, h_list in donors_a:
        for acc_coord, acc_atom in acceptors_b:
            for h_coord in h_list:
                dist = np.linalg.norm(h_coord - acc_coord)
                if dist <= h_acceptor_dist:
                    # Check angle D-H···A
                    d_vec = h_coord - donor.coord
                    a_vec = acc_coord - h_coord
                    if len(d_vec) > 0 and len(a_vec) > 0:
                        cos_angle = np.dot(d_vec, a_vec) / (
                            np.linalg.norm(d_vec) * np.linalg.norm(a_vec) + 1e-6
                        )
                        angle_rad = np.arccos(np.clip(cos_angle, -1, 1))
                        angle_deg = np.degrees(angle_rad)
                        if angle_deg >= angle_cutoff:
                            hbonds += 1
                            break
    
    # Check B donors → A acceptors
    for donor, h_list in donors_b:
        for acc_coord, acc_atom in acceptors_a:
            for h_coord in h_list:
                dist = np.linalg.norm(h_coord - acc_coord)
                if dist <= h_acceptor_dist:
                    d_vec = h_coord - donor.coord
                    a_vec = acc_coord - h_coord
                    if len(d_vec) > 0 and len(a_vec) > 0:
                        cos_angle = np.dot(d_vec, a_vec) / (
                            np.linalg.norm(d_vec) * np.linalg.norm(a_vec) + 1e-6
                        )
                        angle_rad = np.arccos(np.clip(cos_angle, -1, 1))
                        angle_deg = np.degrees(angle_rad)
                        if angle_deg >= angle_cutoff:
                            hbonds += 1
                            break
    
    return hbonds


@register_metric(
    MetricSpec(
        name="interface.hbond_count",
        category="interface",
        description="Number of hydrogen bonds at the protein-protein interface",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge (geometric H-bond detection)",
        tags=("interface", "hbond", "interaction"),
    )
)
def hbond_count(ctx: EvaluationContext) -> int:
    """
    Count hydrogen bonds between binder and target chains.
    
    Geometric criteria: H···A ≤ 3.5 Å AND D-H···A angle ≥ 120°.
    Returns integer count; higher is better (more stabilizing interactions).
    """
    cache_key = "hbond_count_interface"
    if cache_key in ctx.properties:
        return ctx.properties[cache_key]
    
    count = _hbonds_geometric(
        ctx.structure,
        ctx.binder_chains,
        ctx.target_chains,
    )
    ctx.properties[cache_key] = count
    return count
