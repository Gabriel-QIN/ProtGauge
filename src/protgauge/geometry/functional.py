"""
Functional geometry engine for metal coordination and catalytic sites.

Analyzes geometric constraints for functional residues:
- Metal coordination geometry (tetrahedral, octahedral, square planar)
- Catalytic triad/dyad validation
- Functional atom distance constraints

Ported from RFdiffusion2 functional site handling (license: BSD-3-Clause).
License: Adapter code MIT; upstream RFdiffusion2 BSD-3-Clause.
"""
from __future__ import annotations

import numpy as np
from typing import Any

from protgauge.core.exceptions import GeometryError


def compute_coordination_geometry(
    metal_coord: np.ndarray,
    ligand_coords: np.ndarray,
) -> dict[str, Any]:
    """
    Analyze metal coordination geometry.
    
    Parameters
    ----------
    metal_coord : ndarray, shape (3,)
        Metal atom coordinates
    ligand_coords : ndarray, shape (N, 3)
        Coordinating atom coordinates (N = 2-6 typically)
    
    Returns
    -------
    dict with keys:
        coordination_number : int
        geometry : str (e.g., 'tetrahedral', 'octahedral', 'square_planar')
        angles : list[float] (ligand-metal-ligand angles)
        distances : list[float] (metal-ligand distances)
        geometry_score : float (0-1, 1 = ideal geometry)
    """
    n_ligands = len(ligand_coords)
    
    if n_ligands < 2:
        raise GeometryError("Need at least 2 coordinating atoms")
    
    # Compute metal-ligand distances
    distances = np.linalg.norm(ligand_coords - metal_coord, axis=1)
    
    # Compute all ligand-metal-ligand angles
    angles = []
    for i in range(n_ligands):
        for j in range(i + 1, n_ligands):
            v1 = ligand_coords[i] - metal_coord
            v2 = ligand_coords[j] - metal_coord
            
            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            cos_angle = np.clip(cos_angle, -1.0, 1.0)
            angle_deg = np.degrees(np.arccos(cos_angle))
            angles.append(angle_deg)
    
    # Classify geometry and compute score
    geometry = "undefined"
    geometry_score = 0.0
    
    if n_ligands == 2:
        geometry = "linear"
        # Ideal: 180°
        geometry_score = 1.0 - abs(angles[0] - 180.0) / 180.0
    
    elif n_ligands == 3:
        geometry = "trigonal_planar"
        # Ideal: all 120°
        ideal = 120.0
        deviations = [abs(a - ideal) for a in angles]
        geometry_score = 1.0 - np.mean(deviations) / 60.0
    
    elif n_ligands == 4:
        geometry = "tetrahedral"
        # Ideal: all 109.47°
        ideal = 109.47
        deviations = [abs(a - ideal) for a in angles]
        geometry_score = 1.0 - np.mean(deviations) / 60.0
    
    elif n_ligands == 5:
        geometry = "trigonal_bipyramidal"
        # Complex: mix of 90°, 120°, 180°
        geometry_score = 0.5  # Simplified
    
    elif n_ligands == 6:
        geometry = "octahedral"
        # Ideal: 90° and 180°
        # Count angles near 90° and 180°
        n_90 = sum(1 for a in angles if 80 < a < 100)
        n_180 = sum(1 for a in angles if 170 < a < 190)
        geometry_score = (n_90 + n_180) / len(angles)
    
    geometry_score = max(0.0, min(1.0, geometry_score))
    
    return {
        "coordination_number": n_ligands,
        "geometry": geometry,
        "angles": list(angles),
        "distances": list(distances),
        "geometry_score": float(geometry_score),
    }


def validate_catalytic_triad(
    ser_coords: dict[str, np.ndarray],
    his_coords: dict[str, np.ndarray],
    asp_coords: dict[str, np.ndarray],
) -> dict[str, Any]:
    """
    Validate Ser-His-Asp catalytic triad geometry.
    
    Parameters
    ----------
    ser_coords, his_coords, asp_coords : dict
        Each contains {'CA', 'CB', 'OG'/'NE2'/'OD1'} atom coordinates
    
    Returns
    -------
    dict with:
        ser_his_distance : float (OG-NE2, ideal ~3.0Å)
        his_asp_distance : float (NE2-OD1, ideal ~2.8Å)
        geometry_valid : bool
        geometry_score : float (0-1)
    """
    # Key distances for catalytic triad
    og_ser = ser_coords.get("OG")
    ne2_his = his_coords.get("NE2")
    od1_asp = asp_coords.get("OD1")
    
    if og_ser is None or ne2_his is None or od1_asp is None:
        raise GeometryError("Missing critical atoms for catalytic triad")
    
    # Measure distances
    ser_his_dist = float(np.linalg.norm(og_ser - ne2_his))
    his_asp_dist = float(np.linalg.norm(ne2_his - od1_asp))
    
    # Ideal distances (from crystal structures)
    ideal_ser_his = 3.0  # Å
    ideal_his_asp = 2.8  # Å
    
    # Score based on deviations
    ser_his_dev = abs(ser_his_dist - ideal_ser_his)
    his_asp_dev = abs(his_asp_dist - ideal_his_asp)
    
    # Valid if within 1Å of ideal
    valid = (ser_his_dev < 1.0) and (his_asp_dev < 1.0)
    
    # Score: 1 - normalized deviation
    score = 1.0 - (ser_his_dev + his_asp_dev) / 4.0
    score = max(0.0, min(1.0, score))
    
    return {
        "ser_his_distance": ser_his_dist,
        "his_asp_distance": his_asp_dist,
        "geometry_valid": valid,
        "geometry_score": float(score),
    }


def check_functional_constraints(
    structure,
    constraints: list[dict[str, Any]],
) -> dict[str, Any]:
    """
    Check functional atom distance/angle constraints.
    
    Parameters
    ----------
    structure : Bio.PDB.Structure
        Structure to analyze
    constraints : list of dict
        Each dict specifies: {'type': 'distance'|'angle', 'atoms': [...], 'ideal': float, 'tolerance': float}
    
    Returns
    -------
    dict with:
        n_constraints : int
        n_satisfied : int
        satisfaction_rate : float (0-1)
        violations : list[dict] (constraints that failed)
    """
    n_total = len(constraints)
    n_satisfied = 0
    violations = []
    
    for constraint in constraints:
        ctype = constraint.get("type")
        atoms = constraint.get("atoms", [])
        ideal = constraint.get("ideal", 0.0)
        tolerance = constraint.get("tolerance", 1.0)
        
        try:
            if ctype == "distance" and len(atoms) == 2:
                # Extract atom coordinates
                coord1 = _get_atom_coord(structure, atoms[0])
                coord2 = _get_atom_coord(structure, atoms[1])
                
                distance = float(np.linalg.norm(coord1 - coord2))
                deviation = abs(distance - ideal)
                
                if deviation <= tolerance:
                    n_satisfied += 1
                else:
                    violations.append({
                        "type": "distance",
                        "atoms": atoms,
                        "measured": distance,
                        "ideal": ideal,
                        "deviation": deviation,
                    })
            
            elif ctype == "angle" and len(atoms) == 3:
                # Extract atom coordinates
                coord1 = _get_atom_coord(structure, atoms[0])
                coord2 = _get_atom_coord(structure, atoms[1])
                coord3 = _get_atom_coord(structure, atoms[2])
                
                v1 = coord1 - coord2
                v2 = coord3 - coord2
                
                cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
                cos_angle = np.clip(cos_angle, -1.0, 1.0)
                angle_deg = float(np.degrees(np.arccos(cos_angle)))
                
                deviation = abs(angle_deg - ideal)
                
                if deviation <= tolerance:
                    n_satisfied += 1
                else:
                    violations.append({
                        "type": "angle",
                        "atoms": atoms,
                        "measured": angle_deg,
                        "ideal": ideal,
                        "deviation": deviation,
                    })
        
        except Exception:
            # Atom not found or other error
            violations.append({
                "type": ctype,
                "atoms": atoms,
                "error": "atom_not_found",
            })
    
    satisfaction_rate = n_satisfied / n_total if n_total > 0 else 0.0
    
    return {
        "n_constraints": n_total,
        "n_satisfied": n_satisfied,
        "satisfaction_rate": float(satisfaction_rate),
        "violations": violations,
    }


def _get_atom_coord(structure, atom_spec: dict) -> np.ndarray:
    """
    Extract atom coordinate from structure.
    
    atom_spec: {'chain': 'A', 'resnum': 42, 'atom': 'CA'}
    """
    chain_id = atom_spec["chain"]
    resnum = atom_spec["resnum"]
    atom_name = atom_spec["atom"]
    
    chain = structure[0][chain_id]
    residue = chain[resnum]
    atom = residue[atom_name]
    
    return np.array(atom.coord, dtype=float)


# ===========================================================================
# FunctionalGeometry class: static methods for geometric calculations
# ===========================================================================

class FunctionalGeometry:
    """
    Functional geometry calculation engine for metal coordination and catalytic sites.
    
    All methods are static and take numpy arrays or Atom objects as input.
    Returns calculations in standard units (Å for distance, degrees for angles).
    """
    
    @staticmethod
    def distance(atoms: list) -> float:
        """
        Calculate distance between atoms (usually two atoms).
        
        Parameters
        ----------
        atoms : list[Atom]
            List of Bio.PDB Atom objects or numpy arrays. For 2 atoms, returns distance.
            For N atoms, returns mean pairwise distance.
        
        Returns
        -------
        float
            Distance in Ångströms
        """
        if len(atoms) < 2:
            raise GeometryError("Need at least 2 atoms to compute distance")
        
        # Convert to coordinate arrays
        coords = []
        for atom in atoms:
            if hasattr(atom, 'get_vector'):
                coords.append(atom.get_vector().get_array())
            else:
                coords.append(np.asarray(atom, dtype=float))
        coords = np.array(coords)
        
        if len(atoms) == 2:
            return float(np.linalg.norm(coords[0] - coords[1]))
        
        # Mean pairwise distance for N > 2
        total_dist = 0.0
        count = 0
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                total_dist += float(np.linalg.norm(coords[i] - coords[j]))
                count += 1
        return total_dist / count if count > 0 else 0.0
    
    @staticmethod
    def angle(a, b, c) -> float:
        """
        Calculate angle a-b-c (angle at vertex b).
        
        Parameters
        ----------
        a, b, c : Atom
            Bio.PDB Atom objects or numpy arrays (shape (3,))
        
        Returns
        -------
        float
            Angle in degrees (0-180)
        """
        # Handle both Atom objects and numpy arrays
        if hasattr(a, 'get_vector'):
            p_a = a.get_vector().get_array()
        else:
            p_a = np.asarray(a, dtype=float)
        
        if hasattr(b, 'get_vector'):
            p_b = b.get_vector().get_array()
        else:
            p_b = np.asarray(b, dtype=float)
        
        if hasattr(c, 'get_vector'):
            p_c = c.get_vector().get_array()
        else:
            p_c = np.asarray(c, dtype=float)
        
        v1 = p_a - p_b
        v2 = p_c - p_b
        
        norm_v1 = np.linalg.norm(v1)
        norm_v2 = np.linalg.norm(v2)
        
        if norm_v1 < 1e-10 or norm_v2 < 1e-10:
            raise GeometryError("Zero-length vector in angle calculation")
        
        cos_angle = np.dot(v1, v2) / (norm_v1 * norm_v2)
        cos_angle = float(np.clip(cos_angle, -1.0, 1.0))
        
        return float(np.degrees(np.arccos(cos_angle)))
    
    @staticmethod
    def dihedral(a, b, c, d) -> float:
        """
        Calculate dihedral angle a-b-c-d.
        
        Parameters
        ----------
        a, b, c, d : Atom
            Bio.PDB Atom objects or numpy arrays (shape (3,))
        
        Returns
        -------
        float
            Dihedral angle in degrees (-180 to 180).
            Uses arctan2 for numerical stability.
        """
        # Convert to numpy arrays
        def to_array(x):
            if hasattr(x, 'get_vector'):
                return x.get_vector().get_array()
            return np.asarray(x, dtype=float)
        
        p_a = to_array(a)
        p_b = to_array(b)
        p_c = to_array(c)
        p_d = to_array(d)
        
        # Bond vectors
        b1 = p_b - p_a
        b2 = p_c - p_b
        b3 = p_d - p_c
        
        # Normal vectors
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        
        # Compute dihedral using arctan2 for stability
        norm_b2 = np.linalg.norm(b2)
        if norm_b2 < 1e-10:
            raise GeometryError("Zero-length bond vector in dihedral calculation")
        
        m1 = np.cross(n1, b2 / norm_b2)
        
        x = np.dot(n1, n2)
        y = np.dot(m1, n2)
        
        dihedral = float(np.degrees(np.arctan2(y, x)))
        return dihedral
    
    @staticmethod
    def plane_normal(atoms: list) -> np.ndarray:
        """
        Calculate plane normal vector from 3 or more atoms.
        
        Uses first 3 non-collinear atoms to define the plane.
        
        Parameters
        ----------
        atoms : list[Atom]
            Bio.PDB Atom objects or numpy arrays
        
        Returns
        -------
        np.ndarray
            Unit normal vector (shape (3,))
        """
        if len(atoms) < 3:
            raise GeometryError("Need at least 3 atoms to define a plane")
        
        # Convert to coordinates
        coords = []
        for atom in atoms:
            if hasattr(atom, 'get_vector'):
                coords.append(atom.get_vector().get_array())
            else:
                coords.append(np.asarray(atom, dtype=float))
        
        coords = np.array(coords)
        
        # Use first two points to form vectors
        v1 = coords[1] - coords[0]
        
        # Find a third non-collinear point
        v2 = None
        for i in range(2, len(coords)):
            v2_candidate = coords[i] - coords[0]
            # Check if not parallel to v1
            cross = np.cross(v1, v2_candidate)
            if np.linalg.norm(cross) > 1e-10:
                v2 = v2_candidate
                break
        
        if v2 is None:
            raise GeometryError("All points are collinear; cannot define unique plane")
        
        # Normal is cross product
        normal = np.cross(v1, v2)
        norm = np.linalg.norm(normal)
        
        if norm < 1e-10:
            raise GeometryError("Failed to compute plane normal")
        
        return normal / norm
    
    @staticmethod
    def dihedral_periodic(angle: float, period: int = 2) -> float:
        """
        Normalize dihedral angle to periodic range.
        
        For period=2: maps to -180 to 180 (or equiv)
        For period=3: maps to -60 to 60 (or equiv)
        
        Parameters
        ----------
        angle : float
            Input angle in degrees
        period : int
            Periodicity (2 for 180°, 3 for 120°, etc.)
        
        Returns
        -------
        float
            Normalized angle in degrees
        """
        period_deg = 360.0 / period
        half_period = period_deg / 2.0
        
        # Wrap to [-half_period, half_period]
        normalized = angle % period_deg
        if normalized > half_period:
            normalized -= period_deg
        
        return float(normalized)
    
    @staticmethod
    def symmetric_rmsd(pred_atoms, ref_atoms, symmetry_group) -> float:
        """
        RMSD for symmetric sets of atoms (e.g., benzene ring carbons).
        
        Tries all cyclic permutations of reference atoms to find minimum RMSD.
        
        Parameters
        ----------
        pred_atoms : list[Atom] or np.ndarray
            Predicted atom coordinates (N, 3)
        ref_atoms : list[Atom] or np.ndarray
            Reference atom coordinates (N, 3)
        symmetry_group : int or str
            Symmetry group size (e.g., 6 for benzene C6)
            or name like "C6" for cyclic group
        
        Returns
        -------
        float
            Minimum RMSD over all symmetric orientations (Å)
        """
        # Parse symmetry group
        if isinstance(symmetry_group, str):
            # E.g., "C6" -> 6
            if symmetry_group.startswith('C'):
                n_sym = int(symmetry_group[1:])
            else:
                n_sym = int(symmetry_group)
        else:
            n_sym = int(symmetry_group)
        
        # Convert to coordinate arrays
        def to_coords(atoms_input):
            if isinstance(atoms_input, np.ndarray):
                return atoms_input
            coords = []
            for atom in atoms_input:
                if hasattr(atom, 'get_vector'):
                    coords.append(atom.get_vector().get_array())
                else:
                    coords.append(np.asarray(atom, dtype=float))
            return np.array(coords)
        
        pred_coords = to_coords(pred_atoms)
        ref_coords = to_coords(ref_atoms)
        
        if len(pred_coords) != len(ref_coords):
            raise GeometryError(
                f"Coordinate count mismatch: {len(pred_coords)} vs {len(ref_coords)}"
            )
        
        n_atoms = len(pred_coords)
        if n_atoms < n_sym:
            raise GeometryError(
                f"Symmetry group size {n_sym} exceeds atom count {n_atoms}"
            )
        
        min_rmsd = float('inf')
        
        # Try all cyclic permutations
        for shift in range(n_sym):
            indices = [(i + shift) % n_atoms for i in range(n_atoms)]
            ref_permuted = ref_coords[indices]
            
            # Compute RMSD
            diffs = pred_coords - ref_permuted
            rmsd = float(np.sqrt(np.mean((diffs ** 2).sum(axis=1))))
            
            min_rmsd = min(min_rmsd, rmsd)
        
        return min_rmsd

    # =========================================================================
    # Vectorized batch methods for high-performance calculations
    # =========================================================================
    
    @staticmethod
    def batch_distance(coord_pairs: np.ndarray) -> np.ndarray:
        """
        Calculate distances for multiple coordinate pairs using vectorization.
        
        Parameters
        ----------
        coord_pairs : np.ndarray, shape (N, 2, 3)
            N pairs of 3D coordinates. Each pair is [coord1, coord2]
            where coord1 and coord2 are (3,) arrays.
        
        Returns
        -------
        np.ndarray, shape (N,)
            Distances for each pair in Ångströms
        
        Examples
        --------
        >>> coords = np.array([[[0, 0, 0], [1, 0, 0]], 
        ...                     [[0, 0, 0], [0, 1, 0]]])
        >>> dists = FunctionalGeometry.batch_distance(coords)
        >>> dists  # array([1., 1.])
        """
        if coord_pairs.ndim != 3 or coord_pairs.shape[1] != 2 or coord_pairs.shape[2] != 3:
            raise GeometryError(
                f"Expected shape (N, 2, 3), got {coord_pairs.shape}"
            )
        
        # Vectorized: compute all distances at once
        diffs = coord_pairs[:, 0, :] - coord_pairs[:, 1, :]
        distances = np.linalg.norm(diffs, axis=1)
        return distances
    
    @staticmethod
    def batch_angle(coord_triples: np.ndarray) -> np.ndarray:
        """
        Calculate angles for multiple coordinate triples using vectorization.
        
        Parameters
        ----------
        coord_triples : np.ndarray, shape (M, 3, 3)
            M triples of 3D coordinates. Each triple is [coord_a, coord_b, coord_c]
            representing angle a-b-c (angle at vertex b).
        
        Returns
        -------
        np.ndarray, shape (M,)
            Angles in degrees (0-180)
        
        Examples
        --------
        >>> coords = np.array([[[1, 0, 0], [0, 0, 0], [0, 1, 0]]])
        >>> angles = FunctionalGeometry.batch_angle(coords)
        >>> angles  # array([90.])
        """
        if coord_triples.ndim != 3 or coord_triples.shape[1] != 3 or coord_triples.shape[2] != 3:
            raise GeometryError(
                f"Expected shape (M, 3, 3), got {coord_triples.shape}"
            )
        
        # Vectorized angle calculation
        p_a = coord_triples[:, 0, :]  # (M, 3)
        p_b = coord_triples[:, 1, :]  # (M, 3)
        p_c = coord_triples[:, 2, :]  # (M, 3)
        
        v1 = p_a - p_b  # (M, 3)
        v2 = p_c - p_b  # (M, 3)
        
        norm_v1 = np.linalg.norm(v1, axis=1, keepdims=True)  # (M, 1)
        norm_v2 = np.linalg.norm(v2, axis=1, keepdims=True)  # (M, 1)
        
        # Avoid division by zero
        with np.errstate(divide='ignore', invalid='ignore'):
            cos_angles = np.sum(v1 * v2, axis=1) / (norm_v1.ravel() * norm_v2.ravel())
            cos_angles = np.clip(cos_angles, -1.0, 1.0)
        
        angles = np.degrees(np.arccos(cos_angles))
        return angles
    
    @staticmethod
    def batch_dihedral(coord_quadruples: np.ndarray) -> np.ndarray:
        """
        Calculate dihedral angles for multiple coordinate quadruples using vectorization.
        
        Parameters
        ----------
        coord_quadruples : np.ndarray, shape (K, 4, 3)
            K quadruples of 3D coordinates. Each quadruple is [coord_a, coord_b, coord_c, coord_d]
            representing dihedral a-b-c-d.
        
        Returns
        -------
        np.ndarray, shape (K,)
            Dihedral angles in degrees (-180 to 180)
        
        Examples
        --------
        >>> coords = np.array([[[1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1]]])
        >>> dihedrals = FunctionalGeometry.batch_dihedral(coords)
        >>> len(dihedrals)  # 1
        """
        if coord_quadruples.ndim != 3 or coord_quadruples.shape[1] != 4 or coord_quadruples.shape[2] != 3:
            raise GeometryError(
                f"Expected shape (K, 4, 3), got {coord_quadruples.shape}"
            )
        
        # Vectorized dihedral calculation
        p_a = coord_quadruples[:, 0, :]  # (K, 3)
        p_b = coord_quadruples[:, 1, :]  # (K, 3)
        p_c = coord_quadruples[:, 2, :]  # (K, 3)
        p_d = coord_quadruples[:, 3, :]  # (K, 3)
        
        # Bond vectors
        b1 = p_b - p_a  # (K, 3)
        b2 = p_c - p_b  # (K, 3)
        b3 = p_d - p_c  # (K, 3)
        
        # Normal vectors via cross product
        n1 = np.cross(b1, b2)  # (K, 3)
        n2 = np.cross(b2, b3)  # (K, 3)
        
        # Normalize b2 for each quadruple
        norm_b2 = np.linalg.norm(b2, axis=1, keepdims=True)  # (K, 1)
        b2_normalized = b2 / np.clip(norm_b2, 1e-10, None)
        
        # m1 = cross(n1, b2_normalized)
        m1 = np.cross(n1, b2_normalized)  # (K, 3)
        
        # Compute dihedral components
        x = np.sum(n1 * n2, axis=1)  # (K,)
        y = np.sum(m1 * n2, axis=1)  # (K,)
        
        dihedrals = np.degrees(np.arctan2(y, x))
        return dihedrals
