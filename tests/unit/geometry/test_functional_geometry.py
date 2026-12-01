"""Unit tests for FunctionalGeometry engine methods."""
import pytest
import numpy as np
from Bio.PDB import Atom, Residue, Chain, Model, Structure

from protgauge.geometry.functional import FunctionalGeometry
from protgauge.core.exceptions import GeometryError


class MockAtom:
    """Mock Bio.PDB Atom for testing."""
    def __init__(self, coords: np.ndarray):
        self.coords = np.asarray(coords, dtype=float)
    
    def get_vector(self):
        return MockVector(self.coords)


class MockVector:
    """Mock Bio.PDB Vector."""
    def __init__(self, coords: np.ndarray):
        self.coords = coords
    
    def get_array(self):
        return self.coords.copy()


class TestFunctionalGeometryDistance:
    """Test FunctionalGeometry.distance()"""
    
    def test_distance_two_atoms(self):
        """Test distance between two atoms."""
        a1 = MockAtom([0, 0, 0])
        a2 = MockAtom([3, 4, 0])
        
        dist = FunctionalGeometry.distance([a1, a2])
        assert abs(dist - 5.0) < 1e-6
    
    def test_distance_numpy_arrays(self):
        """Test distance using numpy arrays directly."""
        a1 = np.array([0, 0, 0])
        a2 = np.array([1, 1, 1])
        
        dist = FunctionalGeometry.distance([a1, a2])
        expected = np.sqrt(3)
        assert abs(dist - expected) < 1e-6
    
    def test_distance_needs_two_atoms(self):
        """Test that at least 2 atoms are required."""
        a1 = MockAtom([0, 0, 0])
        with pytest.raises(GeometryError):
            FunctionalGeometry.distance([a1])
    
    def test_distance_multiple_atoms(self):
        """Test mean pairwise distance for N > 2 atoms."""
        atoms = [
            MockAtom([0, 0, 0]),
            MockAtom([1, 0, 0]),
            MockAtom([0, 1, 0]),
        ]
        
        # Distances: (0,1)=1, (0,2)=1, (1,2)=sqrt(2)
        # Mean = (1 + 1 + 1.414) / 3 ≈ 1.138
        dist = FunctionalGeometry.distance(atoms)
        expected = (1.0 + 1.0 + np.sqrt(2)) / 3.0
        assert abs(dist - expected) < 1e-3


class TestFunctionalGeometryAngle:
    """Test FunctionalGeometry.angle()"""
    
    def test_angle_right_angle(self):
        """Test 90 degree angle."""
        a = MockAtom([1, 0, 0])
        b = MockAtom([0, 0, 0])  # vertex
        c = MockAtom([0, 1, 0])
        
        angle = FunctionalGeometry.angle(a, b, c)
        assert abs(angle - 90.0) < 1e-6
    
    def test_angle_straight(self):
        """Test 180 degree angle."""
        a = MockAtom([1, 0, 0])
        b = MockAtom([0, 0, 0])  # vertex
        c = MockAtom([-1, 0, 0])
        
        angle = FunctionalGeometry.angle(a, b, c)
        assert abs(angle - 180.0) < 1e-6
    
    def test_angle_acute(self):
        """Test 60 degree angle (equilateral triangle)."""
        a = MockAtom([1, 0, 0])
        b = MockAtom([0, 0, 0])  # vertex
        c = np.array([np.cos(np.pi/3), np.sin(np.pi/3), 0])
        
        angle = FunctionalGeometry.angle(a, b, c)
        assert abs(angle - 60.0) < 1e-5
    
    def test_angle_zero_vector_raises(self):
        """Test that zero-length vector raises error."""
        a = MockAtom([0, 0, 0])
        b = MockAtom([0, 0, 0])  # vertex
        c = MockAtom([1, 0, 0])
        
        with pytest.raises(GeometryError):
            FunctionalGeometry.angle(a, b, c)


class TestFunctionalGeometryDihedral:
    """Test FunctionalGeometry.dihedral()"""
    
    def test_dihedral_planar(self):
        """Test dihedral for planar atoms (should be 0 or 180)."""
        # Four atoms in XY plane
        a = np.array([1, 0, 0])
        b = np.array([0, 0, 0])
        c = np.array([-1, 0, 0])
        d = np.array([-2, 0, 0])
        
        dihedral = FunctionalGeometry.dihedral(a, b, c, d)
        # Should be close to 180 (all in line)
        assert abs(abs(dihedral) - 180.0) < 1e-5 or abs(dihedral) < 1e-5
    
    def test_dihedral_tetrahedral(self):
        """Test dihedral for tetrahedral geometry."""
        # Tetrahedral: ~109.5° angles, dihedrals ~60°
        a = np.array([1, 1, 1])
        b = np.array([0, 0, 0])
        c = np.array([-1, 1, -1])
        d = np.array([-1, -1, 1])
        
        dihedral = FunctionalGeometry.dihedral(a, b, c, d)
        # Should be a valid angle in [-180, 180]
        assert -180 <= dihedral <= 180
    
    def test_dihedral_range(self):
        """Test that dihedral returns values in [-180, 180]."""
        # Random atoms
        a = np.array([1.5, 2.3, -0.8])
        b = np.array([0.1, 0.5, 0.2])
        c = np.array([-1.2, 0.8, 1.5])
        d = np.array([-2.5, 1.5, 0.3])
        
        dihedral = FunctionalGeometry.dihedral(a, b, c, d)
        assert -180 <= dihedral <= 180


class TestFunctionalGeometryPlaneNormal:
    """Test FunctionalGeometry.plane_normal()"""
    
    def test_plane_normal_xy(self):
        """Test normal to XY plane (should be Z)."""
        atoms = [
            np.array([0, 0, 0]),
            np.array([1, 0, 0]),
            np.array([0, 1, 0]),
        ]
        
        normal = FunctionalGeometry.plane_normal(atoms)
        # Normal should be close to [0, 0, ±1]
        assert abs(normal[2]) > 0.9  # Z component dominates
        assert abs(np.linalg.norm(normal) - 1.0) < 1e-6  # Unit vector
    
    def test_plane_normal_needs_three_atoms(self):
        """Test that at least 3 atoms required."""
        atoms = [np.array([0, 0, 0]), np.array([1, 0, 0])]
        
        with pytest.raises(GeometryError):
            FunctionalGeometry.plane_normal(atoms)
    
    def test_plane_normal_collinear_raises(self):
        """Test that collinear atoms raise error."""
        atoms = [
            np.array([0, 0, 0]),
            np.array([1, 0, 0]),
            np.array([2, 0, 0]),
        ]
        
        with pytest.raises(GeometryError):
            FunctionalGeometry.plane_normal(atoms)


class TestFunctionalGeometryDihedralPeriodic:
    """Test FunctionalGeometry.dihedral_periodic()"""
    
    def test_dihedral_periodic_period2(self):
        """Test periodicity for 180° period."""
        angle = FunctionalGeometry.dihedral_periodic(170, period=2)
        assert -180 <= angle <= 180
    
    def test_dihedral_periodic_period3(self):
        """Test periodicity for 120° period."""
        angle = FunctionalGeometry.dihedral_periodic(130, period=3)
        assert -60 <= angle <= 60
    
    def test_dihedral_periodic_identity(self):
        """Test that angles within range are unchanged."""
        angle = FunctionalGeometry.dihedral_periodic(45, period=2)
        assert abs(angle - 45) < 1e-6


class TestFunctionalGeometrySymmetricRMSD:
    """Test FunctionalGeometry.symmetric_rmsd()"""
    
    def test_symmetric_rmsd_perfect_match(self):
        """Test RMSD for identical sets."""
        atoms = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0]])
        
        rmsd = FunctionalGeometry.symmetric_rmsd(atoms, atoms, 4)
        assert abs(rmsd) < 1e-10
    
    def test_symmetric_rmsd_rotated(self):
        """Test RMSD with cyclic rotation."""
        pred = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]])
        ref = np.array([[0, 1, 0], [-1, 0, 0], [0, -1, 0], [1, 0, 0]])
        
        # ref is rotated by 90°, should still have low RMSD
        rmsd = FunctionalGeometry.symmetric_rmsd(pred, ref, 4)
        assert rmsd < 1e-10
    
    def test_symmetric_rmsd_mismatch(self):
        """Test RMSD with actual mismatch."""
        pred = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0]])
        ref = np.array([[2, 0, 0], [0, 2, 0], [-2, 0, 0]])
        
        rmsd = FunctionalGeometry.symmetric_rmsd(pred, ref, 3)
        # Should be non-zero
        assert rmsd > 0.5


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
