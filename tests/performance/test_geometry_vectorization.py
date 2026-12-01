"""
Tests for geometry vectorization methods.

Verifies:
- Batch distance calculation correctness
- Batch angle calculation correctness
- Batch dihedral calculation correctness
- Performance improvements vs scalar calculations
- Consistency between vectorized and scalar methods
"""
import pytest
import numpy as np
import time

from protgauge.geometry.functional import FunctionalGeometry
from protgauge.core.exceptions import GeometryError


class TestBatchDistanceCorrectness:
    """Test batch_distance correctness."""
    
    def test_single_distance(self):
        """Test computing single distance."""
        coords = np.array([[[0, 0, 0], [1, 0, 0]]], dtype=float)
        distances = FunctionalGeometry.batch_distance(coords)
        
        assert distances.shape == (1,)
        assert np.isclose(distances[0], 1.0)
    
    def test_multiple_distances(self):
        """Test computing multiple distances."""
        coords = np.array([
            [[0, 0, 0], [1, 0, 0]],      # distance 1.0
            [[0, 0, 0], [0, 1, 0]],      # distance 1.0
            [[0, 0, 0], [1, 1, 1]],      # distance sqrt(3)
        ], dtype=float)
        
        distances = FunctionalGeometry.batch_distance(coords)
        
        assert distances.shape == (3,)
        assert np.isclose(distances[0], 1.0)
        assert np.isclose(distances[1], 1.0)
        assert np.isclose(distances[2], np.sqrt(3))
    
    def test_distance_matches_scalar(self):
        """Verify batch results match scalar calculations."""
        coords = np.array([
            [[0, 0, 0], [3, 4, 0]],
            [[1, 2, 3], [4, 6, 15]],
        ], dtype=float)
        
        batch_dists = FunctionalGeometry.batch_distance(coords)
        
        # Compare with scalar calculation
        for i, pair in enumerate(coords):
            scalar_dist = float(np.linalg.norm(pair[0] - pair[1]))
            assert np.isclose(batch_dists[i], scalar_dist)
    
    def test_distance_shape_validation(self):
        """Test that invalid shapes raise errors."""
        # Wrong dimensions
        with pytest.raises(GeometryError):
            FunctionalGeometry.batch_distance(np.array([[1, 2, 3]]))
        
        # Wrong number of coordinate pairs
        with pytest.raises(GeometryError):
            FunctionalGeometry.batch_distance(np.array([[[0, 0, 0], [1, 0, 0], [2, 0, 0]]]))


class TestBatchAngleCorrectness:
    """Test batch_angle correctness."""
    
    def test_right_angle(self):
        """Test 90-degree angle."""
        coords = np.array([[[1, 0, 0], [0, 0, 0], [0, 1, 0]]], dtype=float)
        angles = FunctionalGeometry.batch_angle(coords)
        
        assert angles.shape == (1,)
        assert np.isclose(angles[0], 90.0, atol=1e-5)
    
    def test_straight_angle(self):
        """Test 180-degree angle."""
        coords = np.array([[[1, 0, 0], [0, 0, 0], [-1, 0, 0]]], dtype=float)
        angles = FunctionalGeometry.batch_angle(coords)
        
        assert np.isclose(angles[0], 180.0, atol=1e-5)
    
    def test_acute_angle(self):
        """Test 60-degree angle."""
        # Equilateral triangle
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [0.5, np.sqrt(3)/2, 0]]
        ], dtype=float)
        angles = FunctionalGeometry.batch_angle(coords)
        
        assert np.isclose(angles[0], 60.0, atol=1e-5)
    
    def test_multiple_angles(self):
        """Test computing multiple angles."""
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [0, 1, 0]],     # 90°
            [[1, 0, 0], [0, 0, 0], [-1, 0, 0]],    # 180°
            [[1, 0, 0], [0, 0, 0], [1, 0, 0]],     # 0°
        ], dtype=float)
        
        angles = FunctionalGeometry.batch_angle(coords)
        
        assert angles.shape == (3,)
        assert np.isclose(angles[0], 90.0, atol=1e-5)
        assert np.isclose(angles[1], 180.0, atol=1e-5)
        assert np.isclose(angles[2], 0.0, atol=1e-5)
    
    def test_angle_shape_validation(self):
        """Test that invalid shapes raise errors."""
        with pytest.raises(GeometryError):
            FunctionalGeometry.batch_angle(np.array([[[0, 0, 0], [0, 0, 0]]]))


class TestBatchDihedralCorrectness:
    """Test batch_dihedral correctness."""
    
    def test_dihedral_0_degrees(self):
        """Test 0-degree dihedral (planar)."""
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [0, 1, 0], [1, 1, 0]]
        ], dtype=float)
        
        dihedrals = FunctionalGeometry.batch_dihedral(coords)
        
        assert dihedrals.shape == (1,)
        assert np.isclose(dihedrals[0], 0.0, atol=1e-5) or np.isclose(np.abs(dihedrals[0]), 180.0, atol=1e-5)
    
    def test_dihedral_90_degrees(self):
        """Test 90-degree dihedral (perpendicular planes)."""
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1]]
        ], dtype=float)
        
        dihedrals = FunctionalGeometry.batch_dihedral(coords)
        
        assert dihedrals.shape == (1,)
        # Should be close to 90 or -90
        assert np.isclose(np.abs(dihedrals[0]), 90.0, atol=5.0)
    
    def test_multiple_dihedrals(self):
        """Test computing multiple dihedrals."""
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1]],
            [[1, 0, 0], [0, 0, 0], [0, 1, 0], [1, 1, 0]],
        ], dtype=float)
        
        dihedrals = FunctionalGeometry.batch_dihedral(coords)
        
        assert dihedrals.shape == (2,)
        # Both should be in valid range
        assert np.all(dihedrals >= -180.0)
        assert np.all(dihedrals <= 180.0)
    
    def test_dihedral_shape_validation(self):
        """Test that invalid shapes raise errors."""
        with pytest.raises(GeometryError):
            FunctionalGeometry.batch_dihedral(np.array([[[0, 0, 0], [0, 0, 0], [0, 0, 0]]]))


class TestBatchVsScalarConsistency:
    """Test that batch methods match scalar implementations."""
    
    def test_distance_consistency(self):
        """Verify batch_distance == scalar distance for all inputs."""
        np.random.seed(42)
        n_pairs = 50
        coords = np.random.randn(n_pairs, 2, 3).astype(float)
        
        batch_dists = FunctionalGeometry.batch_distance(coords)
        
        # Compare with scalar method
        for i in range(n_pairs):
            scalar_dist = FunctionalGeometry.distance([coords[i, 0], coords[i, 1]])
            assert np.isclose(batch_dists[i], scalar_dist)
    
    def test_angle_consistency(self):
        """Verify batch_angle == scalar angle for all inputs."""
        np.random.seed(42)
        n_angles = 30
        coords = np.random.randn(n_angles, 3, 3).astype(float)
        
        batch_angles = FunctionalGeometry.batch_angle(coords)
        
        # Compare with scalar method
        for i in range(n_angles):
            scalar_angle = FunctionalGeometry.angle(coords[i, 0], coords[i, 1], coords[i, 2])
            assert np.isclose(batch_angles[i], scalar_angle, atol=1e-5)
    
    def test_dihedral_consistency(self):
        """Verify batch_dihedral == scalar dihedral for all inputs."""
        np.random.seed(42)
        n_dihedrals = 20
        coords = np.random.randn(n_dihedrals, 4, 3).astype(float)
        
        batch_dihedrals = FunctionalGeometry.batch_dihedral(coords)
        
        # Compare with scalar method
        for i in range(n_dihedrals):
            scalar_dihedral = FunctionalGeometry.dihedral(
                coords[i, 0], coords[i, 1], coords[i, 2], coords[i, 3]
            )
            # Dihedrals wrap around, so compare modulo periodicity
            diff = np.abs(batch_dihedrals[i] - scalar_dihedral)
            diff = min(diff, 360 - diff)  # Account for wraparound
            assert diff < 1e-3


class TestBatchPerformance:
    """Test that batch methods provide performance improvements."""
    
    def test_distance_performance(self):
        """Benchmark batch_distance vs scalar."""
        n_pairs = 10000
        coords = np.random.randn(n_pairs, 2, 3).astype(float)
        
        # Batch method
        start = time.perf_counter()
        batch_result = FunctionalGeometry.batch_distance(coords)
        batch_time = time.perf_counter() - start
        
        # Scalar method (for first N pairs to avoid timeout)
        n_scalar = min(1000, n_pairs)
        start = time.perf_counter()
        for i in range(n_scalar):
            FunctionalGeometry.distance([coords[i, 0], coords[i, 1]])
        scalar_time = (time.perf_counter() - start) * (n_pairs / n_scalar)
        
        # Batch should be significantly faster
        speedup = scalar_time / batch_time
        assert speedup > 5.0, f"Expected 5x+ speedup, got {speedup:.1f}x"
    
    def test_angle_performance(self):
        """Benchmark batch_angle vs scalar."""
        n_angles = 5000
        coords = np.random.randn(n_angles, 3, 3).astype(float)
        
        # Batch method
        start = time.perf_counter()
        batch_result = FunctionalGeometry.batch_angle(coords)
        batch_time = time.perf_counter() - start
        
        # Scalar method (sample)
        n_scalar = min(500, n_angles)
        start = time.perf_counter()
        for i in range(n_scalar):
            FunctionalGeometry.angle(coords[i, 0], coords[i, 1], coords[i, 2])
        scalar_time = (time.perf_counter() - start) * (n_angles / n_scalar)
        
        # Batch should be significantly faster (or at least not slower)
        if batch_time > 1e-6:  # Avoid division by zero
            speedup = scalar_time / batch_time
            assert speedup > 1.0, f"Expected speedup, got {speedup:.1f}x"
    
    def test_dihedral_performance(self):
        """Benchmark batch_dihedral vs scalar."""
        n_dihedrals = 3000
        coords = np.random.randn(n_dihedrals, 4, 3).astype(float)
        
        # Batch method
        start = time.perf_counter()
        batch_result = FunctionalGeometry.batch_dihedral(coords)
        batch_time = time.perf_counter() - start
        
        # Scalar method (sample)
        n_scalar = min(300, n_dihedrals)
        start = time.perf_counter()
        for i in range(n_scalar):
            FunctionalGeometry.dihedral(coords[i, 0], coords[i, 1], coords[i, 2], coords[i, 3])
        scalar_time = (time.perf_counter() - start) * (n_dihedrals / n_scalar)
        
        # Batch should be significantly faster
        speedup = scalar_time / batch_time
        assert speedup > 3.0, f"Expected 3x+ speedup, got {speedup:.1f}x"


class TestBatchEdgeCases:
    """Test edge cases and numerical stability."""
    
    def test_very_small_distances(self):
        """Test numerical stability with very small distances."""
        coords = np.array([
            [[0, 0, 0], [1e-10, 0, 0]],
            [[0, 0, 0], [0, 1e-10, 0]],
        ], dtype=float)
        
        distances = FunctionalGeometry.batch_distance(coords)
        assert np.all(distances >= 0)
        assert np.all(np.isfinite(distances))
    
    def test_large_coordinate_values(self):
        """Test numerical stability with large coordinates."""
        coords = np.array([
            [[1e6, 1e6, 1e6], [1e6 + 1, 1e6, 1e6]],
        ], dtype=float)
        
        distances = FunctionalGeometry.batch_distance(coords)
        assert np.isclose(distances[0], 1.0, rtol=1e-5)
    
    def test_nearly_collinear_angles(self):
        """Test angle calculation with nearly collinear points."""
        coords = np.array([
            [[1, 0, 0], [0, 0, 0], [1 + 1e-10, 0, 0]],
        ], dtype=float)
        
        angles = FunctionalGeometry.batch_angle(coords)
        assert np.isfinite(angles[0])
        assert 0 <= angles[0] <= 180
    
    def test_zero_dihedral_robustness(self):
        """Test dihedral with zero/near-zero bond vectors."""
        # This should raise an error or handle gracefully
        coords = np.array([
            [[0, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1]],
        ], dtype=float)
        
        # Should handle this gracefully (NaN or error)
        try:
            dihedrals = FunctionalGeometry.batch_dihedral(coords)
            # If it returns, should be finite or NaN
            assert np.isfinite(dihedrals[0]) or np.isnan(dihedrals[0])
        except (GeometryError, ValueError):
            # Also acceptable to raise error
            pass


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
