"""Unit tests for Priority 3 Diversity metrics.

Tests:
- diversity.pae_distribution
- diversity.plddt_distribution
- diversity.sequence_entropy_per_position
- diversity.structural_rmsd_distribution
"""
from __future__ import annotations

import numpy as np
import pytest
from Bio.PDB import Structure, Model, Chain, Residue, Atom

from protgauge.core.context import EvaluationContext
from protgauge.adapters import ConfidenceRecord


def _create_structure_with_ca():
    """Create structure with Cα atoms for RMSD calculation."""
    struct = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    
    # Create 5 residues with Cα atoms
    for i in range(5):
        res = Residue.Residue((" ", i + 1, " "), "ALA", "")
        ca = Atom.Atom("CA", np.array([i * 3.8, 0.0, 0.0]), 0, 0, 0, "C", None, None)
        res.add(ca)
        chain.add(res)
    
    model.add(chain)
    struct.add(model)
    return struct


class TestPAEDistribution:
    """Tests for diversity.pae_distribution metric."""
    
    def test_pae_distribution_basic(self):
        """Test pae_distribution returns dict with statistics."""
        from protgauge.metrics.diversity.pae_plddt_distribution import pae_distribution
        
        pae = np.array([
            [0.0, 2.0, 5.0, 15.0],
            [2.0, 0.0, 6.0, 16.0],
            [5.0, 6.0, 0.0, 10.0],
            [15.0, 16.0, 10.0, 0.0],
        ])
        
        conf = ConfidenceRecord(plddt=np.array([80.0] * 4), pae=pae, model_name="test")
        ctx = EvaluationContext(sample_id="test1", confidence=conf)
        
        result = pae_distribution(ctx)
        
        assert isinstance(result, dict)
        assert "mean" in result
        assert "std" in result
        assert "min" in result
        assert "max" in result
        assert "q25" in result
        assert "q50" in result
        assert "q75" in result
        
        # Check reasonable values
        assert result["mean"] > 0.0
        assert result["min"] <= result["q25"] <= result["q50"] <= result["q75"] <= result["max"]
    
    def test_pae_distribution_no_confidence(self):
        """Test pae_distribution raises error without confidence."""
        from protgauge.metrics.diversity.pae_plddt_distribution import pae_distribution
        
        ctx = EvaluationContext(sample_id="test2")
        
        with pytest.raises(Exception):
            pae_distribution(ctx)


class TestPLDDTDistribution:
    """Tests for diversity.plddt_distribution metric."""
    
    def test_plddt_distribution_basic(self):
        """Test plddt_distribution returns dict with statistics."""
        from protgauge.metrics.diversity.pae_plddt_distribution import plddt_distribution
        
        plddt = np.array([50.0, 65.0, 75.0, 85.0, 95.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        ctx = EvaluationContext(sample_id="test3", confidence=conf)
        
        result = plddt_distribution(ctx)
        
        assert isinstance(result, dict)
        assert "mean" in result
        assert "std" in result
        assert "high_confidence_fraction" in result
        
        # Check reasonable values
        assert 50.0 <= result["mean"] <= 95.0
        assert 0.0 <= result["high_confidence_fraction"] <= 1.0
    
    def test_plddt_distribution_high_confidence(self):
        """Test plddt_distribution high_confidence_fraction calculation."""
        from protgauge.metrics.diversity.pae_plddt_distribution import plddt_distribution
        
        # 60% with pLDDT > 70
        plddt = np.array([80.0, 75.0, 72.0, 50.0, 60.0])
        conf = ConfidenceRecord(plddt=plddt, model_name="test")
        ctx = EvaluationContext(sample_id="test4", confidence=conf)
        
        result = plddt_distribution(ctx)
        
        # Expect 3/5 = 0.6
        assert abs(result["high_confidence_fraction"] - 0.6) < 0.01


class TestSequenceEntropyPerPosition:
    """Tests for diversity.sequence_entropy_per_position metric."""
    
    def test_sequence_entropy_per_position_basic(self):
        """Test sequence_entropy returns list of entropy values."""
        from protgauge.metrics.diversity.sequence_entropy import sequence_entropy_per_position
        
        # Alignment with high and low entropy positions
        alignment = [
            "ACDEFGH",
            "ACDEFGH",
            "ACDEFGI",
            "ACDEFGK",
        ]
        
        ctx = EvaluationContext(
            sample_id="test5",
            sequence="ACDEFGH",
            metadata={"sequence_alignment": alignment}
        )
        
        result = sequence_entropy_per_position(ctx)
        
        assert isinstance(result, list)
        assert len(result) == 7  # Same as alignment length
        
        # All values should be non-negative
        assert all(e >= 0.0 for e in result)
        
        # Last position has variation (H, H, I, K) so higher entropy
        assert result[-1] > result[0]  # Last > first (which is all A)
    
    def test_sequence_entropy_per_position_low_entropy(self):
        """Test sequence_entropy with conserved positions."""
        from protgauge.metrics.diversity.sequence_entropy import sequence_entropy_per_position
        
        # Fully conserved alignment
        alignment = [
            "AAAA",
            "AAAA",
            "AAAA",
        ]
        
        ctx = EvaluationContext(
            sample_id="test6",
            sequence="AAAA",
            metadata={"sequence_alignment": alignment}
        )
        
        result = sequence_entropy_per_position(ctx)
        
        # All positions should have zero or near-zero entropy (fully conserved)
        assert all(e < 0.1 for e in result)


class TestStructuralRMSDDistribution:
    """Tests for diversity.structural_rmsd_distribution metric."""
    
    def test_structural_rmsd_distribution_basic(self):
        """Test structural_rmsd_distribution returns dict with stats."""
        from protgauge.metrics.diversity.rmsd_diversity import structural_rmsd_distribution
        
        struct1 = _create_structure_with_ca()
        struct2 = _create_structure_with_ca()
        struct3 = _create_structure_with_ca()
        
        ctx = EvaluationContext(
            sample_id="test7",
            metadata={"ensemble_structures": [struct1, struct2, struct3]}
        )
        
        result = structural_rmsd_distribution(ctx)
        
        assert isinstance(result, dict)
        assert "mean" in result
        assert "std" in result
        assert "max" in result
        
        # Values should be non-negative
        assert result["mean"] >= 0.0
        assert result["std"] >= 0.0
        assert result["max"] >= 0.0
        assert result["max"] >= result["mean"]
    
    def test_structural_rmsd_distribution_no_ensemble(self):
        """Test structural_rmsd_distribution raises error without ensemble."""
        from protgauge.metrics.diversity.rmsd_diversity import structural_rmsd_distribution
        
        ctx = EvaluationContext(sample_id="test8")
        
        with pytest.raises(Exception):
            structural_rmsd_distribution(ctx)
    
    def test_structural_rmsd_distribution_identical_structures(self):
        """Test RMSD distribution with identical structures."""
        from protgauge.metrics.diversity.rmsd_diversity import structural_rmsd_distribution
        
        struct = _create_structure_with_ca()
        
        ctx = EvaluationContext(
            sample_id="test9",
            metadata={"ensemble_structures": [struct, struct]}
        )
        
        result = structural_rmsd_distribution(ctx)
        
        # Identical structures should have ~0 RMSD
        assert result["mean"] < 0.1 or result["mean"] == 0.0
        assert result["max"] < 0.1 or result["max"] == 0.0
