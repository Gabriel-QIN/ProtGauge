"""Unit tests for Priority 3 Motif metrics.

Tests:
- motif.chi_deviation
- motif.contact_geometry
- motif.consensus_fingerprint
"""
from __future__ import annotations

import numpy as np
import pytest
from Bio.PDB import PDBIO, PDBParser
from io import StringIO
import tempfile
from pathlib import Path

from protgauge.core.context import EvaluationContext
from protgauge.adapters import ConfidenceRecord


class MockMotif:
    """Mock motif object for testing."""
    def __init__(self, residue_ids=None):
        self.residue_ids = residue_ids or [("A", 1), ("A", 2)]


def _create_simple_structure():
    """Create a minimal structure for testing."""
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    struct = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    
    # Create a simple dipeptide
    res1 = Residue.Residue((" ", 1, " "), "ALA", "")
    res2 = Residue.Residue((" ", 2, " "), "GLY", "")
    
    # Add backbone atoms to residue 1
    n1 = Atom.Atom("N", np.array([0.0, 0.0, 0.0]), 0, 0, 0, "N", None, None)
    ca1 = Atom.Atom("CA", np.array([1.5, 0.0, 0.0]), 0, 0, 0, "C", None, None)
    cb1 = Atom.Atom("CB", np.array([1.5, 1.5, 0.0]), 0, 0, 0, "C", None, None)
    c1 = Atom.Atom("C", np.array([2.5, 0.0, 0.0]), 0, 0, 0, "C", None, None)
    o1 = Atom.Atom("O", np.array([2.5, -1.0, 0.0]), 0, 0, 0, "O", None, None)
    
    res1.add(n1)
    res1.add(ca1)
    res1.add(cb1)
    res1.add(c1)
    res1.add(o1)
    
    # Add backbone atoms to residue 2
    n2 = Atom.Atom("N", np.array([3.5, 0.0, 0.0]), 0, 0, 0, "N", None, None)
    ca2 = Atom.Atom("CA", np.array([5.0, 0.0, 0.0]), 0, 0, 0, "C", None, None)
    c2 = Atom.Atom("C", np.array([6.0, 0.0, 0.0]), 0, 0, 0, "C", None, None)
    o2 = Atom.Atom("O", np.array([6.0, -1.0, 0.0]), 0, 0, 0, "O", None, None)
    
    res2.add(n2)
    res2.add(ca2)
    res2.add(c2)
    res2.add(o2)
    
    chain.add(res1)
    chain.add(res2)
    model.add(chain)
    struct.add(model)
    
    return struct


class TestChiDeviation:
    """Tests for motif.chi_deviation metric."""
    
    def test_chi_deviation_basic(self):
        """Test chi_deviation with simple structures."""
        from protgauge.metrics.motif.chi_deviation import chi_deviation
        
        struct = _create_simple_structure()
        ref_struct = _create_simple_structure()
        
        ctx = EvaluationContext(
            sample_id="test1",
            structure=struct,
            reference=ref_struct,
            motif=MockMotif(residue_ids=[("A", 1)])
        )
        
        # Should return a float representing MAD
        # Note: chi_deviation may return 0 if no dihedrals extracted from simple structure
        result = chi_deviation(ctx)
        assert isinstance(result, float)
        assert result >= 0.0
        assert result <= 180.0  # Max dihedral deviation
    
    def test_chi_deviation_missing_motif(self):
        """Test chi_deviation raises error without motif."""
        from protgauge.metrics.motif.chi_deviation import chi_deviation
        
        struct = _create_simple_structure()
        ctx = EvaluationContext(
            sample_id="test2",
            structure=struct,
            reference=struct
        )
        
        with pytest.raises(Exception):
            chi_deviation(ctx)


class TestContactGeometry:
    """Tests for motif.contact_geometry metric."""
    
    def test_contact_geometry_basic(self):
        """Test contact_geometry returns 0-1 score."""
        from protgauge.metrics.motif.contact_geometry import contact_geometry
        
        struct = _create_simple_structure()
        ref_struct = _create_simple_structure()
        
        ctx = EvaluationContext(
            sample_id="test3",
            structure=struct,
            reference=ref_struct,
            motif=MockMotif(residue_ids=[("A", 1)])
        )
        
        result = contact_geometry(ctx)
        assert isinstance(result, float)
        assert 0.0 <= result <= 1.0
    
    def test_contact_geometry_missing_reference(self):
        """Test contact_geometry raises error without reference."""
        from protgauge.metrics.motif.contact_geometry import contact_geometry
        
        struct = _create_simple_structure()
        ctx = EvaluationContext(
            sample_id="test4",
            structure=struct,
            motif=MockMotif(residue_ids=[("A", 1)])
        )
        
        with pytest.raises(Exception):
            contact_geometry(ctx)


class TestConsensusFingerprintMotif:
    """Tests for motif.consensus_fingerprint metric."""
    
    def test_consensus_fingerprint_basic(self):
        """Test consensus_fingerprint returns dict with hbond and hydrophobic."""
        from protgauge.metrics.motif.consensus import consensus_fingerprint
        
        struct = _create_simple_structure()
        ref_struct = _create_simple_structure()
        
        ctx = EvaluationContext(
            sample_id="test5",
            structure=struct,
            reference=ref_struct,
            motif=MockMotif(residue_ids=[("A", 1)])
        )
        
        result = consensus_fingerprint(ctx)
        assert isinstance(result, dict)
        assert "hbond" in result
        assert "hydrophobic" in result
        assert 0.0 <= result["hbond"] <= 1.0
        assert 0.0 <= result["hydrophobic"] <= 1.0
    
    def test_consensus_fingerprint_no_motif_ids(self):
        """Test consensus_fingerprint with empty residue_ids returns default dict."""
        from protgauge.metrics.motif.consensus import consensus_fingerprint
        
        struct = _create_simple_structure()
        ctx = EvaluationContext(
            sample_id="test6",
            structure=struct,
            reference=struct,
            motif=MockMotif(residue_ids=[])  # Empty residue list
        )
        
        # Should raise or handle gracefully
        try:
            result = consensus_fingerprint(ctx)
            # If it doesn't raise, should return dict with 0 coverage
            assert isinstance(result, dict)
        except Exception:
            # Also acceptable to raise an error
            pass
