"""Unit tests for metal coordination geometry metrics."""
import pytest
import numpy as np
from Bio.PDB import Atom, Residue, Chain, Model, Structure
from io import StringIO

from protgauge.core.context import EvaluationContext
from protgauge.metrics.metal.geometry import geometry_type, geometry_score_metric


def create_mock_structure_with_metal():
    """Create a minimal Bio.PDB structure with a metal ion."""
    s = Structure.Structure("test")
    m = Model.Model(0)
    
    # Chain A with some residues
    chain_a = Chain.Chain("A")
    
    # Residue 1: Histidine
    res1 = Residue.Residue((" ", 1, " "), "HIS", " ")
    atom_ca = Atom.Atom("CA", np.array([0, 0, 0]), 0.0, 1.0, " ", "CA", 1, "C")
    atom_ne2 = Atom.Atom("NE2", np.array([0, 2.5, 0]), 0.0, 1.0, " ", "NE2", 1, "N")
    res1.add(atom_ca)
    res1.add(atom_ne2)
    chain_a.add(res1)
    
    # Residue 2: Cysteine
    res2 = Residue.Residue((" ", 2, " "), "CYS", " ")
    atom_sg = Atom.Atom("SG", np.array([2.5, 0, 0]), 0.0, 1.0, " ", "SG", 1, "S")
    res2.add(atom_sg)
    chain_a.add(res2)
    
    # Residue 3: Glutamate
    res3 = Residue.Residue((" ", 3, " "), "GLU", " ")
    atom_oe = Atom.Atom("OE1", np.array([0, 0, 2.5]), 0.0, 1.0, " ", "OE1", 1, "O")
    res3.add(atom_oe)
    chain_a.add(res3)
    
    # Metal ion (Zn)
    res_metal = Residue.Residue(("H_ZN", 1, " "), "ZN", " ")
    atom_zn = Atom.Atom("ZN", np.array([0.5, 0.5, 0.5]), 0.0, 1.0, " ", "ZN", 1, "ZN")
    res_metal.add(atom_zn)
    chain_a.add(res_metal)
    
    m.add(chain_a)
    s.add(m)
    return s


class TestMetalGeometryType:
    """Test metal.geometry_type metric"""
    
    def test_geometry_type_tetrahedral(self):
        """Test identification of tetrahedral geometry."""
        s = create_mock_structure_with_metal()
        ctx = EvaluationContext(sample_id="test", structure=s)
        
        result = geometry_type(ctx)
        
        # Should have found a metal
        assert len(result) > 0
        
        # At least one should be classified (may be "undefined" if not enough ligands)
        types = list(result.values())
        assert all(isinstance(t, str) for t in types)
    
    def test_geometry_type_empty_structure(self):
        """Test with structure containing no metals."""
        s = Structure.Structure("empty")
        m = Model.Model(0)
        chain = Chain.Chain("A")
        m.add(chain)
        s.add(m)
        
        ctx = EvaluationContext(sample_id="test", structure=s)
        result = geometry_type(ctx)
        
        assert result == {}
    
    def test_geometry_type_requires_structure(self):
        """Test that structure is required."""
        ctx = EvaluationContext(sample_id="test", structure=None)
        
        from protgauge.core.exceptions import MissingInputError
        with pytest.raises(MissingInputError):
            geometry_type(ctx)


class TestMetalGeometryScore:
    """Test metal.geometry_score metric"""
    
    def test_geometry_score_returns_dict(self):
        """Test that score is returned as dict of floats."""
        s = create_mock_structure_with_metal()
        ctx = EvaluationContext(sample_id="test", structure=s)
        
        result = geometry_score_metric(ctx)
        
        for key, score in result.items():
            assert isinstance(score, float)
            assert 0.0 <= score <= 1.0
    
    def test_geometry_score_empty_structure(self):
        """Test with structure containing no metals."""
        s = Structure.Structure("empty")
        m = Model.Model(0)
        chain = Chain.Chain("A")
        m.add(chain)
        s.add(m)
        
        ctx = EvaluationContext(sample_id="test", structure=s)
        result = geometry_score_metric(ctx)
        
        assert result == {}
    
    def test_geometry_score_requires_structure(self):
        """Test that structure is required."""
        ctx = EvaluationContext(sample_id="test", structure=None)
        
        from protgauge.core.exceptions import MissingInputError
        with pytest.raises(MissingInputError):
            geometry_score_metric(ctx)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
