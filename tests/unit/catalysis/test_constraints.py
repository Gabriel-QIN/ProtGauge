"""Unit tests for catalytic constraint metrics."""
import pytest
import numpy as np
from Bio.PDB import Structure, Model, Chain, Residue, Atom

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError
from protgauge.metrics.catalysis.constraints import (
    constraint_satisfaction,
    mechanism_coverage,
)


def create_test_structure():
    """Create a minimal test structure."""
    s = Structure.Structure("test")
    m = Model.Model(0)
    chain = Chain.Chain("A")
    
    residues_data = [
        (1, "SER", {"CA": [0, 0, 0], "CB": [1, 0, 0]}),
        (2, "HIS", {"CA": [2, 0, 0], "NE2": [3, 0, 0]}),
        (3, "ASP", {"CA": [4, 0, 0], "OD1": [5, 0, 0]}),
    ]
    
    for resid, resname, atoms_coords in residues_data:
        res = Residue.Residue((" ", resid, " "), resname, " ")
        for atom_name, coords in atoms_coords.items():
            atom = Atom.Atom(
                atom_name,
                np.array(coords, dtype=float),
                0.0, 1.0, " ", atom_name, 1, atom_name[0]
            )
            res.add(atom)
        chain.add(res)
    
    m.add(chain)
    s.add(m)
    return s


class MockMotif:
    """Mock MotifSpec for testing."""
    def __init__(self, **kwargs):
        for key, value in kwargs.items():
            setattr(self, key, value)


class TestConstraintSatisfaction:
    """Test catalysis.constraint_satisfaction metric"""
    
    def test_constraint_satisfaction_all_satisfied(self):
        """Test when all constraints are satisfied."""
        s = create_test_structure()
        
        # Distance constraint: SER CA to HIS CA is 2.0 Å
        constraints = [
            {
                "type": "distance",
                "atoms": [("A", 1, "CA"), ("A", 2, "CA")],
                "min": 1.5,
                "max": 2.5,
            }
        ]
        
        motif = MockMotif(constraints=constraints)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        satisfaction = constraint_satisfaction(ctx)
        assert satisfaction > 0.5  # At least some should pass
    
    def test_constraint_satisfaction_all_violated(self):
        """Test when all constraints are violated."""
        s = create_test_structure()
        
        # Distance constraint: requires CA-CA distance < 0.1 Å (impossible)
        constraints = [
            {
                "type": "distance",
                "atoms": [("A", 1, "CA"), ("A", 2, "CA")],
                "min": 0.0,
                "max": 0.1,
            }
        ]
        
        motif = MockMotif(constraints=constraints)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        satisfaction = constraint_satisfaction(ctx)
        assert satisfaction == 0.0
    
    def test_constraint_satisfaction_requires_motif(self):
        """Test that motif is required."""
        s = create_test_structure()
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=None,
        )
        
        with pytest.raises(MissingInputError):
            constraint_satisfaction(ctx)
    
    def test_constraint_satisfaction_requires_constraints(self):
        """Test that constraints attribute is required."""
        s = create_test_structure()
        motif = MockMotif()  # No constraints
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        with pytest.raises(MissingInputError):
            constraint_satisfaction(ctx)


class TestMechanismCoverage:
    """Test catalysis.mechanism_coverage metric"""
    
    def test_mechanism_coverage_all_present(self):
        """Test when all mechanism steps are present."""
        s = create_test_structure()
        
        mechanism_steps = [
            {"name": "step1", "residues": [("A", 1), ("A", 2)]},
            {"name": "step2", "residues": [("A", 2), ("A", 3)]},
        ]
        
        motif = MockMotif(mechanism_steps=mechanism_steps)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        coverage = mechanism_coverage(ctx)
        assert abs(coverage - 1.0) < 1e-6
    
    def test_mechanism_coverage_partial(self):
        """Test when some steps are missing."""
        s = create_test_structure()
        
        mechanism_steps = [
            {"name": "step1", "residues": [("A", 1), ("A", 2)]},
            {"name": "step2", "residues": [("A", 99)]},  # Doesn't exist
        ]
        
        motif = MockMotif(mechanism_steps=mechanism_steps)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        coverage = mechanism_coverage(ctx)
        assert 0.0 < coverage < 1.0
        assert abs(coverage - 0.5) < 1e-6
    
    def test_mechanism_coverage_none_present(self):
        """Test when no steps are present."""
        s = create_test_structure()
        
        mechanism_steps = [
            {"name": "step1", "residues": [("A", 99)]},
            {"name": "step2", "residues": [("A", 100)]},
        ]
        
        motif = MockMotif(mechanism_steps=mechanism_steps)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        coverage = mechanism_coverage(ctx)
        assert coverage == 0.0
    
    def test_mechanism_coverage_requires_motif(self):
        """Test that motif is required."""
        s = create_test_structure()
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=None,
        )
        
        with pytest.raises(MissingInputError):
            mechanism_coverage(ctx)
    
    def test_mechanism_coverage_requires_steps(self):
        """Test that mechanism_steps attribute is required."""
        s = create_test_structure()
        motif = MockMotif()  # No mechanism_steps
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            motif=motif,
        )
        
        with pytest.raises(MissingInputError):
            mechanism_coverage(ctx)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
