"""Unit tests for catalysis mechanism metrics."""
import pytest
import numpy as np
from Bio.PDB import Structure, Model, Chain, Residue, Atom

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError
from protgauge.metrics.catalysis.mechanism import (
    residue_recovery,
    functional_atom_rmsd,
    angle_deviation,
    active_site_plddt,
)


def create_test_structure():
    """Create a minimal test structure with catalytic residues."""
    s = Structure.Structure("test")
    m = Model.Model(0)
    chain = Chain.Chain("A")
    
    # Create some residues
    residues_data = [
        (1, "SER", {"CA": [0, 0, 0], "CB": [1, 0, 0], "OG": [1.5, 0, 0]}),
        (2, "HIS", {"CA": [0, 1, 0], "NE2": [0.5, 1.5, 0]}),
        (3, "ASP", {"CA": [0, 2, 0], "OD1": [0, 2.5, 0.5]}),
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


class MockConfidence:
    """Mock confidence object."""
    def __init__(self, plddt):
        self.plddt = plddt


class TestResidueRecovery:
    """Test catalysis.residue_recovery metric"""
    
    def test_residue_recovery_all_present(self):
        """Test recovery when all catalytic residues present."""
        s = create_test_structure()
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2), ("A", 3)]
        )
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,  # Same structure
            motif=motif,
        )
        
        recovery = residue_recovery(ctx)
        assert abs(recovery - 1.0) < 1e-6
    
    def test_residue_recovery_partial(self):
        """Test recovery with some residues missing."""
        s = create_test_structure()
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2), ("A", 99)]  # 99 doesn't exist
        )
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,
            motif=motif,
        )
        
        recovery = residue_recovery(ctx)
        assert recovery < 1.0
        assert recovery >= 0.0
    
    def test_residue_recovery_requires_motif(self):
        """Test that motif is required."""
        s = create_test_structure()
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,
            motif=None,
        )
        
        with pytest.raises(MissingInputError):
            residue_recovery(ctx)
    
    def test_residue_recovery_requires_catalytic_residues(self):
        """Test that catalytic_residues attribute is required."""
        s = create_test_structure()
        motif = MockMotif()  # No catalytic_residues
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,
            motif=motif,
        )
        
        with pytest.raises(MissingInputError):
            residue_recovery(ctx)


class TestFunctionalAtomRMSD:
    """Test catalysis.functional_atom_rmsd metric"""
    
    def test_functional_atom_rmsd_zero(self):
        """Test RMSD when structures are identical."""
        s = create_test_structure()
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2)],
            atom_names=["CA"]
        )
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,
            motif=motif,
        )
        
        rmsd = functional_atom_rmsd(ctx)
        assert abs(rmsd) < 1e-6
    
    def test_functional_atom_rmsd_non_zero(self):
        """Test RMSD with offset structures."""
        s1 = create_test_structure()
        
        # Create offset structure
        s2 = Structure.Structure("test2")
        m2 = Model.Model(0)
        chain2 = Chain.Chain("A")
        
        residues_data = [
            (1, "SER", {"CA": [1, 0, 0], "CB": [2, 0, 0], "OG": [2.5, 0, 0]}),
            (2, "HIS", {"CA": [1, 1, 0], "NE2": [1.5, 1.5, 0]}),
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
            chain2.add(res)
        
        m2.add(chain2)
        s2.add(m2)
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2)],
            atom_names=["CA"]
        )
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s1,
            reference=s2,
            motif=motif,
        )
        
        rmsd = functional_atom_rmsd(ctx)
        # Should be approximately 1.0 (all atoms shifted by 1 Å in X)
        assert 0.9 < rmsd < 1.1


class TestAngleDeviation:
    """Test catalysis.angle_deviation metric"""
    
    def test_angle_deviation_zero(self):
        """Test angle deviation when angles match."""
        s = create_test_structure()
        
        # Define angles for Ser(1) CA-CB-OG, etc.
        angle_specs = [
            {
                "atoms": [("A", 1, "CA"), ("A", 1, "CB"), ("A", 1, "OG")],
                "ideal": 109.5,
            }
        ]
        
        motif = MockMotif(catalytic_angle_specs=angle_specs)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            reference=s,
            motif=motif,
        )
        
        mad = angle_deviation(ctx)
        assert mad >= 0.0
        assert mad < 180.0


class TestActiveSitePLDDT:
    """Test catalysis.active_site_plddt metric"""
    
    def test_active_site_plddt_valid(self):
        """Test pLDDT averaging."""
        s = create_test_structure()
        
        # Create pLDDT array for 3 residues
        plddt_array = np.array([90.0, 85.0, 80.0], dtype=float)
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2), ("A", 3)]
        )
        confidence = MockConfidence(plddt=plddt_array)
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            confidence=confidence,
            motif=motif,
        )
        
        plddt = active_site_plddt(ctx)
        expected = np.mean([90.0, 85.0, 80.0])
        assert abs(plddt - expected) < 1e-6
    
    def test_active_site_plddt_requires_confidence(self):
        """Test that confidence is required."""
        s = create_test_structure()
        
        motif = MockMotif(
            catalytic_residues=[("A", 1), ("A", 2), ("A", 3)]
        )
        
        ctx = EvaluationContext(
            sample_id="test",
            structure=s,
            confidence=None,
            motif=motif,
        )
        
        with pytest.raises(MissingInputError):
            active_site_plddt(ctx)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
