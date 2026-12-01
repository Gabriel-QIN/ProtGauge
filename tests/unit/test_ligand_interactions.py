"""
Unit tests for ligand-protein interaction metrics.

Tests the ProLIF-inspired interaction detection functions.
"""
from __future__ import annotations

import pytest
import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry


def _has_rdkit_and_biopdb():
    """Check if RDKit and Bio.PDB are available."""
    try:
        import rdkit
        from Bio import PDB
        return True
    except ImportError:
        return False


def test_hbond_count_requires_ligand():
    """Test that hbond_count raises when ligand is missing."""
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.hbond_count")
    
    ctx = EvaluationContext(sample_id="test", structure=None, ligand=None)
    
    with pytest.raises(ValueError, match="ligand"):
        metric_fn(ctx)


def test_hydrophobic_contacts_requires_ligand():
    """Test that hydrophobic_contacts raises when ligand is missing."""
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.hydrophobic_contacts")
    
    ctx = EvaluationContext(sample_id="test", structure=None, ligand=None)
    
    with pytest.raises(ValueError, match="ligand"):
        metric_fn(ctx)


def test_pi_stacking_requires_ligand():
    """Test that pi_stacking raises when ligand is missing."""
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.pi_stacking")
    
    ctx = EvaluationContext(sample_id="test", structure=None, ligand=None)
    
    with pytest.raises(ValueError, match="ligand"):
        metric_fn(ctx)


def test_ionic_interactions_requires_ligand():
    """Test that ionic_interactions raises when ligand is missing."""
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.ionic_interactions")
    
    ctx = EvaluationContext(sample_id="test", structure=None, ligand=None)
    
    with pytest.raises(ValueError, match="ligand"):
        metric_fn(ctx)


def test_interaction_fingerprint_requires_ligand():
    """Test that interaction_fingerprint raises when ligand is missing."""
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.interaction_fingerprint")
    
    ctx = EvaluationContext(sample_id="test", structure=None, ligand=None)
    
    with pytest.raises(ValueError, match="ligand"):
        metric_fn(ctx)


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_hbond_detection_with_simple_ligand():
    """Test H-bond detection with a simple molecule."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    # Create simple ligand with H-bond donor (alcohol)
    mol = Chem.MolFromSmiles("CCO")  # ethanol
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create minimal protein structure with H-bond acceptor
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    residue = Residue.Residue((" ", 1, " "), "SER", "")
    
    # Add oxygen atom near ligand
    atom = Atom.Atom("O", np.array([2.0, 2.0, 2.0]), 0.0, 1.0, " ", "O", 1, "O")
    residue.add(atom)
    chain.add(residue)
    model.add(chain)
    structure.add(model)
    
    ctx = EvaluationContext(sample_id="test", structure=structure, ligand=mol)
    
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.hbond_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_interaction_fingerprint_returns_list():
    """Test that interaction fingerprint returns a list."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    mol = Chem.MolFromSmiles("c1ccccc1")  # benzene
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(sample_id="test", structure=structure, ligand=mol)
    
    registry = get_registry()
    spec, metric_fn = registry.get("ligand.interaction_fingerprint")
    
    result = metric_fn(ctx)
    assert isinstance(result, list)
    # Should return [hbond, hydrophobic, pi_stacking, ionic]
    assert len(result) == 4
    assert all(isinstance(x, float) for x in result)
