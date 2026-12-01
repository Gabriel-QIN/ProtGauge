"""
Unit tests for contact and clash metrics.

Tests:
- ligand.contact_residue_count: Number of contacting residues
- ligand.clash_count: Number of steric clashes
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


def test_contact_residue_count_requires_ligand_and_structure():
    """Test that contact_residue_count raises when inputs are missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.contact_residue_count")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, structure=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


def test_clash_count_requires_ligand_and_structure():
    """Test that clash_count raises when inputs are missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.clash_count")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, structure=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_contact_residue_count_returns_int():
    """Test that contact_residue_count returns a number."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    # Create ligand
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create structure with nearby residues
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    
    # Add residues at different distances
    for res_id in range(3):
        residue = Residue.Residue((" ", res_id, " "), "ALA", "")
        
        # Add atoms at varying distances
        pos = np.array([1.0 + res_id * 2.0, 0.0, 0.0])
        atom = Atom.Atom("C", pos, 0.0, 1.0, " ", "C", 1, "C")
        residue.add(atom)
        chain.add(residue)
    
    model.add(chain)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.contact_residue_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_clash_count_returns_int():
    """Test that clash_count returns a non-negative number."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    # Create ligand
    mol = Chem.MolFromSmiles("C")  # Methane
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create structure
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    residue = Residue.Residue((" ", 1, " "), "ALA", "")
    
    # Add atom at some distance
    pos = np.array([3.0, 0.0, 0.0])
    atom = Atom.Atom("C", pos, 0.0, 1.0, " ", "C", 1, "C")
    residue.add(atom)
    
    chain.add(residue)
    model.add(chain)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.clash_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0


def test_contact_residue_count_metric_spec():
    """Test that contact_residue_count metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.contact_residue_count")
    
    assert spec.name == "ligand.contact_residue_count"
    assert spec.category == "ligand"
    assert spec.unit == "count"
    assert spec.direction == "higher_better"
    assert "contact" in spec.tags


def test_clash_count_metric_spec():
    """Test that clash_count metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.clash_count")
    
    assert spec.name == "ligand.clash_count"
    assert spec.category == "ligand"
    assert spec.unit == "count"
    assert spec.direction == "lower_better"
    assert "clash" in spec.tags


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_contact_residue_count_with_no_contacts():
    """Test contact_residue_count returns 0 when ligand is far from structure."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    # Create ligand
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create structure very far away
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    residue = Residue.Residue((" ", 1, " "), "ALA", "")
    
    # Add atom very far from ligand
    pos = np.array([100.0, 100.0, 100.0])
    atom = Atom.Atom("C", pos, 0.0, 1.0, " ", "C", 1, "C")
    residue.add(atom)
    
    chain.add(residue)
    model.add(chain)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.contact_residue_count")
    
    result = metric_fn(ctx)
    assert result == 0.0
