"""
Unit tests for new interaction metrics.

Tests:
- ligand.cation_pi_count: Cation-π interactions
- ligand.halogen_bond_count: Halogen bonds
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


def test_cation_pi_count_requires_ligand_and_structure():
    """Test that cation_pi_count raises when inputs are missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.cation_pi_count")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, structure=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


def test_halogen_bond_count_requires_ligand_and_structure():
    """Test that halogen_bond_count raises when inputs are missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.halogen_bond_count")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, structure=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_cation_pi_count_returns_int():
    """Test that cation_pi_count returns a non-negative number."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    # Create aromatic ligand (benzene)
    mol = Chem.MolFromSmiles("c1ccccc1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create minimal structure
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.cation_pi_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_halogen_bond_count_returns_int():
    """Test that halogen_bond_count returns a non-negative number."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    # Create ligand with halogen (chlorobenzene)
    mol = Chem.MolFromSmiles("c1ccc(Cl)cc1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create minimal structure
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.halogen_bond_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0


def test_cation_pi_count_metric_spec():
    """Test that cation_pi_count metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.cation_pi_count")
    
    assert spec.name == "ligand.cation_pi_count"
    assert spec.category == "ligand"
    assert spec.unit == "count"
    assert spec.direction == "higher_better"
    assert "interaction" in spec.tags


def test_halogen_bond_count_metric_spec():
    """Test that halogen_bond_count metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.halogen_bond_count")
    
    assert spec.name == "ligand.halogen_bond_count"
    assert spec.category == "ligand"
    assert spec.unit == "count"
    assert spec.direction == "higher_better"
    assert "halogen" in spec.tags


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_cation_pi_count_with_cationic_ligand():
    """Test cation_pi_count with a cationic aromatic."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    # Create cationic aromatic (pyridinium)
    mol = Chem.MolFromSmiles("c1cc[nH+]cc1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.cation_pi_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_halogen_bond_count_with_multiple_halogens():
    """Test halogen_bond_count with ligand containing multiple halogens."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    # Create ligand with multiple halogens
    mol = Chem.MolFromSmiles("c1cc(F)c(Cl)c(Br)c1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.halogen_bond_count")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0
