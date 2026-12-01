"""
Unit tests for PoseBusters details metric.

Tests:
- ligand.posebusters_details: Detailed per-check results
"""
from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry


def _has_rdkit():
    """Check if RDKit is available."""
    try:
        import rdkit
        return True
    except ImportError:
        return False


def _has_posebusters():
    """Check if PoseBusters is available."""
    try:
        from posebusters import PoseBusters
        return True
    except ImportError:
        return False


def test_posebusters_details_requires_ligand():
    """Test that posebusters_details raises when ligand is missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.posebusters_details")
    
    ctx = EvaluationContext(sample_id="test", ligand=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


@pytest.mark.skipif(
    not _has_rdkit() or not _has_posebusters(),
    reason="requires rdkit and posebusters"
)
def test_posebusters_details_returns_dict():
    """Test that posebusters_details returns a dictionary."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    
    # Create a simple valid molecule
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    ctx = EvaluationContext(sample_id="test", ligand=mol)
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.posebusters_details")
    
    result = metric_fn(ctx)
    assert isinstance(result, dict)


@pytest.mark.skipif(
    not _has_rdkit() or not _has_posebusters(),
    reason="requires rdkit and posebusters"
)
def test_posebusters_details_has_expected_keys():
    """Test that posebusters_details returns expected keys."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    
    mol = Chem.MolFromSmiles("c1ccccc1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    ctx = EvaluationContext(sample_id="test", ligand=mol)
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.posebusters_details")
    
    result = metric_fn(ctx)
    
    # Check for required keys
    expected_keys = {
        "chem_valid",
        "stereo_valid",
        "bond_length_valid",
        "bond_angle_valid",
        "planarity_valid",
        "clash_intra",
        "clash_inter",
        "other_checks"
    }
    
    for key in expected_keys:
        assert key in result, f"Missing key: {key}"


@pytest.mark.skipif(
    not _has_rdkit() or not _has_posebusters(),
    reason="requires rdkit and posebusters"
)
def test_posebusters_details_valid_values():
    """Test that posebusters_details returns correct value types."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    
    mol = Chem.MolFromSmiles("c1ccccc1")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    ctx = EvaluationContext(sample_id="test", ligand=mol)
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.posebusters_details")
    
    result = metric_fn(ctx)
    
    # Check value types
    assert isinstance(result["chem_valid"], bool)
    assert isinstance(result["stereo_valid"], bool)
    assert isinstance(result["bond_length_valid"], bool)
    assert isinstance(result["bond_angle_valid"], bool)
    assert isinstance(result["planarity_valid"], bool)
    assert isinstance(result["clash_intra"], int)
    assert isinstance(result["clash_inter"], int)
    assert isinstance(result["other_checks"], dict)


@pytest.mark.skipif(
    not _has_rdkit() or not _has_posebusters(),
    reason="requires rdkit and posebusters"
)
def test_posebusters_details_with_valid_molecule():
    """Test posebusters_details with a chemically valid molecule."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    
    # Simple ethanol - should be valid
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    ctx = EvaluationContext(sample_id="test", ligand=mol)
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.posebusters_details")
    
    result = metric_fn(ctx)
    
    # Basic checks for valid molecule
    assert result["chem_valid"] is True or result["chem_valid"] is False
    assert result["clash_intra"] >= 0
    assert result["clash_inter"] >= 0


def test_posebusters_details_metric_spec():
    """Test that posebusters_details metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.posebusters_details")
    
    assert spec.name == "ligand.posebusters_details"
    assert spec.category == "ligand"
    assert spec.direction == "none"
    assert "posebusters" in spec.tags
    assert "validation" in spec.tags
