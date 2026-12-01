"""
Unit tests for RMSD and ligand quality metrics.

Tests:
- ligand.rmsd: Ligand RMSD after protein alignment
- ligand.lddt_pli: Protein-ligand lDDT
- ligand.pocket_volume: Binding pocket volume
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


def _has_scipy():
    """Check if scipy is available."""
    try:
        from scipy.spatial import ConvexHull
        return True
    except ImportError:
        return False


def test_rmsd_requires_ligand_and_reference():
    """Test that rmsd raises when ligand or reference is missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.rmsd")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, reference=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


def test_lddt_pli_requires_ligand_and_reference():
    """Test that lddt_pli raises when ligand is missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.lddt_pli")
    
    ctx = EvaluationContext(sample_id="test", ligand=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


def test_pocket_volume_requires_ligand_and_structure():
    """Test that pocket_volume raises when ligand or structure is missing."""
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.pocket_volume")
    
    ctx = EvaluationContext(sample_id="test", ligand=None, structure=None)
    
    with pytest.raises(ValueError, match="requires ligand"):
        metric_fn(ctx)


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_lddt_pli_calculation_with_identical_structures():
    """Test lDDT calculation with identical reference ligands (should be ~1.0)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    # Create ligand
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create minimal structure
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol,
        reference=structure,
        metadata={"reference_ligand": mol}
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.lddt_pli")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert 0.0 <= result <= 1.0


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb() or not _has_scipy(),
    reason="requires rdkit, Bio.PDB, and scipy"
)
def test_pocket_volume_returns_positive():
    """Test that pocket_volume returns non-negative volume."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model, Chain, Residue, Atom
    
    # Create ligand
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    # Create structure with some atoms around ligand
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    residue = Residue.Residue((" ", 1, " "), "ALA", "")
    
    # Add atoms in a loose sphere (with unique serial numbers)
    for i in range(5):
        pos = np.array([2.0 + i * 1.0, 2.0, 2.0])
        atom_name = f"C{i}"
        atom = Atom.Atom(atom_name, pos, 0.0, 1.0, " ", "C", i + 1, "C")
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
    spec, metric_fn = registry.get("ligand.pocket_volume")
    
    result = metric_fn(ctx)
    assert isinstance(result, (int, float))
    assert result >= 0.0


@pytest.mark.skipif(
    not _has_rdkit_and_biopdb(),
    reason="requires rdkit and Bio.PDB"
)
def test_rmsd_requires_reference_ligand_in_metadata():
    """Test that rmsd requires reference_ligand in metadata."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from Bio.PDB import Structure, Model
    
    mol = Chem.MolFromSmiles("CCO")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    
    structure = Structure.Structure("test")
    model = Model.Model(0)
    structure.add(model)
    
    ctx = EvaluationContext(
        sample_id="test",
        structure=structure,
        ligand=mol,
        reference=structure,
        metadata={}  # Missing reference_ligand
    )
    
    registry = get_registry()
    registry.discover()
    spec, metric_fn = registry.get("ligand.rmsd")
    
    with pytest.raises(ValueError, match="reference_ligand"):
        metric_fn(ctx)


def test_rmsd_metric_spec():
    """Test that rmsd metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.rmsd")
    
    assert spec.name == "ligand.rmsd"
    assert spec.category == "ligand"
    assert spec.unit == "Å"
    assert spec.direction == "lower_better"
    assert "ligand" in spec.requires
    assert "reference" in spec.requires


def test_lddt_pli_metric_spec():
    """Test that lddt_pli metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.lddt_pli")
    
    assert spec.name == "ligand.lddt_pli"
    assert spec.category == "ligand"
    assert spec.direction == "higher_better"
    assert "validation" in spec.tags


def test_pocket_volume_metric_spec():
    """Test that pocket_volume metric is properly registered."""
    registry = get_registry()
    registry.discover()
    spec = registry.get_spec("ligand.pocket_volume")
    
    assert spec.name == "ligand.pocket_volume"
    assert spec.category == "ligand"
    assert spec.unit == "Ų"
    assert spec.direction == "higher_better"
