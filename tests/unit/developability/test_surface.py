"""Unit tests for SASA composition and static SAP (D04)."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext


def _ctx_from_pdb(tmp_path, pdb_text: str) -> EvaluationContext:
    pytest.importorskip("Bio")
    from protgauge.io.pdb import read_pdb

    p = tmp_path / "surf.pdb"
    p.write_text(pdb_text)
    structure = read_pdb(p)
    return EvaluationContext(sample_id="test", structure=structure)


def test_sasa_total_positive(tmp_path, surface_pdb_text):
    from protgauge.metrics.developability.surface import sasa_total

    ctx = _ctx_from_pdb(tmp_path, surface_pdb_text)
    result = sasa_total(ctx)
    assert result > 0.0


def test_sasa_components_sum_consistency(tmp_path, surface_pdb_text):
    """nonpolar + polar + charged should not exceed total (Gly/Pro excluded
    from all three bins; LEU is nonpolar, ASP is charged, SER is polar."""
    from protgauge.metrics.developability.surface import (
        sasa_charged,
        sasa_nonpolar,
        sasa_polar,
        sasa_total,
    )

    ctx = _ctx_from_pdb(tmp_path, surface_pdb_text)
    total = sasa_total(ctx)
    nonpolar = sasa_nonpolar(ctx)
    polar = sasa_polar(ctx)
    charged = sasa_charged(ctx)
    # LEU -> nonpolar, ASP -> charged, SER -> polar: all three residues are
    # covered by exactly one bin, so the sum should equal total (within fp
    # tolerance), since there's no residue left uncategorized in this fixture.
    assert nonpolar + polar + charged == pytest.approx(total, rel=1e-6)
    assert nonpolar > 0 and polar > 0 and charged > 0


def test_sasa_nonpolar_fraction_in_range(tmp_path, surface_pdb_text):
    from protgauge.metrics.developability.surface import sasa_nonpolar_fraction

    ctx = _ctx_from_pdb(tmp_path, surface_pdb_text)
    result = sasa_nonpolar_fraction(ctx)
    assert 0.0 <= result <= 1.0


def test_surface_hydrophobic_patch_count_nonnegative(tmp_path, surface_pdb_text):
    from protgauge.metrics.developability.surface import surface_hydrophobic_patch_count

    ctx = _ctx_from_pdb(tmp_path, surface_pdb_text)
    result = surface_hydrophobic_patch_count(ctx)
    assert result >= 0.0


def test_missing_structure_raises():
    from protgauge.core.exceptions import MissingInputError
    from protgauge.metrics.developability.surface import sasa_total

    ctx = EvaluationContext(sample_id="x")
    with pytest.raises(MissingInputError):
        sasa_total(ctx)
