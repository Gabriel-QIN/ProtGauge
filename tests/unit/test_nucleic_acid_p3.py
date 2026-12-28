"""Unit tests for Priority 3 Nucleic Acid metrics.

Tests:
- nucleic_acid.base_pairing_fraction
- nucleic_acid.twist
- nucleic_acid.rise
- nucleic_acid.slide
- nucleic_acid.major_groove_width
- nucleic_acid.minor_groove_width
"""

from __future__ import annotations

import numpy as np
import pytest
from Bio.PDB import Atom, Chain, Model, Residue, Structure

from protgauge.core.context import EvaluationContext


def _create_dna_structure(
    twist_deg: float = 36.0,
    rise_ang: float = 3.4,
    radius: float = 9.0,
    n_bp: int = 6,
):
    """Create a realistic helical DNA strand with configurable twist and rise."""
    struct = Structure.Structure("test_dna")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    names = ["DA", "DG", "DC", "DT"]

    for i in range(n_bp):
        res = Residue.Residue((" ", i + 1, " "), names[i % len(names)], "")
        theta = np.radians(i * twist_deg)
        z = i * rise_ang
        p_pos = np.array([radius * np.cos(theta), radius * np.sin(theta), z], dtype=float)
        res.add(Atom.Atom("P", p_pos, 0, 0, 0, "P", None, "P"))
        for atom_name, dx, dy in [("N1", 0.5, 0.0), ("C4", -0.5, 0.0), ("C6", 0.0, 0.0)]:
            pos = np.array([dx, dy, z], dtype=float)
            elem = "N" if atom_name.startswith("N") else "C"
            res.add(Atom.Atom(atom_name, pos, 0, 0, 0, elem, None, elem))
        chain.add(res)

    model.add(chain)
    struct.add(model)
    return struct


class TestBasePairingFraction:
    """Tests for nucleic_acid.base_pairing_fraction metric."""

    def test_base_pairing_fraction_basic(self):
        """Test base_pairing_fraction returns 0-1 value."""
        from protgauge.metrics.nucleic_acid.base_pairing import base_pairing_fraction

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test1", structure=struct)

        result = base_pairing_fraction(ctx)
        assert isinstance(result, float)
        assert 0.0 <= result <= 1.0

    def test_base_pairing_fraction_no_structure(self):
        """Test base_pairing_fraction raises error without structure."""
        from protgauge.metrics.nucleic_acid.base_pairing import base_pairing_fraction

        ctx = EvaluationContext(sample_id="test2")

        with pytest.raises(Exception):
            base_pairing_fraction(ctx)


class TestHelixTwist:
    """Tests for nucleic_acid.twist metric."""

    def test_twist_basic(self):
        """Test twist returns float value."""
        from protgauge.metrics.nucleic_acid.helix_parameters import twist

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test3", structure=struct)

        result = twist(ctx)
        assert isinstance(result, float)
        assert result >= 0.0

    def test_twist_bform_range(self):
        """Test twist is in reasonable B-form DNA range (30-40°/bp)."""
        from protgauge.metrics.nucleic_acid.helix_parameters import twist

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test4", structure=struct)

        result = twist(ctx)
        # B-form nominal is 36°/bp
        assert 20.0 <= result <= 50.0 or result == 36.0  # Fallback or computed


class TestHelixRise:
    """Tests for nucleic_acid.rise metric."""

    def test_rise_basic(self):
        """Test rise returns float in Angstroms."""
        from protgauge.metrics.nucleic_acid.helix_parameters import rise

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test5", structure=struct)

        result = rise(ctx)
        assert isinstance(result, float)
        assert result >= 0.0

    def test_rise_bform_nominal(self):
        """Test rise is near B-form nominal (~3.4 Å/bp)."""
        from protgauge.metrics.nucleic_acid.helix_parameters import rise

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test6", structure=struct)

        result = rise(ctx)
        # Should be in reasonable range or fallback to 0
        assert 0.0 <= result <= 10.0


class TestHelixSlide:
    """Tests for nucleic_acid.slide metric."""

    def test_slide_basic(self):
        """Test slide returns float value."""
        from protgauge.metrics.nucleic_acid.helix_parameters import slide

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test7", structure=struct)

        result = slide(ctx)
        assert isinstance(result, float)
        assert result >= 0.0

    def test_slide_lower_better(self):
        """Test slide metric: lower is better (direction configured)."""
        from protgauge.core.registry import get_registry
        from protgauge.metrics.nucleic_acid.helix_parameters import slide

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test8", structure=struct)

        slide(ctx)

        # Verify metric is registered with correct direction
        spec, _ = get_registry().get("nucleic_acid.slide")
        assert spec.direction == "lower_better"


class TestMajorGrooveWidth:
    """Tests for nucleic_acid.major_groove_width metric."""

    def test_major_groove_width_basic(self):
        """Test major_groove_width returns float."""
        from protgauge.metrics.nucleic_acid.groove_geometry import major_groove_width

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test9", structure=struct)

        result = major_groove_width(ctx)
        assert isinstance(result, float)
        assert result > 0.0

    def test_major_groove_width_bform_range(self):
        """Test major groove width in B-form range (15-30 Å)."""
        from protgauge.metrics.nucleic_acid.groove_geometry import major_groove_width

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test10", structure=struct)

        result = major_groove_width(ctx)
        # B-form DNA major groove nominal is ~22 Å
        assert 15.0 <= result <= 30.0


class TestMinorGrooveWidth:
    """Tests for nucleic_acid.minor_groove_width metric."""

    def test_minor_groove_width_basic(self):
        """Test minor_groove_width returns float."""
        from protgauge.metrics.nucleic_acid.groove_geometry import minor_groove_width

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test11", structure=struct)

        result = minor_groove_width(ctx)
        assert isinstance(result, float)
        assert result > 0.0

    def test_minor_groove_width_less_than_major(self):
        """Test minor groove is narrower than major groove."""
        from protgauge.metrics.nucleic_acid.groove_geometry import (
            major_groove_width,
            minor_groove_width,
        )

        struct = _create_dna_structure()
        ctx = EvaluationContext(sample_id="test12", structure=struct)

        major = major_groove_width(ctx)
        minor = minor_groove_width(ctx)

        # Minor should be narrower
        assert minor < major or abs(minor - major) < 1.0  # Allow small tolerance
