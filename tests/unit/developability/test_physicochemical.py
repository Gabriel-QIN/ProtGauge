"""Unit tests for developability physicochemical descriptors (D03)."""

from __future__ import annotations

import math

import pytest

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError


def _ctx(seq: str) -> EvaluationContext:
    return EvaluationContext(sample_id="test", sequence=seq)


def test_net_charge_ph_matches_biopython():
    pytest.importorskip("Bio")
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    from protgauge.metrics.developability.physicochemical import net_charge_ph

    seq = "DEKRH"
    expected = ProteinAnalysis(seq).charge_at_pH(7.0)
    result = net_charge_ph(_ctx(seq), pH=7.0)
    assert result == pytest.approx(expected, abs=1e-6)


def test_net_charge_ph_configurable():
    pytest.importorskip("Bio")
    from protgauge.metrics.developability.physicochemical import net_charge_ph

    seq = "DEKRH"
    low_ph = net_charge_ph(_ctx(seq), pH=2.0)
    high_ph = net_charge_ph(_ctx(seq), pH=12.0)
    # At very low pH, acidic/basic residues are more positively charged
    # than at very high pH.
    assert low_ph > high_ph


def test_hydrophobic_fraction_all_hydrophobic():
    from protgauge.metrics.developability.physicochemical import hydrophobic_fraction

    # A, I, L, V are all on the hydrophobic set
    result = hydrophobic_fraction(_ctx("AILV"))
    assert result == pytest.approx(1.0)


def test_hydrophobic_fraction_none_hydrophobic():
    from protgauge.metrics.developability.physicochemical import hydrophobic_fraction

    # D, E, K, R are not in the hydrophobic (KD > 0) set
    result = hydrophobic_fraction(_ctx("DEKR"))
    assert result == pytest.approx(0.0)


def test_cysteine_fraction():
    from protgauge.metrics.developability.physicochemical import cysteine_fraction

    result = cysteine_fraction(_ctx("CCAA"))
    assert result == pytest.approx(0.5)


def test_amino_acid_composition():
    from protgauge.metrics.developability.physicochemical import amino_acid_composition

    result = amino_acid_composition(_ctx("AAAC"), residue="A")
    assert result == pytest.approx(0.75)


def test_amino_acid_composition_invalid_residue():
    from protgauge.metrics.developability.physicochemical import amino_acid_composition

    with pytest.raises(ValueError):
        amino_acid_composition(_ctx("AAAA"), residue="Z")


def test_sequence_entropy_uniform_is_max():
    from protgauge.metrics.developability.physicochemical import sequence_entropy

    # 20 distinct residues, each once -> maximum entropy = log2(20)
    seq = "ACDEFGHIKLMNPQRSTVWY"
    result = sequence_entropy(_ctx(seq))
    assert result == pytest.approx(math.log2(20), abs=1e-9)


def test_sequence_entropy_homopolymer_is_zero():
    from protgauge.metrics.developability.physicochemical import sequence_entropy

    result = sequence_entropy(_ctx("AAAAAA"))
    assert result == pytest.approx(0.0, abs=1e-9)


def test_low_complexity_fraction_homopolymer_is_one():
    from protgauge.metrics.developability.physicochemical import low_complexity_fraction

    result = low_complexity_fraction(_ctx("A" * 20), window=12, entropy_threshold=2.0)
    assert result == pytest.approx(1.0)


def test_low_complexity_fraction_diverse_sequence_is_low():
    from protgauge.metrics.developability.physicochemical import low_complexity_fraction

    # Highly diverse 24-residue sequence (repeating the 20-letter alphabet)
    seq = ("ACDEFGHIKLMNPQRSTVWY" * 2)[:24]
    result = low_complexity_fraction(_ctx(seq), window=12, entropy_threshold=2.0)
    assert result == pytest.approx(0.0)


def test_missing_sequence_raises():
    from protgauge.metrics.developability.physicochemical import hydrophobic_fraction

    ctx = EvaluationContext(sample_id="x")
    with pytest.raises(MissingInputError):
        hydrophobic_fraction(ctx)
