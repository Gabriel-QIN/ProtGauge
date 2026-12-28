"""Unit tests for sequence composition metrics."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext


def _ctx(seq: str) -> EvaluationContext:
    return EvaluationContext(sample_id="test", sequence=seq)


def test_sequence_length():
    from protgauge.metrics.sequence.composition import length

    result = length(_ctx("MAKTVL"))
    assert result == 6.0


def test_molecular_weight():
    pytest.importorskip("Bio")
    from protgauge.metrics.sequence.composition import molecular_weight

    result = molecular_weight(_ctx("MAKTVL"))
    assert 600 < result < 700, f"Expected ~672 Da, got {result}"


def test_isoelectric_point():
    pytest.importorskip("Bio")
    from protgauge.metrics.sequence.composition import isoelectric_point

    result = isoelectric_point(_ctx("MAKTVL"))
    assert 4.0 < result < 12.0


def test_gravy():
    pytest.importorskip("Bio")
    from protgauge.metrics.sequence.composition import gravy

    result = gravy(_ctx("MAKTVL"))
    assert isinstance(result, float)


def test_missing_sequence_raises():
    from protgauge.core.exceptions import MissingInputError
    from protgauge.metrics.sequence.composition import length

    # EvaluationContext with no sequence
    ctx = EvaluationContext(sample_id="x")
    with pytest.raises(MissingInputError):
        length(ctx)
