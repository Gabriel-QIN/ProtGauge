"""Unit tests for EvaluationContext."""
from __future__ import annotations

import numpy as np
import pytest

from protgauge.core.context import EvaluationContext


def test_context_has_sequence():
    ctx = EvaluationContext(sample_id="s1", sequence="MAKTVL")
    assert ctx.has("sequence")
    assert not ctx.has("structure")


def test_context_missing():
    ctx = EvaluationContext(sample_id="s1", sequence="MAKTVL")
    missing = ctx.missing("sequence", "structure", "confidence")
    # missing() returns the first missing field name, or None
    assert missing in ("structure", "confidence")  # one of them is missing
    assert ctx.missing("sequence") is None  # sequence is present


def test_context_cache():
    ctx = EvaluationContext(sample_id="s1")
    ctx.cache_set("my_key", 42.0)
    assert ctx.cache_get("my_key") == 42.0
    assert ctx.cache_get("missing_key") is None


def test_cache_get_or_compute():
    call_count = [0]

    def compute():
        call_count[0] += 1
        return np.array([1.0, 2.0])

    ctx = EvaluationContext(sample_id="s1")
    v1 = ctx.cache_get_or_compute("arr", compute)
    v2 = ctx.cache_get_or_compute("arr", compute)
    assert call_count[0] == 1   # only computed once
    np.testing.assert_array_equal(v1, v2)
