"""Verify developability presets resolve to real, registered metrics."""

from __future__ import annotations

import pytest

from protgauge.core.registry import get_registry

# Importing the developability metric modules registers them.
from protgauge.metrics.developability import (  # noqa: F401
    disulfide,
    liabilities,
    physicochemical,
    surface,
)
from protgauge.presets import list_presets, load_preset


@pytest.mark.parametrize(
    "preset_name",
    [
        "developability_sequence",
        "developability_structure",
        "developability_basic",
        "developability_full",
    ],
)
def test_developability_preset_metrics_are_registered(preset_name):
    registry = get_registry()
    preset = load_preset(preset_name)
    assert len(preset.metrics) > 0
    for metric_name in preset.metrics:
        assert registry.get(metric_name) is not None, f"{metric_name} not registered"


def test_developability_presets_listed():
    names = list_presets()
    for expected in (
        "developability_sequence",
        "developability_structure",
        "developability_basic",
        "developability_full",
    ):
        assert expected in names


def test_developability_basic_is_union_of_sequence_and_structure():
    basic = set(load_preset("developability_basic").metrics)
    seq = set(load_preset("developability_sequence").metrics)
    struct = set(load_preset("developability_structure").metrics)
    assert basic == seq | struct
