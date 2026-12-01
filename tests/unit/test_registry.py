"""Unit tests for the core registry."""
from __future__ import annotations

import pytest

from protgauge.core import MetricRegistry, MetricSpec, register_metric, EvaluationContext


def test_registry_singleton():
    from protgauge.core import get_registry
    r1 = get_registry()
    r2 = get_registry()
    assert r1 is r2


def test_register_and_retrieve():
    spec = MetricSpec(
        name="test.dummy_unit",
        category="test",
        description="A dummy metric for testing",
        version="0.0.1",
        unit="",
        direction="none",
        requires=(),
        scope="sample",
        source="test",
    )

    @register_metric(spec)
    def _dummy(ctx: EvaluationContext) -> float:
        return 1.0

    from protgauge.core import get_registry
    registry = get_registry()
    retrieved = registry.get_spec("test.dummy_unit")
    assert retrieved.name == "test.dummy_unit"
    assert retrieved.category == "test"


def test_metric_spec_validation():
    with pytest.raises(ValueError, match="name"):
        MetricSpec(
            name="",           # invalid: empty
            category="test",
            description="bad",
            version="1.0.0",
            unit="",
            direction="higher_better",
            requires=(),
            scope="sample",
            source="test",
        )


def test_metric_spec_direction_validation():
    with pytest.raises(ValueError, match="direction"):
        MetricSpec(
            name="test.bad_direction",
            category="test",
            description="bad direction",
            version="1.0.0",
            unit="",
            direction="sideways",   # invalid
            requires=(),
            scope="sample",
            source="test",
        )


def test_all_metrics_returns_dict():
    from protgauge.core import get_registry
    registry = get_registry()
    registry.discover()
    all_m = registry.list()
    assert isinstance(all_m, list)
    assert len(all_m) > 0


def test_discover_finds_builtins():
    from protgauge.core import get_registry
    registry = get_registry()
    registry.discover()
    names = {s.name for s in registry.list()}
    # At minimum these should be present after discovery
    assert "sequence.length" in names or any("sequence" in n for n in names)
