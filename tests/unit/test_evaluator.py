"""Unit tests for the evaluator."""

from __future__ import annotations

import pytest

from protgauge.core import EvaluationContext, Evaluator, MetricRegistry, MetricResult


def test_evaluator_resolve_metric_names():
    registry = MetricRegistry()
    registry.discover()
    evaluator = Evaluator(registry)

    # Wildcard expansion
    names = evaluator.resolve_metric_names(["sequence.*"])
    assert len(names) > 0
    assert all(n.startswith("sequence.") for n in names)


def test_evaluator_evaluate_single():
    pytest.importorskip("Bio")
    registry = MetricRegistry()
    registry.discover()
    evaluator = Evaluator(registry)

    ctx = EvaluationContext(sample_id="test", sequence="MAKTVL")
    results = evaluator.evaluate(ctx, ["sequence.length", "sequence.molecular_weight"])

    assert len(results) == 2
    assert all(isinstance(r, MetricResult) for r in results)
    assert results[0].metric_name == "sequence.length"
    assert results[0].value == 6.0
    assert results[0].status == "ok"


def test_evaluator_missing_input():
    registry = MetricRegistry()
    registry.discover()
    evaluator = Evaluator(registry)

    ctx = EvaluationContext(sample_id="test", sequence="MAKTVL")
    # Request a structure metric but no structure provided
    results = evaluator.evaluate(ctx, ["structure.backbone_rmsd"])

    assert len(results) == 1
    assert results[0].status == "missing_input"


def test_evaluator_batch():
    pytest.importorskip("Bio")
    registry = MetricRegistry()
    registry.discover()
    evaluator = Evaluator(registry)

    contexts = [
        EvaluationContext(sample_id="s1", sequence="MAKTVL"),
        EvaluationContext(sample_id="s2", sequence="AAAA"),
    ]
    results = evaluator.evaluate_batch(contexts, ["sequence.length"])
    assert len(results) == 2
    assert results[0].sample_id == "s1"
    assert results[1].sample_id == "s2"
