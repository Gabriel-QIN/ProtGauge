"""Regression tests for metric selection and metric discovery.

Covers three previously-observed defects:

1. ``motif.chi_deviation`` was registered in both
   ``protgauge.metrics.motif.chi_deviation`` and
   ``protgauge.metrics.motif.scaffolding``. The duplicate made the
   ``scaffolding`` module raise on import, so ``discover()`` skipped it and
   ``motif.motif_rmsd`` / ``motif.motif_lddt`` never reached the registry.
2. Passing a preset name to ``evaluate`` (e.g. ``metrics="protein_binder"``)
   was treated as an unknown token and silently produced no results.
3. Metric discovery must leave no module import warnings behind.
"""

from __future__ import annotations

import logging

import pytest

from protgauge import evaluate, load_metrics
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import get_registry
from protgauge.presets import list_presets, load_preset


@pytest.fixture(scope="module", autouse=True)
def _discovered():
    load_metrics()


class TestMetricDiscovery:
    """Every built-in metric module must import cleanly."""

    def test_no_module_import_warnings(self, caplog):
        with caplog.at_level(logging.WARNING, logger="protgauge.core.registry"):
            get_registry().discover()
        failures = [
            r.getMessage()
            for r in caplog.records
            if "Failed to import metric module" in r.getMessage()
        ]
        assert failures == [], f"metric modules failed to import: {failures}"

    def test_scaffolding_metrics_registered(self):
        """The scaffolding module's metrics survive discovery."""
        registry = get_registry()
        assert "motif.motif_rmsd" in registry
        assert "motif.motif_lddt" in registry

    def test_chi_deviation_registered_once(self):
        """chi_deviation resolves to the real implementation, not the old stub."""
        registry = get_registry()
        assert "motif.chi_deviation" in registry
        spec, fn = registry.get("motif.chi_deviation")
        # The surviving implementation lives in its own module and reports
        # sample scope; the removed stub used scope="motif".
        assert fn.__module__ == "protgauge.metrics.motif.chi_deviation"
        assert spec.scope == "sample"


class TestPresetSelection:
    """Preset names are valid metric selection tokens."""

    def test_preset_name_expands(self):
        ev = Evaluator()
        preset = load_preset("protein_binder")
        assert ev.resolve_metric_names("protein_binder") == list(preset.metrics)

    @pytest.mark.parametrize("name", list_presets())
    def test_every_preset_fully_resolves(self, name):
        """No preset references an unregistered metric."""
        ev = Evaluator()
        declared = load_preset(name).metrics
        assert ev.resolve_metric_names(name) == list(declared)

    def test_preset_mixed_with_other_tokens(self):
        ev = Evaluator()
        names = ev.resolve_metric_names(["monomer", "interface.bsa"])
        assert "interface.bsa" in names
        assert "sequence.length" in names

    def test_preset_token_dedups(self):
        ev = Evaluator()
        names = ev.resolve_metric_names(["monomer", "sequence.length"])
        assert names.count("sequence.length") == 1

    def test_evaluate_accepts_preset_name(self):
        results = evaluate(sequence="MAKTVLGSGS", metrics="monomer")
        assert len(results) == len(load_preset("monomer").metrics)
        assert any(r.status == "ok" for r in results)

    def test_unknown_token_still_warns(self, caplog):
        ev = Evaluator()
        with caplog.at_level(logging.WARNING, logger="protgauge.core.evaluator"):
            names = ev.resolve_metric_names("not_a_metric_or_preset")
        assert names == []
        assert any("Unknown metric selection token" in r.getMessage() for r in caplog.records)
