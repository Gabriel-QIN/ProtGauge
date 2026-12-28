"""
Evaluator – resolves metrics for a context and computes them safely.

Contract
--------
For each requested metric:

1. Check every field in ``spec.requires`` against the context
   (``context.has(...)``).  Missing → ``missing_input`` result.
2. Invoke the metric function with keyword overrides.
3. Catch any exception → ``compute_error`` result.  Never raise out of
   the loop; one failing metric must not abort a batch.
4. Record wall-clock runtime.

Special cases
-------------
- Functions returning a list/dict of per-entity values emit one
  ``MetricResult`` per entity (scope=atom/residue/chain/…).
- A function may return a ``MetricResult`` directly, which is passed
  through unchanged (used by metrics with custom NA logic).
"""

from __future__ import annotations

import concurrent.futures
import logging
import time
from collections.abc import Sequence
from typing import Any

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError
from protgauge.core.registry import MetricRegistry, get_registry
from protgauge.core.result import MetricResult

log = logging.getLogger(__name__)


class Evaluator:
    """Compute a selection of metrics against one or more contexts."""

    def __init__(self, registry: MetricRegistry | None = None) -> None:
        self.registry = registry or get_registry()

    # ------------------------------------------------------------------
    def resolve_metric_names(
        self,
        selection: str | Sequence[str] | None,
        context: EvaluationContext | None = None,
    ) -> list[str]:
        """
        Expand a metric selection into concrete metric names.

        - ``None`` or ``"all"``  → every registered metric.
        - ``"category.*"``      → all metrics in a category.
        - a preset name (e.g. ``"protein_binder"``) → that preset's metrics.
        - comma/whitespace-separated string or list of names/patterns.
        """
        if selection is None or (isinstance(selection, str) and selection.strip() == "all"):
            return [s.name for s in self.registry.list()]
        if isinstance(selection, str):
            selection = [t.strip() for t in selection.replace(",", " ").split() if t.strip()]

        names: list[str] = []
        for token in selection:
            if token == "all":
                names.extend(s.name for s in self.registry.list())
            elif token.endswith(".*"):
                cat = token[:-2]
                names.extend(s.name for s in self.registry.list(category=cat))
            elif token in self.registry:
                names.append(token)
            else:
                preset_metrics = self._resolve_preset(token)
                if preset_metrics is not None:
                    names.extend(preset_metrics)
                else:
                    log.warning(
                        "Unknown metric selection token: %r (not a metric name, "
                        "not a 'category.*' pattern, not a preset name)",
                        token,
                    )
        # de-dup, keep order
        seen: set[str] = set()
        out = [n for n in names if not (n in seen or seen.add(n))]
        return out

    # ------------------------------------------------------------------
    def _resolve_preset(self, token: str) -> list[str] | None:
        """
        Expand *token* if it names a preset, otherwise return ``None``.

        Preset metric names that are not registered (optional backends,
        metrics that are still planned) are dropped with a warning rather
        than aborting the whole selection.
        """
        from protgauge.presets import load_preset  # local: avoids import cycle

        try:
            preset = load_preset(token)
        except KeyError:
            return None

        known, unknown = [], []
        for name in preset.metrics:
            (known if name in self.registry else unknown).append(name)
        if unknown:
            log.warning(
                "Preset %r references %d unregistered metric(s), skipping them: %s",
                token,
                len(unknown),
                ", ".join(unknown),
            )
        log.debug("Expanded preset %r into %d metrics", token, len(known))
        return known

    # ------------------------------------------------------------------
    def evaluate(
        self,
        context: EvaluationContext,
        metrics: str | Sequence[str] | None = "all",
        parameters: dict[str, dict[str, Any]] | None = None,
    ) -> list[MetricResult]:
        """
        Evaluate one context.

        ``parameters`` maps metric name → dict of keyword arguments forwarded
        to the metric function (e.g. thresholds).
        """
        names = self.resolve_metric_names(metrics, context)
        parameters = parameters or {}
        results: list[MetricResult] = []

        for name in names:
            spec, fn = self.registry.get(name)
            t0 = time.perf_counter()

            missing = context.missing(*spec.requires)
            if missing is not None:
                results.append(
                    MetricResult.missing_input(
                        sample_id=context.sample_id, spec=spec, missing=missing
                    )
                )
                continue

            kwargs = parameters.get(name, {})
            try:
                value = fn(context, **kwargs)
                runtime = time.perf_counter() - t0
                results.extend(self._wrap_value(value, spec, context, runtime, kwargs))
            except MissingInputError as exc:
                log.debug("Metric %s missing input: %s", name, exc)
                results.append(
                    MetricResult.missing_input(
                        sample_id=context.sample_id, spec=spec, missing=str(exc)
                    )
                )
            except DependencyNotInstalledError as exc:
                log.debug("Metric %s missing dependency: %s", name, exc)
                results.append(
                    MetricResult.dependency_error(
                        sample_id=context.sample_id, spec=spec, dep=exc.package
                    )
                )
            except Exception as exc:
                log.debug("Metric %s failed: %s", name, exc, exc_info=True)
                results.append(
                    MetricResult.compute_error(sample_id=context.sample_id, spec=spec, exc=exc)
                )
        return results

    # ------------------------------------------------------------------
    def _wrap_value(
        self,
        value: Any,
        spec,
        context: EvaluationContext,
        runtime: float,
        kwargs: dict[str, Any],
    ) -> list[MetricResult]:
        if isinstance(value, MetricResult):
            return [value]
        if isinstance(value, (int, float)):
            return [
                MetricResult.ok(
                    sample_id=context.sample_id,
                    spec=spec,
                    value=float(value),
                    runtime=runtime,
                    parameters=kwargs or None,
                )
            ]
        if isinstance(value, (list, tuple)):
            # list of floats → one per entity, or list of MetricResult
            if value and isinstance(value[0], MetricResult):
                return list(value)
            return [
                MetricResult.ok(
                    sample_id=context.sample_id,
                    spec=spec,
                    value=float(v),
                    entity_id=str(i),
                    runtime=runtime,
                    parameters=kwargs or None,
                )
                for i, v in enumerate(value)
            ]
        if isinstance(value, dict):
            out = []
            for key, v in value.items():
                out.append(
                    MetricResult.ok(
                        sample_id=context.sample_id,
                        spec=spec,
                        value=float(v),
                        entity_id=str(key),
                        runtime=runtime,
                        parameters=kwargs or None,
                    )
                )
            return out
        raise TypeError(f"Metric {spec.name} returned unsupported type {type(value).__name__}")

    # ------------------------------------------------------------------
    def evaluate_batch(
        self,
        contexts: Sequence[EvaluationContext],
        metrics: str | Sequence[str] | None = "all",
        parameters: dict[str, dict[str, Any]] | None = None,
        n_workers: int = 1,
    ) -> list[MetricResult]:
        """Evaluate many contexts, collecting all results in input order."""
        if n_workers <= 1 or len(contexts) <= 1:
            all_results: list[MetricResult] = []
            for ctx in contexts:
                all_results.extend(self.evaluate(ctx, metrics, parameters))
            return all_results

        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
            per_ctx = list(pool.map(lambda ctx: self.evaluate(ctx, metrics, parameters), contexts))
        all_results = []
        for batch in per_ctx:
            all_results.extend(batch)
        return all_results
