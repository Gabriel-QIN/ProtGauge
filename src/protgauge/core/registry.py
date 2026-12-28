"""
MetricRegistry – central store for MetricSpec / function pairs.

Registration
------------
Metrics register themselves via ``@register_metric(spec)`` decorator, or
programmatically via ``registry.add(spec, fn)``.

Auto-discovery
--------------
Call ``registry.discover()`` (or ``protgauge.load_metrics()``) to import every
module under ``protgauge.metrics.*`` and any additional paths passed by the
user.  The import side-effect fires all ``@register_metric`` decorators.

Plugin registration
-------------------
Third-party packages can expose a ``protgauge.metrics`` entry-point group.
Each entry-point value should be a module path; ``discover()`` imports it.
"""

from __future__ import annotations

import importlib
import importlib.metadata
import importlib.util
import logging
import pkgutil
from collections.abc import Sequence
from pathlib import Path
from typing import Callable

from protgauge.core.exceptions import DuplicateMetricError, MetricNotFoundError
from protgauge.core.metric import MetricSpec

log = logging.getLogger(__name__)

MetricFn = Callable  # (EvaluationContext, **kwargs) -> float | list[float]


class MetricRegistry:
    """Thread-safe registry mapping metric name → (MetricSpec, MetricFn)."""

    def __init__(self) -> None:
        self._specs: dict[str, MetricSpec] = {}
        self._fns: dict[str, MetricFn] = {}

    # ------------------------------------------------------------------
    # Registration
    # ------------------------------------------------------------------
    def add(self, spec: MetricSpec, fn: MetricFn, *, overwrite: bool = False) -> None:
        """Register *spec* → *fn*.  Raises ``DuplicateMetricError`` unless *overwrite*."""
        if spec.name in self._specs and not overwrite:
            raise DuplicateMetricError(
                f"Metric '{spec.name}' is already registered "
                f"(version {self._specs[spec.name].version}). "
                "Pass overwrite=True to replace it."
            )
        self._specs[spec.name] = spec
        self._fns[spec.name] = fn
        log.debug("Registered metric: %s v%s", spec.name, spec.version)

    def register(self, spec: MetricSpec, *, overwrite: bool = False):
        """Return a decorator that registers the wrapped function under *spec*."""

        def decorator(fn: MetricFn) -> MetricFn:
            self.add(spec, fn, overwrite=overwrite)
            return fn

        return decorator

    # ------------------------------------------------------------------
    # Lookup
    # ------------------------------------------------------------------
    def get_spec(self, name: str) -> MetricSpec:
        try:
            return self._specs[name]
        except KeyError:
            raise MetricNotFoundError(
                f"Metric '{name}' is not registered. "
                "Run `protgauge metrics list` to see available metrics."
            ) from None

    def get_fn(self, name: str) -> MetricFn:
        try:
            return self._fns[name]
        except KeyError:
            raise MetricNotFoundError(name) from None

    def get(self, name: str) -> tuple[MetricSpec, MetricFn]:
        return self.get_spec(name), self.get_fn(name)

    def __contains__(self, name: str) -> bool:
        return name in self._specs

    # ------------------------------------------------------------------
    # Filtering
    # ------------------------------------------------------------------
    def list(
        self,
        *,
        category: str | None = None,
        tag: str | None = None,
        requires: str | None = None,
    ) -> list[MetricSpec]:
        """Return sorted list of MetricSpec objects, optionally filtered."""
        specs = list(self._specs.values())
        if category:
            specs = [s for s in specs if s.category == category]
        if tag:
            specs = [s for s in specs if tag in s.tags]
        if requires:
            specs = [s for s in specs if requires in s.requires]
        return sorted(specs, key=lambda s: s.name)

    @property
    def categories(self) -> list[str]:
        return sorted({s.category for s in self._specs.values()})

    def __len__(self) -> int:
        return len(self._specs)

    # ------------------------------------------------------------------
    # Auto-discovery
    # ------------------------------------------------------------------
    def discover(self, extra_paths: Sequence[str | Path] | None = None) -> None:
        """
        Import all built-in metric modules and any extras.

        Built-ins
        ---------
        Every sub-package under ``protgauge.metrics`` is walked recursively.

        Extras
        ------
        1. ``extra_paths`` – explicit Python file or module paths.
        2. ``protgauge.metrics`` entry-point group (third-party plugins).
        """
        import protgauge.metrics as _metrics_pkg

        pkg_path = Path(_metrics_pkg.__file__).parent
        self._walk_package(pkg_path, "protgauge.metrics")

        # entry-point plugins
        try:
            eps = importlib.metadata.entry_points(group="protgauge.metrics")
        except TypeError:
            # Python < 3.12 fallback
            eps = importlib.metadata.entry_points().get("protgauge.metrics", [])

        for ep in eps:
            try:
                importlib.import_module(ep.value)
                log.debug("Loaded plugin metric module: %s", ep.value)
            except Exception as exc:
                log.warning("Failed to load plugin metric '%s': %s", ep.value, exc)

        # explicit extra paths
        for p in extra_paths or []:
            self._import_path(Path(p))

    def _walk_package(self, pkg_path: Path, pkg_name: str) -> None:
        for finder, name, is_pkg in pkgutil.walk_packages(
            path=[str(pkg_path)], prefix=pkg_name + "."
        ):
            try:
                importlib.import_module(name)
            except Exception as exc:
                log.warning("Failed to import metric module '%s': %s", name, exc)

    def _import_path(self, path: Path) -> None:
        if not path.exists():
            log.warning("Extra metric path not found: %s", path)
            return
        spec = importlib.util.spec_from_file_location(path.stem, path)
        if spec is None:
            log.warning("Cannot load metric module from %s", path)
            return
        mod = importlib.util.module_from_spec(spec)
        try:
            spec.loader.exec_module(mod)  # type: ignore[union-attr]
            log.debug("Loaded extra metric module: %s", path)
        except Exception as exc:
            log.warning("Error loading %s: %s", path, exc)


# ---------------------------------------------------------------------------
# Module-level singleton
# ---------------------------------------------------------------------------
_registry = MetricRegistry()


def get_registry() -> MetricRegistry:
    """Return the global MetricRegistry singleton."""
    return _registry


def register_metric(spec: MetricSpec, *, overwrite: bool = False):
    """
    Module-level decorator that registers a metric function in the global registry.

    Usage::

        @register_metric(MetricSpec(name="sequence.molecular_weight", ...))
        def molecular_weight(context: EvaluationContext) -> float:
            ...
    """
    return _registry.register(spec, overwrite=overwrite)
