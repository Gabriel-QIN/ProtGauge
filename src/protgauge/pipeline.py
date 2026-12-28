"""Ergonomic pipeline integration helpers for protein design workflows.

Provides:
- ``DesignScorer``: reusable scorer accepting file paths or in-memory objects,
  returning a flat ``dict[str, float]`` for design/RL/filtering loops.
- ``filter_designs``: safe multi-criterion AND filtering over long or wide
  result DataFrames with sorting and Top-N selection.
- ``parse_filter_rule``: safe parser for ``"metric op value"`` expressions.
"""

from __future__ import annotations

import concurrent.futures
import operator
import re
import threading
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from protgauge.adapters import (
    auto_load_confidence,
    find_confidence_for_structure,
    load_esmfold_confidence,
)
from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import MetricRegistry, get_registry
from protgauge.io.structure import read_structure

_OPS: dict[str, Callable[[float, float], bool]] = {
    "<=": operator.le,
    ">=": operator.ge,
    "==": operator.eq,
    "!=": operator.ne,
    "<": operator.lt,
    ">": operator.gt,
}

_RULE_RE = re.compile(
    r"^\s*([A-Za-z0-9_.\-]+)\s*(<=|>=|==|!=|<|>)\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*$"
)
_COND_RE = re.compile(r"^\s*(<=|>=|==|!=|<|>)\s*(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*$")


def parse_filter_rule(expr: str) -> tuple[str, str, float]:
    """Parse ``'metric_name <= 2.0'`` into ``(metric_name, op_str, threshold)``."""
    match = _RULE_RE.match(expr)
    if not match:
        raise ValueError(
            f"Invalid filter expression {expr!r}. "
            "Expected format: '<metric_name> <op> <number>', e.g. 'confidence.iptm >= 0.7'"
        )
    metric_name, op_str, num_str = match.groups()
    return metric_name, op_str, float(num_str)


def _normalize_criterion(
    metric_name: str,
    spec: Any,
) -> Callable[[float], bool]:
    if callable(spec):
        return lambda v: bool(spec(v))
    if isinstance(spec, str):
        m = _COND_RE.match(spec)
        if not m:
            raise ValueError(
                f"Invalid condition {spec!r} for metric {metric_name!r}. "
                "Expected e.g. '<= 2.0', '>= 0.7', '== 0'."
            )
        op_fn = _OPS[m.group(1)]
        thr = float(m.group(2))
        return lambda v: bool(op_fn(v, thr))
    if isinstance(spec, tuple) and len(spec) == 2 and spec[0] in _OPS:
        op_fn = _OPS[spec[0]]
        thr = float(spec[1])
        return lambda v: bool(op_fn(v, thr))
    if isinstance(spec, (int, float)):
        thr = float(spec)
        return lambda v: bool(v == thr)
    raise ValueError(f"Unsupported criterion {spec!r} for metric {metric_name!r}")


def _to_rule_list(
    criteria: Mapping[str, Any] | Sequence[str],
) -> list[tuple[str, Callable[[float], bool]]]:
    rules: list[tuple[str, Callable[[float], bool]]] = []
    if isinstance(criteria, Mapping):
        for metric_name, spec in criteria.items():
            rules.append((metric_name, _normalize_criterion(metric_name, spec)))
    else:
        for expr in criteria:
            metric_name, op_str, thr = parse_filter_rule(expr)
            op_fn = _OPS[op_str]
            rules.append((metric_name, lambda v, _op=op_fn, _t=thr: bool(_op(v, _t))))
    return rules


def filter_designs(
    df: pd.DataFrame,
    criteria: Mapping[str, Any] | Sequence[str] = (),
    *,
    method: str | None = None,
    sort_by: str | None = None,
    ascending: bool = False,
    top: int | None = None,
) -> pd.DataFrame:
    """Filter long or wide ProtGauge results DataFrame with AND criteria.

    Automatically pivots long-format results (containing ``metric_name``,
    ``value``, ``status``) to wide format before applying thresholds.
    """
    if df.empty:
        return df.copy()

    work = df.copy()
    if {"metric_name", "value", "status"}.issubset(work.columns):
        work = work[work["status"] == "ok"].copy()
        if method and "method" in work.columns:
            work = work[work["method"] == method]
        if work.empty:
            return pd.DataFrame()
        idx_cols = ["sample_id"] + (["method"] if "method" in work.columns else [])
        work = work.pivot_table(
            index=idx_cols, columns="metric_name", values="value", aggfunc="mean"
        ).reset_index()
        work.columns.name = None
    elif method and "method" in work.columns:
        work = work[work["method"] == method].copy()

    for metric_name, pred in _to_rule_list(criteria):
        if metric_name not in work.columns:
            return work.iloc[0:0].copy()
        mask = work[metric_name].apply(
            lambda val, _p=pred: False if pd.isna(val) else _p(float(val))
        )
        work = work[mask]

    if sort_by and sort_by in work.columns:
        work = work.sort_values(sort_by, ascending=ascending, na_position="last")
    if top is not None and top >= 0:
        work = work.head(top)
    return work.reset_index(drop=True)


def _resolve_confidence(
    confidence: Any,
    structure_path: Path | None,
    auto_confidence: bool,
):
    if confidence is None:
        return None
    if isinstance(confidence, str) and confidence.lower() == "auto":
        if not auto_confidence or structure_path is None:
            return None
        conf_p, pae_p = find_confidence_for_structure(structure_path)
        if conf_p is not None:
            return auto_load_confidence(conf_p, pae_path=pae_p)
        return load_esmfold_confidence(structure_path)
    if isinstance(confidence, (str, Path)):
        return auto_load_confidence(confidence)
    return confidence


class DesignScorer:
    """Reusable evaluator tailored for protein design pipelines and screening loops."""

    def __init__(
        self,
        metrics: str | Sequence[str] | None = "benchmark_default",
        *,
        preset: str | None = None,
        binder_chains: tuple[str, ...] = (),
        target_chains: tuple[str, ...] = (),
        ligand_chains: tuple[str, ...] = (),
        reference: Any = None,
        parameters: dict[str, dict[str, Any]] | None = None,
        auto_confidence: bool = True,
        registry: MetricRegistry | None = None,
    ) -> None:
        self.metrics: str | Sequence[str] | None = preset if preset is not None else metrics
        self.binder_chains = tuple(binder_chains)
        self.target_chains = tuple(target_chains)
        self.ligand_chains = tuple(ligand_chains)
        self.parameters = parameters or {}
        self.auto_confidence = auto_confidence
        self.registry = registry or get_registry()
        self.registry.discover()
        self.evaluator = Evaluator(self.registry)

        self._ref_lock = threading.Lock()
        self._ref_cache: dict[str, Any] = {}
        self._default_reference = self._load_ref(reference) if reference is not None else None

    def _load_ref(self, ref: Any):
        if ref is None:
            return None
        if isinstance(ref, (str, Path)):
            key = str(Path(ref).resolve())
            with self._ref_lock:
                if key not in self._ref_cache:
                    self._ref_cache[key] = read_structure(ref)
                return self._ref_cache[key]
        return ref

    def score(
        self,
        structure: Any = None,
        *,
        sequence: str | None = None,
        reference: Any = None,
        confidence: Any = "auto",
        ligand: Any = None,
        motif: Any = None,
        sample_id: str | None = None,
        binder_chains: tuple[str, ...] | None = None,
        target_chains: tuple[str, ...] | None = None,
        ligand_chains: tuple[str, ...] | None = None,
        include_status: bool = False,
    ) -> dict[str, Any]:
        """Score a single design and return a flat ``{metric_name: value}`` dict."""
        struct_path: Path | None = None
        if isinstance(structure, (str, Path)):
            struct_path = Path(structure)
            struct_obj = read_structure(struct_path)
        else:
            struct_obj = structure

        sid = sample_id or (struct_path.stem if struct_path is not None else "sample")
        ref_obj = self._load_ref(reference) if reference is not None else self._default_reference
        conf_obj = _resolve_confidence(confidence, struct_path, self.auto_confidence)

        lig_obj = ligand
        if isinstance(ligand, (str, Path)):
            from protgauge.io.ligand import read_ligand

            lig_obj = read_ligand(ligand)

        ctx = EvaluationContext(
            sample_id=sid,
            sequence=sequence,
            structure=struct_obj,
            reference=ref_obj,
            confidence=conf_obj,
            ligand=lig_obj,
            motif=motif,
            binder_chains=tuple(binder_chains) if binder_chains is not None else self.binder_chains,
            target_chains=tuple(target_chains) if target_chains is not None else self.target_chains,
            ligand_chains=tuple(ligand_chains) if ligand_chains is not None else self.ligand_chains,
        )
        if ctx.structure is not None and not ctx.sequence:
            ctx.populate_sequences_from_structure()

        try:
            results = self.evaluator.evaluate(ctx, self.metrics, self.parameters)
        finally:
            ctx.clear_sasa_cache()

        if include_status:
            out_status: dict[str, Any] = {}
            grouped: dict[str, list[float]] = {}
            for r in results:
                if r.status == "ok" and r.value is not None:
                    grouped.setdefault(r.metric_name, []).append(float(r.value))
                else:
                    out_status[r.metric_name] = {
                        "value": None,
                        "status": r.status,
                        "error": r.error_message,
                    }
            for k, vals in grouped.items():
                out_status[k] = {
                    "value": float(np.mean(vals)) if len(vals) > 1 else vals[0],
                    "status": "ok",
                    "error": None,
                }
            return out_status

        buckets: dict[str, list[float]] = {}
        for r in results:
            if r.status == "ok" and r.value is not None:
                buckets.setdefault(r.metric_name, []).append(float(r.value))
        return {k: (float(np.mean(v)) if len(v) > 1 else v[0]) for k, v in buckets.items()}

    def passes(
        self,
        scores: Mapping[str, Any],
        criteria: Mapping[str, Any] | Sequence[str],
    ) -> bool:
        """Return ``True`` iff all threshold criteria pass on ``scores``."""
        for metric_name, pred in _to_rule_list(criteria):
            raw = scores.get(metric_name)
            if isinstance(raw, Mapping):
                raw = raw.get("value")
            if raw is None or (isinstance(raw, float) and np.isnan(raw)):
                return False
            if not pred(float(raw)):
                return False
        return True

    def score_many(
        self,
        items: Sequence[str | Path | Mapping[str, Any]],
        *,
        n_workers: int = 1,
    ) -> pd.DataFrame:
        """Score many structure paths or spec dicts and return a wide DataFrame."""

        def _run_item(item: str | Path | Mapping[str, Any]) -> dict[str, Any]:
            if isinstance(item, Mapping):
                row_struct = item.get("structure")
                sid = item.get("sample_id") or (
                    Path(row_struct).stem if isinstance(row_struct, (str, Path)) else "sample"
                )
                scored = self.score(
                    structure=row_struct,
                    sequence=item.get("sequence"),
                    reference=item.get("reference"),
                    confidence=item.get("confidence", "auto"),
                    ligand=item.get("ligand"),
                    motif=item.get("motif"),
                    sample_id=sid,
                )
                return {"sample_id": sid, **scored}
            sid = Path(item).stem
            scored = self.score(structure=item, sample_id=sid)
            return {"sample_id": sid, **scored}

        if n_workers <= 1 or len(items) <= 1:
            rows = [_run_item(it) for it in items]
        else:
            with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
                rows = list(pool.map(_run_item, items))
        return pd.DataFrame(rows)
