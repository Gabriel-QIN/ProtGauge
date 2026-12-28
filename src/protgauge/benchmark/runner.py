"""Batch benchmark evaluation runner and result aggregation."""

from __future__ import annotations

import concurrent.futures
import json
import logging
import threading
from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from protgauge.adapters import auto_load_confidence
from protgauge.benchmark.manifest import BenchmarkSample, discover_benchmark_samples
from protgauge.benchmark.report import generate_html_report
from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import MetricRegistry, get_registry
from protgauge.core.result import MetricResult
from protgauge.geometry.alignment import tm_score
from protgauge.io.structure import read_structure

log = logging.getLogger(__name__)


def _pairwise_sequence_identity(sequences: list[str]) -> float:
    if len(sequences) < 2:
        return 1.0 if sequences else 0.0
    seqs = sequences[:200]
    identities: list[float] = []
    for i in range(len(seqs)):
        s1 = seqs[i]
        for j in range(i + 1, len(seqs)):
            s2 = seqs[j]
            min_len = min(len(s1), len(s2))
            max_len = max(len(s1), len(s2))
            if max_len == 0:
                continue
            matches = sum(1 for a, b in zip(s1[:min_len], s2[:min_len]) if a == b)
            identities.append(matches / max_len)
    return float(np.mean(identities)) if identities else 0.0


def _extract_ca_coords(structure) -> np.ndarray | None:
    if structure is None:
        return None
    model = next(structure.get_models(), None) if hasattr(structure, "get_models") else structure
    if model is None:
        return None
    coords = [
        np.asarray(r["CA"].coord, dtype=float)
        for c in model.get_chains()
        for r in c.get_residues()
        if r.id[0] == " " and "CA" in r
    ]
    if len(coords) < 3:
        return None
    return np.asarray(coords, dtype=float)


def _structural_diversity_metrics(
    ca_list: list[np.ndarray],
    tm_threshold: float = 0.5,
) -> dict[str, float]:
    """Greedy TM-score clustering diversity for an ensemble of Cα coordinate arrays."""
    subset = ca_list[:100]
    n = len(subset)
    if n < 2:
        return {}

    def _pair_tm(a: np.ndarray, b: np.ndarray) -> float:
        m = min(len(a), len(b))
        if m < 3:
            return 0.0
        norm_len = max(len(a), len(b))
        return tm_score(a[:m], b[:m], length=norm_len)

    representatives: list[np.ndarray] = []
    pairwise_tms: list[float] = []
    for i in range(n):
        ci = subset[i]
        assigned = False
        for rep in representatives:
            if _pair_tm(ci, rep) >= tm_threshold:
                assigned = True
                break
        if not assigned:
            representatives.append(ci)
        for j in range(i + 1, n):
            pairwise_tms.append(_pair_tm(ci, subset[j]))

    n_clusters = len(representatives)
    return {
        "n_structural_clusters": float(n_clusters),
        "structural_diversity": float(n_clusters / n),
        "mean_pairwise_tm_score": float(np.mean(pairwise_tms)) if pairwise_tms else 0.0,
    }


def _bootstrap_ci95(values: np.ndarray, n_boot: int = 500) -> tuple[float | None, float | None]:
    if len(values) < 3:
        return None, None
    rng = np.random.default_rng(42)
    idx = rng.integers(0, len(values), size=(n_boot, len(values)))
    means = values[idx].mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


@dataclass
class BenchmarkResult:
    """Aggregated outputs of a batch benchmark evaluation."""

    results: list[MetricResult]
    samples: list[BenchmarkSample]
    long_df: pd.DataFrame
    wide_df: pd.DataFrame
    summary_df: pd.DataFrame
    batch_metrics: dict[str, dict[str, float]] = field(default_factory=dict)
    comparisons_df: pd.DataFrame = field(default_factory=pd.DataFrame)

    def filter(
        self,
        criteria: dict[str, Any] | Sequence[str] = (),
        *,
        method: str | None = None,
        sort_by: str | None = None,
        ascending: bool = False,
        top: int | None = None,
    ) -> pd.DataFrame:
        """Filter designs in ``wide_df`` using AND threshold criteria."""
        from protgauge.pipeline import filter_designs

        return filter_designs(
            self.wide_df,
            criteria,
            method=method,
            sort_by=sort_by,
            ascending=ascending,
            top=top,
        )

    def save(self, output_dir: str | Path, *, html_report: bool = True) -> dict[str, Path]:
        """Write long CSV, wide CSV, summary CSV/JSON, comparisons CSV, and optional HTML report."""
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        paths: dict[str, Path] = {}

        long_path = out / "results_long.csv"
        self.long_df.to_csv(long_path, index=False)
        paths["long_csv"] = long_path

        wide_path = out / "results_wide.csv"
        self.wide_df.to_csv(wide_path, index=False)
        paths["wide_csv"] = wide_path

        summary_csv = out / "summary.csv"
        self.summary_df.to_csv(summary_csv, index=False)
        paths["summary_csv"] = summary_csv

        if not self.comparisons_df.empty:
            comp_csv = out / "comparisons.csv"
            self.comparisons_df.to_csv(comp_csv, index=False)
            paths["comparisons_csv"] = comp_csv

        summary_json = out / "summary.json"
        payload = {
            "n_samples": len(self.samples),
            "batch_metrics": self.batch_metrics,
            "summary": (
                self.summary_df.where(pd.notna(self.summary_df), None).to_dict(orient="records")
                if not self.summary_df.empty
                else []
            ),
            "comparisons": (
                self.comparisons_df.where(pd.notna(self.comparisons_df), None).to_dict(
                    orient="records"
                )
                if not self.comparisons_df.empty
                else []
            ),
        }
        summary_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        paths["summary_json"] = summary_json

        if html_report:
            report_path = out / "report.html"
            generate_html_report(
                self.long_df,
                report_path,
                summary_df=self.summary_df,
                wide_df=self.wide_df,
                batch_metrics=self.batch_metrics,
                comparisons_df=self.comparisons_df,
            )
            paths["html_report"] = report_path

        return paths


class BenchmarkRunner:
    """Evaluate many BenchmarkSamples in parallel and compute summary tables."""

    def __init__(
        self,
        metrics: str | Sequence[str] | None = "benchmark_default",
        *,
        parameters: dict[str, dict[str, Any]] | None = None,
        n_workers: int = 1,
        auto_sequence: bool = True,
        registry: MetricRegistry | None = None,
    ) -> None:
        self.metrics = metrics
        self.parameters = parameters or {}
        self.n_workers = max(1, int(n_workers))
        self.auto_sequence = auto_sequence
        self.registry = registry or get_registry()
        self.registry.discover()
        self.evaluator = Evaluator(self.registry)

    def _evaluate_one(
        self,
        sample: BenchmarkSample,
        ref_cache: dict[str, Any],
        ref_lock: threading.Lock,
    ) -> tuple[list[MetricResult], str | None, np.ndarray | None]:
        ctx = EvaluationContext(
            sample_id=sample.sample_id,
            sequence=sample.sequence,
            binder_chains=sample.binder_chains,
            target_chains=sample.target_chains,
            ligand_chains=sample.ligand_chains,
            metadata={"method": sample.method, **sample.metadata},
        )
        extracted_seq: str | None = sample.sequence
        ca_coords: np.ndarray | None = None

        try:
            if sample.structure_path is not None:
                ctx.structure = read_structure(sample.structure_path)
                ca_coords = _extract_ca_coords(ctx.structure)
            if sample.reference_path is not None:
                key = str(Path(sample.reference_path).resolve())
                with ref_lock:
                    if key not in ref_cache:
                        ref_cache[key] = read_structure(sample.reference_path)
                    ctx.reference = ref_cache[key]
            if sample.confidence_path is not None:
                ctx.confidence = auto_load_confidence(
                    sample.confidence_path, pae_path=sample.pae_path
                )
            if sample.ligand_path is not None:
                from protgauge.io.ligand import read_ligand

                ctx.ligand = read_ligand(sample.ligand_path)
            if self.auto_sequence and ctx.structure is not None and not ctx.sequence:
                ctx.populate_sequences_from_structure()
                extracted_seq = ctx.sequence
        except Exception as exc:
            log.warning("Failed loading inputs for sample %s: %s", sample.sample_id, exc)
            err_results = [
                MetricResult(
                    sample_id=sample.sample_id,
                    metric_name="__sample_load__",
                    metric_version="1.0.0",
                    value=None,
                    unit="",
                    scope="sample",
                    entity_id=None,
                    status="compute_error",
                    error_message=f"{type(exc).__name__}: {exc}",
                    source="ProtGauge BenchmarkRunner",
                    runtime=0.0,
                )
            ]
            return err_results, extracted_seq, ca_coords

        try:
            results = self.evaluator.evaluate(ctx, self.metrics, self.parameters)
        finally:
            ctx.clear_sasa_cache()
        return results, extracted_seq, ca_coords

    def run(self, samples: Sequence[BenchmarkSample]) -> BenchmarkResult:
        """Execute evaluation across all samples and assemble aggregate tables."""
        samples_list = list(samples)
        ref_cache: dict[str, Any] = {}
        ref_lock = threading.Lock()

        if self.n_workers <= 1 or len(samples_list) <= 1:
            per_sample = [self._evaluate_one(s, ref_cache, ref_lock) for s in samples_list]
        else:
            with concurrent.futures.ThreadPoolExecutor(max_workers=self.n_workers) as pool:
                per_sample = list(
                    pool.map(lambda s: self._evaluate_one(s, ref_cache, ref_lock), samples_list)
                )

        all_results: list[MetricResult] = []
        long_rows: list[dict[str, Any]] = []
        seqs_by_method: dict[str, list[str]] = {}
        cas_by_method: dict[str, list[np.ndarray]] = {}
        spec_directions: dict[str, str] = {s.name: s.direction for s in self.registry.list()}

        for sample, (res_list, seq, ca_arr) in zip(samples_list, per_sample):
            all_results.extend(res_list)
            if seq:
                seqs_by_method.setdefault(sample.method, []).append(seq)
            if ca_arr is not None:
                cas_by_method.setdefault(sample.method, []).append(ca_arr)
            for r in res_list:
                long_rows.append(
                    {
                        "sample_id": r.sample_id,
                        "method": sample.method,
                        "metric_name": r.metric_name,
                        "value": r.value,
                        "unit": r.unit,
                        "scope": r.scope,
                        "entity_id": r.entity_id,
                        "status": r.status,
                        "error_message": r.error_message,
                        "runtime": r.runtime,
                        "direction": spec_directions.get(r.metric_name, ""),
                    }
                )

        long_df = pd.DataFrame(long_rows)
        wide_df = self._build_wide_df(long_df)
        summary_df = self._build_summary_df(long_df)
        batch_metrics = self._compute_batch_metrics(
            samples_list, long_df, seqs_by_method, cas_by_method
        )
        comparisons_df = self._build_comparisons_df(long_df)

        return BenchmarkResult(
            results=all_results,
            samples=samples_list,
            long_df=long_df,
            wide_df=wide_df,
            summary_df=summary_df,
            batch_metrics=batch_metrics,
            comparisons_df=comparisons_df,
        )

    @staticmethod
    def _build_wide_df(long_df: pd.DataFrame) -> pd.DataFrame:
        if long_df.empty:
            return pd.DataFrame()
        ok_df = long_df[long_df["status"] == "ok"].copy()
        if ok_df.empty:
            return pd.DataFrame()
        piv = ok_df.pivot_table(
            index=["sample_id", "method"],
            columns="metric_name",
            values="value",
            aggfunc="mean",
        ).reset_index()
        piv.columns.name = None
        return piv

    @staticmethod
    def _build_summary_df(long_df: pd.DataFrame) -> pd.DataFrame:
        if long_df.empty:
            return pd.DataFrame()
        rows: list[dict[str, Any]] = []
        for (method, metric_name), grp in long_df.groupby(["method", "metric_name"], sort=True):
            ok = grp[grp["status"] == "ok"]["value"].dropna()
            vals = ok.to_numpy(dtype=float)
            n_total = len(grp)
            n_ok = len(vals)
            n_missing = int((grp["status"] == "missing_input").sum())
            n_error = int(grp["status"].isin(["compute_error", "dependency_error"]).sum())
            unit = grp["unit"].dropna().iloc[0] if not grp["unit"].dropna().empty else ""
            direction = grp["direction"].iloc[0] if "direction" in grp.columns else ""
            ci_low, ci_high = _bootstrap_ci95(vals)
            rows.append(
                {
                    "method": method,
                    "metric_name": metric_name,
                    "n_total": n_total,
                    "n_ok": n_ok,
                    "n_missing": n_missing,
                    "n_error": n_error,
                    "mean": float(np.mean(vals)) if n_ok else None,
                    "std": (
                        float(np.std(vals, ddof=1)) if n_ok > 1 else (0.0 if n_ok == 1 else None)
                    ),
                    "ci95_low": ci_low,
                    "ci95_high": ci_high,
                    "median": float(np.median(vals)) if n_ok else None,
                    "min": float(np.min(vals)) if n_ok else None,
                    "max": float(np.max(vals)) if n_ok else None,
                    "q25": float(np.quantile(vals, 0.25)) if n_ok else None,
                    "q75": float(np.quantile(vals, 0.75)) if n_ok else None,
                    "direction": direction,
                    "unit": unit,
                }
            )
        return pd.DataFrame(rows)

    @staticmethod
    def _build_comparisons_df(long_df: pd.DataFrame) -> pd.DataFrame:
        if long_df.empty or "method" not in long_df.columns:
            return pd.DataFrame()
        methods = sorted(long_df["method"].dropna().unique())
        if len(methods) < 2:
            return pd.DataFrame()

        ok_df = long_df[long_df["status"] == "ok"]
        rows: list[dict[str, Any]] = []
        for metric_name, m_grp in ok_df.groupby("metric_name", sort=True):
            direction = m_grp["direction"].iloc[0] if "direction" in m_grp.columns else ""
            for ma, mb in combinations(methods, 2):
                va = m_grp[m_grp["method"] == ma]["value"].dropna().to_numpy(dtype=float)
                vb = m_grp[m_grp["method"] == mb]["value"].dropna().to_numpy(dtype=float)
                if len(va) < 2 or len(vb) < 2:
                    continue
                try:
                    stat = mannwhitneyu(va, vb, alternative="two-sided")
                    pval = float(stat.pvalue)
                except ValueError:
                    pval = 1.0
                mean_a = float(np.mean(va))
                mean_b = float(np.mean(vb))
                rows.append(
                    {
                        "metric_name": metric_name,
                        "method_a": ma,
                        "method_b": mb,
                        "n_a": int(len(va)),
                        "n_b": int(len(vb)),
                        "mean_a": mean_a,
                        "mean_b": mean_b,
                        "delta_mean": mean_a - mean_b,
                        "p_value": pval,
                        "significant_005": bool(pval < 0.05),
                        "direction": direction,
                    }
                )
        return pd.DataFrame(rows)

    @staticmethod
    def _compute_batch_metrics(
        samples: list[BenchmarkSample],
        long_df: pd.DataFrame,
        seqs_by_method: dict[str, list[str]],
        cas_by_method: dict[str, list[np.ndarray]],
    ) -> dict[str, dict[str, float]]:
        out: dict[str, dict[str, float]] = {}
        methods = sorted({s.method for s in samples})
        for method in methods:
            m_samples = [s for s in samples if s.method == method]
            bm: dict[str, float] = {"n_samples": float(len(m_samples))}
            seqs = seqs_by_method.get(method, [])
            if seqs:
                bm["unique_sequences"] = float(len(set(seqs)))
                if len(seqs) >= 2:
                    bm["mean_pairwise_sequence_identity"] = _pairwise_sequence_identity(seqs)
            cas = cas_by_method.get(method, [])
            if len(cas) >= 2:
                bm.update(_structural_diversity_metrics(cas))
            if not long_df.empty:
                m_df = long_df[(long_df["method"] == method) & (long_df["status"] == "ok")]
                des = m_df[m_df["metric_name"] == "designability.designable"]["value"].dropna()
                if not des.empty:
                    bm["designability_rate"] = float(des.mean())
                else:
                    sc = m_df[m_df["metric_name"] == "designability.scrmsd"]["value"].dropna()
                    if not sc.empty:
                        bm["designability_rate"] = float((sc <= 2.0).mean())
            out[method] = bm
        return out


def evaluate_benchmark(
    input_path: str | Path,
    *,
    metrics: str | Sequence[str] | None = "benchmark_default",
    output_dir: str | Path | None = None,
    reference: str | Path | None = None,
    reference_dir: str | Path | None = None,
    confidence_dir: str | Path | None = None,
    binder_chains: tuple[str, ...] = (),
    target_chains: tuple[str, ...] = (),
    ligand_chains: tuple[str, ...] = (),
    n_workers: int = 1,
    multi_method: bool = False,
    recursive: bool = True,
    parameters: dict[str, dict[str, Any]] | None = None,
    html_report: bool = True,
) -> BenchmarkResult:
    """Discover benchmark samples, run evaluation, and optionally save all outputs."""
    samples = discover_benchmark_samples(
        input_path,
        reference=reference,
        reference_dir=reference_dir,
        confidence_dir=confidence_dir,
        binder_chains=binder_chains,
        target_chains=target_chains,
        ligand_chains=ligand_chains,
        recursive=recursive,
        multi_method=multi_method,
    )
    runner = BenchmarkRunner(
        metrics=metrics,
        parameters=parameters,
        n_workers=n_workers,
    )
    result = runner.run(samples)
    if output_dir is not None:
        result.save(output_dir, html_report=html_report)
    return result
