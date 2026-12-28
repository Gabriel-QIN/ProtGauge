"""ProtGauge command-line interface.

Usage::

    protgauge metrics list
    protgauge metrics info <metric_name>
    protgauge score <predictions_dir_or_file> --preset monomer --format json
    protgauge benchmark <input_dir_or_manifest> --preset benchmark_default -o results/
    protgauge filter results/results_wide.csv --where "designability.scrmsd <= 2.0" --top 20
    protgauge rank results.csv --metric confidence.mean_plddt --top 20
    protgauge stats results.csv
    protgauge report results.csv --output report.html
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

try:
    import click
except ImportError:
    print(
        "ProtGauge CLI requires click. Install with: pip install protgauge[cli]",
        file=sys.stderr,
    )
    sys.exit(1)

import pandas as pd

from protgauge import __version__
from protgauge.core import get_registry
from protgauge.presets import list_presets, load_preset

_STRUCT_SUFFIXES = (".pdb", ".cif", ".mmcif", ".ent")


def _split_chains(raw: str | None) -> tuple[str, ...]:
    if not raw:
        return ()
    return tuple(c.strip() for c in raw.replace(";", ",").split(",") if c.strip())


@click.group()
@click.version_option(version=__version__, prog_name="ProtGauge")
def main():
    """ProtGauge: Unified protein design evaluation metrics."""
    pass


# ---------------------------------------------------------------------------
# metrics subcommands
# ---------------------------------------------------------------------------


@main.group()
def metrics():
    """List and inspect registered metrics."""
    pass


@metrics.command(name="list")
@click.option("--category", help="Filter by category (e.g., confidence, structure)")
@click.option("--tags", help="Filter by tag (comma-separated)")
def metrics_list(category: str | None, tags: str | None):
    """List all registered metrics."""
    registry = get_registry()
    registry.discover()

    specs = registry.list()
    if category:
        specs = [s for s in specs if s.category == category]
    if tags:
        tag_set = {t.strip() for t in tags.split(",")}
        specs = [s for s in specs if tag_set & set(s.tags)]

    if not specs:
        click.echo("No metrics found matching criteria.")
        return

    by_cat: dict[str, list] = {}
    for spec in specs:
        by_cat.setdefault(spec.category, []).append(spec)

    for cat in sorted(by_cat):
        click.echo(click.style(f"\n{cat}:", fg="cyan", bold=True))
        for spec in sorted(by_cat[cat], key=lambda s: s.name):
            direction = {"higher_better": "↑", "lower_better": "↓", "none": "-"}.get(
                spec.direction, ""
            )
            click.echo(f"  {spec.name:42} {direction:2} {spec.description}")


@metrics.command(name="info")
@click.argument("metric_name")
def metrics_info(metric_name: str):
    """Show detailed information for a metric."""
    registry = get_registry()
    registry.discover()
    try:
        spec = registry.get_spec(metric_name)
    except Exception:
        click.echo(f"Metric {metric_name!r} not found.", err=True)
        sys.exit(1)

    click.echo(click.style(spec.name, fg="green", bold=True))
    click.echo(f"  Category:    {spec.category}")
    click.echo(f"  Description: {spec.description}")
    click.echo(f"  Version:     {spec.version}")
    click.echo(f"  Unit:        {spec.unit or '(dimensionless)'}")
    click.echo(f"  Direction:   {spec.direction}")
    click.echo(f"  Requires:    {', '.join(spec.requires)}")
    click.echo(f"  Scope:       {spec.scope}")
    click.echo(f"  Source:      {spec.source}")
    if spec.tags:
        click.echo(f"  Tags:        {', '.join(spec.tags)}")


# ---------------------------------------------------------------------------
# score command
# ---------------------------------------------------------------------------


@main.command()
@click.argument("predictions", type=click.Path(exists=True))
@click.option("--metrics", "metrics_arg", help="Comma-separated metric names, patterns, or 'all'")
@click.option("--preset", help="Preset name (e.g., protein_binder, monomer, benchmark_default)")
@click.option("--reference", type=click.Path(exists=True), help="Single reference structure")
@click.option(
    "--reference-dir",
    type=click.Path(exists=True),
    help="Directory of reference structures matched by stem",
)
@click.option(
    "--confidence-dir",
    type=click.Path(exists=True),
    help="Directory of confidence JSON/NPZ files",
)
@click.option("--binder-chains", help="Comma-separated binder chain IDs (e.g., A)")
@click.option("--target-chains", help="Comma-separated target chain IDs (e.g., B,C)")
@click.option("--workers", default=1, show_default=True, type=int, help="Parallel worker threads")
@click.option("--recursive/--no-recursive", default=True, show_default=True)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["csv", "json", "jsonl"]),
    default="csv",
    show_default=True,
    help="Output format; json/jsonl without -o writes cleanly to stdout",
)
@click.option(
    "--output", "-o", type=click.Path(), help="Output path (default: results.csv for csv)"
)
@click.option("--wide-output", type=click.Path(), help="Optional wide CSV path")
@click.option("--plugin", multiple=True, help="Path to custom metrics plugin file")
def score(
    predictions: str,
    metrics_arg: str | None,
    preset: str | None,
    reference: str | None,
    reference_dir: str | None,
    confidence_dir: str | None,
    binder_chains: str | None,
    target_chains: str | None,
    workers: int,
    recursive: bool,
    fmt: str,
    output: str | None,
    wide_output: str | None,
    plugin: tuple[str, ...],
):
    """Evaluate predictions in PREDICTIONS directory, manifest file, or single structure."""
    from protgauge import load_metrics
    from protgauge.benchmark import evaluate_benchmark

    if plugin:
        load_metrics(extra_paths=list(plugin))

    to_stdout = fmt in ("json", "jsonl") and not output
    if preset:
        selection: str | list[str] = preset
        click.echo(f"Using preset {preset!r}.", err=to_stdout)
    elif metrics_arg:
        selection = (
            "all"
            if metrics_arg.strip().lower() == "all"
            else [m.strip() for m in metrics_arg.split(",") if m.strip()]
        )
    else:
        click.echo("Error: must specify --metrics or --preset.", err=True)
        sys.exit(1)

    res = evaluate_benchmark(
        predictions,
        metrics=selection,
        reference=reference,
        reference_dir=reference_dir,
        confidence_dir=confidence_dir,
        binder_chains=_split_chains(binder_chains),
        target_chains=_split_chains(target_chains),
        n_workers=workers,
        recursive=recursive,
    )

    if res.long_df.empty:
        click.echo("No results collected.", err=True)
        sys.exit(1)

    if fmt in ("json", "jsonl"):
        records = (
            res.wide_df.where(pd.notna(res.wide_df), None).to_dict(orient="records")
            if not res.wide_df.empty
            else []
        )
        if fmt == "json":
            payload = json.dumps(records[0] if len(records) == 1 else records, indent=2)
        else:
            payload = "\n".join(json.dumps(rec) for rec in records)
        if output:
            Path(output).parent.mkdir(parents=True, exist_ok=True)
            Path(output).write_text(payload + "\n", encoding="utf-8")
            click.echo(f"Wrote {len(records)} sample(s) to {output}")
        else:
            click.echo(payload)
    else:
        out_path = output or "results.csv"
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        res.long_df.to_csv(out_path, index=False)
        click.echo(
            f"Evaluated {len(res.samples)} sample(s). Wrote {len(res.long_df)} rows to {out_path}"
        )

    if wide_output:
        Path(wide_output).parent.mkdir(parents=True, exist_ok=True)
        res.wide_df.to_csv(wide_output, index=False)
        click.echo(f"Wrote wide table ({len(res.wide_df)} rows) to {wide_output}", err=to_stdout)


# ---------------------------------------------------------------------------
# benchmark command
# ---------------------------------------------------------------------------


@main.command()
@click.argument("input_path", type=click.Path(exists=True))
@click.option("--metrics", "metrics_arg", help="Comma-separated metric names, patterns, or 'all'")
@click.option(
    "--preset", default=None, help="Preset name (default: benchmark_default when --metrics omitted)"
)
@click.option("--reference", type=click.Path(exists=True), help="Single reference structure")
@click.option(
    "--reference-dir",
    type=click.Path(exists=True),
    help="Directory of reference structures matched by stem",
)
@click.option(
    "--confidence-dir",
    type=click.Path(exists=True),
    help="Directory of confidence JSON/NPZ files",
)
@click.option("--binder-chains", help="Comma-separated binder chain IDs")
@click.option("--target-chains", help="Comma-separated target chain IDs")
@click.option(
    "--multi-method", is_flag=True, help="Treat immediate subdirectories as distinct methods"
)
@click.option("--workers", default=1, show_default=True, type=int, help="Parallel worker threads")
@click.option("--recursive/--no-recursive", default=True, show_default=True)
@click.option(
    "--output-dir",
    "-o",
    default="benchmark_results",
    show_default=True,
    type=click.Path(),
    help="Directory for output tables and report",
)
@click.option("--no-html", is_flag=True, help="Skip HTML report generation")
@click.option("--plugin", multiple=True, help="Path to custom metrics plugin file")
def benchmark(
    input_path: str,
    metrics_arg: str | None,
    preset: str | None,
    reference: str | None,
    reference_dir: str | None,
    confidence_dir: str | None,
    binder_chains: str | None,
    target_chains: str | None,
    multi_method: bool,
    workers: int,
    recursive: bool,
    output_dir: str,
    no_html: bool,
    plugin: tuple[str, ...],
):
    """Run batch benchmark evaluation and write long/wide CSV, summary, comparisons, and HTML."""
    from protgauge import load_metrics
    from protgauge.benchmark import evaluate_benchmark

    if plugin:
        load_metrics(extra_paths=list(plugin))

    if metrics_arg:
        selection: str | list[str] = (
            "all"
            if metrics_arg.strip().lower() == "all"
            else [m.strip() for m in metrics_arg.split(",") if m.strip()]
        )
    else:
        selection = preset or "benchmark_default"

    res = evaluate_benchmark(
        input_path,
        metrics=selection,
        output_dir=output_dir,
        reference=reference,
        reference_dir=reference_dir,
        confidence_dir=confidence_dir,
        binder_chains=_split_chains(binder_chains),
        target_chains=_split_chains(target_chains),
        n_workers=workers,
        multi_method=multi_method,
        recursive=recursive,
        html_report=not no_html,
    )

    click.echo(f"Benchmark complete: {len(res.samples)} sample(s), {len(res.long_df)} metric rows.")
    click.echo(f"Outputs written to: {output_dir}")
    if not res.summary_df.empty:
        ok_summary = res.summary_df[res.summary_df["n_ok"] > 0]
        if not ok_summary.empty:
            click.echo("\nSummary (metrics with ok values):")
            for _, row in ok_summary.head(20).iterrows():
                click.echo(
                    f"  [{row['method']}] {row['metric_name']:38} "
                    f"mean={row['mean']:8.3f} std={row['std']:7.3f} "
                    f"ok={int(row['n_ok'])}/{int(row['n_total'])}"
                )


# ---------------------------------------------------------------------------
# filter command
# ---------------------------------------------------------------------------


@main.command(name="filter")
@click.argument("results_csv", type=click.Path(exists=True))
@click.option(
    "--where",
    "rules",
    multiple=True,
    help="Filter expression, e.g. --where 'designability.scrmsd <= 2.0' (repeatable)",
)
@click.option("--method", help="Optional method name filter")
@click.option("--sort-by", help="Metric name to sort passing designs by")
@click.option("--direction", type=click.Choice(["asc", "desc"]), default="desc", show_default=True)
@click.option("--top", default=None, type=int, help="Keep only top N passing designs")
@click.option("--output", "-o", type=click.Path(), help="Write filtered wide CSV to this path")
@click.option(
    "--copy-structures",
    nargs=2,
    type=click.Path(),
    metavar="SRC_DIR DST_DIR",
    help="Copy winning structure files matching sample_id from SRC_DIR to DST_DIR",
)
def filter_cmd(
    results_csv: str,
    rules: tuple[str, ...],
    method: str | None,
    sort_by: str | None,
    direction: str,
    top: int | None,
    output: str | None,
    copy_structures: tuple[str, str] | None,
):
    """Filter evaluated designs by multi-metric thresholds and optionally copy winners."""
    from protgauge.pipeline import filter_designs

    df = pd.read_csv(results_csv)
    filtered = filter_designs(
        df,
        criteria=list(rules),
        method=method,
        sort_by=sort_by,
        ascending=(direction == "asc"),
        top=top,
    )

    click.echo(f"Selected {len(filtered)} design(s) matching criteria.")
    if not filtered.empty and not output:
        click.echo(filtered.head(30).to_string(index=False))

    if output:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        filtered.to_csv(output, index=False)
        click.echo(f"Wrote filtered results to {output}")

    if copy_structures and not filtered.empty and "sample_id" in filtered.columns:
        src_dir, dst_dir = Path(copy_structures[0]), Path(copy_structures[1])
        dst_dir.mkdir(parents=True, exist_ok=True)
        index: dict[str, Path] = {}
        for p in src_dir.rglob("*"):
            if p.is_file() and p.suffix.lower() in _STRUCT_SUFFIXES:
                index.setdefault(p.stem, p)
        copied = 0
        for sid in filtered["sample_id"].astype(str):
            src_file = index.get(sid)
            if src_file is not None:
                shutil.copy2(src_file, dst_dir / src_file.name)
                copied += 1
        click.echo(f"Copied {copied}/{len(filtered)} structure file(s) to {dst_dir}")


# ---------------------------------------------------------------------------
# rank command
# ---------------------------------------------------------------------------


@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
@click.option("--metric", required=True, help="Metric name to rank by")
@click.option("--direction", type=click.Choice(["asc", "desc"]), default="desc", show_default=True)
@click.option("--method", help="Optional method name filter")
@click.option("--top", default=20, show_default=True, type=int, help="Maximum rows to display")
@click.option("--output", "-o", type=click.Path(), help="Optional CSV path to write ranked rows")
def rank(
    results_csv: str,
    metric: str,
    direction: str,
    method: str | None,
    top: int,
    output: str | None,
):
    """Rank samples by a specific metric from results CSV."""
    df = pd.read_csv(results_csv)
    subset = df[(df["metric_name"] == metric) & (df["status"] == "ok")].copy()
    if method and "method" in subset.columns:
        subset = subset[subset["method"] == method]
    if subset.empty:
        click.echo(f"No ok results for metric {metric!r}", err=True)
        sys.exit(1)

    ascending = direction == "asc"
    subset = subset.sort_values("value", ascending=ascending).head(top)

    if output:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        subset.to_csv(output, index=False)
        click.echo(f"Wrote {len(subset)} ranked rows to {output}")

    cols = [c for c in ["sample_id", "method", "value", "unit", "status"] if c in subset.columns]
    click.echo(f"\nTop {len(subset)} samples by {metric} ({direction}):\n")
    click.echo(subset[cols].to_string(index=False))


# ---------------------------------------------------------------------------
# stats command
# ---------------------------------------------------------------------------


@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
@click.option("--method", help="Optional method name filter")
def stats(results_csv: str, method: str | None):
    """Compute summary statistics over all samples in results CSV."""
    df = pd.read_csv(results_csv)
    if method and "method" in df.columns:
        df = df[df["method"] == method]
    if df.empty:
        click.echo("No rows found matching criteria.")
        return

    group_cols = ["method", "metric_name"] if "method" in df.columns else ["metric_name"]
    click.echo("\nSummary statistics:\n")
    for keys, subset in df.groupby(group_cols, sort=True):
        ok = subset[subset["status"] == "ok"]["value"].dropna()
        n_ok = int(ok.count())
        n_tot = len(subset)
        if n_ok == 0:
            continue
        unit = (
            subset["unit"].dropna().iloc[0]
            if "unit" in subset.columns and not subset["unit"].dropna().empty
            else ""
        )
        label = f"[{keys[0]}] {keys[1]}" if isinstance(keys, tuple) else str(keys)
        mean = ok.mean()
        std = ok.std(ddof=1) if n_ok > 1 else 0.0
        med = ok.median()
        mn, mx = ok.min(), ok.max()
        click.echo(
            f"{label:44} n={n_ok}/{n_tot:<4} "
            f"mean={mean:8.3f} std={std:7.3f} med={med:8.3f} "
            f"[{mn:.3f}, {mx:.3f}] {unit}"
        )


# ---------------------------------------------------------------------------
# report command
# ---------------------------------------------------------------------------


@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), default="report.html", show_default=True)
@click.option("--title", default="ProtGauge Benchmark Report", show_default=True)
def report(results_csv: str, output: str, title: str):
    """Generate a self-contained HTML evaluation report from results CSV."""
    from protgauge.benchmark.report import generate_html_report

    df = pd.read_csv(results_csv)
    out = generate_html_report(df, output, title=title)
    click.echo(f"Wrote HTML report to {out}")


# ---------------------------------------------------------------------------
# presets command
# ---------------------------------------------------------------------------


@main.command()
def presets():
    """List all available presets."""
    ps = list_presets()
    click.echo(click.style("Available presets:", fg="cyan", bold=True))
    for name in ps:
        preset = load_preset(name)
        click.echo(f"  {name:24} {preset.description}")


if __name__ == "__main__":
    main()
