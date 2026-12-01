"""ProtGauge command-line interface.

Usage::

    protgauge metrics list
    protgauge metrics info <metric_name>
    protgauge score <predictions_dir> --metrics all
    protgauge score <predictions_dir> --preset protein_binder
    protgauge score <predictions_dir> --reference native.cif --metrics structure.*
"""
from __future__ import annotations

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

    # Group by category
    by_cat: dict[str, list] = {}
    for spec in specs:
        by_cat.setdefault(spec.category, []).append(spec)

    for cat in sorted(by_cat):
        click.echo(click.style(f"\n{cat}:", fg="cyan", bold=True))
        for spec in sorted(by_cat[cat], key=lambda s: s.name):
            direction = {"higher_better": "↑", "lower_better": "↓", "none": "-"}.get(
                spec.direction, ""
            )
            click.echo(f"  {spec.name:40} {direction:2} {spec.description}")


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
@click.option("--metrics", help="Comma-separated metric names or 'all'")
@click.option("--preset", help="Preset name (e.g., protein_binder, monomer)")
@click.option("--reference", type=click.Path(exists=True), help="Reference structure for comparison")
@click.option("--output", "-o", type=click.Path(), help="Output CSV path (default: results.csv)")
@click.option("--plugin", multiple=True, help="Path to custom metrics plugin file")
def score(
    predictions: str,
    metrics: str | None,
    preset: str | None,
    reference: str | None,
    output: str | None,
    plugin: tuple[str, ...],
):
    """
    Batch evaluate predictions in PREDICTIONS directory.

    PREDICTIONS can be a directory (will scan for PDB/CIF files) or a single structure file.
    """
    from protgauge import evaluate, load_metrics
    from protgauge.io import read_structure

    # Load custom plugins
    if plugin:
        for p in plugin:
            load_metrics(extra_paths=[p])

    # Resolve metric names
    metric_names: list[str] = []
    if preset:
        pr = load_preset(preset)
        metric_names = list(pr.metrics)
        click.echo(f"Using preset {preset!r} with {len(metric_names)} metrics.")
    elif metrics:
        if metrics.lower() == "all":
            registry = get_registry()
            registry.discover()
            metric_names = [s.name for s in registry.list()]
        else:
            metric_names = [m.strip() for m in metrics.split(",")]
    else:
        click.echo("Error: must specify --metrics or --preset.", err=True)
        sys.exit(1)

    # Collect prediction files
    pred_path = Path(predictions)
    if pred_path.is_dir():
        files = list(pred_path.glob("*.pdb")) + list(pred_path.glob("*.cif"))
    else:
        files = [pred_path]

    if not files:
        click.echo(f"No structure files found in {predictions}", err=True)
        sys.exit(1)

    click.echo(f"Found {len(files)} structure(s) to evaluate.")

    # Load reference if provided
    ref_struct = None
    if reference:
        ref_struct = read_structure(reference)
        click.echo(f"Loaded reference: {reference}")

    # Evaluate each
    results = []
    for fpath in files:
        sample_id = fpath.stem
        structure = read_structure(fpath)
        # TODO: also load confidence JSON if available
        try:
            res = evaluate(
                sample_id=sample_id,
                structure=structure,
                reference=ref_struct,
                metrics=metric_names,
            )
            results.extend(res)
        except Exception as e:
            click.echo(f"Error evaluating {fpath.name}: {e}", err=True)

    # Write output
    if not results:
        click.echo("No results collected.", err=True)
        sys.exit(1)

    df = pd.DataFrame([r.__dict__ for r in results])
    out_path = output or "results.csv"
    df.to_csv(out_path, index=False)
    click.echo(f"Wrote {len(results)} results to {out_path}")


# ---------------------------------------------------------------------------
# rank command (placeholder)
# ---------------------------------------------------------------------------

@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
@click.option("--metric", required=True, help="Metric name to rank by")
@click.option("--direction", type=click.Choice(["asc", "desc"]), default="desc")
def rank(results_csv: str, metric: str, direction: str):
    """Rank samples by a specific metric from results CSV."""
    df = pd.read_csv(results_csv)
    subset = df[df["metric_name"] == metric].copy()
    if subset.empty:
        click.echo(f"No results for metric {metric!r}", err=True)
        sys.exit(1)

    ascending = direction == "asc"
    subset = subset.sort_values("value", ascending=ascending)

    click.echo(f"\nTop samples by {metric} ({direction}):\n")
    click.echo(subset[["sample_id", "value", "unit", "status"]].to_string(index=False))


# ---------------------------------------------------------------------------
# stats command (placeholder)
# ---------------------------------------------------------------------------

@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
def stats(results_csv: str):
    """Compute summary statistics over all samples in results CSV."""
    df = pd.read_csv(results_csv)
    click.echo("\nSummary statistics by metric:\n")
    for metric_name in df["metric_name"].unique():
        subset = df[df["metric_name"] == metric_name]
        ok = subset[subset["status"] == "ok"]
        if ok.empty:
            continue
        mean = ok["value"].mean()
        std = ok["value"].std()
        unit = ok["unit"].iloc[0]
        click.echo(f"{metric_name:40} mean={mean:8.3f} std={std:8.3f} {unit}")


# ---------------------------------------------------------------------------
# report command (placeholder)
# ---------------------------------------------------------------------------

@main.command()
@click.argument("results_csv", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), default="report.html")
def report(results_csv: str, output: str):
    """Generate HTML evaluation report from results CSV."""
    click.echo(f"Generating HTML report from {results_csv} → {output}")
    click.echo("(HTML report generation not yet implemented)")


# ---------------------------------------------------------------------------
# benchmark command (placeholder)
# ---------------------------------------------------------------------------

@main.command()
def benchmark():
    """Run ProtGauge benchmark suite (upstream parity tests)."""
    click.echo("Running upstream parity benchmarks...")
    click.echo("(Benchmark suite not yet implemented)")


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
        click.echo(f"  {name:20} {preset.description}")


if __name__ == "__main__":
    main()
