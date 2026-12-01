"""
PoseBusters bridge: physical validity checks for small-molecule poses.

Wraps PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters).
Returns individual check results as a dict metric.
"""
from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.core.result import MetricResult


@register_metric(
    MetricSpec(
        name="ligand.pb_valid",
        category="ligand",
        description="PoseBusters overall validity (all checks pass)",
        version="1.0.0",
        unit="bool",
        direction="higher_better",
        requires=("ligand",),
        scope="ligand",
        source="PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters)",
        tags=("ligand", "posebusters"),
    )
)
def pb_valid(ctx: EvaluationContext) -> float:
    df = _run_posebusters(ctx)
    return float(bool(df.all(axis=None)))


@register_metric(
    MetricSpec(
        name="ligand.pb_check_count",
        category="ligand",
        description="Number of PoseBusters checks that pass",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("ligand",),
        scope="ligand",
        source="PoseBusters (BSD-3-Clause, github.com/maabuu/posebusters)",
        tags=("ligand",),
    )
)
def pb_check_count(ctx: EvaluationContext) -> float:
    df = _run_posebusters(ctx)
    return float(df.sum(axis=None))


def _run_posebusters(ctx: EvaluationContext):
    try:
        from posebusters import PoseBusters
    except ImportError as exc:
        raise DependencyNotInstalledError("posebusters", "posebusters") from exc

    mol = ctx.ligand
    if mol is None:
        raise ValueError("ligand is None")

    buster = PoseBusters(config="mol")
    try:
        df = buster.bust([mol], full_report=False)
        return df
    except TypeError:
        # Older API: bust takes a file path
        import tempfile, os
        from rdkit.Chem import AllChem
        with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as tmp:
            path = tmp.name
        try:
            w = AllChem.SDWriter(path)
            w.write(mol)
            w.close()
            df = buster.bust([path], full_report=False)
        finally:
            os.unlink(path)
        return df
