"""Novelty metrics: sequence identity to known databases.

For full functionality requires MMseqs2 or BLAST installed on PATH.
Falls back to a placeholder `missing_input` when neither is available.

Ported from: PXDesignBench (Apache-2.0) novelty scoring.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import DependencyNotInstalledError, MissingInputError


def _mmseqs_max_identity(query_seq: str, db_path: str | None) -> float:
    """Run MMseqs2 easy-search against *db_path* and return max sequence identity."""
    if shutil.which("mmseqs") is None:
        raise DependencyNotInstalledError(
            "mmseqs2",
            "pip install mmseqs2  # or install via conda: conda install -c bioconda mmseqs2",
        )
    if db_path is None:
        raise MissingInputError("novelty.db_path (path to MMseqs2 database)")

    with tempfile.TemporaryDirectory() as tmp:
        query_fasta = Path(tmp) / "query.fasta"
        result_tsv = Path(tmp) / "result.tsv"
        query_fasta.write_text(f">query\n{query_seq}\n")

        subprocess.run(
            [
                "mmseqs",
                "easy-search",
                str(query_fasta),
                str(db_path),
                str(result_tsv),
                str(Path(tmp) / "mmseqs_tmp"),
                "--format-output",
                "query,target,pident",
                "-s",
                "7.5",
                "--threads",
                "4",
            ],
            check=True,
            capture_output=True,
        )

        lines = result_tsv.read_text().strip().splitlines()
        if not lines:
            return 0.0
        pidents = []
        for line in lines:
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    pidents.append(float(parts[2]))
                except ValueError:
                    pass
        return max(pidents) / 100.0 if pidents else 0.0


@register_metric(
    MetricSpec(
        name="novelty.max_identity_to_pdb",
        category="novelty",
        description=(
            "Maximum sequence identity to any sequence in the PDB (via MMseqs2). "
            "Requires ctx.properties['novelty.db_path'] pointing to an MMseqs2 PDB database."
        ),
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench (Apache-2.0) / MMseqs2",
        tags=("design",),
    )
)
def max_identity_to_pdb(ctx: EvaluationContext) -> float:
    """Max sequence identity to any PDB sequence via MMseqs2."""
    if not ctx.sequence:
        raise MissingInputError("sequence")
    db_path = ctx.properties.get("novelty.db_path")
    return _mmseqs_max_identity(ctx.sequence, db_path)


@register_metric(
    MetricSpec(
        name="novelty.is_novel",
        category="novelty",
        description="1.0 if max PDB identity < threshold (default 0.3), else 0.0",
        version="1.0.0",
        unit="bool",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
        tags=("design",),
    )
)
def is_novel(ctx: EvaluationContext) -> float:
    threshold: float = ctx.properties.get("novelty.threshold", 0.3)
    identity = max_identity_to_pdb(ctx)
    return 1.0 if identity < threshold else 0.0
