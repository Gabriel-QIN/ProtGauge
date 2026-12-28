"""Unit tests for the protein design pipeline integration layer."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from click.testing import CliRunner

import protgauge
from protgauge.cli import main as cli_main
from protgauge.pipeline import DesignScorer, filter_designs, parse_filter_rule

_TEST_STRUCTS = Path(__file__).resolve().parents[2] / "examples" / "test_structures"


def test_evaluate_accepts_file_paths_and_auto_confidence():
    pdb = _TEST_STRUCTS / "2KL8.pdb"
    results = protgauge.evaluate(
        structure=str(pdb),
        reference=pdb,
        confidence="auto",
        metrics=["sequence.length", "designability.scrmsd", "confidence.mean_plddt"],
    )
    by_name = {r.metric_name: r for r in results}
    assert by_name["sequence.length"].status == "ok"
    assert by_name["sequence.length"].value > 0
    assert by_name["designability.scrmsd"].status == "ok"
    assert by_name["designability.scrmsd"].value < 1e-4
    assert by_name["confidence.mean_plddt"].status == "ok"
    assert by_name["sequence.length"].sample_id == "2KL8"


def test_design_scorer_and_passes(tmp_path: Path):
    pdb1 = tmp_path / "d1.pdb"
    pdb2 = tmp_path / "d2.pdb"
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", pdb1)
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", pdb2)

    scorer = DesignScorer(
        metrics=["sequence.length", "structure.clashscore", "designability.scrmsd"],
        reference=pdb1,
    )
    s1 = scorer.score(pdb1)
    assert "sequence.length" in s1 and "designability.scrmsd" in s1
    assert scorer.passes(s1, {"designability.scrmsd": "<= 1.0", "sequence.length": ">= 10"})
    assert not scorer.passes(s1, ["designability.scrmsd < -1.0"])

    df = scorer.score_many([pdb1, pdb2], n_workers=2)
    assert len(df) == 2
    assert "sample_id" in df.columns

    filtered = filter_designs(
        df,
        criteria={"sequence.length": "> 0"},
        sort_by="structure.clashscore",
        ascending=True,
        top=1,
    )
    assert len(filtered) == 1


def test_parse_filter_rule():
    assert parse_filter_rule("confidence.iptm >= 0.7") == ("confidence.iptm", ">=", 0.7)
    assert parse_filter_rule("designability.scrmsd<=2") == ("designability.scrmsd", "<=", 2.0)


def test_cli_score_json_and_filter_copy(tmp_path: Path):
    preds = tmp_path / "preds"
    preds.mkdir()
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", preds / "c1.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", preds / "c2.pdb")

    runner = CliRunner()
    # Single-file JSON stdout mode (suitable for Nextflow/Snakemake/jq)
    r_json = runner.invoke(
        cli_main,
        ["score", str(preds / "c1.pdb"), "--metrics", "sequence.length", "--format", "json"],
    )
    assert r_json.exit_code == 0, r_json.output
    data = json.loads(r_json.output)
    assert data["sample_id"] == "c1"
    assert data["sequence.length"] > 0

    # Score directory -> filter -> copy winning PDBs
    csv_out = tmp_path / "res.csv"
    r_score = runner.invoke(
        cli_main,
        [
            "score",
            str(preds),
            "--metrics",
            "sequence.length,structure.clashscore",
            "-o",
            str(csv_out),
        ],
    )
    assert r_score.exit_code == 0, r_score.output

    selected_csv = tmp_path / "selected.csv"
    selected_pdbs = tmp_path / "winners"
    r_flt = runner.invoke(
        cli_main,
        [
            "filter",
            str(csv_out),
            "--where",
            "sequence.length > 0",
            "--sort-by",
            "structure.clashscore",
            "--direction",
            "asc",
            "--top",
            "1",
            "--copy-structures",
            str(preds),
            str(selected_pdbs),
            "-o",
            str(selected_csv),
        ],
    )
    assert r_flt.exit_code == 0, r_flt.output
    assert selected_csv.is_file()
    assert len(list(selected_pdbs.glob("*.pdb"))) == 1
