"""Unit and integration tests for batch benchmark evaluation and CLI."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from click.testing import CliRunner

from protgauge.adapters import auto_load_confidence, find_confidence_for_structure
from protgauge.benchmark import (
    BenchmarkRunner,
    discover_benchmark_samples,
    evaluate_benchmark,
)
from protgauge.cli import main as cli_main

_TEST_STRUCTS = Path(__file__).resolve().parents[2] / "examples" / "test_structures"


def test_auto_load_and_find_confidence(tmp_path: Path):
    pdb = tmp_path / "design_1.pdb"
    pdb.write_text("HEADER\n", encoding="utf-8")
    scores = tmp_path / "design_1_scores.json"
    scores.write_text(
        json.dumps({"plddt": [80.0, 90.0, 85.0], "ptm": 0.88, "iptm": 0.72}),
        encoding="utf-8",
    )
    pae = tmp_path / "design_1_pae.json"
    pae.write_text(json.dumps({"pae": [[1.0, 2.0], [2.0, 1.0]]}), encoding="utf-8")

    found_c, found_p = find_confidence_for_structure(pdb)
    assert found_c == scores
    assert found_p == pae

    rec = auto_load_confidence(found_c, pae_path=found_p)
    assert rec.ptm == 0.88
    assert rec.iptm == 0.72
    assert rec.pae is not None and rec.pae.shape == (2, 2)


def test_discover_multi_method_and_manifest(tmp_path: Path):
    m1 = tmp_path / "method_a"
    m2 = tmp_path / "method_b"
    m1.mkdir()
    m2.mkdir()
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", m1 / "s1.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", m2 / "s2.pdb")

    samples = discover_benchmark_samples(tmp_path, multi_method=True)
    assert len(samples) == 2
    assert {s.method for s in samples} == {"method_a", "method_b"}

    manifest = tmp_path / "manifest.csv"
    manifest.write_text(
        "sample_id,structure_path,method,binder_chains,target_chains\n"
        "s1,method_a/s1.pdb,method_a,A,\n"
        "s2,method_b/s2.pdb,method_b,A,\n",
        encoding="utf-8",
    )
    msamples = discover_benchmark_samples(manifest)
    assert len(msamples) == 2
    assert msamples[0].binder_chains == ("A",)
    assert msamples[0].structure_path.exists()


def test_benchmark_runner_and_save(tmp_path: Path):
    in_dir = tmp_path / "inputs"
    in_dir.mkdir()
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", in_dir / "d1.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", in_dir / "d2.pdb")
    # Also test corrupt file resilience
    (in_dir / "bad.pdb").write_text("NOT A VALID PDB", encoding="utf-8")

    # Add confidence JSON for d1
    (in_dir / "d1_scores.json").write_text(
        json.dumps({"plddt": [85.0, 90.0, 88.0], "ptm": 0.91}), encoding="utf-8"
    )

    out_dir = tmp_path / "out"
    res = evaluate_benchmark(
        in_dir,
        metrics=[
            "sequence.length",
            "confidence.mean_plddt",
            "structure.clashscore",
            "structure.ramachandran_favored_fraction",
        ],
        output_dir=out_dir,
        n_workers=2,
    )
    assert len(res.samples) == 3
    assert not res.long_df.empty
    assert not res.wide_df.empty
    assert not res.summary_df.empty
    assert "default" in res.batch_metrics
    assert res.batch_metrics["default"]["n_samples"] == 3.0

    for fname in (
        "results_long.csv",
        "results_wide.csv",
        "summary.csv",
        "summary.json",
        "report.html",
    ):
        assert (out_dir / fname).is_file()
    html_text = (out_dir / "report.html").read_text(encoding="utf-8")
    assert "ProtGauge Benchmark Report" in html_text
    assert "structure.clashscore" in html_text


def test_benchmark_runner_ref_cache_and_designability(tmp_path: Path):
    pdb = _TEST_STRUCTS / "2KL8.pdb"
    samples = discover_benchmark_samples(pdb, reference=pdb)
    runner = BenchmarkRunner(metrics=["designability.scrmsd", "designability.designable"])
    res = runner.run(samples)
    assert res.batch_metrics["default"]["designability_rate"] == 1.0


def test_cli_benchmark_score_stats_rank_report(tmp_path: Path):
    in_dir = tmp_path / "preds"
    in_dir.mkdir()
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", in_dir / "m1.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", in_dir / "m2.pdb")

    runner = CliRunner()
    bench_out = tmp_path / "bench"
    r1 = runner.invoke(
        cli_main,
        ["benchmark", str(in_dir), "--preset", "monomer", "--output-dir", str(bench_out)],
    )
    assert r1.exit_code == 0, r1.output
    long_csv = bench_out / "results_long.csv"
    assert long_csv.is_file()
    assert (bench_out / "report.html").is_file()

    r2 = runner.invoke(cli_main, ["stats", str(long_csv)])
    assert r2.exit_code == 0, r2.output
    assert "sequence.length" in r2.output

    r3 = runner.invoke(
        cli_main,
        ["rank", str(long_csv), "--metric", "structure.clashscore", "--direction", "asc"],
    )
    assert r3.exit_code == 0, r3.output

    html_out = tmp_path / "custom_report.html"
    r4 = runner.invoke(cli_main, ["report", str(long_csv), "-o", str(html_out)])
    assert r4.exit_code == 0, r4.output
    assert html_out.is_file()

    score_csv = tmp_path / "score_long.csv"
    wide_csv = tmp_path / "score_wide.csv"
    r5 = runner.invoke(
        cli_main,
        [
            "score",
            str(in_dir),
            "--metrics",
            "sequence.length,structure.clashscore",
            "-o",
            str(score_csv),
            "--wide-output",
            str(wide_csv),
        ],
    )
    assert r5.exit_code == 0, r5.output
    assert score_csv.is_file()
    assert wide_csv.is_file()
