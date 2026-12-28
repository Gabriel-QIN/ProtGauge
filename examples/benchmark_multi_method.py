"""Example: multi-method batch benchmark evaluation with HTML report.

Demonstrates how to compare multiple protein-design methods using
``evaluate_benchmark()``, inspect bootstrap 95% confidence intervals,
structural TM-score clustering diversity, and Mann-Whitney U statistical
comparisons, and save CSV/JSON/HTML outputs.

Usage::

    python examples/benchmark_multi_method.py
"""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

from protgauge import evaluate_benchmark

EXAMPLE_DIR = Path(__file__).resolve().parent / "test_structures"


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        method_a = tmp_path / "method_a"
        method_b = tmp_path / "method_b"
        method_a.mkdir()
        method_b.mkdir()

        # Populate two mock methods with example structures
        shutil.copy(EXAMPLE_DIR / "2KL8.pdb", method_a / "design_1.pdb")
        shutil.copy(EXAMPLE_DIR / "1qys.pdb", method_a / "design_2.pdb")
        shutil.copy(EXAMPLE_DIR / "1YCR.pdb", method_b / "design_1.pdb")
        shutil.copy(EXAMPLE_DIR / "2KL8.pdb", method_b / "design_2.pdb")

        out_dir = Path("benchmark_results_example")
        result = evaluate_benchmark(
            tmp_path,
            metrics="monomer",
            multi_method=True,
            n_workers=2,
            output_dir=out_dir,
        )

        print("=== Batch / Ensemble Metrics ===")
        for method, metrics in result.batch_metrics.items():
            print(method, metrics)

        print("\n=== Summary (first 10 rows) ===")
        print(
            result.summary_df[
                ["method", "metric_name", "mean", "std", "ci95_low", "ci95_high"]
            ].head(10)
        )

        if not result.comparisons_df.empty:
            print("\n=== Mann-Whitney U Comparisons ===")
            print(
                result.comparisons_df[
                    ["metric_name", "mean_a", "mean_b", "p_value", "significant_005"]
                ]
            )

        print(f"\nSaved full results and HTML report to: {out_dir.resolve()}")


if __name__ == "__main__":
    main()
