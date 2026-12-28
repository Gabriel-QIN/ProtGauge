"""Regression and algorithmic parity tests for ProtGauge v1.3.0 upgrades.

Verifies:
- DockQ LRMSD superposes receptor (target) and measures binder (ligand) RMSD.
- Iterative Zhang-Skolnick TM-score ignores a displaced flexible tail.
- Nucleic acid twist/rise/slide recover real B-DNA and A-DNA geometry.
- Surface-normal shape complementarity (Sc) distinguishes bound vs separated chains.
- Real-format AF3, Boltz, Chai, and ESMFold adapters parse JSON/NPZ/B-factor outputs.
- Batch benchmark computes structural clustering diversity, bootstrap 95% CI,
  and Mann-Whitney U cross-method comparisons.
"""

from __future__ import annotations

import copy
import json
import shutil
from pathlib import Path

import numpy as np
from Bio.PDB import Atom, Chain, Model, PDBParser, Residue, Structure

from protgauge.adapters import (
    auto_load_confidence,
    load_alphafold3_confidence,
    load_boltz_confidence,
    load_chai_confidence,
    load_esmfold_confidence,
)
from protgauge.benchmark import evaluate_benchmark
from protgauge.core.context import EvaluationContext
from protgauge.geometry.alignment import tm_score
from protgauge.metrics.interface.quality import shape_complementarity
from protgauge.metrics.nucleic_acid.helix_parameters import _get_base_pair_parameters
from protgauge.metrics.structure.dockq import compute_dockq

_TEST_STRUCTS = Path(__file__).resolve().parents[2] / "examples" / "test_structures"


def test_dockq_lrmsd_measures_binder_shift_after_receptor_alignment():
    ref = PDBParser(QUIET=True).get_structure("ref", str(_TEST_STRUCTS / "1YCR.pdb"))
    mod = copy.deepcopy(ref)
    # Translate binder chain B by 5.0 Å along X while keeping receptor chain A fixed
    shift = np.array([5.0, 0.0, 0.0], dtype=float)
    for atom in mod[0]["B"].get_atoms():
        atom.set_coord(atom.coord + shift)

    res = compute_dockq(mod, ref, binder_chains=("B",), target_chains=("A",))
    assert abs(res["lrmsd"] - 5.0) < 0.05, f"Expected LRMSD ~5.0 Å, got {res['lrmsd']}"
    assert res["fnat"] < 1.0
    assert res["dockq"] < 0.9


def test_tm_score_iterative_alignment_handles_flexible_tail():
    rng = np.random.default_rng(7)
    n_core = 50
    n_tail = 10
    ref = np.cumsum(rng.normal(scale=2.0, size=(n_core + n_tail, 3)), axis=0)
    pred = ref.copy()
    # Swing the C-terminal tail 25 Å away while core stays identical
    pred[n_core:] += np.array([25.0, 0.0, 0.0])

    assert tm_score(ref, ref) == 1.0
    score = tm_score(pred, ref)
    assert score > 0.80, f"Iterative TM-score should stay high on conserved core, got {score}"

    # Verify short-length guard (norm_len <= 15) produces real float
    short_score = tm_score(ref[:10], ref[:10], length=10)
    assert isinstance(short_score, float) and short_score == 1.0


def _make_helix_dna(twist_deg: float, rise_ang: float, radius: float = 9.0, n_bp: int = 8):
    struct = Structure.Structure("dna")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    names = ["DA", "DG", "DC", "DT"]
    for i in range(n_bp):
        res = Residue.Residue((" ", i + 1, " "), names[i % 4], "")
        theta = np.radians(i * twist_deg)
        z = i * rise_ang
        res.add(
            Atom.Atom(
                "P",
                np.array([radius * np.cos(theta), radius * np.sin(theta), z]),
                0,
                0,
                0,
                "P",
                None,
                "P",
            )
        )
        for aname, dx, dy in [("N1", 0.5, 0.0), ("C4", -0.5, 0.0), ("C6", 0.0, 0.0)]:
            res.add(Atom.Atom(aname, np.array([dx, dy, z]), 0, 0, 0, "C", None, "C"))
        chain.add(res)
    model.add(chain)
    struct.add(model)
    return struct


def test_nucleic_acid_helix_parameters_distinguish_b_and_a_dna():
    b_dna = _get_base_pair_parameters(_make_helix_dna(twist_deg=36.0, rise_ang=3.4))
    a_dna = _get_base_pair_parameters(_make_helix_dna(twist_deg=32.7, rise_ang=2.56))

    assert abs(b_dna["twist"] - 36.0) < 0.2
    assert abs(b_dna["rise"] - 3.4) < 0.05
    assert b_dna["slide"] < 0.05

    assert abs(a_dna["twist"] - 32.7) < 0.2
    assert abs(a_dna["rise"] - 2.56) < 0.05
    assert a_dna["twist"] < b_dna["twist"]


def test_shape_complementarity_bound_vs_separated():
    bound = PDBParser(QUIET=True).get_structure("bound", str(_TEST_STRUCTS / "1YCR.pdb"))
    ctx_bound = EvaluationContext(
        sample_id="bound",
        structure=bound,
        binder_chains=("B",),
        target_chains=("A",),
    )
    sc_bound = shape_complementarity(ctx_bound)
    assert 0.2 < sc_bound <= 1.0

    separated = copy.deepcopy(bound)
    for atom in separated[0]["B"].get_atoms():
        atom.set_coord(atom.coord + np.array([30.0, 0.0, 0.0]))
    ctx_sep = EvaluationContext(
        sample_id="sep",
        structure=separated,
        binder_chains=("B",),
        target_chains=("A",),
    )
    assert shape_complementarity(ctx_sep) == 0.0


def test_real_format_adapters(tmp_path: Path):
    # AlphaFold3 split files with atom -> residue aggregation
    af3_conf = tmp_path / "job_confidences.json"
    af3_sum = tmp_path / "job_summary_confidences.json"
    af3_conf.write_text(
        json.dumps(
            {
                "atom_plddts": [80.0, 90.0, 70.0, 60.0],
                "atom_chain_ids": ["A", "A", "B", "B"],
                "atom_res_ids": [1, 1, 1, 1],
                "token_chain_ids": ["A", "B"],
                "pae": [[0.5, 5.0], [5.0, 0.5]],
            }
        ),
        encoding="utf-8",
    )
    af3_sum.write_text(
        json.dumps({"ptm": 0.86, "iptm": 0.74, "ranking_score": 0.81}),
        encoding="utf-8",
    )
    rec_af3 = load_alphafold3_confidence(af3_conf)
    assert rec_af3.ptm == 0.86 and rec_af3.iptm == 0.74
    assert np.allclose(rec_af3.plddt, [85.0, 65.0])
    assert rec_af3.chain_to_residue_indices == {"A": [0], "B": [1]}
    assert rec_af3.metadata["ranking_score"] == 0.81

    # Boltz JSON + companion NPZ
    boltz_json = tmp_path / "confidence_m1.json"
    boltz_json.write_text(
        json.dumps({"confidence_score": 0.79, "ptm": 0.82, "iptm": 0.68}),
        encoding="utf-8",
    )
    np.savez(tmp_path / "plddt_m1.npz", plddt=np.array([0.8, 0.9, 0.85]))
    np.savez(tmp_path / "pae_m1.npz", pae=np.array([[1.0, 2.0], [2.0, 1.0]]))
    rec_boltz = load_boltz_confidence(boltz_json)
    assert rec_boltz.ptm == 0.82 and rec_boltz.iptm == 0.68
    assert rec_boltz.plddt.shape == (3,)
    assert rec_boltz.pae is not None and rec_boltz.pae.shape == (2, 2)

    # Chai-1 NPZ via auto_load_confidence
    chai_npz = tmp_path / "scores.model_idx_0.npz"
    np.savez(
        chai_npz,
        ptm=np.array([0.9]),
        iptm=np.array([0.75]),
        aggregate_score=np.array([0.78]),
        plddt=np.array([88.0, 92.0]),
    )
    rec_chai = auto_load_confidence(chai_npz)
    assert abs(rec_chai.ptm - 0.9) < 1e-6
    assert abs(rec_chai.iptm - 0.75) < 1e-6
    assert len(rec_chai.plddt) == 2
    chai_direct = load_chai_confidence(chai_npz)
    assert chai_direct.metadata["aggregate_score"] == rec_chai.metadata["aggregate_score"]

    # ESMFold B-factor adapter
    rec_esm = load_esmfold_confidence(_TEST_STRUCTS / "2KL8.pdb")
    assert rec_esm.plddt.size > 0
    assert "A" in rec_esm.chain_to_residue_indices
    assert auto_load_confidence(_TEST_STRUCTS / "2KL8.pdb").metadata["source"] == "ESMFold/B-factor"


def test_benchmark_clustering_ci_and_mannwhitney(tmp_path: Path):
    m1 = tmp_path / "method_a"
    m2 = tmp_path / "method_b"
    m1.mkdir()
    m2.mkdir()
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", m1 / "a1.pdb")
    shutil.copy(_TEST_STRUCTS / "2KL8.pdb", m1 / "a2.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", m1 / "a3.pdb")

    shutil.copy(_TEST_STRUCTS / "1qys.pdb", m2 / "b1.pdb")
    shutil.copy(_TEST_STRUCTS / "1YCR.pdb", m2 / "b2.pdb")
    shutil.copy(_TEST_STRUCTS / "1qys.pdb", m2 / "b3.pdb")

    out_dir = tmp_path / "out"
    res = evaluate_benchmark(
        tmp_path,
        metrics=["sequence.length", "structure.clashscore"],
        multi_method=True,
        output_dir=out_dir,
    )
    # Structural diversity clustering should be populated for both methods
    assert "n_structural_clusters" in res.batch_metrics["method_a"]
    assert "structural_diversity" in res.batch_metrics["method_a"]
    assert "mean_pairwise_tm_score" in res.batch_metrics["method_a"]

    # Bootstrap 95% CI columns populated when n_ok >= 3
    assert "ci95_low" in res.summary_df.columns
    assert "ci95_high" in res.summary_df.columns
    assert res.summary_df["ci95_low"].notna().any()

    # Mann-Whitney U comparisons generated and saved
    assert not res.comparisons_df.empty
    assert (out_dir / "comparisons.csv").is_file()
    html_text = (out_dir / "report.html").read_text(encoding="utf-8")
    assert "Statistical Method Comparison (Mann-Whitney U)" in html_text
    assert "95% CI" in html_text


def test_wc_base_pairing_and_duplex_grooves():
    from protgauge.metrics.nucleic_acid.base_pairing import base_pairing_fraction
    from protgauge.metrics.nucleic_acid.groove_geometry import (
        major_groove_width,
        minor_groove_width,
    )

    struct = Structure.Structure("duplex")
    model = Model.Model(0)
    c_a = Chain.Chain("A")
    c_b = Chain.Chain("B")
    seq_a = ["DA", "DC", "DG", "DT", "DA", "DG"]
    seq_b = ["DT", "DG", "DC", "DA", "DT", "DC"]

    for i in range(6):
        theta = np.radians(i * 36.0)
        z = i * 3.4
        # Strand A base center at (-3, 0, z) rotated; Strand B at (+3, 0, z) -> 6.0 Å WC distance
        ra = Residue.Residue((" ", i + 1, " "), seq_a[i], "")
        pa = np.array([9.0 * np.cos(theta), 9.0 * np.sin(theta), z])
        ba = np.array([-3.0 * np.cos(theta), -3.0 * np.sin(theta), z])
        ra.add(Atom.Atom("P", pa, 0, 0, 0, "P", None, "P"))
        ra.add(Atom.Atom("N1", ba, 0, 0, 0, "N", None, "N"))
        c_a.add(ra)

        rb = Residue.Residue((" ", i + 1, " "), seq_b[i], "")
        pb = np.array([9.0 * np.cos(theta + 2.4), 9.0 * np.sin(theta + 2.4), z])
        bb = np.array([3.0 * np.cos(theta), 3.0 * np.sin(theta), z])
        rb.add(Atom.Atom("P", pb, 0, 0, 0, "P", None, "P"))
        rb.add(Atom.Atom("N1", bb, 0, 0, 0, "N", None, "N"))
        c_b.add(rb)

    model.add(c_a)
    model.add(c_b)
    struct.add(model)

    ctx = EvaluationContext(sample_id="duplex", structure=struct)
    assert base_pairing_fraction(ctx) == 1.0
    maj = major_groove_width(ctx)
    min_w = minor_groove_width(ctx)
    assert maj > min_w >= 5.0


def test_fold_novelty_real_fingerprint_similarity():
    from protgauge.metrics.novelty.sequence_novelty import fold_novelty_score

    # Identical numeric fingerprint -> novelty 0.0
    ctx_same = EvaluationContext(
        sample_id="n1",
        sequence="MAKTVL",
        metadata={
            "query_fold_fingerprint": [1.0, 0.0, 0.0],
            "known_fold_fingerprints": [[1.0, 0.0, 0.0]],
        },
    )
    assert abs(fold_novelty_score(ctx_same) - 0.0) < 1e-6

    # Orthogonal fingerprint -> novelty 1.0
    ctx_diff = EvaluationContext(
        sample_id="n2",
        sequence="MAKTVL",
        metadata={
            "query_fold_fingerprint": [1.0, 0.0, 0.0],
            "known_fold_fingerprints": [[0.0, 1.0, 0.0]],
        },
    )
    assert abs(fold_novelty_score(ctx_diff) - 1.0) < 1e-6
