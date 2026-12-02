# ProtGauge Examples

Five runnable scripts plus a few small test structures. Full documentation
lives in the [wiki](https://github.com/Gabriel-QIN/ProtGauge/wiki/Examples).

```bash
pip install -e ".[bio]"
```

| Script | Arguments | What it shows |
|---|---|---|
| `basic_sequence.py` | none | Sequence-only metrics via `evaluate(sequence=...)` |
| `confidence_preset.py` | none | Mock `ConfidenceRecord` + the `protein_binder` preset |
| `developability_batch.py` | none | Batch developability scoring over `test_structures/`, writes CSV and plots |
| `comprehensive_design_evaluator.py` | `<pdb> [--type …] [--target …] [--sample-id …] [--output-csv …]` | Per-design report by design type |
| `rfd_full_pipeline.py` | `[--designs_per_type N] [--output DIR] [--types …]` | RFdiffusion generation → ProtGauge evaluation |

```bash
python examples/basic_sequence.py
python examples/comprehensive_design_evaluator.py examples/test_structures/1qys.pdb --type monomer
```

## Test structures

| File | Description |
|---|---|
| `1qys.pdb` | Top7, de novo designed monomer |
| `1YCR.pdb` | MDM2 + p53 peptide, two-chain interface |
| `2KL8.pdb` | De novo designed monomer (NMR) |
| `nickel_symmetric_motif.pdb` | Symmetric histidine metal-binding motif |

## Guides

| Topic | Page |
|---|---|
| Installation | [Installation](https://github.com/Gabriel-QIN/ProtGauge/wiki/Installation) |
| Choosing metrics | [Design Guide](https://github.com/Gabriel-QIN/ProtGauge/wiki/Design-Guide) |
| RFdiffusion pipeline | [RFdiffusion Workflow](https://github.com/Gabriel-QIN/ProtGauge/wiki/RFdiffusion-Workflow) |
| End-to-end campaign | [Workflow Tutorial](https://github.com/Gabriel-QIN/ProtGauge/wiki/Workflow-Tutorial) |
