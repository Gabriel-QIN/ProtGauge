# RFdiffusion Workflow

An end-to-end recipe for generating backbones with
[RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) and scoring them
with ProtGauge.

```
RFdiffusion backbones
      ↓  (ProteinMPNN / LigandMPNN)
sequences
      ↓  (AlphaFold2 / ColabFold / Boltz / Chai)
predicted structures + confidence
      ↓  protgauge score
metrics table
      ↓  protgauge rank / stats
shortlist for the wet lab
```

ProtGauge covers the last two stages. It does not generate or predict anything
itself.

## 1. Environment

```bash
conda create -n rfd_protgauge python=3.10 pytorch::pytorch torchvision \
  pytorch-cuda=12.1 -c pytorch -c nvidia -y
conda activate rfd_protgauge
```

### RFdiffusion

```bash
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion
pip install -e .
python scripts/download_models.py   # ~1.5 GB, one-time
cd ..
```

### ProtGauge

```bash
pip install "protgauge[bio]"
```

### Verify

```bash
python -c "from rf_diffusion.inference import Diffuser; print('RFdiffusion OK')"
python -c "import torch; print(torch.__version__, torch.cuda.is_available())"
protgauge metrics list | head
```

## 2. Monomer design

Generate:

```bash
python RFdiffusion/scripts/inference.py \
  --input_pdb structures/template.pdb \
  --output_dir outputs/monomer_designs \
  --num_designs 10
```

Score the whole directory:

```bash
protgauge score outputs/monomer_designs/ --preset monomer -o monomer.csv
```

Rank and summarise:

```bash
protgauge rank monomer.csv --metric developability.gravy --direction asc
protgauge stats monomer.csv
```

Adding developability on top of the fold quality metrics:

```bash
protgauge score outputs/monomer_designs/ --preset developability_full -o monomer_dev.csv
```

## 3. Protein–protein binder design

Prepare the target:

```bash
wget https://files.rcsb.org/download/1MBN.pdb -O structures/target.pdb
```

Generate binders:

```bash
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --target_pdb structures/target.pdb \
  --binder_len 50-100 \
  --output_dir outputs/binders \
  --num_designs 20
```

After sequence design and structure prediction, score the complexes:

```bash
protgauge score predictions/binders/ --preset protein_binder -o binders.csv
protgauge rank binders.csv --metric confidence.iptm --direction desc
```

To include confidence metrics such as pDockQ and ipSAE, load the predictor
output through an adapter:

```python
from pathlib import Path
import pandas as pd
from protgauge import evaluate
from protgauge.adapters import load_colabfold_confidence

rows = []
for pdb in sorted(Path("predictions/binders").glob("*.pdb")):
    confidence = load_colabfold_confidence(pdb.with_suffix(".json"))
    results = evaluate(
        sample_id=pdb.stem,
        structure=str(pdb),
        confidence=confidence,
        target_chains=["A"],
        binder_chains=["B"],
        metrics="protein_binder",
    )
    rows.extend(r.__dict__ for r in results)

df = pd.DataFrame(rows)
df.to_csv("binders_full.csv", index=False)
```

Adapters are available for ColabFold, AlphaFold3, Boltz-1, Chai-1 and
Protenix — see [Python API](Python-API).

## 4. Motif scaffolding

```bash
python RFdiffusion/scripts/inference.py \
  --input_pdb motifs/site.pdb \
  --contigmap.contigs "10-40/A163-181/10-40" \
  --output_dir outputs/scaffolds \
  --num_designs 20
```

Score against the motif:

```python
results = evaluate(
    sample_id="scaffold_001",
    structure="outputs/scaffolds/scaffold_001.pdb",
    motif="motifs/site.pdb",
    metrics="motif_scaffolding",
)
```

The `motif_scaffolding` preset covers motif RMSD, success rate and side-chain
chi deviation. See [Presets](Presets).

## 5. Ligand, metal and nucleic-acid binders

| Design type | Preset | Extra context |
|---|---|---|
| Small-molecule binder | `ligand_binder` | `ligand=` path to the ligand SDF/PDB, `ligand_chains=` |
| Metal-ion binder | `full` or `metal.*` | metal present in the structure |
| DNA/RNA binder | `full` or `nucleic_acid.*` | nucleic-acid chains in the structure |

```bash
protgauge score outputs/ligand_binders/ --preset ligand_binder -o ligand.csv
```

## 6. Batch loop

```python
#!/usr/bin/env python
"""Generate -> evaluate -> report, one iteration at a time."""
import subprocess
from pathlib import Path

import pandas as pd
from protgauge import evaluate


def generate(iteration: int, n: int = 10) -> Path:
    out = Path(f"outputs/iteration_{iteration}")
    subprocess.run(
        ["python", "RFdiffusion/scripts/inference.py",
         "--output_dir", str(out), "--num_designs", str(n)],
        check=True,
    )
    return out


def score(directory: Path) -> pd.DataFrame:
    rows = []
    for pdb in sorted(directory.glob("*.pdb")):
        for r in evaluate(sample_id=pdb.stem, structure=str(pdb), metrics="monomer"):
            rows.append(r.__dict__)
    return pd.DataFrame(rows)


for iteration in range(5):
    print(f"=== iteration {iteration + 1} ===")
    df = score(generate(iteration))
    ok = df[df.status == "ok"]
    print(ok.groupby("metric_name")["value"].describe()[["mean", "std"]])
```

Failures never abort the loop: a metric that cannot run returns a result with a
non-`ok` `status` and an `error_message`.

## 7. Picking winners

Filtering and Pareto selection are plain pandas on the results table:

```python
import pandas as pd

df = pd.read_csv("binders.csv")
wide = df[df.status == "ok"].pivot(index="sample_id", columns="metric_name", values="value")

shortlist = wide[
    (wide["confidence.iptm"] > 0.7)
    & (wide["developability.net_charge"].between(-2, 2))
    & (wide["developability.sasa_nonpolar_fraction"] < 0.45)
]
print(shortlist.sort_values("confidence.iptm", ascending=False).head(10))
```

Thresholds per design problem are collected in the [Design Guide](Design-Guide)
and [Best Practices](Best-Practices).

## Troubleshooting

**CUDA out of memory** — lower `--num_designs` and the batch size, or shorten
the designs. ProtGauge itself is CPU-only.

**Metrics come back `missing_input`** — the context lacked something the metric
needs (a reference structure, a confidence record, a ligand). This is expected
when you score a bare backbone; supply the field or drop the metric.

**Metrics come back `dependency_error`** — an optional dependency is missing.
Install the relevant extra, e.g. `pip install "protgauge[bio]"` or
`pip install "protgauge[all]"`. See [Installation](Installation).

**A whole metric module is missing** — check the discovery warnings on import.
A duplicate metric name makes the entire module fail to load; see
[Adding Metrics](Adding-Metrics).

## References

* RFdiffusion — Watson et al., *Nature* 620, 1089–1100 (2023).
  <https://github.com/RosettaCommons/RFdiffusion>
* ProteinMPNN — Dauparas et al., *Science* 378, 49–56 (2022).
* Issues with this workflow: <https://github.com/Gabriel-QIN/ProtGauge/issues>
