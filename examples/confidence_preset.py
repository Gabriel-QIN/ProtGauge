"""ProtGauge example: preset-based confidence evaluation."""
import numpy as np
from protgauge import evaluate, load_metrics
from protgauge.adapters import ConfidenceRecord
from protgauge.presets import load_preset

load_metrics()

# Simulate a mock confidence record (as returned by e.g. load_colabfold_confidence)
mock_confidence = ConfidenceRecord(
    plddt=np.array([85.0, 90.0, 78.5, 92.3, 88.1,
                    82.0, 95.0, 70.0, 88.5, 91.0]),
    pae=np.random.uniform(0, 5, (10, 10)),
    ptm=0.82,
    iptm=0.75,
    model_name="mock_model_0",
    chain_to_residue_indices={"A": list(range(5)), "B": list(range(5, 10))},
)

preset = load_preset("protein_binder")
print(f"Running preset '{preset.name}' ({len(preset.metrics)} metrics)")

results = evaluate(
    sample_id="mock_binder_001",
    confidence=mock_confidence,
    binder_chains=("A",),
    target_chains=("B",),
    metrics=list(preset.metrics),
)

print("\nResults:")
for r in results:
    if r.status == "ok":
        print(f"  {r.metric_name:40} {r.value:8.3f}  {r.unit}")
    elif r.status in ("missing_input", "not_applicable"):
        print(f"  {r.metric_name:40} [{r.status}]")
    else:
        print(f"  {r.metric_name:40} [ERROR] {r.error_message}")
