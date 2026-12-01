"""ProtGauge example: basic sequence evaluation."""
from protgauge import evaluate, load_metrics

# Ensure built-in metrics are discovered
load_metrics()

# Evaluate a simple sequence
results = evaluate(
    sample_id="design_001",
    sequence="MAKTVLGSGSGMAKTVL",
    metrics=[
        "sequence.length",
        "sequence.molecular_weight",
        "sequence.isoelectric_point",
        "sequence.instability_index",
        "sequence.gravy",
    ],
)

print("=" * 50)
print("ProtGauge Basic Sequence Evaluation")
print("=" * 50)
for r in results:
    if r.status == "ok":
        print(f"{r.metric_name:40} {r.value:10.3f} {r.unit}")
    else:
        print(f"{r.metric_name:40} [{r.status}] {r.error_message}")
