#!/usr/bin/env python
"""
Protein-nucleic acid binder evaluation example.

Demonstrates evaluation of designed protein binders against DNA/RNA targets,
including nucleic acid interaction metrics.
"""

from pathlib import Path
from typing import Dict

from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb


def evaluate_nucleic_acid_binder(binder_pdb: str, nucleic_acid_pdb: str = None) -> Dict:
    """
    Evaluate a designed protein binder for nucleic acids.
    
    Args:
        binder_pdb: Path to designed protein structure
        nucleic_acid_pdb: Path to DNA/RNA target structure (optional)
    
    Returns:
        Dictionary of {metric_name: value}
    """
    binder_struct = read_pdb(binder_pdb)
    
    # Extract protein sequence
    from Bio.PDB import PPBuilder
    ppb = PPBuilder()
    
    binder_chains = list(binder_struct.get_chains())
    if not binder_chains:
        raise ValueError(f"No chains in {binder_pdb}")
    
    binder_peptides = list(ppb.build_peptides(binder_chains[0]))
    if not binder_peptides:
        raise ValueError(f"No peptides in {binder_pdb}")
    
    binder_seq = str(binder_peptides[0].get_sequence())
    
    ctx = EvaluationContext(
        sample_id=Path(binder_pdb).stem,
        sequence=binder_seq,
        structure=binder_struct
    )
    
    # Evaluate metrics
    registry = get_registry()
    results = {}
    
    # Sequence metrics
    for spec in registry.list(category="sequence"):
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {"value": value, "unit": spec.unit, "category": "Sequence"}
        except:
            pass
    
    # Developability (protein properties important for DNA/RNA binding)
    for spec in registry.list(category="developability"):
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {"value": value, "unit": spec.unit, "category": "Developability"}
        except:
            pass
    
    # Nucleic acid metrics (if available)
    try:
        for spec in registry.list(category="nucleic_acid"):
            try:
                fn = registry.get_fn(spec.name)
                value = fn(ctx)
                results[spec.name] = {"value": value, "unit": spec.unit, "category": "Nucleic Acid"}
            except:
                pass
    except:
        pass
    
    return results


def print_nucleic_acid_binder_report(binder_name: str, results: Dict):
    """Print formatted nucleic acid binder evaluation report."""
    print(f"\n{'='*70}")
    print(f"Protein-Nucleic Acid Binder: {binder_name}")
    print(f"{'='*70}\n")
    
    from collections import defaultdict
    by_category = defaultdict(list)
    
    for metric_name, data in results.items():
        cat = data.get('category', 'Other')
        by_category[cat].append((metric_name, data))
    
    for category in sorted(by_category.keys()):
        print(f"\n{category.upper()}")
        print("-" * 70)
        for metric_name, data in sorted(by_category[category]):
            if 'value' in data:
                val = data['value']
                if isinstance(val, float):
                    val = f"{val:.4f}"
                unit = data['unit'] if data.get('unit') else '—'
                print(f"  {metric_name:50} {val:>12} {unit}")
    
    # Key indicators for DNA/RNA binding
    print(f"\n{'KEY INDICATORS FOR DNA/RNA BINDING'}")
    print("-" * 70)
    
    indicators = {
        'developability.net_charge_ph': 'Positive charge (DNA/RNA attraction)',
        'developability.hydrophobic_fraction': 'Hydrophobic content',
        'developability.cysteine_count': 'Disulfide stability',
        'developability.sasa_total': 'Surface accessibility',
    }
    
    for metric, description in indicators.items():
        if metric in results and 'value' in results[metric]:
            val = results[metric]['value']
            if isinstance(val, float):
                val = f"{val:.4f}"
            print(f"  {description:40} {val:>15}")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python example_nucleic_acid_binder.py <protein_pdb> [dna_pdb]")
        print("\nExample:")
        print("  python example_nucleic_acid_binder.py protein.pdb target_dna.pdb")
        sys.exit(1)
    
    protein_pdb = sys.argv[1]
    dna_pdb = sys.argv[2] if len(sys.argv) > 2 else None
    
    try:
        results = evaluate_nucleic_acid_binder(protein_pdb, dna_pdb)
        print_nucleic_acid_binder_report(Path(protein_pdb).stem, results)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
