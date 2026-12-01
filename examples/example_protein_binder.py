#!/usr/bin/env python
"""
Protein-protein binder evaluation example.

Demonstrates evaluation of designed protein binders against target proteins,
including interface quality metrics.
"""

from pathlib import Path
from typing import Dict
import csv

from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb


def evaluate_protein_binder(binder_pdb: str, target_pdb: str = None) -> Dict:
    """
    Evaluate a designed protein binder.
    
    Args:
        binder_pdb: Path to designed binder structure
        target_pdb: Path to target protein structure (optional)
    
    Returns:
        Dictionary of {metric_name: value}
    """
    binder_struct = read_pdb(binder_pdb)
    target_struct = None
    if target_pdb:
        target_struct = read_pdb(target_pdb)
    
    # Extract sequences
    from Bio.PDB import PPBuilder
    ppb = PPBuilder()
    
    # Binder sequence
    binder_chains = list(binder_struct.get_chains())
    if not binder_chains:
        raise ValueError(f"No chains in {binder_pdb}")
    
    binder_peptides = list(ppb.build_peptides(binder_chains[0]))
    binder_seq = str(binder_peptides[0].get_sequence())
    
    # Create context (combine structures if target provided)
    combined_struct = binder_struct
    if target_struct:
        # In real use, would need proper chain handling for complexes
        pass
    
    ctx = EvaluationContext(
        sample_id=Path(binder_pdb).stem,
        sequence=binder_seq,
        structure=combined_struct
    )
    
    # Evaluate metrics
    registry = get_registry()
    results = {}
    
    # Confidence metrics
    confidence_metrics = registry.list(category="confidence")
    for spec in confidence_metrics[:5]:  # Sample
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {"value": value, "unit": spec.unit}
        except:
            pass
    
    # Sequence metrics
    sequence_metrics = registry.list(category="sequence")
    for spec in sequence_metrics:
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {"value": value, "unit": spec.unit}
        except:
            pass
    
    # Interface metrics (if target available)
    if target_struct:
        interface_metrics = registry.list(category="interface")
        for spec in interface_metrics:
            try:
                fn = registry.get_fn(spec.name)
                value = fn(ctx)
                results[spec.name] = {"value": value, "unit": spec.unit}
            except:
                pass
    
    # Developability metrics
    dev_metrics = registry.list(category="developability")
    for spec in dev_metrics:
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {"value": value, "unit": spec.unit}
        except:
            pass
    
    return results


def print_binder_report(binder_name: str, results: Dict):
    """Print formatted binder evaluation report."""
    print(f"\n{'='*70}")
    print(f"Protein-Protein Binder: {binder_name}")
    print(f"{'='*70}\n")
    
    # Group by category
    from collections import defaultdict
    by_category = defaultdict(list)
    
    for metric_name, data in results.items():
        cat = metric_name.split('.')[0]
        by_category[cat].append((metric_name, data))
    
    # Print grouped
    for category in sorted(by_category.keys()):
        print(f"\n{category.upper()}")
        print("-" * 70)
        for metric_name, data in sorted(by_category[category]):
            if 'value' in data:
                val = data['value']
                if isinstance(val, float):
                    val = f"{val:.4f}"
                unit = data['unit'] if data['unit'] else '—'
                print(f"  {metric_name:50} {val:>12} {unit}")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python example_protein_binder.py <binder_pdb> [target_pdb]")
        print("\nExample:")
        print("  python example_protein_binder.py designed_binder.pdb target.pdb")
        sys.exit(1)
    
    binder_pdb = sys.argv[1]
    target_pdb = sys.argv[2] if len(sys.argv) > 2 else None
    
    try:
        results = evaluate_protein_binder(binder_pdb, target_pdb)
        print_binder_report(Path(binder_pdb).stem, results)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
