#!/usr/bin/env python
"""
Example: Evaluate developability metrics on protein structures.

This script demonstrates how to:
1. Load a protein structure (PDB file)
2. Extract sequence
3. Evaluate all developability metrics
4. Compare metrics across different targets
"""

from pathlib import Path
from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb
from protgauge.metrics.developability import physicochemical, surface, liabilities, disulfide


def evaluate_developability(pdb_file: str, sample_id: str = None) -> dict:
    """
    Evaluate all developability metrics for a PDB file.
    
    Args:
        pdb_file: Path to PDB file
        sample_id: Optional sample identifier (defaults to filename)
    
    Returns:
        Dictionary of {metric_name: value}
    """
    if sample_id is None:
        sample_id = Path(pdb_file).stem
    
    # Read PDB structure
    structure = read_pdb(pdb_file)
    
    # Extract sequence from structure
    from Bio.PDB import PPBuilder
    ppb = PPBuilder()
    chains = list(structure.get_chains())
    if chains:
        chain = chains[0]
        peptides = ppb.build_peptides(chain)
        if peptides:
            pp = peptides[0]
            sequence = str(pp.get_sequence())
        else:
            raise ValueError(f"No peptides extracted from {pdb_file}")
    else:
        raise ValueError(f"No chains found in {pdb_file}")
    
    # Create evaluation context
    ctx = EvaluationContext(
        sample_id=sample_id,
        sequence=sequence,
        structure=structure
    )
    
    # Get all developability metrics
    registry = get_registry()
    dev_metrics = registry.list(category="developability")
    
    # Evaluate each metric
    results = {}
    for spec in dev_metrics:
        try:
            fn = registry.get_fn(spec.name)
            value = fn(ctx)
            results[spec.name] = {
                "value": value,
                "unit": spec.unit,
                "description": spec.description
            }
        except Exception as e:
            results[spec.name] = {
                "error": str(e),
                "unit": spec.unit
            }
    
    return results


def print_results(sample_id: str, results: dict):
    """Pretty-print metric results."""
    print(f"\n{'='*70}")
    print(f"Sample: {sample_id}")
    print(f"{'='*70}\n")
    
    # Group by category
    from collections import defaultdict
    by_group = defaultdict(list)
    for name, data in results.items():
        group = name.split('.')[1].split('_')[0]  # Extract first word after prefix
        by_group[group].append((name, data))
    
    # Print by group
    groups_order = [
        'net', 'hydrophobic', 'cysteine', 'amino', 'sequence', 'low',  # D03
        'sasa', 'surface', 'largest',  # D04
        'n_', 'oxidation', 'deamidation', 'disulfide', 'unpaired', 'cysteine'  # D06
    ]
    
    for name, items in sorted(by_group.items()):
        for metric_name, data in sorted(items):
            if 'error' in data:
                print(f"  ✗ {metric_name:50} ERROR: {data['error']}")
            else:
                unit = data['unit'] if data['unit'] else '—'
                val = data['value']
                if isinstance(val, float):
                    val = f"{val:.4f}"
                print(f"  • {metric_name:50} {val:>12} {unit}")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: python example_developability.py <pdb_file> [<pdb_file> ...]")
        print("\nExample:")
        print("  python example_developability.py target_A.pdb target_B.pdb")
        print("\nThis script evaluates 22 developability metrics on each PDB file:")
        print("  - D03 Physicochemical (6 metrics)")
        print("  - D04 Surface/SASA (9 metrics)")
        print("  - D06 Liabilities (7 metrics)")
        sys.exit(1)
    
    # Evaluate each PDB file
    all_results = {}
    for pdb_file in sys.argv[1:]:
        try:
            results = evaluate_developability(pdb_file)
            all_results[pdb_file] = results
            print_results(Path(pdb_file).stem, results)
        except Exception as e:
            print(f"Error processing {pdb_file}: {e}", file=sys.stderr)
    
    # Summary comparison (if multiple files)
    if len(all_results) > 1:
        print(f"\n{'='*70}")
        print("SUMMARY COMPARISON")
        print(f"{'='*70}\n")
        print(f"{'Sample':<30} {'net_charge_ph':<15} {'sasa_total':<15} {'disulfide_count':<15}")
        print("-" * 75)
        for pdb_file, results in all_results.items():
            sample_id = Path(pdb_file).stem
            charge = results.get('developability.net_charge_ph', {}).get('value', '—')
            sasa = results.get('developability.sasa_total', {}).get('value', '—')
            disulf = results.get('developability.disulfide_count', {}).get('value', '—')
            if isinstance(charge, float):
                charge = f"{charge:.2f}"
            if isinstance(sasa, float):
                sasa = f"{sasa:.1f}"
            if isinstance(disulf, float):
                disulf = f"{disulf:.0f}"
            print(f"{sample_id:<30} {charge:<15} {sasa:<15} {disulf:<15}")
