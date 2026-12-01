#!/usr/bin/env python
"""
Batch evaluation and filtering of developability metrics.

Features:
- Load multiple PDB structures
- Filter by metric thresholds
- Export results to CSV
- Visualize with Nature-style plots
"""

import sys
from pathlib import Path
from typing import List, Dict, Tuple
import csv
from dataclasses import dataclass

from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb
from protgauge.metrics.developability import physicochemical, surface, liabilities, disulfide


@dataclass
class FilterCriteria:
    """Define filtering rules for metrics."""
    metric_name: str
    min_value: float = None
    max_value: float = None
    
    def matches(self, value: float) -> bool:
        """Check if value matches criteria."""
        if self.min_value is not None and value < self.min_value:
            return False
        if self.max_value is not None and value > self.max_value:
            return False
        return True


class DevelopabilityBatchEvaluator:
    """Batch evaluation with filtering and export."""
    
    def __init__(self):
        self.results: Dict[str, Dict] = {}
        self.registry = get_registry()
    
    def evaluate_pdb(self, pdb_file: str, sample_id: str = None) -> Dict:
        """Evaluate a single PDB file."""
        if sample_id is None:
            sample_id = Path(pdb_file).stem
        
        try:
            structure = read_pdb(pdb_file)
            
            # Extract sequence
            from Bio.PDB import PPBuilder
            ppb = PPBuilder()
            chains = list(structure.get_chains())
            if not chains:
                raise ValueError(f"No chains in {pdb_file}")
            
            peptides = list(ppb.build_peptides(chains[0]))
            if not peptides:
                raise ValueError(f"No peptides in {pdb_file}")
            
            sequence = str(peptides[0].get_sequence())
            
            # Create context
            ctx = EvaluationContext(
                sample_id=sample_id,
                sequence=sequence,
                structure=structure
            )
            
            # Evaluate all metrics
            metrics_data = {}
            dev_metrics = self.registry.list(category="developability")
            
            for spec in dev_metrics:
                try:
                    fn = self.registry.get_fn(spec.name)
                    value = fn(ctx)
                    metrics_data[spec.name] = {
                        "value": value,
                        "unit": spec.unit,
                        "description": spec.description
                    }
                except Exception as e:
                    metrics_data[spec.name] = {
                        "error": str(e),
                        "unit": spec.unit
                    }
            
            self.results[sample_id] = metrics_data
            return metrics_data
            
        except Exception as e:
            print(f"Error processing {pdb_file}: {e}", file=sys.stderr)
            return {}
    
    def evaluate_batch(self, pdb_files: List[str]) -> None:
        """Evaluate multiple PDB files."""
        for pdb_file in pdb_files:
            self.evaluate_pdb(pdb_file)
    
    def filter_samples(self, criteria: List[FilterCriteria]) -> Dict[str, bool]:
        """
        Filter samples based on metric criteria.
        
        Returns:
            Dict of {sample_id: passes_filter}
        """
        filtered = {}
        
        for sample_id, metrics in self.results.items():
            passes = True
            for criterion in criteria:
                if criterion.metric_name not in metrics:
                    passes = False
                    break
                
                data = metrics[criterion.metric_name]
                if 'error' in data:
                    passes = False
                    break
                
                if not criterion.matches(data['value']):
                    passes = False
                    break
            
            filtered[sample_id] = passes
        
        return filtered
    
    def export_csv(self, output_file: str, metric_names: List[str] = None) -> None:
        """Export results to CSV file."""
        if not self.results:
            print("No results to export.", file=sys.stderr)
            return
        
        # Get metrics to export
        if metric_names is None:
            all_metrics = set()
            for metrics in self.results.values():
                all_metrics.update(metrics.keys())
            metric_names = sorted(all_metrics)
        
        # Write CSV
        with open(output_file, 'w', newline='') as f:
            writer = csv.writer(f)
            
            # Header
            writer.writerow(['Sample'] + metric_names)
            
            # Data rows
            for sample_id in sorted(self.results.keys()):
                metrics = self.results[sample_id]
                row = [sample_id]
                for metric in metric_names:
                    if metric in metrics and 'value' in metrics[metric]:
                        row.append(f"{metrics[metric]['value']:.4f}")
                    else:
                        row.append("NA")
                writer.writerow(row)
        
        print(f"Results exported to {output_file}")
    
    def get_filtered_results(self, criteria: List[FilterCriteria]):
        """Get only samples that pass filters."""
        filtered = self.filter_samples(criteria)
        return {k: v for k, v in self.results.items() if filtered.get(k, False)}


def plot_developability_heatmap(evaluator: DevelopabilityBatchEvaluator, 
                                 output_file: str = "heatmap.png",
                                 metric_subset: List[str] = None):
    """
    Create Nature-style heatmap of developability metrics.
    
    Requires matplotlib.
    """
    try:
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
        import numpy as np
    except ImportError:
        print("matplotlib required for plotting. Install with: pip install matplotlib", 
              file=sys.stderr)
        return
    
    if not evaluator.results:
        print("No results to plot.", file=sys.stderr)
        return
    
    # Prepare data
    samples = sorted(evaluator.results.keys())
    
    if metric_subset is None:
        all_metrics = set()
        for metrics in evaluator.results.values():
            all_metrics.update([m for m in metrics.keys() if 'error' not in metrics[m]])
        metric_subset = sorted(all_metrics)
    
    # Build matrix
    data = []
    for sample_id in samples:
        row = []
        for metric in metric_subset:
            if metric in evaluator.results[sample_id]:
                val = evaluator.results[sample_id][metric]
                if 'value' in val:
                    # Normalize to 0-1
                    row.append(val['value'])
                else:
                    row.append(np.nan)
            else:
                row.append(np.nan)
        data.append(row)
    
    data = np.array(data)
    
    # Normalize columns independently
    data_norm = np.zeros_like(data)
    for i in range(data.shape[1]):
        col = data[:, i]
        col_valid = col[~np.isnan(col)]
        if len(col_valid) > 0:
            vmin, vmax = col_valid.min(), col_valid.max()
            if vmax > vmin:
                data_norm[:, i] = (col - vmin) / (vmax - vmin)
            else:
                data_norm[:, i] = 0.5
    
    # Nature-style plot
    fig, ax = plt.subplots(figsize=(12, 6))
    
    # Heatmap
    im = ax.imshow(data_norm, cmap='RdYlGn', aspect='auto', vmin=0, vmax=1)
    
    # Formatting
    ax.set_xticks(np.arange(len(metric_subset)))
    ax.set_yticks(np.arange(len(samples)))
    ax.set_xticklabels([m.split('.')[-1][:20] for m in metric_subset], 
                        rotation=45, ha='right', fontsize=9)
    ax.set_yticklabels(samples, fontsize=10)
    
    # Grid
    ax.set_xticks(np.arange(len(metric_subset)) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(samples)) - 0.5, minor=True)
    ax.grid(which='minor', color='white', linestyle='-', linewidth=0.5)
    
    # Colorbar
    cbar = plt.colorbar(im, ax=ax, label='Normalized Value')
    cbar.set_label('Normalized Value', fontsize=10)
    
    # Labels
    ax.set_xlabel('Developability Metrics', fontsize=11, fontweight='bold')
    ax.set_ylabel('Samples', fontsize=11, fontweight='bold')
    ax.set_title('Developability Metrics Heatmap', fontsize=12, fontweight='bold', pad=20)
    
    # Nature-style formatting
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(0.5)
    ax.spines['bottom'].set_linewidth(0.5)
    
    fig.tight_layout()
    fig.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Heatmap saved to {output_file}")
    plt.close()


def plot_metric_comparison(evaluator: DevelopabilityBatchEvaluator,
                           metric_name: str,
                           output_file: str = "comparison.png"):
    """Create Nature-style bar plot comparing a single metric across samples."""
    try:
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib required. Install with: pip install matplotlib", 
              file=sys.stderr)
        return
    
    samples = sorted(evaluator.results.keys())
    values = []
    valid_samples = []
    
    for sample_id in samples:
        if metric_name in evaluator.results[sample_id]:
            data = evaluator.results[sample_id][metric_name]
            if 'value' in data:
                values.append(data['value'])
                valid_samples.append(sample_id)
    
    if not values:
        print(f"No valid values for {metric_name}", file=sys.stderr)
        return
    
    # Nature-style bar plot
    fig, ax = plt.subplots(figsize=(8, 5))
    
    x = np.arange(len(valid_samples))
    colors = plt.cm.Blues(np.linspace(0.4, 0.8, len(values)))
    
    bars = ax.bar(x, values, color=colors, edgecolor='black', linewidth=0.5)
    
    ax.set_xticks(x)
    ax.set_xticklabels(valid_samples, rotation=45, ha='right', fontsize=10)
    ax.set_ylabel(f"{metric_name.split('.')[-1]} ({evaluator.results[valid_samples[0]].get(metric_name, {}).get('unit', '')})",
                  fontsize=11, fontweight='bold')
    ax.set_title(f"Comparison of {metric_name}", fontsize=12, fontweight='bold', pad=15)
    
    # Nature formatting
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(0.5)
    ax.spines['bottom'].set_linewidth(0.5)
    ax.grid(axis='y', alpha=0.3, linestyle='--', linewidth=0.5)
    
    fig.tight_layout()
    fig.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Comparison plot saved to {output_file}")
    plt.close()


if __name__ == "__main__":
    # Example: batch processing with filtering
    
    # Create evaluator
    evaluator = DevelopabilityBatchEvaluator()
    
    # Evaluate test structures
    test_dir = Path(__file__).parent / "test_structures"
    if test_dir.exists():
        pdb_files = list(test_dir.glob("*.pdb"))
        
        print(f"Evaluating {len(pdb_files)} PDB files...")
        evaluator.evaluate_batch([str(f) for f in pdb_files])
        
        # Export results
        evaluator.export_csv("developability_results.csv")
        
        # Filter by criteria
        print("\n--- Filtering by criteria ---")
        criteria = [
            FilterCriteria("developability.net_charge_ph", min_value=-2, max_value=5),
            FilterCriteria("developability.disulfide_count", min_value=0, max_value=3),
        ]
        
        filtered = evaluator.filter_samples(criteria)
        print(f"Samples passing filters: {sum(1 for v in filtered.values() if v)}")
        for sample_id, passes in filtered.items():
            status = "✓ PASS" if passes else "✗ FAIL"
            print(f"  {status}: {sample_id}")
        
        # Visualizations
        print("\n--- Generating plots ---")
        plot_developability_heatmap(evaluator, "heatmap.png")
        plot_metric_comparison(evaluator, "developability.sasa_total", "sasa_comparison.png")
    else:
        print(f"Test structures directory not found: {test_dir}")
        print("Run test_structures_generator.py first")
