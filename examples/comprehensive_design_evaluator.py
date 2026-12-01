#!/usr/bin/env python
"""
Comprehensive protein design evaluation framework.

Supports evaluation of:
- Protein-protein binders
- Protein-nucleic acid binders
- Protein-small molecule binders
- Protein-metal ion binders
- Predicted structures from AF2/AF3
- Final protein designs
"""

import sys
from pathlib import Path
from typing import Dict, List, Optional, Literal
from dataclasses import dataclass
from enum import Enum
import csv

from protgauge import load_metrics
from protgauge.core.context import EvaluationContext
from protgauge.core.evaluator import Evaluator
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb


class BinderType(Enum):
    """Types of binders that can be designed."""
    PROTEIN = "protein"
    NUCLEIC_ACID = "nucleic_acid"
    SMALL_MOLECULE = "small_molecule"
    METAL_ION = "metal_ion"
    MONOMER = "monomer"  # Single protein (not a binder)
    ENZYME = "enzyme"    # Designed or engineered enzyme


@dataclass
class DesignEvaluation:
    """Results of a design evaluation."""
    sample_id: str
    binder_type: BinderType
    metrics: Dict[str, Dict]
    sequence: str
    structure_file: str


class ProteinDesignEvaluator:
    """Unified protein design evaluation framework."""
    
    def __init__(self):
        # Metric modules register themselves on import, so discovery must run
        # before the registry is queried; without it every category is empty
        # and the report comes out blank.
        load_metrics()
        self.registry = get_registry()
        self.evaluator = Evaluator(self.registry)
        self.evaluations: Dict[str, DesignEvaluation] = {}
        self.skipped: List[tuple] = []
    
    def evaluate_design(
        self,
        binder_pdb: str,
        binder_type: BinderType = BinderType.MONOMER,
        target_pdb: Optional[str] = None,
        sample_id: Optional[str] = None
    ) -> DesignEvaluation:
        """
        Evaluate a protein design.
        
        Args:
            binder_pdb: Path to designed protein structure (PDB)
            binder_type: Type of binder/design
            target_pdb: Optional target structure (for complex evaluation)
            sample_id: Optional sample identifier
        
        Returns:
            DesignEvaluation with results
        """
        if sample_id is None:
            sample_id = Path(binder_pdb).stem
        
        # Load structures
        binder_struct = read_pdb(binder_pdb)
        
        # Extract sequence
        from Bio.PDB import PPBuilder
        ppb = PPBuilder()
        
        chains = list(binder_struct.get_chains())
        if not chains:
            raise ValueError(f"No chains in {binder_pdb}")
        
        peptides = list(ppb.build_peptides(chains[0]))
        if not peptides:
            raise ValueError(f"No peptides in {binder_pdb}")
        
        sequence = str(peptides[0].get_sequence())
        
        # Create evaluation context
        ctx = EvaluationContext(
            sample_id=sample_id,
            sequence=sequence,
            structure=binder_struct
        )
        
        # Evaluate all applicable metrics
        metrics = self._evaluate_all_metrics(ctx, binder_type, target_pdb)
        
        # Create evaluation result
        eval_result = DesignEvaluation(
            sample_id=sample_id,
            binder_type=binder_type,
            metrics=metrics,
            sequence=sequence,
            structure_file=binder_pdb
        )
        
        self.evaluations[sample_id] = eval_result
        return eval_result
    
    # Which metric categories to run for each design type. Interface metrics
    # only make sense for complexes, so the monomer case omits them.
    _CATEGORIES: Dict[BinderType, tuple] = {
        BinderType.MONOMER: ("sequence", "developability", "confidence", "structure"),
        BinderType.PROTEIN: ("sequence", "developability", "confidence", "interface",
                             "designability", "structure"),
        BinderType.NUCLEIC_ACID: ("sequence", "developability", "confidence",
                                  "interface", "nucleic_acid"),
        BinderType.SMALL_MOLECULE: ("sequence", "developability", "confidence",
                                    "interface", "ligand"),
        BinderType.METAL_ION: ("sequence", "developability", "confidence",
                               "interface", "metal"),
        BinderType.ENZYME: ("sequence", "developability", "confidence", "interface",
                            "catalysis", "motif", "structure"),
    }

    def _evaluate_all_metrics(
        self,
        ctx: EvaluationContext,
        binder_type: BinderType,
        target_pdb: Optional[str] = None,
    ) -> Dict[str, Dict]:
        """Evaluate every metric in the categories relevant to *binder_type*.

        Delegates to :class:`Evaluator`, which checks ``spec.requires`` up
        front and turns failures into ``MetricResult`` objects instead of
        exceptions. Metrics whose inputs are absent come back as
        ``missing_input`` and are recorded as skipped, so a run with no
        confidence file still reports which metrics it could not compute
        rather than silently emitting nothing.
        """
        categories = self._CATEGORIES.get(binder_type, ("sequence", "developability"))
        selection = [f"{cat}.*" for cat in categories]

        results = self.evaluator.evaluate(ctx, metrics=selection)

        metrics: Dict[str, Dict] = {}
        for r in results:
            if r.status == "ok":
                key = r.metric_name if r.entity_id is None else f"{r.metric_name}[{r.entity_id}]"
                metrics[key] = {
                    "value": r.value,
                    "unit": r.unit,
                    "category": r.metric_name.split(".")[0].replace("_", " ").title(),
                }
            else:
                self.skipped.append((r.metric_name, r.status, r.error_message))

        if not metrics:
            print(
                f"Warning: no metric produced a value for {ctx.sample_id}. "
                f"{len(self.skipped)} metric(s) were skipped; "
                "run with --show-skipped to see why.",
                file=sys.stderr,
            )
        return metrics

    def print_report(self, sample_id: str):
        """Print formatted evaluation report."""
        if sample_id not in self.evaluations:
            print(f"No evaluation found for {sample_id}")
            return
        
        eval_result = self.evaluations[sample_id]
        
        print(f"\n{'='*80}")
        print(f"Design Evaluation Report")
        print(f"{'='*80}")
        print(f"Sample ID:      {eval_result.sample_id}")
        print(f"Binder Type:    {eval_result.binder_type.value.replace('_', ' ').title()}")
        print(f"Sequence:       {eval_result.sequence[:60]}{'...' if len(eval_result.sequence) > 60 else ''}")
        print(f"Length:         {len(eval_result.sequence)} residues")
        print(f"Structure File: {eval_result.structure_file}")
        print(f"{'='*80}\n")
        
        # Group metrics by category
        from collections import defaultdict
        by_category = defaultdict(list)
        
        for metric_name, data in eval_result.metrics.items():
            cat = data.get('category', 'Other')
            by_category[cat].append((metric_name, data))
        
        # Print by category
        for category in sorted(by_category.keys()):
            print(f"\n{category.upper()}")
            print("-" * 80)
            for metric_name, data in sorted(by_category[category]):
                if 'value' in data:
                    val = data['value']
                    if isinstance(val, float):
                        val = f"{val:.4f}"
                    unit = data['unit'] if data['unit'] else '—'
                    desc = metric_name.split('.')[-1][:40]
                    print(f"  {desc:<40} {val:>15} {unit}")
        
        print(f"\n{'='*80}\n")
    
    def print_skipped(self):
        """Print metrics that could not be computed, with the reason."""
        if not self.skipped:
            print("No metrics were skipped.")
            return
        print(f"\nSKIPPED METRICS ({len(self.skipped)})")
        print("-" * 80)
        for name, status, reason in self.skipped:
            print(f"  {name:<48} [{status}] {reason}")
        print()

    def export_csv(self, output_file: str):
        """Export all evaluations to CSV."""
        if not self.evaluations:
            print("No evaluations to export")
            return
        
        # Collect all metrics
        all_metrics = set()
        for eval_result in self.evaluations.values():
            all_metrics.update(eval_result.metrics.keys())
        
        all_metrics = sorted(all_metrics)
        
        # Write CSV
        with open(output_file, 'w', newline='') as f:
            writer = csv.writer(f)
            
            # Header
            writer.writerow(['Sample', 'Binder Type', 'Sequence Length'] + all_metrics)
            
            # Data rows
            for sample_id in sorted(self.evaluations.keys()):
                eval_result = self.evaluations[sample_id]
                row = [
                    sample_id,
                    eval_result.binder_type.value,
                    len(eval_result.sequence)
                ]
                
                for metric in all_metrics:
                    if metric in eval_result.metrics and 'value' in eval_result.metrics[metric]:
                        row.append(f"{eval_result.metrics[metric]['value']:.6f}")
                    else:
                        row.append("NA")
                
                writer.writerow(row)
        
        print(f"Exported {len(self.evaluations)} evaluations to {output_file}")


def main():
    """Example usage."""
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Evaluate protein designs (binders, structures, etc.)"
    )
    parser.add_argument("pdb_file", help="PDB file to evaluate")
    parser.add_argument(
        "--type",
        choices=["protein", "nucleic_acid", "small_molecule", "metal_ion", "monomer", "enzyme"],
        default="monomer",
        help="Type of design/binder"
    )
    parser.add_argument("--target", help="Target structure (optional)")
    parser.add_argument("--output-csv", help="Export results to CSV")
    parser.add_argument("--sample-id", help="Sample identifier")
    parser.add_argument(
        "--show-skipped",
        action="store_true",
        help="List metrics that could not be computed, with the reason",
    )
    
    args = parser.parse_args()
    
    # Create evaluator
    evaluator = ProteinDesignEvaluator()
    
    # Evaluate design
    binder_type = BinderType[args.type.upper()]
    eval_result = evaluator.evaluate_design(
        args.pdb_file,
        binder_type=binder_type,
        target_pdb=args.target,
        sample_id=args.sample_id
    )
    
    # Print report
    evaluator.print_report(eval_result.sample_id)

    if args.show_skipped:
        evaluator.print_skipped()
    
    # Export if requested
    if args.output_csv:
        evaluator.export_csv(args.output_csv)


if __name__ == "__main__":
    main()
