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

from protgauge.core.context import EvaluationContext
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
        self.registry = get_registry()
        self.evaluations: Dict[str, DesignEvaluation] = {}
    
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
    
    def _evaluate_all_metrics(
        self, 
        ctx: EvaluationContext, 
        binder_type: BinderType,
        target_pdb: Optional[str] = None
    ) -> Dict[str, Dict]:
        """Evaluate relevant metrics based on binder type."""
        metrics = {}
        
        # Always evaluate sequence metrics
        for spec in self.registry.list(category="sequence"):
            try:
                fn = self.registry.get_fn(spec.name)
                value = fn(ctx)
                metrics[spec.name] = {
                    "value": value,
                    "unit": spec.unit,
                    "category": "Sequence"
                }
            except:
                pass
        
        # Always evaluate developability metrics
        for spec in self.registry.list(category="developability"):
            try:
                fn = self.registry.get_fn(spec.name)
                value = fn(ctx)
                metrics[spec.name] = {
                    "value": value,
                    "unit": spec.unit,
                    "category": "Developability"
                }
            except:
                pass
        
        # Protein-specific evaluations
        if binder_type in [BinderType.PROTEIN, BinderType.MONOMER]:
            # Confidence metrics (from AF2/AF3 predictions)
            for spec in self.registry.list(category="confidence")[:8]:
                try:
                    fn = self.registry.get_fn(spec.name)
                    value = fn(ctx)
                    metrics[spec.name] = {
                        "value": value,
                        "unit": spec.unit,
                        "category": "Confidence"
                    }
                except:
                    pass
        
        # Interface metrics for all binders
        if binder_type != BinderType.MONOMER:
            try:
                for spec in self.registry.list(category="interface"):
                    try:
                        fn = self.registry.get_fn(spec.name)
                        value = fn(ctx)
                        metrics[spec.name] = {
                            "value": value,
                            "unit": spec.unit,
                            "category": "Interface"
                        }
                    except:
                        pass
            except:
                pass
        
        # Ligand metrics for small molecules
        if binder_type == BinderType.SMALL_MOLECULE:
            try:
                for spec in self.registry.list(category="ligand"):
                    try:
                        fn = self.registry.get_fn(spec.name)
                        value = fn(ctx)
                        metrics[spec.name] = {
                            "value": value,
                            "unit": spec.unit,
                            "category": "Ligand"
                        }
                    except:
                        pass
            except:
                pass
        
        # Metal coordination metrics for metal ion binders
        if binder_type == BinderType.METAL_ION:
            try:
                for spec in self.registry.list(category="metal"):
                    try:
                        fn = self.registry.get_fn(spec.name)
                        value = fn(ctx)
                        metrics[spec.name] = {
                            "value": value,
                            "unit": spec.unit,
                            "category": "Metal"
                        }
                    except:
                        pass
            except:
                pass
        
        # Nucleic acid metrics
        if binder_type == BinderType.NUCLEIC_ACID:
            try:
                for spec in self.registry.list(category="nucleic_acid"):
                    try:
                        fn = self.registry.get_fn(spec.name)
                        value = fn(ctx)
                        metrics[spec.name] = {
                            "value": value,
                            "unit": spec.unit,
                            "category": "Nucleic Acid"
                        }
                    except:
                        pass
            except:
                pass
        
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
    
    # Export if requested
    if args.output_csv:
        evaluator.export_csv(args.output_csv)


if __name__ == "__main__":
    main()
