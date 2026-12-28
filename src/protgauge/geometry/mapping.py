"""
Chain and atom mapping between a predicted model and a reference structure.

Requires Bio.PDB; raises DependencyNotInstalledError otherwise.
"""

from __future__ import annotations

from typing import Any


def chain_mapping(model: Any, reference: Any) -> dict[str, str]:
    """Return {model_chain_id: ref_chain_id} based on sequence identity.

    Uses ``Bio.Align.PairwiseAligner`` to find the best matching chain pairs.
    Falls back to positional mapping (chain[0]→chain[0], …) when biopython
    is unavailable.
    """
    try:
        from Bio.Align import PairwiseAligner
        from Bio.PDB import PPBuilder
    except ImportError:
        # Positional fallback
        try:
            m_chains = [c.id for c in model.get_chains()]
            r_chains = [c.id for c in reference.get_chains()]
        except Exception:
            return {}
        return {m: r for m, r in zip(m_chains, r_chains)}

    ppb = PPBuilder()

    def _seq(struct: Any) -> dict[str, str]:
        seqs: dict[str, str] = {}
        for chain in struct.get_chains():
            pp = ppb.build_peptides(chain)
            seqs[chain.id] = "".join(str(p.get_sequence()) for p in pp)
        return seqs

    m_seqs = _seq(model)
    r_seqs = _seq(reference)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = 0.0
    aligner.extend_gap_score = 0.0

    mapping: dict[str, str] = {}
    used_ref: set[str] = set()
    for mc, mseq in m_seqs.items():
        best_score = -1.0
        best_rc = None
        for rc, rseq in r_seqs.items():
            if rc in used_ref:
                continue
            if not mseq or not rseq:
                continue
            score = float(aligner.score(mseq, rseq)) / max(len(mseq), len(rseq))
            if score > best_score:
                best_score = score
                best_rc = rc
        if best_rc is not None:
            mapping[mc] = best_rc
            used_ref.add(best_rc)
    return mapping


def atom_mapping(
    res_model: Any,
    res_ref: Any,
) -> list[tuple[Any, Any]]:
    """Return [(model_atom, ref_atom)] for atoms present in both residues."""
    ref_atoms = {a.name: a for a in res_ref.get_atoms()}
    pairs = []
    for atom in res_model.get_atoms():
        if atom.name in ref_atoms:
            pairs.append((atom, ref_atoms[atom.name]))
    return pairs
