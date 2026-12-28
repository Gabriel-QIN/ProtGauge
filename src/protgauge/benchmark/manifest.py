"""Manifest parsing and automatic sample discovery for batch benchmarking."""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from protgauge.adapters import find_confidence_for_structure

_STRUCTURE_SUFFIXES = {".pdb", ".cif", ".mmcif", ".ent"}
_MANIFEST_SUFFIXES = {".csv", ".tsv", ".json", ".jsonl"}


@dataclass
class BenchmarkSample:
    """Description of one design/structure sample inside a benchmark run."""

    sample_id: str
    structure_path: Path | None = None
    reference_path: Path | None = None
    confidence_path: Path | None = None
    pae_path: Path | None = None
    ligand_path: Path | None = None
    sequence: str | None = None
    binder_chains: tuple[str, ...] = ()
    target_chains: tuple[str, ...] = ()
    ligand_chains: tuple[str, ...] = ()
    method: str = "default"
    metadata: dict[str, Any] = field(default_factory=dict)


def _parse_chain_tuple(raw: Any) -> tuple[str, ...]:
    if raw is None or raw == "":
        return ()
    if isinstance(raw, (list, tuple)):
        return tuple(str(x).strip() for x in raw if str(x).strip())
    text = str(raw).strip()
    if not text:
        return ()
    for sep in (";", ",", " "):
        if sep in text:
            return tuple(t.strip() for t in text.split(sep) if t.strip())
    return (text,)


def _resolve_optional_path(raw: Any, base_dir: Path) -> Path | None:
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    p = Path(text)
    if not p.is_absolute():
        p = (base_dir / p).resolve()
    return p


def _row_to_sample(row: dict[str, Any], base_dir: Path, idx: int) -> BenchmarkSample:
    struct_path = _resolve_optional_path(
        row.get("structure_path") or row.get("structure"), base_dir
    )
    ref_path = _resolve_optional_path(row.get("reference_path") or row.get("reference"), base_dir)
    conf_path = _resolve_optional_path(
        row.get("confidence_path") or row.get("confidence"), base_dir
    )
    pae_path = _resolve_optional_path(row.get("pae_path") or row.get("pae"), base_dir)
    lig_path = _resolve_optional_path(row.get("ligand_path") or row.get("ligand"), base_dir)

    raw_id = row.get("sample_id") or row.get("id") or row.get("name")
    if raw_id is not None and str(raw_id).strip():
        sample_id = str(raw_id).strip()
    elif struct_path is not None:
        sample_id = struct_path.stem
    else:
        sample_id = f"sample_{idx}"

    seq_raw = row.get("sequence")
    sequence = str(seq_raw).strip() if seq_raw is not None and str(seq_raw).strip() else None

    method_raw = row.get("method") or row.get("group") or row.get("model") or "default"
    method = str(method_raw).strip() or "default"

    known_keys = {
        "sample_id",
        "id",
        "name",
        "structure_path",
        "structure",
        "reference_path",
        "reference",
        "confidence_path",
        "confidence",
        "pae_path",
        "pae",
        "ligand_path",
        "ligand",
        "sequence",
        "binder_chains",
        "target_chains",
        "ligand_chains",
        "method",
        "group",
        "model",
    }
    metadata = {k: v for k, v in row.items() if k not in known_keys and v not in (None, "")}

    return BenchmarkSample(
        sample_id=sample_id,
        structure_path=struct_path,
        reference_path=ref_path,
        confidence_path=conf_path,
        pae_path=pae_path,
        ligand_path=lig_path,
        sequence=sequence,
        binder_chains=_parse_chain_tuple(row.get("binder_chains")),
        target_chains=_parse_chain_tuple(row.get("target_chains")),
        ligand_chains=_parse_chain_tuple(row.get("ligand_chains")),
        method=method,
        metadata=metadata,
    )


def load_manifest(manifest_path: str | Path) -> list[BenchmarkSample]:
    """Load benchmark samples from a CSV, TSV, JSON, or JSONL manifest file.

    Relative paths inside the manifest are resolved relative to the manifest's
    parent directory.
    """
    path = Path(manifest_path).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Manifest file not found: {path}")

    suffix = path.suffix.lower()
    base_dir = path.parent
    rows: list[dict[str, Any]] = []

    if suffix in {".csv", ".tsv"}:
        delimiter = "\t" if suffix == ".tsv" else ","
        with open(path, encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter=delimiter)
            rows = [dict(r) for r in reader]
    elif suffix == ".json":
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        if isinstance(data, list):
            rows = data
        elif isinstance(data, dict) and isinstance(data.get("samples"), list):
            rows = data["samples"]
        else:
            raise ValueError(
                f"JSON manifest {path} must be a list of sample objects or "
                "a dict with a 'samples' list."
            )
    elif suffix == ".jsonl":
        with open(path, encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if line:
                    rows.append(json.loads(line))
    else:
        raise ValueError(
            f"Unsupported manifest format {suffix!r}. Expected .csv, .tsv, .json, or .jsonl."
        )

    return [_row_to_sample(row, base_dir, idx) for idx, row in enumerate(rows)]


def _match_reference(sample_stem: str, ref_map: dict[str, Path]) -> Path | None:
    """Match a sample stem against reference stems (exact, then longest prefix)."""
    if sample_stem in ref_map:
        return ref_map[sample_stem]
    best_path: Path | None = None
    best_len = 0
    for ref_stem, ref_path in ref_map.items():
        if sample_stem.startswith(ref_stem) and len(ref_stem) > best_len:
            best_len = len(ref_stem)
            best_path = ref_path
        elif ref_stem.startswith(sample_stem) and len(sample_stem) > best_len:
            best_len = len(sample_stem)
            best_path = ref_path
    return best_path


def _iter_structure_files(root: Path, recursive: bool) -> list[Path]:
    iterator = root.rglob("*") if recursive else root.iterdir()
    return sorted(p for p in iterator if p.is_file() and p.suffix.lower() in _STRUCTURE_SUFFIXES)


def discover_benchmark_samples(
    input_path: str | Path,
    *,
    reference: str | Path | None = None,
    reference_dir: str | Path | None = None,
    confidence_dir: str | Path | None = None,
    binder_chains: tuple[str, ...] = (),
    target_chains: tuple[str, ...] = (),
    ligand_chains: tuple[str, ...] = (),
    recursive: bool = True,
    multi_method: bool = False,
) -> list[BenchmarkSample]:
    """Discover benchmark samples from a manifest file, directory, or single structure.

    When ``input_path`` is a directory and either ``multi_method=True`` or the
    directory contains no top-level structure files but has subdirectories with
    structures, each immediate subdirectory name is used as ``sample.method``.
    """
    path = Path(input_path)
    if not path.exists():
        raise FileNotFoundError(f"Benchmark input not found: {path}")

    if path.is_file():
        if path.suffix.lower() in _MANIFEST_SUFFIXES:
            samples = load_manifest(path)
            if reference is not None:
                ref_p = Path(reference)
                for s in samples:
                    if s.reference_path is None:
                        s.reference_path = ref_p
            if binder_chains:
                for s in samples:
                    if not s.binder_chains:
                        s.binder_chains = binder_chains
            if target_chains:
                for s in samples:
                    if not s.target_chains:
                        s.target_chains = target_chains
            if ligand_chains:
                for s in samples:
                    if not s.ligand_chains:
                        s.ligand_chains = ligand_chains
            return samples
        if path.suffix.lower() in _STRUCTURE_SUFFIXES:
            conf_p, pae_p = find_confidence_for_structure(path, confidence_dir)
            ref_p = Path(reference) if reference is not None else None
            return [
                BenchmarkSample(
                    sample_id=path.stem,
                    structure_path=path,
                    reference_path=ref_p,
                    confidence_path=conf_p,
                    pae_path=pae_p,
                    binder_chains=binder_chains,
                    target_chains=target_chains,
                    ligand_chains=ligand_chains,
                    method="default",
                )
            ]
        raise ValueError(f"Unsupported input file format: {path.suffix!r}")

    # Directory mode
    ref_map: dict[str, Path] = {}
    if reference_dir is not None:
        rdir = Path(reference_dir)
        if not rdir.is_dir():
            raise FileNotFoundError(f"Reference directory not found: {rdir}")
        for rp in _iter_structure_files(rdir, recursive=False):
            ref_map[rp.stem] = rp
    single_ref = Path(reference) if reference is not None else None

    top_level_structs = _iter_structure_files(path, recursive=False)
    subdirs = sorted(d for d in path.iterdir() if d.is_dir() and not d.name.startswith("."))

    use_multi_method = multi_method or (not top_level_structs and bool(subdirs))

    samples: list[BenchmarkSample] = []
    if use_multi_method:
        for subdir in subdirs:
            method_files = _iter_structure_files(subdir, recursive=recursive)
            if not method_files:
                continue
            method_conf_dir = (
                Path(confidence_dir) / subdir.name
                if confidence_dir is not None and (Path(confidence_dir) / subdir.name).is_dir()
                else confidence_dir
            )
            for fpath in method_files:
                conf_p, pae_p = find_confidence_for_structure(fpath, method_conf_dir)
                ref_p = single_ref or _match_reference(fpath.stem, ref_map)
                samples.append(
                    BenchmarkSample(
                        sample_id=fpath.stem,
                        structure_path=fpath,
                        reference_path=ref_p,
                        confidence_path=conf_p,
                        pae_path=pae_p,
                        binder_chains=binder_chains,
                        target_chains=target_chains,
                        ligand_chains=ligand_chains,
                        method=subdir.name,
                    )
                )
    else:
        for fpath in _iter_structure_files(path, recursive=recursive):
            conf_p, pae_p = find_confidence_for_structure(fpath, confidence_dir)
            ref_p = single_ref or _match_reference(fpath.stem, ref_map)
            samples.append(
                BenchmarkSample(
                    sample_id=fpath.stem,
                    structure_path=fpath,
                    reference_path=ref_p,
                    confidence_path=conf_p,
                    pae_path=pae_p,
                    binder_chains=binder_chains,
                    target_chains=target_chains,
                    ligand_chains=ligand_chains,
                    method="default",
                )
            )

    return samples
