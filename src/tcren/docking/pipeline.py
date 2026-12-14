"""Orchestrate canonicalization of TCR-pMHC structures into the common MHC frame."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from .align import apply_transform
from ..structure.io import structure_id_from_path
from ..structure.model import Structure
from .chains import _has_multiple_copies, rename_chains, select_primary_complex
from .exceptions import detect_reverse_dock
from .frame import CanonResult, canonical_frame


def canonicalize_structure(
    structure: Structure,
    reference_id: str | None = None,
    force_pca: bool = False,
    select_primary: bool = True,
) -> tuple[Structure, CanonResult]:
    """Orient an (already chain-typed + MHC-annotated) structure into the canonical frame.

    Returns the oriented, A–E renamed structure and the populated :class:`CanonResult`
    (transform, frame, rmsd, reverse-dock flag, chain map). Coordinates are transformed; the
    chain roles drive the rename, so order matters (frame + reverse-dock are read before the
    transform clears region markup).
    """
    s = select_primary_complex(structure) if select_primary else structure
    result = canonical_frame(s, reference_id, force_pca)
    result.reversed_dock = detect_reverse_dock(s, result.rotation, result.translation)
    oriented = apply_transform(s, result)
    oriented.cell_type = s.cell_type
    oriented, chain_map = rename_chains(oriented)
    result.chain_map = chain_map
    return oriented, result


def align_to_canonical(
    structure: Structure,
    reference_id: str | None = None,
    organism: str = "human",
    force_pca: bool = False,
) -> tuple[Structure, CanonResult]:
    """Align a NEW (parsed) structure onto the Native141226 canonical frame.

    Runs chain typing + MHC annotation, then :func:`canonicalize_structure`. The stored
    per-class ``R_canon`` is reused, so the result is in the same frame as the dataset and the
    composed transform in the returned :class:`CanonResult` replays the placement exactly.
    """
    from ..annotation import classify_chains
    from ..mhc import annotate_mhc

    classify_chains(structure, organism=organism)
    annotate_mhc(structure)
    return canonicalize_structure(structure, reference_id=reference_id, force_pca=force_pca)


def check_oriented_complex(structure, max_peptide_len: int = 25, max_offset: float = 25.0,
                           max_tcr_gap: float = 15.0, max_orphan: float = 70.0):
    """Geometric sanity check on an oriented A–E complex; ``(ok, reason)``.

    Rejects structures whose canonical placement is inconsistent: missing / overlong peptide,
    peptide not at the groove centre (≈ origin), the TCR not engaging the peptide, or any chain
    stranded far from the complex (an orphan copy that survived primary-complex selection).
    """
    import numpy as np

    ca = {c.chain_id: np.asarray([r.ca for r in c.residues if r.ca is not None])
          for c in structure.chains}
    pep = ca.get("C")
    if pep is None or len(pep) < 2:
        return False, "no_peptide"
    if len(pep) > max_peptide_len:
        return False, "peptide_too_long"
    if np.linalg.norm(pep.mean(axis=0)) > max_offset:
        return False, "peptide_off_center"
    tcr = [ca[k] for k in ("A", "B") if k in ca and len(ca[k])]
    if tcr:
        t = np.vstack(tcr)
        if float(np.min(np.linalg.norm(t[:, None, :] - pep[None, :, :], axis=2))) > max_tcr_gap:
            return False, "tcr_not_engaged"
    for cid, arr in ca.items():
        if len(arr) and np.linalg.norm(arr.mean(axis=0)) > max_orphan:
            return False, f"orphan_chain_{cid}"
    return True, "ok"


_ROW_KEYS =("pdb.id", "status", "mhc.class", "species", "tcr.type", "cell.type", "frame",
             "reference.id", "rmsd", "n.anchor.atoms", "reversed.dock", "n.copies",
             "chain.map", "transform")


def _orient_row(pdb_id, status="ok"):
    row = dict.fromkeys(_ROW_KEYS)
    row["pdb.id"], row["status"] = pdb_id, status
    return row


def _finish_orient(structure, pdb_id, out, reference_id, force_pca,
                   mmcif=False, compress=True) -> dict:
    """Canonicalize an (already classified + MHC-annotated) structure → metadata row."""
    from ..structure.io import structure_output_path, write_structure

    row = _orient_row(pdb_id)
    row["mhc.class"] = "MHCII" if any(c.chain_type == "MHCb" for c in structure.chains) else "MHCI"
    row["species"] = structure.complex_species
    loci = {c.chain_type for c in structure.chains if c.chain_type in ("TRA", "TRB", "TRD", "TRG")}
    row["tcr.type"] = ("ab" if {"TRA", "TRB"} <= loci and not (loci & {"TRD", "TRG"})
                       else "gd" if {"TRD", "TRG"} <= loci else "other")
    row["n.copies"] = 2 if _has_multiple_copies(structure) else 1
    oriented, res = canonicalize_structure(structure, reference_id=reference_id,
                                           force_pca=force_pca)
    ok, reason = check_oriented_complex(oriented)
    row.update({"frame": res.frame, "reference.id": res.reference_id, "rmsd": res.rmsd,
                "n.anchor.atoms": res.n_anchor_atoms, "reversed.dock": res.reversed_dock,
                "cell.type": oriented.cell_type, "chain.map": json.dumps(res.chain_map),
                "transform": json.dumps({"rotation": res.rotation.tolist(),
                                         "translation": res.translation.tolist()})})
    if ok:
        write_structure(oriented, structure_output_path(out, pdb_id, mmcif, compress))
    else:
        row["status"] = f"rejected: {reason}"
    return row


def _write_metadata(df: pl.DataFrame, path: Path) -> None:
    """Write the orient metadata; ``.json`` (the format ``superimpose`` reads) unless ``.csv``."""
    if path.suffix.lower() == ".csv":
        df.write_csv(path)
    else:
        df.write_json(path)


def run_folder(
    structures: str | Path,
    out: str | Path,
    metadata: str | Path | None = None,
    organism: str = "human",
    reference_id: str | None = None,
    force_pca: bool = False,
    threads: int | None = None,
    mmcif: bool = False,
    compress: bool = False,
) -> pl.DataFrame:
    """Canonicalize a file or folder of structures; write oriented structures + a metadata table.

    Output format follows ``mmcif`` (``.cif`` vs ``.pdb``) and ``compress`` (trailing ``.gz``);
    plain PDB by default (pass ``compress=True`` to rebuild the gzipped Canonical2026 set).

    Annotation is BATCHED — one mmseqs search for all TCR chains (per organism) and one for all
    MHC chains across the whole set (mmseqs parallelises internally; never per-structure, never
    Python-threaded). Only the embarrassingly-parallel, mmseqs-free stages — parsing and the
    structural alignment + write — use a thread pool (``threads`` worker threads, default
    all allocated CPUs).
    """
    from multiprocessing.pool import ThreadPool
    from ..runtime import native_threads, resolve_threads
    from .align import DEFAULT_REFERENCE, _reference_structure

    from ..annotation import classify_chains
    from ..annotation.arda_adapter import _import_arda
    from ..mhc import annotate_mhc_batch
    from ..annotation.batch import _batch_annotate
    from ..structure.io import import_structure

    from ..structure.io import structure_paths

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    files = structure_paths(Path(structures))
    threads = resolve_threads(0 if threads is None else threads)

    # 1. Parse (I/O + gunzip — thread-friendly).
    def _parse(fp):
        try:
            return structure_id_from_path(fp), import_structure(fp, pdb_id=structure_id_from_path(fp),
                                                                keep_c_gene=True), None
        except Exception as exc:  # noqa: BLE001
            return structure_id_from_path(fp), None, f"error: {type(exc).__name__}: {str(exc)[:80]}"

    with ThreadPool(min(threads, max(1, len(files)))) as pool:
        parsed_all = pool.map(_parse, files, chunksize=max(1, (len(files) + threads - 1) // threads))
    parsed = [(pid, s) for pid, s, err in parsed_all if s is not None]
    rows = [_orient_row(pid, err) for pid, s, err in parsed_all if s is None]

    # 2. Batched annotation: one mmseqs pass for TCR chains, one for MHC chains (no threads).
    records = _batch_annotate([s for _, s in parsed], _import_arda(), threads=threads)
    for (_pid, s), recs in zip(parsed, records):
        classify_chains(s, organism=organism, precomputed_records=recs)
    annotate_mhc_batch([s for _, s in parsed], threads=threads)

    def ref_id(s):
        cls = next((c.chain_supertype for c in s.chains
                    if c.chain_type in ("MHCa", "MHCb")), "MHCI")
        return reference_id or DEFAULT_REFERENCE.get(cls, "1ao7")

    # The fixed class references can trigger annotation too. Warm them before the
    # geometry pool, so lru_cache's concurrent cold misses cannot launch searches.
    ref_errors = {}
    if not force_pca:
        for rid in sorted({ref_id(s) for _, s in parsed}):
            try:
                _reference_structure(rid)
            except Exception as exc:  # noqa: BLE001 - retain per-query error/fallback behavior
                ref_errors[rid] = exc

    # 3. Structural alignment + write (CPU/SVD + I/O — thread-friendly, mmseqs-free).
    def _orient(item):
        pid, s = item
        try:
            error = ref_errors.get(ref_id(s)) if not force_pca else None
            fallback = error is not None and reference_id is None and isinstance(
                error, (FileNotFoundError, ValueError))
            if error is not None and not fallback:
                raise error
            return _finish_orient(s, pid, out, reference_id, force_pca or fallback, mmcif, compress)
        except Exception as exc:  # noqa: BLE001 - keep the batch resilient
            return _orient_row(pid, f"error: {type(exc).__name__}: {str(exc)[:80]}")

    with native_threads(), ThreadPool(min(threads, max(1, len(parsed)))) as pool:
        rows += pool.map(_orient, parsed, chunksize=max(1, (len(parsed) + threads - 1) // threads))

    df = pl.DataFrame(rows)
    metadata = Path(metadata) if metadata is not None else out / "orient_metadata.json"
    _write_metadata(df, metadata)
    ok = df.filter(pl.col("status") == "ok").height
    print(f"oriented {ok}/{df.height} structures -> {out}")
    return df


def _resolve_inputs(structures: str | Path) -> list:
    """Parse inputs from a file, directory, ``.tar.gz``, or a shell glob (``'data/*.pdb'``)."""
    from ..structure.io import iter_structures, parse_structure, structure_id_from_path

    spec = str(structures)
    if any(ch in spec for ch in "*?[") and not Path(spec).exists():
        import glob

        from ..structure.io import is_structure_file
        out = []
        for path in sorted(glob.glob(spec)):
            p = Path(path)
            if is_structure_file(p):
                out.append((structure_id_from_path(p), parse_structure(p)))
        return out
    return list(iter_structures(structures, importer=parse_structure))


def _output_target(out: str | Path, n_inputs: int, mmcif: bool, compress: bool) -> Path | None:
    """Validate ``out``; return a single output file path, or ``None`` if ``out`` is a directory.

    A structure-suffixed ``out`` (``oriented.pdb``, ``x.cif.gz``) means single-file output: its
    extension must match ``--mmCIF``/``--compress`` and there must be exactly one input. Anything
    else is treated as an output directory.
    """
    from ..structure.io import _strip_gz, is_structure_file

    out = Path(out)
    if not is_structure_file(out):
        return None  # directory
    if n_inputs != 1:
        raise ValueError(f"-o is a single file but {n_inputs} input structures were given; "
                         "pass an output directory instead")
    inner, gz = _strip_gz(out.name)
    is_cif = inner.lower().endswith((".cif", ".mmcif"))
    if is_cif != mmcif:
        raise ValueError(f"-o {out.name!r} extension does not match "
                         f"{'--mmCIF' if mmcif else 'PDB output'}")
    if gz != compress:
        raise ValueError(f"-o {out.name!r} {'must' if compress else 'must not'} end in .gz "
                         f"to match {'--compress' if compress else 'the uncompressed default'}")
    return out


def run_superimpose(
    structures: str | Path,
    out: str | Path,
    db_dir: str | Path | None = None,
    organism: str = "human",
    mmcif: bool = False,
    compress: bool = False,
    threads: int | None = None,
) -> pl.DataFrame:
    """Superimpose input structure(s) onto a canonical database; write oriented structures.

    ``structures`` is a file, directory, ``.tar.gz``, or a shell glob. ``out`` is an output
    directory, or — for a single input — a structure file whose extension must match
    ``mmcif``/``compress``. Annotation is BATCHED (one mmseqs pass over all inputs); only the
    mmseqs-free ensemble alignment + write runs on the thread pool (``threads`` workers, default
    all cores). See :func:`tcren.docking.superimpose` for the MHC-ensemble method.
    """
    from multiprocessing.pool import ThreadPool
    from ..runtime import native_threads, resolve_threads

    from ..annotation import classify_chains
    from ..annotation.arda_adapter import _import_arda
    from ..mhc import annotate_mhc_batch
    from ..docking.superimpose import superimpose, _canonical_references, _query_class_species
    from ..paths import canonical_dir
    from ..annotation.batch import _batch_annotate
    from ..structure.io import structure_output_path, write_structure

    parsed = _resolve_inputs(structures)
    single = _output_target(out, len(parsed), mmcif, compress)
    if single is None:
        Path(out).mkdir(parents=True, exist_ok=True)
    threads = resolve_threads(0 if threads is None else threads)

    # Batched annotation: one mmseqs pass for TCR chains, one for MHC chains (no threads).
    records = _batch_annotate([s for _, s in parsed], _import_arda(), threads=threads)
    for (_pid, s), recs in zip(parsed, records):
        classify_chains(s, organism=organism, precomputed_records=recs)
    annotate_mhc_batch([s for _, s in parsed], threads=threads)

    db_dir = Path(db_dir) if db_dir is not None else canonical_dir()
    ref_errors = {}
    for cls, species in sorted({_query_class_species(s) for _, s in parsed}):
        try:
            _canonical_references(db_dir, cls, species, organism, threads=threads)
        except Exception as exc:  # noqa: BLE001 - report the shared failure per query
            ref_errors[cls, species] = exc

    def _one(item):
        pid, s = item
        try:
            if _query_class_species(s) in ref_errors:
                raise ref_errors[_query_class_species(s)]
            oriented, res = superimpose(s, db_dir=db_dir, organism=organism, annotate=False)
            ok, reason = check_oriented_complex(oriented)
            if ok:
                dest = single if single is not None else structure_output_path(out, pid, mmcif, compress)
                write_structure(oriented, dest)
            return {"pdb.id": pid, "status": "ok" if ok else f"rejected: {reason}",
                    "reference.id": res.reference_id, "rmsd": res.rmsd,
                    "n.references": res.n_anchor_atoms}
        except Exception as exc:  # noqa: BLE001 - keep the batch resilient
            return {"pdb.id": pid, "status": f"error: {type(exc).__name__}: {str(exc)[:80]}",
                    "reference.id": None, "rmsd": None, "n.references": None}

    with native_threads(), ThreadPool(min(threads, max(1, len(parsed)))) as pool:
        rows = pool.map(_one, parsed, chunksize=max(1, (len(parsed) + threads - 1) // threads))

    df = pl.DataFrame(rows)
    ok = df.filter(pl.col("status") == "ok").height if df.height else 0
    print(f"superimposed {ok}/{df.height} structures -> {out}")
    if df.height and not ok:  # every input failed — say why instead of reporting "0/N" and exiting 0
        raise ValueError("no structure could be superimposed; first status: " + str(df["status"][0]))
    return df
