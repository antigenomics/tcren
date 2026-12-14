"""Command-line interface for tcren.

Commands are grouped in ``tcren --help``:

Scoring & prediction
    * ``tcren score`` — end-to-end candidate-epitope scoring (drop-in for ``run_TCRen.R``).
    * ``tcren rank`` — percentile-rank a peptide's energy against a random pMHC background.
    * ``tcren ddg`` — ΔΔG of peptide mutations (fast virtual-matrix path; alanine scan / neoantigens).
    * ``tcren assess`` — the score set on a folder of models: pose, binder, the five channels.
    * ``tcren energy`` — DOPE atom-level interface interaction energy (the ΔΔG ``e_native`` scorer).
    * ``tcren mechanics`` — interface mechanics (stiffness / rupture / coupling) — the koff proxies.
    * ``tcren scoring`` — per-interface contact energies Φ (``--delta`` for ΔΦ, ``--geometry`` for Q).
    * ``tcren surface`` — pMHC surface topology: height/hydropathy/charge maps + epitope comparison.
    * ``tcren cpl`` — combinatorial-peptide-library response matrix from one template structure.
    * ``tcren recognize`` — every interface descriptor, and Q/T/S from a feature table.

Annotation & contacts
    * ``tcren annotate`` — chain typing + region markup (TCR CDR/FR, MHC groove, peptide; ``--pseudo``).
    * ``tcren contacts`` — annotated residue or atom contact table for an interface.

Orientation & refinement
    * ``tcren superimpose`` — orient structure(s) onto the canonical database by MHC.
    * ``tcren refine`` — potential-guided peptide-pose refinement (DOPE MC; optional ``--substitute``).
    * ``tcren substitute-tcr`` — graft a donor TCR onto a host pMHC (a chimeric complex).

Reference data & potentials
    * ``tcren orient`` — build a canonical database from native complexes.
    * ``tcren shuffle`` — wrong-TCR-on-real-pMHC decoys, the negatives for a recognition model.
    * ``tcren derive-potential`` — derive a TCRen potential from a contact-map table.
    * ``tcren potts`` — the contact map as a Boltzmann field: ``fit`` a coupled model over the
      residue pairs that *could* have contacted, ``score`` a structure's map (energy, log Z,
      likelihood), ``contacts`` for per-residue-pair contact probabilities, ``map`` to close
      those onto a loop x peptide-position frequency map or a per-residue importance profile.
    * ``tcren fetch-data`` / ``fetch-recent`` — fetch reference sets / recent RCSB TCR-pMHC entries.
    * ``tcren build-mhc-ref`` — build the IMGT/HLA + mouse MHC allele reference.

Info
    * ``tcren info`` — version + dependency check.
    * ``tcren paper …`` — Nat Comput Sci 2022 reproduction helpers.
"""

from __future__ import annotations


from pathlib import Path
from typing import Annotated

import polars as pl
import typer

from . import __version__
from .runtime import native_threads, parallel_map, resolve_threads
from .annotation import classify_chains
from .contactmap import TCR_REGIONS, ContactMap
from .potential import Potential, derive_tcren, derive_tcren_loo, tcren, tcren2
from .energetics.scoring import score_peptides
from .structure import iter_structures, parse_structure
from .annotation.batch import iter_typed as _iter_typed

app = typer.Typer(
    add_completion=True,  # `tcren --install-completion` for bash/zsh; --show-completion to print
    help="Structure-based TCR–epitope recognition: score epitopes, rank binders, ΔΔG, "
         "orient/refine poses, and derive potentials from TCR:pMHC structures.",
)

# Help panels grouping the commands in `tcren --help` (rich_help_panel below). Typer orders
# panels by first use, so _P_MAIN must be used before any other panel for it to render first.
_P_MAIN = "Start here"
_P_SCORE = "Scoring & prediction"
_P_ANNOT = "Annotation & contacts"
_P_ORIENT = "Orientation & refinement"
_P_DATA = "Reference data & potentials"
_P_INFO = "Info"
paper_app = typer.Typer(add_completion=False, help="Nat Comput Sci 2022 reproduction.")
app.add_typer(paper_app, name="paper")


@app.callback()
def _runtime(ctx: typer.Context):
    """Use serial numerical kernels; command budgets control searches/coarse workers."""
    limits = native_threads()
    limits.__enter__()
    ctx.call_on_close(lambda: limits.__exit__(None, None, None))


def _score_pipeline_one(args):
    from .pipeline import run, score_row
    structure, kwargs = args
    try:
        return score_row(run(structure, typed=True, **kwargs))
    except Exception as exc:
        return {"pdb.id": structure.pdb_id, "Phi_total": None,
                "error": f"{type(exc).__name__}: {str(exc)[:80]}"}



def _typed_batch(structures, organism: str, mhc: bool = True, *, threads: int = 0) -> list:
    """Every structure of ``structures``, chain-typed and (optionally) MHC-annotated, BATCHED.

    Two mmseqs searches for the whole set, never two per structure. Calling ``classify_chains`` or
    ``annotate_mhc`` inside a ``for`` loop spawns one ``mmseqs easy-search`` per structure and the
    process startup dominates -- it is the single most repeated performance defect in this package
    and the reason ``tcren.annotation.batch`` exists. Any command that iterates a structure set
    goes through here.
    """
    # `structures` is a CLI -s spec: one path, a repeated flag, a comma-separated list, a glob or
    # a manifest. Resolving it here is what makes a repeated -s mean what it says -- `tcren score`
    # declared it as a single Path and silently kept only the last one.
    threads = resolve_threads(threads)
    structs = list(_iter_typed(structures, organism, threads=threads))
    if structs and mhc:
        from .mhc import annotate_mhc_batch
        annotate_mhc_batch(structs, threads=threads)
        from .mhc.metadata import apply_metadata
        apply_metadata(structs, structures)
    return structs


@paper_app.command("bootstrap")
def paper_bootstrap(
    structures: bool = typer.Option(True, "--structures/--no-structures"),
    canonical: bool = typer.Option(False, "--canonical", help="also fetch the Canonical2026 set"),
) -> None:
    """Fetch HF structure sets into notebooks/data/<Set>/ (gitignored; non-structure inputs
    are already committed under natcompsci2022/data_legacy/)."""
    from .paper import bootstrap as run

    summary = run(structures=structures, canonical=canonical)
    for k, v in summary.items():
        typer.echo(f"{k}: {v}")

from .pipeline import _BUNDLED_POTENTIALS  # the one map; see pipeline.py


def _load_potential(spec: str | None) -> Potential:
    """Resolve a potential from ``None`` (TCRen2, the default), a bundled name, or a CSV path."""
    if spec is None:
        return tcren2()
    if spec in _BUNDLED_POTENTIALS:
        return _BUNDLED_POTENTIALS[spec]()
    p = Path(spec)
    if p.exists():
        return Potential.from_csv(p)
    raise typer.BadParameter(
        f"potential not recognised: {spec!r} (use a bundled name "
        f"{sorted(_BUNDLED_POTENTIALS)} or an existing CSV path)"
    )


def _load_template_potentials(
    spec: str | None, mapping: Path | None, ids: list[str],
) -> Potential | dict[str, Potential]:
    """Resolve an explicit frozen potential for every scored template."""
    if mapping is None:
        return _load_potential(spec)
    if spec is not None:
        raise typer.BadParameter("--potential-map and --potential are mutually exclusive")
    table = pl.read_csv(mapping, separator="\t", infer_schema=False)
    if not {"complex.id", "potential"} <= set(table.columns) or table.is_empty():
        raise typer.BadParameter("--potential-map requires nonempty complex.id and potential columns")
    table = table.select("complex.id", "potential")
    if any(table[c].null_count() or (table[c].str.strip_chars() == "").any() for c in table.columns):
        raise typer.BadParameter("--potential-map requires nonempty IDs and potentials")
    table = table.with_columns(pl.col("complex.id").str.to_lowercase())
    if table["complex.id"].n_unique() != table.height or len(ids) != len(set(ids)):
        raise typer.BadParameter("--potential-map requires unique template IDs")
    if set(table["complex.id"]) != set(ids):
        raise typer.BadParameter("--potential-map IDs must match scored template IDs exactly")
    loaded, result = {}, {}
    for ident, value in table.iter_rows():
        key = value if value in _BUNDLED_POTENTIALS else str((mapping.parent / value).resolve())
        if key not in loaded:
            loaded[key] = _load_potential(key)
        result[ident] = loaded[key]
    return result


def _read_candidates(path: Path) -> list[str] | dict[str, list[str]]:
    """Candidate peptides: one flat list, or one list per template.

    A plain file is one peptide per line and every structure scores every peptide. A **manifest**
    is a TSV whose header names ``complex.id`` and ``peptide``, and each structure then scores only
    its own rows -- which is what a benchmark of many templates each with its own candidate pool
    needs. Without it that benchmark is one CLI call per unit, and each call re-runs the chain
    typing: 204 units became 204 mmseqs searches where one batched call does.
    """
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if not lines:
        return []
    header = lines[0].lower().replace(",", "\t").split("\t")
    if "complex.id" in header and "peptide" in header:
        sep = "," if "," in lines[0] else "\t"
        ic, ip = header.index("complex.id"), header.index("peptide")
        pools: dict[str, list[str]] = {}
        for line in lines[1:]:
            f = line.split(sep)
            pools.setdefault(f[ic].strip().lower(), []).append(f[ip].strip())
        return pools
    return [line for line in lines if line.lower() != "peptide"]


#: Re-exported so `screen`'s option defaults read from one place.
from .screen import MIN_COHORT as SCREEN_MIN_COHORT  # noqa: E402


def _screen_residue_chunk(structs):
    """Reduce a contiguous chunk to residue counts before returning to the parent."""
    from .contacts.observations import atom_inventory, contact_observations
    from .contacts.residue_surprise import residue_counts

    return pl.concat([
        residue_counts(atom_inventory(s), contact_observations(s, interface="tcr_peptide"))
        for s in structs
    ], how="vertical_relaxed")


def _screen_descriptors(structs: list, task, *, organism: str, threads: int, motif: bool = False) -> pl.DataFrame:
    """The component columns the screen reference names, for one already-typed batch.

    The structural alanine reference is taken on the side that VARIES, which is the whole point
    of splitting the tasks: the epitope for epitope ranking, the contacted CDRs for TCR ranking.
    Both are the STRUCTURAL form -- alanine truncated in 3D with the contact map rebuilt -- not
    the fixed-map virtual substitution.
    """
    from .contactmap import ContactMap
    from .exports import receptor_reference
    from .potential import mj, tcren2
    from .recognition import recognition_table
    from .topology.graph import recognition_graph_features
    from .screen import CohortKind

    # sc_shape and g_cyclo_frac come from the existing descriptor path, one batched call.
    # recognition_table takes (id, structure) pairs; _typed_batch hands back bare Structures.
    shape = pl.DataFrame(recognition_table(
        [(s.pdb_id, s) for s in structs], organism=organism,
        include=("interface", "topology"), threads=threads, annotate=False))
    key = "complex.id" if "complex.id" in shape.columns else "pdb.id"
    keep = [c for c in ("sc_shape", "g_cyclo_frac") if c in shape.columns]
    table = shape.select(pl.col(key).alias("complex.id"), *keep)

    peptide_pot, mhc_pot = tcren2(), mj()
    rows = []
    for s in structs:
        cm = ContactMap.from_structure(s, cutoff=5.0)
        if task is CohortKind.TCR_RANKING:
            row = receptor_reference(cm, peptide_pot, mhc_pot, structure=s, cutoff=5.0)
            rows.append({"complex.id": s.pdb_id,
                         "n_contacts_tp": cm.tcr_peptide().height,
                         "dFT_tcr_pep_cdr": row.get("dFT_tcr_pep_cdr"),
                         **recognition_graph_features(cm)})
        else:
            from .energetics.mutation import reference_delta
            peptide = next((c.sequence() for c in s.chains if c.chain_type == "PEPTIDE"), None)
            rows.append({"complex.id": s.pdb_id,
                         "n_contacts_tp": cm.tcr_peptide().height,
                         "dPhi_tcr_pep": float(reference_delta(
                             cm, peptide, peptide_pot, interface="tcr_peptide", structure=s))})
    # The energy frame has one row per structure and is the authority on membership; the shape
    # frame may be missing a row whose surface map failed, so join onto the energy frame.
    energy = pl.DataFrame(rows)
    if motif:
        from .runtime import parallel_map
        from .contacts.motif import bundled_enrichment

        size = max(1, (len(structs) + threads - 1) // threads)
        chunks = [structs[i:i + size] for i in range(0, len(structs), size)]
        residues = pl.concat(parallel_map(_screen_residue_chunk, chunks, threads),
                             how="vertical_relaxed")
        enrichment = bundled_enrichment(residues).rename({"id": "complex.id"})
        energy = energy.join(enrichment, on="complex.id", how="left", validate="1:1",
                             maintain_order="left")
    return energy.join(table, on="complex.id", how="left", validate="1:1", maintain_order="left")


def _screen_confidence(
    confidence: Path | None, structures, *, unit: str | None = None,
) -> pl.DataFrame | None:
    """ipTM for the set: an explicit table if given, otherwise the set's own metadata.tsv."""
    from .metadata import read_metadata

    if confidence is not None:
        sep = "," if Path(confidence).suffix.lower() == ".csv" else "\t"
        t = pl.read_csv(confidence, separator=sep, infer_schema_length=None,
                        schema_overrides={"complex.id": pl.String})
        missing = {"complex.id", "iptm"} - set(t.columns)
        if missing:
            raise typer.BadParameter(f"--confidence needs {sorted(missing)}; got {t.columns[:6]}")
        if t["complex.id"].is_duplicated().any():
            raise typer.BadParameter("--confidence has duplicate complex.id values")
        return t.select("complex.id", *[pl.col(c).cast(pl.Float64)
                        for c in ("iptm", "plddt") if c in t.columns],
                        *([unit] if unit in t.columns else []))
    tables = []
    for spec in (structures if isinstance(structures, list) else [structures]):
        meta = read_metadata(spec)
        if meta is not None and "iptm" in meta.columns:
            tables.append(meta.select(pl.col("id").cast(pl.String).alias("complex.id"),
                                      *[pl.col(c).cast(pl.Float64)
                                        for c in ("iptm", "plddt") if c in meta.columns],
                                      *([unit] if unit in meta.columns else [])))
    if not tables:
        return None
    merged = pl.concat(tables, how="diagonal_relaxed").unique(maintain_order=True)
    if merged["complex.id"].is_duplicated().any():
        raise typer.BadParameter("conflicting confidence metadata for duplicate complex.id")
    return merged



def _native_screen_table(
    structures, confidence, task: str, ranking_unit: str | None,
    contact_reference: Path | None, organism: str, threads: int,
) -> tuple[pl.DataFrame, str]:
    from .native_ranking import native_epitope_features, native_receptor_features
    from .screen import CohortKind, cohort_signature, identities

    if task not in ("tcr", "epitope"):
        raise ValueError("native structure ranking requires --task tcr or epitope")
    if (task == "tcr") != (contact_reference is not None):
        raise ValueError("--contact-reference is required for native TCR structures only")
    if ranking_unit in {"complex.id", "iptm", "plddt", "peptide"}:
        raise ValueError("--ranking-unit must name a separate cohort column")
    iptm = _screen_confidence(confidence, structures, unit=ranking_unit)
    if iptm is None:
        raise ValueError("provide ipTM with --confidence or metadata.tsv")
    single_unit = ranking_unit is None
    if single_unit:
        ranking_unit = "cohort"
    elif ranking_unit not in iptm.columns:
        raise ValueError(f"confidence metadata needs ranking-unit column {ranking_unit!r}")

    threads = resolve_threads(threads)
    batch = _typed_batch(structures, organism, threads=threads)
    if not batch or len({s.pdb_id for s in batch}) != len(batch):
        raise ValueError("native ranking requires a nonempty set with unique structure IDs")
    peptides, receptors = identities(batch)
    keys = pl.DataFrame({"complex.id": [s.pdb_id for s in batch]}).with_row_index("index")
    members = keys.join(iptm, on="complex.id", how="left", validate="1:1", maintain_order="left")
    if single_unit:
        members = members.with_columns(pl.lit("input").alias(ranking_unit))
    elif members[ranking_unit].null_count():
        raise ValueError("each structure needs a ranking-unit value in confidence metadata")
    for (unit,), group in members.group_by(ranking_unit, maintain_order=True):
        indices = group["index"].to_list()
        kind, _ = cohort_signature([peptides[i] for i in indices], [receptors[i] for i in indices])
        if kind is not CohortKind(task):
            raise ValueError(f"ranking unit {unit!r} does not match declared task {task!r}")
        if task == "tcr":
            mhc = {tuple(sorted((c.chain_type, c.sequence()) for c in batch[i].chains
                                if c.chain_type in {"MHCa", "MHCb"})) for i in indices}
            if len(mhc) != 1 or not next(iter(mhc)):
                raise ValueError(f"ranking unit {unit!r} requires matching MHC chain sequences")

    if contact_reference is None:
        features = native_epitope_features(batch, threads=threads)
    else:
        from .contacts.language import load_contact_language_reference

        model = load_contact_language_reference(contact_reference)
        features = native_receptor_features(batch, model, threads=threads)
    members = members.drop("index").with_columns(pl.Series("peptide", peptides))
    return members.join(features, on="complex.id", how="left", validate="1:1",
                        maintain_order="left"), ranking_unit


@app.command(rich_help_panel=_P_MAIN)
def screen(
    structures: list[str] = typer.Option(None, "-s", "--structures", help="structure file(s), directory, .tar.gz, glob, or a .txt manifest of paths; repeatable and comma-separable"),
    out: Path = typer.Option("screen.tsv", "-o", "--out", help="per-model score table (TSV)"),
    task: str = typer.Option("auto", "--task", help="auto|epitope|tcr; a declared task is verified against the structures"),
    method: Annotated[str, typer.Option("--method", help="legacy or native387-v1")] = "legacy",
    features: Annotated[Path | None, typer.Option("--features", help="prepared native387-v1 feature table")] = None,
    ranking_unit: Annotated[str | None, typer.Option("--ranking-unit", help="column identifying each native ranking unit")] = None,
    contact_reference: Annotated[Path | None, typer.Option("--contact-reference", help="versioned contact-language reference for native receptor structures")] = None,
    confidence: Path = typer.Option(None, "--confidence", help="table of complex.id, iptm and optional plddt (0–100); defaults to metadata.tsv"),
    confidence_context: str = typer.Option("cohort", "--confidence-context", help="cohort (default) | nearest-plddt (each model) | nearest-mean-plddt (supplied same-pMHC set); proxy modes require --task tcr and keep --min-cohort"),
    reference: Path = typer.Option(None, "--reference", help="frozen reference JSON (default: the bundled one for the detected task)"),
    min_cohort: int = typer.Option(SCREEN_MIN_COHORT, "--min-cohort", help="below this many models the combined score is withheld and only components are reported"),
    on_flag: str = typer.Option("report", "--on-flag", help="what to do when a cohort is flagged low_confidence: report (default, change nothing) | structure (drop ipTM, score on structure alone) | geometry (geometry component alone) | withhold | reverse. All but report are opt-in because the only evidence that acting helps comes from the evaluation panels themselves."),
    weight: float = typer.Option(None, "--weight", help="confidence weight in the reference combination, in [0, 1]; default: the reference's own, which is task-specific"),
    template_metadata: Path = typer.Option(None, "--template-metadata", help="TCR template inventory TSV with epitope column; records context (legacy references may select a weight)"),
    template_status: str = typer.Option(None, "--template-status", help="present|absent; explicit TCR template availability instead of an inventory"),
    organism: str = typer.Option("human", "--organism"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Rank a COHORT of modelled complexes — start here.

    \b
    A cohort holds one side fixed. The command works out which, and refuses a set that is
    neither rather than scoring it as though it were one:

      same receptor, peptides vary  ->  EPITOPE RANKING
      same pMHC, receptors vary     ->  TCR RANKING

    The two are different tasks and do not share a score. The alanine reference is taken on the
    side that VARIES — the epitope for epitope ranking, the contacted CDRs for TCR ranking — and
    topology is carried only for TCR ranking, because its direction inverts on peptide ranking.

    \b
    Keep generator ipTM alongside the energy and structural components. The default
    TCR combination uses ipTM, recognition cycle fraction and mock-calibrated
    motif enrichment. Its frozen weights depend on the unlabelled cohort mean
    pLDDT; provide generator plddt (0–100) alongside iptm in --confidence.

    The default cohort floor withholds the combined score below 30 contact-bearing models.
    For explicit small-set proxy scoring choose --task tcr, --confidence-context and
    --min-cohort 1; missing context and zero-contact models still withhold scores.

    Everything else in this package is a toolkit: `annotate` and `contacts` for markup and
    contact listing, `superimpose` for canonical orientation, `surface` for pMHC topography,
    `features` for the full descriptor table.
    """
    if method != "legacy":
        from .associations import read_table
        from .native_ranking import METHOD, rank_native_screen
        from .provenance import stamp

        if method != METHOD:
            raise typer.BadParameter(f"--method must be legacy or {METHOD}")
        if confidence_context != "cohort" or on_flag != "report" or weight is not None:
            raise typer.BadParameter("native ranking uses its fixed weights and cohort confidence")
        if template_metadata is not None or template_status is not None:
            raise typer.BadParameter("native ranking uses the bundled native reference for coverage")
        try:
            if structures:
                if features is not None:
                    raise ValueError("choose --structures or --features")
                table, ranking_unit = _native_screen_table(
                    structures, confidence, task, ranking_unit, contact_reference, organism, threads,
                )
            else:
                if features is None or not ranking_unit or confidence is not None or contact_reference is not None:
                    raise ValueError("native table ranking requires --features and --ranking-unit")
                table = read_table(features)
            result = rank_native_screen(table, task=task, ranking_unit=ranking_unit,
                                        min_cohort=min_cohort, reference_path=reference)
        except (OSError, ValueError, pl.exceptions.PolarsError) as exc:
            raise typer.BadParameter(str(exc)) from exc
        result.write_csv(out, separator="\t")
        stamp(out, command="screen", columns=result.columns, extra={
            "score_method": METHOD, "task": task, "ranking_unit": ranking_unit,
            "reference_sha256": result["native_reference_sha256"][0], "min_cohort": min_cohort,
            "contact_reference_sha256": (result["contact_reference_sha256"][0]
                                         if "contact_reference_sha256" in result.columns else None),
        })
        zero = result["no_interface"].sum()
        if zero:
            typer.echo(f"WARNING: {zero} zero-contact model(s), screen_score=0", err=True)
        typer.echo(f"wrote {out} ({result.height} rows)")
        return
    if not structures:
        raise typer.BadParameter("--structures is required for legacy screening")
    if features is not None or ranking_unit is not None or contact_reference is not None:
        raise typer.BadParameter("--features, --ranking-unit and --contact-reference require --method native387-v1")

    from .screen import (
        FLAGS as FLAG_TEXT, CohortKind, FlagResponse, apply_flag_response, bundled_reference,
        cohort_flags, cohort_signature, identities, read_reference, screen_scores,
        template_coverage, withhold_reason,
    )

    if task not in ("auto", "epitope", "tcr"):
        raise typer.BadParameter("--task must be auto, epitope or tcr")
    if confidence_context not in ("cohort", "nearest-plddt", "nearest-mean-plddt"):
        raise typer.BadParameter("--confidence-context must be cohort, nearest-plddt or nearest-mean-plddt")
    proxy_context = confidence_context != "cohort"
    if proxy_context and task != "tcr":
        raise typer.BadParameter("nearest confidence context requires explicit --task tcr")
    if template_status not in (None, "present", "absent"):
        raise typer.BadParameter("--template-status must be present or absent")
    if template_status is not None and template_metadata is not None:
        raise typer.BadParameter("use either --template-status or --template-metadata")
    n_threads = resolve_threads(threads)
    structs = _typed_batch(structures, organism, threads=n_threads)
    if not structs:
        raise typer.BadParameter(f"no structures found in {structures!r}")

    peptides, receptors = identities(structs)
    if proxy_context:
        mhc_sequences = [tuple(sorted((c.chain_type, c.sequence()) for c in s.chains
                                      if c.chain_type in {"MHCa", "MHCb"})) for s in structs]
        if len(set(peptides)) != 1 or any(not value for value in mhc_sequences) or len(set(mhc_sequences)) != 1:
            raise typer.BadParameter("nearest confidence context requires one peptide and matching observed MHC chain sequences")
    if proxy_context and len(set(peptides)) == len(set(receptors)) == 1:
        detected = CohortKind.TCR_RANKING
        summary = {"n_structures": len(structs), "n_distinct_peptides": 1, "n_distinct_receptors": 1}
    else:
        detected, summary = cohort_signature(peptides, receptors)
    if task != "auto" and CohortKind(task) is not detected:
        raise typer.BadParameter(
            f"--task {task} was declared but the structures are a {detected.value} cohort: "
            f"{summary['n_distinct_peptides']} distinct peptides and "
            f"{summary['n_distinct_receptors']} distinct receptors across "
            f"{summary['n_structures']} structures")

    coverage = None
    if template_metadata is not None:
        if detected is not CohortKind.TCR_RANKING:
            raise typer.BadParameter("--template-metadata applies only to TCR ranking")
        try:
            coverage = template_coverage(peptides[0], template_metadata)
        except ValueError as exc:
            raise typer.BadParameter(str(exc)) from exc

    if template_status is not None:
        if detected is not CohortKind.TCR_RANKING:
            raise typer.BadParameter("--template-status applies only to TCR ranking")
        coverage = {"native_template": template_status == "present", "source": "explicit status"}

    ref = bundled_reference(detected) if reference is None else read_reference(reference)
    use_motif = ref.get("score_method") == "confidence_motif"
    if proxy_context and not use_motif:
        raise typer.BadParameter("nearest confidence context requires the TCR confidence-motif reference")
    table = _screen_descriptors(structs, detected, organism=organism, threads=n_threads,
                                motif=use_motif)
    iptm = _screen_confidence(confidence, structures)
    if iptm is not None:
        table = table.join(iptm, on="complex.id", how="left", validate="1:1", maintain_order="left")
    else:
        table = table.with_columns(iptm=pl.lit(None, dtype=pl.Float64))

    if use_motif and "plddt" not in table.columns:
        table = table.with_columns(plddt=pl.lit(None, dtype=pl.Float64))
    if (template_metadata is not None and weight is None
            and "template_absent_weight" not in ref and not use_motif):
        raise typer.BadParameter("legacy --template-metadata requires explicit --weight")
    flags = cohort_flags(table, ref, min_cohort=min_cohort, confidence_context=confidence_context)
    # Flags report by default; changing the score requires an explicit --on-flag response.
    try:
        response = FlagResponse(on_flag)
    except ValueError as exc:
        raise typer.BadParameter(
            f"--on-flag must be one of {', '.join(r.value for r in FlagResponse)}") from exc
    suppress = withhold_reason(flags, detected)
    result = screen_scores(table, ref, weight=weight, min_cohort=min_cohort, suppress=suppress,
                           native_template=coverage["native_template"] if coverage else None,
                           confidence_context=confidence_context)
    # Act on a flag only if asked, and never on a cohort whose score was already withheld for
    # size -- rewriting a score that does not exist would only confuse the reason column.
    acted = None
    if (response is not FlagResponse.REPORT and flags.get("low_confidence") is True
            and not flags.get("small_cohort")):
        acted = f"low_confidence: {FLAG_TEXT['low_confidence']}"
        result = apply_flag_response(result, table, ref, response=response, reason=acted,
                                     confidence_context=confidence_context)
    for name in ("small_cohort", "no_interface", "forced_pose", "low_confidence",
                 "confidence_disagrees"):
        result = result.with_columns(pl.lit(flags.get(name)).alias(f"flag_{name}"))
    result = result.with_columns(
        cohort_mean_iptm=pl.lit(flags.get("mean_iptm")),
        cohort_confidence_z=pl.lit(flags.get("cohort_confidence_z")),
        cohort_n_no_interface=pl.lit(flags.get("n_no_interface")),
        cohort_confidence_structure_agreement=pl.lit(
            flags.get("confidence_structure_agreement")))
    result.write_csv(out, separator="\t")
    from .provenance import stamp
    stamp(out, command="screen", extra={"task": detected.value, "format": ref["format"],
                                        "score_method": ref.get("score_method", "stouffer"),
                                        "flags": {k: v for k, v in flags.items()},
                                        "on_flag": response.value,
                                        "flag_response_applied": acted is not None,
                                        "reference_sha256": ref["reference_sha256"],
                                        "weight": weight if weight is not None
                                        else ref.get("default_weight"),
                                        "template_gate": coverage,
                                        "effective_weight": result["confidence_weight"][0],
                                        "min_cohort": min_cohort,
                                        "confidence_context": confidence_context,
                                        "cohort": summary})
    scored = int(result["screen_score"].is_not_null().sum())
    discarded = int(result["no_interface"].sum()) if "no_interface" in result.columns else 0
    raised = [k for k in ("small_cohort", "no_interface", "forced_pose", "low_confidence",
                          "confidence_disagrees") if flags.get(k) is True]
    typer.echo(
        f"{detected.value} cohort: {summary['n_structures']} models, "
        f"{summary['n_distinct_peptides']} peptide(s), {summary['n_distinct_receptors']} receptor(s)"
        + (f"; mean ipTM {flags['mean_iptm']:.3f} (z {flags['cohort_confidence_z']:+.2f})"
           if flags.get("cohort_confidence_z") == flags.get("cohort_confidence_z") else "")
        + (f"; {discarded} zero-contact models scored 0" if discarded else "")
        + (f"; flags: {', '.join(raised)}" if raised else "; no flags")
        + ("" if iptm is not None else "; no ipTM supplied"))
    if discarded:
        typer.echo(
            f"WARNING: {discarded} model(s) have zero TCR:peptide contacts; screen_score=0 "
            "(no binding interface in the supplied model; no_interface=true).", err=True)
    if acted and response is not FlagResponse.WITHHOLD:
        typer.echo(f"--on-flag {response.value} applied — {acted}")
    if scored:
        typer.echo(f"{scored} models scored")
    else:
        # read the reason off the table rather than re-deriving it, so the line cannot disagree
        # with the column: a flag response and the size floor withhold for different reasons.
        reasons = [r for r in result["score_unavailable"].unique().to_list() if r]
        typer.echo("combined score withheld — "
                   + (reasons[0] if reasons else f"cohort below --min-cohort {min_cohort}"))


@app.command(rich_help_panel=_P_INFO)
def info() -> None:
    """Show version and dependency availability."""
    typer.echo(f"tcren {__version__}")
    try:
        import arda  # noqa: PLC0415

        arda_status = f"available ({Path(arda.__file__).parent})"
    except ImportError:
        arda_status = "NOT available — run: pip install arda-mapper (or bash setup.sh)"
    typer.echo(f"arda: {arda_status}")
    typer.echo(f"default potential TCRen2: {tcren2().matrix.height} pairs "
               f"(karnaukhov2022: {tcren().matrix.height})")


_REGION_CHAINS = {
    "tcr": {"TRA", "TRB", "TRD", "TRG"},
    "mhc": {"MHCa", "MHCb", "B2M"},
    "peptide": {"PEPTIDE"},
}


@app.command(rich_help_panel=_P_ANNOT)
def annotate(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, directory, or .tar.gz (.pdb/.cif/.pdb.gz/.cif.gz)"),
    out: Path = typer.Option("markup.csv", "-o", "--out", help="output residue-markup CSV"),
    regions: str = typer.Option("all", "--regions", help="which chains to annotate: all|tcr|mhc|peptide"),
    pseudo: bool = typer.Option(False, "--pseudo", help="also mark MHC pseudosequence (MPS) residues"),
    organism: str = typer.Option("human", "--organism"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Annotate chains and emit a per-residue region-markup table.

    Covers TCR (CDR/FR), MHC groove (helices/floor) and peptide in one pass — ``--regions``
    restricts the output to one chain class. ``--pseudo`` additionally marks the NetMHCpan MHC
    pseudosequence residues (region ``MPS``). MHC groove + ``MPS`` require MHC annotation, which
    runs automatically when needed.
    """
    from .contacts.table import residue_annotation

    if regions not in ("all", "tcr", "mhc", "peptide"):
        raise typer.BadParameter("--regions must be one of all|tcr|mhc|peptide")
    want_mhc = pseudo or regions in ("all", "mhc")
    keep = None if regions == "all" else _REGION_CHAINS[regions]

    frames = []
    for s in _typed_batch(structures, organism, mhc=want_mhc, threads=threads):
        pid = s.pdb_id
        if pseudo:
            from .mhc import annotate_pseudo
            annotate_pseudo(s)
        df = residue_annotation(s).with_columns(pl.lit(pid).alias("pdb.id"))
        if keep is not None:
            df = df.filter(pl.col("chain.type").is_in(list(keep)))
        frames.append(df)
    pl.concat(frames).write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command(rich_help_panel=_P_ANNOT)
def contacts(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, directory, or .tar.gz (.pdb/.cif/.pdb.gz/.cif.gz)"),
    out: Path = typer.Option("contacts.csv", "-o", "--out"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    interface: str = typer.Option("tcr_peptide", "--interface", help="tcr_peptide|tcr_mhc|peptide_mhc|all"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    atom_pairs: str = typer.Option(
        "closest", "--atom-pairs", help="closest per residue pair, or all heavy-atom pairs"
    ),
    typicality: bool = typer.Option(
        False, "--typicality", help="output one Native387 typicality row per structure"
    ),
    organism: str = typer.Option("human", "--organism"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Compute and emit an annotated contact table."""
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    if atom_pairs not in ("closest", "all"):
        raise typer.BadParameter("--atom-pairs must be closest or all")
    if typicality:
        if cutoff != 5.0 or regions != "all" or interface not in ("all", "tcr_peptide"):
            raise typer.BadParameter(
                "--typicality requires a 5 Å cutoff, all regions, and tcr_peptide or all"
            )
        from .contact_typicality import contact_typicality, native_contact_observations

        scope = "complex" if interface == "all" else interface
        alphabet = "atom" if atom_pairs == "all" else "residue"
        batch = _typed_batch(structures, organism, mhc=scope == "complex", threads=threads)
        if not batch:
            raise typer.BadParameter(f"no structures found in {structures!r}")
        observations = pl.concat([
            native_contact_observations(s, alphabet=alphabet, scope=scope) for s in batch
        ])
        table = contact_typicality(observations, [s.pdb_id for s in batch],
                                   alphabet=alphabet, scope=scope)
        table.write_csv(out)
        typer.echo(f"wrote {out} ({table.height} structures)")
        return
    all_atoms = atom_pairs == "all"
    # An MHC-side interface selects nothing until annotate_mhc splits "MHC" into MHCa/MHCb, and
    # `ContactMap.interface` now refuses rather than returning an empty frame. `all` needs it too:
    # the unrefined table is missing every MHC-side row without saying so.
    need_mhc = interface in ("tcr_mhc", "peptide_mhc", "all")
    frames = []
    for s in _typed_batch(structures, organism, mhc=need_mhc, threads=threads):
        cm = ContactMap.from_structure(s, cutoff=cutoff, atom_pairs=all_atoms)
        if interface == "all":
            table = cm.labeled_contacts() if all_atoms else cm.contacts
        else:
            table = cm.interface(interface, tcr_regions=regions)
            if all_atoms:
                table = table.with_columns(pl.lit(interface).alias("interface"))
        frames.append(table)
    pl.concat(frames).write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command(rich_help_panel=_P_DATA)
def orient(
    structures: Path = typer.Option(..., "-s", "--structures", help="PDB/CIF file or directory of native complexes"),
    out: Path = typer.Option("oriented", "-o", "--out", help="output dir for oriented structures"),
    metadata: Path = typer.Option(None, "--metadata", help="metadata table (default: <out>/orient_metadata.json, the format `superimpose` reads; .csv writes CSV)"),
    organism: str = typer.Option("human", "--organism"),
    reference_id: str = typer.Option(None, "--reference", help="force a reference complex id"),
    force_pca: bool = typer.Option(False, "--force-pca", help="skip native superposition"),
    threads: int = typer.Option(None, "--threads", "-t", help="threads for alignment/IO (default: all cores)"),
    mmcif: bool = typer.Option(False, "--mmCIF", help="write mmCIF (.cif) instead of PDB"),
    compress: bool = typer.Option(False, "--compress", help="gzip the output (.gz)"),
) -> None:
    """Build a canonical database: orient native TCR-pMHC complexes into the common MHC frame.

    Derives the per-class canonical frame and writes every complex into it (A–E chains). This is
    how the bundled ``Canonical2026`` set is produced; use ``superimpose`` to bring a *new*
    structure into an existing canonical database.
    """
    from .docking import run_folder

    run_folder(structures, out, metadata=metadata, organism=organism,
               reference_id=reference_id, force_pca=force_pca, threads=threads,
               mmcif=mmcif, compress=compress)


@app.command(rich_help_panel=_P_DATA)
def shuffle(
    structures: Path = typer.Option(..., "-s", "--structures", help="dir of ORIENTED TCR-pMHC (co-framed; run `orient`/`superimpose` first)"),
    out: Path = typer.Option("shuffled", "-o", "--out", help="output dir for decoy complexes"),
    n: int = typer.Option(10, "--n", help="decoys generated per pMHC"),
    seed: int = typer.Option(0, "--seed"),
    within_class: bool = typer.Option(True, "--within-class/--any-class", help="graft only same-MHC-class TCRs"),
    organism: str = typer.Option("human", "--organism"),
    compress: bool = typer.Option(False, "--compress", help="gzip the output (.gz)"),
) -> None:
    """Generate wrong-TCR-on-real-pMHC decoys (a Shuffled set) for recognition models.

    Keeps each oriented complex's pMHC intact and grafts on ``n`` different complexes' TCRs (a within-MHC-class
    derangement, so no decoy reproduces a real pairing). Real (label 1) vs these decoys (label 0) trains a
    label-free TCR-recognition classifier. Inputs must be co-framed — run ``tcren orient`` first.
    """
    from .shuffle import run_shuffle

    written = run_shuffle(structures, out, n=n, seed=seed, within_class=within_class,
                          organism=organism, compress=compress)
    typer.echo(f"wrote {written} decoys to {out}")


@app.command(rich_help_panel=_P_ORIENT)
def superimpose(
    structures: str = typer.Option(..., "-s", "--structures", help="structure file, directory, .tar.gz, or a glob ('data/*.pdb')"),
    out: Path = typer.Option("superimposed", "-o", "--out", help="output directory, or a single structure file (one input)"),
    db: Path = typer.Option(None, "--db", help="canonical database dir (default: data/Canonical2026, fetched at install)"),
    organism: str = typer.Option("human", "--organism"),
    threads: int = typer.Option(None, "--threads", "-t", help="threads for the alignment/write (default: all cores)"),
    mmcif: bool = typer.Option(False, "--mmCIF", help="write mmCIF (.cif) instead of PDB"),
    compress: bool = typer.Option(False, "--compress", help="gzip the output (.gz)"),
) -> None:
    """Superimpose structure(s) onto a canonical database by MHC.

    Detects each input's MHC chains, class, and species, then superposes its conserved groove Cα
    onto *every* database structure of the same class and species and averages the transforms into
    one consensus placement. The database defaults to ``data/Canonical2026`` (populated at install).

    ``-s`` accepts a file, directory, ``.tar.gz``, or a shell glob. ``-o`` is an output directory,
    or — for a single input — a structure file whose extension must match ``--mmCIF``/``--compress``.
    Annotation is one batched mmseqs call; ``-t`` threads the alignment + write.
    """
    from .docking import run_superimpose

    try:
        run_superimpose(structures, out, db_dir=db, organism=organism,
                        threads=threads, mmcif=mmcif, compress=compress)
    except ValueError as exc:
        raise typer.BadParameter(str(exc)) from exc


@app.command("derive-potential", rich_help_panel=_P_DATA)
def derive_potential(
    contact_maps: Path | None = typer.Option(None, "-i", "--contact-maps", help="contact-map CSV"),
    out: Path = typer.Option("TCRen_potential.csv", "-o", "--out"),
    summary: Path | None = typer.Option(None, "--summary", help="summary CSV with a nonred flag"),
    nonred: bool = typer.Option(False, "--nonred", help="NOT USED FOR TCRen2. restrict to non-redundant structures"),
    structure_dir: Path | None = typer.Option(
        None, "--structure-dir",
        help="folder of PDBs to assemble contacts from (PDBs→contacts) when no -i CSV is given",
    ),
    interface: str = typer.Option("tcr_peptide", "--interface",
        help="directed derivation interface: tcr_peptide|tcr_mhc|peptide_mhc"),
    threads: int = typer.Option(0, "-t", "--threads", help="annotation CPUs; 0 uses all allocated"),
    redundancy_t: float | None = typer.Option(
        None, "--redundancy-t",
        help="NOT USED FOR TCRen2. non-redundancy clustering cutoff over αβ structures (off by default; "
             "requires markup, available with --structure-dir)",
    ),
    variant: str = typer.Option("classic", "--variant", help="classic|am"),
    pseudocount: int = typer.Option(1, "--pseudocount"),
    balance: str | None = typer.Option(
        None, "--balance",
        help="down-weight PDB redundancy: epitope|tcr|both. Each structure is weighted by "
             "the mean of 1/(structures sharing its value) over the chosen axes, so a "
             "re-solved complex counts once while a novel receptor on a common epitope "
             "still counts (requires --structure-dir)",
    ),
    weight_column: str | None = typer.Option(
        None, "--weight-column",
        help="explicit finite nonnegative per-contact weights in the input table; multiplied "
             "with --balance weights when both are supplied",
    ),
    drop_cys: bool | None = typer.Option(
        None, "--drop-cys/--keep-cys",
        help="override variant cysteine policy (classic drops receptor Cys; am keeps it)",
    ),
    loo: bool = typer.Option(False, "--loo", help="NOT USED FOR TCRen2. emit leave-one-out potentials instead"),
    contacts_out: Path | None = typer.Option(
        None, "--contacts-out",
        help="also write the contact table the derivation actually used. Any downstream analysis "
             "of the derivation must read THIS, not a separately assembled table, or the two "
             "describe different structure sets under one name",
    ),
    keep_withdrawn: bool = typer.Option(
        False, "--keep-withdrawn",
        help="keep withdrawn and superseded PDB entries. Off by default and only for auditing the "
             "difference; see data/pdb_withdrawn.csv for what is dropped and why",
    ),
) -> None:
    """Derive a TCRen potential from observed contacts.

    Provide contacts either as a precomputed ``-i`` CSV or as a ``--structure-dir`` of
    PDBs (assembled via ``annotate_structure_set``); pass exactly one. With a structure
    directory, ``--redundancy-t`` additionally restricts derivation to one representative
    per non-redundant cluster of αβ complexes (PDBs→contacts→cluster→derive in one call).
    """
    if (contact_maps is None) == (structure_dir is None):
        raise typer.BadParameter("pass exactly one of -i/--contact-maps or --structure-dir")

    if interface not in {"tcr_peptide", "tcr_mhc", "peptide_mhc"}:
        raise typer.BadParameter("--interface must be tcr_peptide, tcr_mhc or peptide_mhc")
    from .runtime import resolve_threads
    selected_threads = resolve_threads(threads)
    markup = None
    if structure_dir is not None:
        from .paper import annotate_structure_set
        contacts, markup = annotate_structure_set(
            structure_dir, interface=interface, threads=selected_threads,
            on_error="raise" if interface != "tcr_peptide" else "skip")
    else:
        contacts = pl.read_csv(contact_maps)

    include = None
    if nonred:
        if summary is None:
            raise typer.BadParameter("--nonred requires --summary")
        include = pl.read_csv(summary).filter(pl.col("nonred"))["pdb.id"].to_list()
    if redundancy_t is not None:
        from .potential import alphabeta_ids, nonredundant_ids
        if markup is None:
            raise typer.BadParameter("--redundancy-t requires markup (use --structure-dir)")
        ab = alphabeta_ids(contacts)
        include = nonredundant_ids(markup.filter(pl.col("pdb.id").is_in(ab)), t=redundancy_t)

    if markup is not None:
        # HARD RULE: tcren is for alpha-beta TCR : peptide-MHC and nothing else. A structure
        # missing either CDR3 or the peptide is not in scope, and it is not merely useless --
        # `--balance` skips a structure with a null on any axis, and `derive_tcren` then defaults
        # it to weight 1.0, the maximum. On Native2026 that admitted 12 files (3 pMHC-only, 8
        # single-chain, one gamma-delta), three near-duplicate pairs among them at full weight
        # each. There is no flag to turn this off.
        before = markup.height
        markup = markup.filter(
            pl.col("cdr3a").is_not_null() & pl.col("cdr3b").is_not_null()
            & pl.col("peptide").is_not_null()
        )
        if markup.height < before:
            typer.echo(f"alpha-beta TCR:pMHC only: {markup.height} of {before} structures kept")

        # A withdrawn PDB entry is not a judgement call. Two kinds are dropped and they fail
        # differently. A SUPERSEDED entry whose successor is also in the set puts one complex in
        # twice, which is precisely what a set built to be non-redundant must not contain, and the
        # redundancy weighting cannot see it because the two carry different ids. An entry
        # withdrawn WITHOUT a successor was withdrawn for a reason, and for 4euq that reason is a
        # TCR alpha chain modelled from the wrong gene at positions 93-98 -- the CDR3a region this
        # potential reads. Neither is correctable, so both are removed and the list says why.
        if not keep_withdrawn:
            from .potential import withdrawn_ids
            drop = withdrawn_ids()
            # 28IL explicitly supersedes 8RJ5 in its mmCIF. Older panels lack 28IL.
            if "28il" in markup["pdb.id"].str.to_lowercase():
                drop.add("8rj5")
            present = markup.filter(pl.col("pdb.id").str.to_lowercase().is_in(drop))
            if present.height:
                before_w = markup.height
                markup = markup.filter(~pl.col("pdb.id").str.to_lowercase().is_in(drop))
                names = ", ".join(sorted(present["pdb.id"].str.to_lowercase().to_list()))
                typer.echo(f"withdrawn PDB entries dropped: {before_w - markup.height} "
                           f"({names}); {markup.height} structures kept. "
                           f"--keep-withdrawn restores them")

        keep = set(markup["pdb.id"])
        include = sorted(keep) if include is None else [i for i in include if i in keep]

    weights = None
    if balance is not None:
        from .potential import balanced_weights
        axes = {"epitope": (("peptide",),),
                "tcr": (("cdr3a", "cdr3b"),),
                "both": (("peptide",), ("cdr3a", "cdr3b"))}.get(balance)
        if axes is None:
            raise typer.BadParameter("--balance must be one of: epitope, tcr, both")
        if markup is None:
            raise typer.BadParameter("--balance requires markup (use --structure-dir)")
        weights = balanced_weights(markup, axes=axes)

    if weight_column is not None:
        if weight_column not in contacts.columns:
            raise typer.BadParameter(f"missing weight column: {weight_column}")
        try:
            votes = contacts[weight_column].cast(pl.Float64)
        except pl.exceptions.InvalidOperationError as exc:
            raise typer.BadParameter("contact weights must be finite nonnegative numbers") from exc
        selected_votes = (votes.filter(contacts["pdb.id"].is_in(include))
                          if include is not None else votes)
        if (votes.null_count() or not votes.is_finite().all()
                or (votes < 0).any() or not (selected_votes > 0).any()):
            raise typer.BadParameter(
                "contact weights must be finite nonnegative numbers with at least one positive weight")
    if loo and (weight_column is not None or drop_cys is not None):
        raise typer.BadParameter("--loo does not support --weight-column or cysteine overrides")

    if loo:
        ids = include or contacts["pdb.id"].unique().to_list()
        derive_tcren_loo(contacts, ids, variant=variant, pseudocount=pseudocount).write_csv(str(out))
    else:
        pot = derive_tcren(contacts, include=include, variant=variant,
                           pseudocount=pseudocount, weights=weights,
                           weight_col=weight_column, drop_cys=drop_cys)
        pot.to_csv(out)
    typer.echo(f"wrote {out}")

    if contacts_out is not None:
        # The contact table AFTER every filter, so a downstream count of structures or contacts is
        # a count of what the shipped matrix was derived from. Assembling a second table by hand and
        # counting that is how a manuscript comes to report a derivation set the matrix never saw.
        used = contacts if include is None else contacts.filter(pl.col("pdb.id").is_in(include))
        if interface != "tcr_peptide" and weights is not None:
            used = used.with_columns(pl.col("pdb.id").replace_strict(
                weights, return_dtype=pl.Float64).alias("structure_weight"))
        used.write_csv(str(contacts_out))
        from .provenance import stamp
        n_kept = len(include) if include is not None else contacts["pdb.id"].n_unique()
        stamp(contacts_out, command="derive-potential --contacts-out",
              extra={"structures_kept": int(n_kept), "interface": interface,
                     "threads": selected_threads,
                     "structures_with_contacts": int(used["pdb.id"].n_unique()),
                     "contacts": int(used.height), "balance": balance, "variant": variant,
                     "weight_column": weight_column, "drop_cys": drop_cys})
        typer.echo(f"wrote {contacts_out} ({used.height} contacts over "
                   f"{used['pdb.id'].n_unique()} of {n_kept} kept structures) -- the table the "
                   f"matrix was derived from, for any downstream count")



@app.command("potential-table", rich_help_panel=_P_DATA)
def potential_table(
    potential: str | None = typer.Option(
        None, "-p", "--potential",
        help="bundled name or a CSV path; default TCRen2",
    ),
    out: Path = typer.Option("potential.csv", "-o", "--out"),
) -> None:
    """Write out the residue-pair energy table behind ``-p``, as a long-form CSV.

    Nothing is computed: this is the shipped matrix, resolved by the same name every scoring
    command resolves, so a figure or a table can be drawn from the command line rather than from
    a file path into the installed wheel.
    """
    pot = _load_potential(potential)
    pot.to_csv(out)
    typer.echo(f"{pot.name}: {pot.matrix.height} pairs over {len(pot.alphabet)} residues -> {out}")

@app.command("reference", rich_help_panel=_P_DATA)
def native_reference(
    show: bool = typer.Option(False, "--show", help="print the complete reference and digest"),
) -> None:
    """Inspect the bundled, content-verified native reference."""
    import json

    from .native_reference import load_native_reference

    reference = load_native_reference()
    keys = ("version", "reference_sha256", "native_structures", "cutoff_A")
    output = reference if show else {key: reference[key] for key in keys}
    typer.echo(json.dumps(output, indent=2, sort_keys=True))


@app.command("fetch-data", rich_help_panel=_P_DATA)
def fetch_data(
    canonical: bool = typer.Option(True, "--canonical/--no-canonical", help="also fetch Canonical2026"),
    sets: str = typer.Option(
        "", "--sets",
        help="comma-separated set names, or 'all'. Default: Native141226 (+ Canonical2026). "
             "Use --list to see what exists",
    ),
    list_only: bool = typer.Option(False, "--list", help="list every set on the Hub and exit"),
    tables: bool = typer.Option(
        False, "--tables",
        help="also fetch the derived-table deposit: the outputs of the corpus-scale featurisations "
             "that do not fit in the reproduction budget",
    ),
    dest: Path = typer.Option(None, "--dest", help="where to put it (default: $TCREN_DATA_DIR)"),
    force: bool = typer.Option(False, "--force", help="re-fetch sets already present"),
) -> None:
    """Populate ``data/`` with the reference structure sets from the HF dataset.

    Run once at install (``setup.sh`` does this). With no options it fetches ``Native141226`` (the
    orientation references) and ``Canonical2026`` (the default ``superimpose`` database) into
    ``$TCREN_DATA_DIR``, skipping what is already there.

    ``--sets`` reaches the rest of the deposit. The listing is read from the Hub rather than
    hard-coded, so a set added there is fetchable at once::

        tcren fetch-data --list
        tcren fetch-data --sets all
        tcren fetch-data --sets cpl,tcrvdb,garcia_b27

    ``--tables`` adds the derived-table deposit. Those files are the outputs of featurisations
    that take hours over tens of thousands of structures, and each carries the verbatim command,
    the released version and the descriptor-catalogue digest that produced it, so fetching them is
    a shortcut through work that is published rather than a substitute for it.
    """
    import importlib

    bootstrap = importlib.import_module(".paper.bootstrap", __package__)
    from .paths import data_dir

    out = dest or data_dir()

    if list_only:
        listing = bootstrap.hf_listing()
        width = max(len(k) for k in listing) if listing else 10
        typer.echo(f"{bootstrap.HF_REPO}:")
        for name, meta in sorted(listing.items()):
            typer.echo(f"  {name:<{width}}  {meta['files']:>5} files  "
                       f"{meta['bytes'] / 1e6:>8.1f} MB")
        typer.echo(f"\nfetch with: tcren fetch-data --sets {','.join(sorted(listing)[:3])}  "
                   f"(or --sets all)")
        return

    if sets.strip().lower() == "all":
        folders = tuple(sorted(bootstrap.hf_listing()))
    elif sets.strip():
        folders = tuple(x.strip() for x in sets.split(",") if x.strip())
        known = set(bootstrap.hf_listing())
        unknown = [f for f in folders if f not in known]
        if unknown:
            raise typer.BadParameter(
                f"no such set on {bootstrap.HF_REPO}: {', '.join(unknown)}. "
                f"Run `tcren fetch-data --list` to see what exists")
    else:
        folders = ("Native141226",) + (("Canonical2026",) if canonical else ())

    summary = bootstrap.fetch_hf_structures(out, folders=folders, force=force)
    for k, v in summary.items():
        typer.echo(f"{k}: {v} files")

    if tables:
        n = bootstrap.fetch_hf_tables(out, force=force)
        typer.echo(f"derived tables: {n} files from {bootstrap.HF_TABLES_REPO}")


@app.command("build-mhc-ref", rich_help_panel=_P_DATA)
def build_mhc_ref(
    species: str = typer.Option("human,mouse", "--species", help="comma-separated"),
    force_download: bool = typer.Option(False, "--force-download"),
    all_alleles: bool = typer.Option(False, "--all-alleles", help="Keep the full source protein vocabulary for explicit fine mapping."),
) -> None:
    """Prepare the MHC reference from bundled sources; --force-download refreshes raw inputs."""
    from .mhc import reference

    fasta = reference.build(
        species=tuple(s.strip() for s in species.split(",")), force_download=force_download,
        all_alleles=all_alleles,
    )
    typer.echo(f"MHC reference written to {fasta}")


@app.command("fetch-recent", rich_help_panel=_P_DATA)
def fetch_recent(
    dest: Path = typer.Option(None, "--dest", help="output dir (default: data/pdb_recent)"),
    discover: bool = typer.Option(False, "--discover", help="also RCSB-search new TCR-pMHC entries"),
    after: str = typer.Option(None, "--after", help="discovery: release date >= YYYY-MM-DD"),
    organism: str = typer.Option("human", "--organism"),
) -> None:
    """Download recent TCR-pMHC structures from RCSB into data/pdb_recent.

    Seeds with the Native141226 ids; with --discover also full-text-searches RCSB for new
    entries. Each is pulled as mmCIF (.cif.gz; handles extended PDB ids), annotated, and kept
    only if it has all 5 required chains (MHCa + b2m/MHCb + peptide + TCR pair).
    """
    from .recent import discover_similar, fetch_ids, native_ids

    ids = native_ids()
    if discover:
        have = set(ids)
        ids = ids + [i for i in discover_similar(after_date=after) if i not in have]
    summary = fetch_ids(ids, dest=dest, organism=organism)
    for k, v in summary.items():
        typer.echo(f"{k}: {v}")


def _soft_score(structure, candidates, potential, interface, cutoff, contact_probabilities):
    """Score candidates over rotamer-averaged contact probabilities instead of a hard contact map.

    Built as its own map because the probabilities carry pairs the input pose never contacted, which
    a ContactMap by construction cannot hold.
    """
    import numpy as np

    p = contact_probabilities(structure, interface, cutoff=cutoff)
    matrix, index = potential.as_matrix()
    pep = next(c for c in structure.chains if c.chain_type == "PEPTIDE")
    pos = {r.seq_index: i for i, r in enumerate(pep.residues)}
    to_pos = np.array([pos.get(i, -1) for i in p["residue.index.to"].to_list()], dtype=np.int64)
    fixed = np.array([index.get(a, -1) for a in p["residue.aa.from"].to_list()], dtype=np.int64)
    w = p["p"].to_numpy()

    rows = []
    for peptide in candidates:
        if len(peptide) != len(pep.residues):
            continue
        sub = np.array([index.get(peptide[q], -1) if 0 <= q < len(peptide) else -1 for q in to_pos],
                       dtype=np.int64)
        ok = (fixed >= 0) & (sub >= 0)
        rows.append({"complex.id": structure.pdb_id, "peptide": peptide,
                     "score": float(np.nansum(matrix[fixed[ok], sub[ok]] * w[ok]))})
    return (pl.DataFrame(rows, schema={"complex.id": pl.Utf8, "peptide": pl.Utf8,
                                       "score": pl.Float64})
            .with_columns(pl.lit(potential.name).alias("potential"))
            .select("complex.id", "peptide", "potential", "score").sort("complex.id", "score"))


def _score_weights(structure, cm, interface, regions, drop_untyped, position_scheme):
    """Combine the optional contact-type and peptide-position weights, or None when both are off."""
    import numpy as np

    if not drop_untyped and position_scheme == "uniform":
        return None
    w = np.ones(cm.interface(interface, tcr_regions=regions).height, dtype=np.float64)
    if drop_untyped:
        from .contact_types import classify_contacts, stacked_pairs, type_weights
        typed = classify_contacts(cm.interface(interface, tcr_regions=regions), "v2",
                                  stacked_pairs(structure))
        w *= type_weights(typed)
    if position_scheme != "uniform":
        from .energetics.scoring import peptide_positions, position_weights
        w *= position_weights(peptide_positions(cm, structure, interface, regions), position_scheme)
    return w


def _reference_energy(structure, cm, potential, interface, regions, mode, reference_aa,
                      cutoff, drop_untyped=False, position_scheme="uniform"):
    """Φ of the poly-``reference_aa`` peptide — the constant ``--delta`` subtracts.

    It does not depend on the candidate, so one call per template covers the whole pool. The two
    modes are different quantities: ``virtual`` charges the reference for every contact the real
    side chains make, ``structural`` truncates the peptide and lets the reference find its own
    contacts, which is what a poly-alanine baseline is meant to mean.
    """
    from .energetics.mutation import _mutant_map, _score_one

    ref = reference_aa * cm.peptide_length
    if mode == "virtual":
        w = _score_weights(structure, cm, interface, regions, drop_untyped, position_scheme)
        return _score_one(cm, ref, potential, interface, regions, weights=w)
    rcm = _mutant_map(structure, ref, cutoff, False)
    # The rebuilt map has its own contacts, so a weight vector indexed on the template's would be
    # the wrong length; the reference is reweighted against its own.
    w = _score_weights(structure, rcm, interface, regions, drop_untyped, position_scheme)
    return _score_one(rcm, ref, potential, interface, regions, weights=w)


def _candidate_score_chunk(work):
    """Score a coarse contiguous template chunk without annotation searches."""
    entries, potentials, options = work
    interface, regions, cutoff, intra_weight, drop_untyped, position_scheme, soft, delta, reference, reference_aa = options
    frames = []
    for s, mine in entries:
        pot = potentials[str(s.pdb_id).lower()] if isinstance(potentials, dict) else potentials
        cm = ContactMap.from_structure(s, cutoff=cutoff, peptide_internal=bool(intra_weight))
        if soft:
            from .energetics.rotamers import contact_probabilities
            frames.append(_soft_score(s, mine, pot, interface, cutoff, contact_probabilities))
            continue
        w = _score_weights(s, cm, interface, regions, drop_untyped, position_scheme)
        frame = score_peptides(cm, mine, pot, interface=interface, tcr_regions=regions,
                               intra_weight=intra_weight, weights=w)
        if delta:
            frame = frame.with_columns(
                (pl.col("score") - _reference_energy(
                    s, cm, pot, interface, regions, reference, reference_aa, cutoff,
                    drop_untyped, position_scheme)).alias("dphi"))
        frames.append(frame)
    return frames


@app.command(rich_help_panel=_P_SCORE)
def score(
    structures: list[str] = typer.Option(..., "-s", "--structures", help="structure file(s), directory, .tar.gz, glob, or a .txt manifest of paths; repeatable and comma-separable"),
    candidates: Path = typer.Option(..., "-c", "--candidates", help="candidate epitopes file"),
    potential: str | None = typer.Option(None, "-p", "--potential", help="potential: bundled name (tcren2|native141226|native2026|released_tcren2|original_tcren|tcren2_em|karnaukhov2022|mj|keskin) or CSV path (default: tcren2)"),
    potential_map: Path | None = typer.Option(None, "--potential-map", exists=True, dir_okay=False, help="TSV: complex.id,potential; frozen bundled name or CSV per scored template; mutually exclusive with --potential"),
    out: Path = typer.Option("candidate_epitopes_TCRen.csv", "-o", "--out"),
    interface: str = typer.Option("tcr_peptide", "--interface"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    intra_weight: float = typer.Option(0.0, "--intra-weight", help="weight of the intra-peptide term: score = interface energy + w x the candidate's contact energy with itself (0 = off, the default)"),
    drop_untyped: bool = typer.Option(False, "--drop-untyped", help="ignore contacts that are only proximity (no salt bridge / h-bond / stacking / hydrophobic / polar chemistry)"),
    position_scheme: str = typer.Option("uniform", "--position-weights", help="weight contacts by where they sit on the peptide: uniform|central|tcr_facing"),
    soft: bool = typer.Option(False, "--soft", help="rotamer-averaged contacts: replace the hard 5 A cutoff with a Boltzmann-weighted contact probability over chi rotamers"),
    delta: bool = typer.Option(False, "--delta", help="also report ΔΦ, the poly-alanine-referenced energy"),
    reference: str = typer.Option("structural", "--reference", help="how the poly-alanine baseline is built for --delta: structural (rebuild its own contacts) or virtual (re-index on the template map)"),
    reference_aa: str = typer.Option("A", "--reference-aa", help="reference residue for --delta (default: alanine)"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Score candidate epitopes against input structures (end-to-end pipeline).

    ``--intra-weight`` adds the term the interface sum omits: a candidate threaded onto the
    template's peptide conformation also pays for the contacts that conformation makes it have
    with **itself** (5 Å, sequence separation >= 3, MJ). It is off by default; a class-I 9-mer is
    extended and makes zero to two such contacts, so it separates candidates only where the peptide
    is genuinely bulged or self-packed.

    ``--delta`` adds ``dphi`` = Φ(candidate) − Φ(poly-alanine), the referenced energy of
    :func:`tcren.ddg.reference_delta`. Φ(reference) does not depend on the candidate, so it is
    computed **once per template** and subtracted from every row. The two references are not the
    same quantity and are not interchangeable. ``--reference structural`` (the default) truncates
    the peptide and **recomputes the contact map**, so the baseline is what backbone plus Cβ alone
    reach; ``--reference virtual`` re-indexes poly-alanine on the template's own map, so the
    baseline is charged for every contact the real side chains make. On 2b4/3QIB under
    ``karnaukhov2022`` the two read −1.3916 and −0.0166.

    On a single template ΔΦ is Φ minus a constant and cannot change a ranking — it changes the
    scale and the zero. It separates candidates only where each carries its **own** structure, and
    across templates it is what makes two units commensurate.

    ``--drop-untyped``, ``--position-weights`` and ``--soft`` all reweight the same sum, and all
    default to off so the score is unchanged unless asked. The first uses the chemical typing to
    ignore pairs that are within 5 Å but make no interaction; the second says a contact under the
    CDR3 loops in the middle of the peptide is not worth the same as one at an anchor the TCR never
    touches; the third replaces the hard cutoff with a contact *probability* averaged over side-chain
    rotamers, which is what stops a single wrong χ1 from moving the energy by more than the energy
    itself (measured ``|ΔΦ|`` 0.524 → 0.054 under a deliberately wrong rotamer).
    """
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    from .energetics.scoring import POSITION_SCHEMES
    if position_scheme not in POSITION_SCHEMES:
        raise typer.BadParameter(f"--position-weights must be one of {'|'.join(POSITION_SCHEMES)}")
    if reference not in ("structural", "virtual"):
        raise typer.BadParameter("--reference must be structural or virtual")
    cands = _read_candidates(candidates)
    pools = cands if isinstance(cands, dict) else None
    threads = resolve_threads(threads)
    entries = []
    for s in _typed_batch(structures, organism, mhc=soft, threads=threads):
        # Manifest pools belong to one template; a flat pool applies to every template.
        mine = pools.get(str(s.pdb_id).lower()) if pools is not None else cands
        if mine:
            entries.append((s, mine))
    pot = _load_template_potentials(potential, potential_map, [str(s.pdb_id).lower() for s, _ in entries])
    options = (interface, regions, cutoff, intra_weight, drop_untyped, position_scheme,
               soft, delta, reference, reference_aa)
    count = min(threads, len(entries))
    work = [(entries[i*len(entries)//count:(i+1)*len(entries)//count], pot, options)
            for i in range(count)]
    frames = [frame for group in parallel_map(_candidate_score_chunk, work, threads) for frame in group]
    result = pl.concat(frames) if frames else pl.DataFrame()
    result.write_csv(str(out))
    typer.echo(f"The ranked list of candidate epitopes can be found in {out}")


def _receptor_score_chunk(work):
    """Thread paired observed receptor regions onto physical TRA/TRB contacts."""
    entries, potentials, cutoff, receptor_region = work
    frames = []
    alphabet = set("ACDEFGHIKLMNPQRSTVWY")
    for structure, candidates in entries:
        pot = potentials[str(structure.pdb_id).lower()] if isinstance(potentials, dict) else potentials
        peptides = structure.by_type("PEPTIDE")
        if (len(peptides) != 1 or not peptides[0].residues or
                not set(peptides[0].sequence()) <= alphabet):
            raise ValueError(f"{structure.pdb_id}: require exactly one observed standard-amino-acid peptide")
        cm = ContactMap.from_structure(structure, cutoff=cutoff)
        chain_scores = []
        for chain_type, suffix in (("TRA", "a"), ("TRB", "b")):
            column = receptor_region + suffix
            chains = structure.by_type(chain_type)
            regions = [r for c in chains for r in c.regions if r.region_type == "CDR3"]
            if len(chains) != 1 or len(regions) != 1 or not regions[0].residues:
                raise ValueError(f"{structure.pdb_id}: require exactly one observed {chain_type} CDR3")
            region = regions[0]
            observed = "".join(r.aa for r in region.residues)
            if (not set(observed) <= alphabet or
                    [r.seq_index for r in region.residues] !=
                    list(range(region.start_seq_index, region.start_seq_index + len(observed)))):
                raise ValueError(f"{structure.pdb_id}: invalid observed {chain_type} CDR3 annotation")
            residues = region.residues
            if receptor_region == "junction":
                flanks = [[r for r in chains[0].regions if r.region_type == name]
                          for name in ("FR3", "FR4")]
                if any(len(regions) != 1 or not regions[0].residues for regions in flanks):
                    raise ValueError(f"{structure.pdb_id}: junction requires observed FR3/FR4 anchors")
                fr3, fr4 = [regions[0] for regions in flanks]
                left, right = fr3.residues[-1], fr4.residues[0]
                if (left.aa != "C" or right.aa not in "FW" or
                        left.seq_index != fr3.end_seq_index or
                        right.seq_index != fr4.start_seq_index or
                        left.seq_index + 1 != region.start_seq_index or
                        region.end_seq_index != residues[-1].seq_index or
                        residues[-1].seq_index + 1 != right.seq_index):
                    raise ValueError(f"{structure.pdb_id}: junction requires adjacent observed Cys104 and F/W118 anchors")
                residues = [left, *residues, right]
                if any((actual := chains[0].by_seq_index(r.seq_index)) is None or actual.aa != r.aa
                       for r in residues):
                    raise ValueError(f"{structure.pdb_id}: junction annotation does not match observed residues")
                observed = "".join(r.aa for r in residues)
            sequences = candidates[column].unique(maintain_order=True).to_list()
            if any(len(seq) != len(observed) for seq in sequences):
                raise ValueError(f"{structure.pdb_id}: {column} must match observed {receptor_region} length {len(observed)}"
                                 + (" (anchors excluded)" if receptor_region == "cdr3" else " (anchors included)"))
            contacts = cm.contacts.filter(
                (pl.col("chain.id.from") == chains[0].chain_id) &
                (pl.col("region.type.from") == "CDR3"))
            if receptor_region == "junction":
                contacts = cm.contacts.filter(
                    (pl.col("chain.id.from") == chains[0].chain_id) &
                    pl.col("residue.index.from").is_in([r.seq_index for r in residues]))
                contacts = contacts.with_columns(
                    pl.lit(residues[0].seq_index).alias("region.start.from"))
            selected = ContactMap(cm.pdb_id, contacts, cm.peptide_length)
            scores = score_peptides(selected, sequences, pot, substituted_side="from",
                                    require_same_length=False)
            # Score each distinct sequence once, then map back to candidate IDs; identical
            # sequences belonging to distinct donors retain their original multiplicity.
            lookup = dict(zip(scores["peptide"], scores["score"]))
            chain_scores.append(candidates[column].replace_strict(lookup, return_dtype=pl.Float64)
                                .alias(f"score.{chain_type.lower()}"))
        frames.append(candidates.with_columns(*chain_scores, pl.lit(structure.pdb_id).alias("complex.id"),
                        pl.lit(pot.name).alias("potential"))
                      .with_columns((pl.col("score.tra") + pl.col("score.trb")).alias("score")))
    return frames


@app.command("score-receptors", rich_help_panel=_P_SCORE)
def score_receptors(
    receptor_region: str = typer.Option("cdr3", "--receptor-region", help="cdr3 excludes anchors; junction includes observed Cys104 and F/W118"),
    structures: list[str] = typer.Option(..., "-s", "--structures"),
    candidates: Path = typer.Option(..., "-c", "--candidates", help="TSV: complex.id,candidate.id and cdr3a/cdr3b or junctiona/junctionb"),
    potential: str | None = typer.Option(None, "-p", "--potential"),
    potential_map: Path | None = typer.Option(None, "--potential-map", exists=True, dir_okay=False, help="TSV: complex.id,potential; frozen bundled name or CSV per scored template; mutually exclusive with --potential"),
    out: Path = typer.Option("candidate_receptors_TCRen.csv", "-o", "--out"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Thread paired CDR3s or observed junctions onto fixed receptor:peptide contacts.

    Output retains every candidate ID and reports directed TRA, TRB and summed
    contact energies. Junction mode includes the observed FR3/FR4 anchor contacts.
    No coordinates or peptide identities change.
    """
    from math import isfinite

    if not isfinite(cutoff) or cutoff <= 0:
        raise typer.BadParameter("--cutoff must be finite and positive")
    if receptor_region not in ("cdr3", "junction"):
        raise typer.BadParameter("--receptor-region must be cdr3 or junction")
    columns = ["complex.id", "candidate.id", receptor_region + "a", receptor_region + "b"]
    frame = pl.read_csv(candidates, separator="\t", infer_schema=False)
    if not set(columns) <= set(frame.columns):
        raise typer.BadParameter(f"candidate TSV requires {','.join(columns)}")
    frame = frame.select(columns).with_columns(pl.col("complex.id").str.to_lowercase())
    if frame.is_empty() or any(frame[c].null_count() or (frame[c] == "").any() for c in columns):
        raise typer.BadParameter("candidate TSV must contain nonempty IDs and receptor sequences")
    if frame.select("complex.id", "candidate.id").is_duplicated().any():
        raise typer.BadParameter("candidate.id must be unique within each template")
    for column in columns[2:]:
        if not frame[column].str.contains("^[ACDEFGHIKLMNPQRSTVWY]+$").all():
            raise typer.BadParameter(f"{column} must contain standard uppercase amino acids only")
        if receptor_region == "junction" and not frame[column].str.contains("^C[ACDEFGHIKLMNPQRSTVWY]+[FW]$").all():
            raise typer.BadParameter(f"{column} junction must start with C and end with F or W")
    threads = resolve_threads(threads)
    typed = _typed_batch(structures, organism, mhc=False, threads=threads)
    ids = [str(s.pdb_id).lower() for s in typed]
    if len(ids) != len(set(ids)):
        raise typer.BadParameter("template complex.id must be unique")
    missing = set(frame["complex.id"]) - set(ids)
    if missing:
        raise typer.BadParameter(f"candidate templates not found: {', '.join(sorted(missing))}")
    entries = [(s, frame.filter(pl.col("complex.id") == str(s.pdb_id).lower())) for s in typed]
    entries = [(s, rows) for s, rows in entries if not rows.is_empty()]
    pot = _load_template_potentials(potential, potential_map, [str(s.pdb_id).lower() for s, _ in entries])
    count = min(threads, len(entries))
    work = [(entries[i*len(entries)//count:(i+1)*len(entries)//count], pot, cutoff, receptor_region)
            for i in range(count)]
    frames = [f for group in parallel_map(_receptor_score_chunk, work, threads) for f in group]
    pl.concat(frames).write_csv(out)
    typer.echo(f"Candidate receptor scores can be found in {out}")


@app.command("ddg", rich_help_panel=_P_SCORE)
def ddg_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, directory, or .tar.gz (.pdb/.cif/.pdb.gz/.cif.gz)"),
    native: str = typer.Option(..., "--native", help="native peptide sequence"),
    alanine_scan: bool = typer.Option(False, "--alanine-scan", help="ΔΔG of every position mutated to alanine, in 3D"),
    side: str = typer.Option("peptide", "--side", help="which side the alanine scan walks: peptide|tcr|both"),
    virtual: bool = typer.Option(False, "--virtual", help="alanine scan without moving atoms (fast; peptide side only)"),
    mutant: list[str] = typer.Option(None, "--mutant", help="mutant peptide(s); repeat for several (neoantigen mode)"),
    potential: str | None = typer.Option(None, "-p", "--potential", help="potential: bundled name (tcren2|native141226|native2026|released_tcren2|original_tcren|tcren2_em|karnaukhov2022|mj|keskin) or CSV path (default: tcren2)"),
    out: Path = typer.Option("ddg.csv", "-o", "--out"),
    interface: str = typer.Option("tcr_peptide", "--interface", help="tcr_peptide|tcr_mhc|peptide_mhc|complex (both peptide-bearing interfaces summed)"),
    mhc_potential: str | None = typer.Option(None, "--mhc-potential", help="peptide:MHC potential for --interface complex (default: Miyazawa-Jernigan)"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """ΔΔG of point mutations; ``ddG = E(native) - E(mutant)``, positive => STABILISING.

    ``--alanine-scan`` walks one residue at a time, truncating it to alanine **in 3D** and
    rescoring the rebuilt contact map, so a side chain that was the only thing bridging to its
    partner loses those contacts. ``--side`` chooses which side is walked: ``peptide`` (default),
    ``tcr`` (the contacted CDR residues) or ``both``. ``--virtual`` takes the fast path instead,
    re-indexing the mutant on the native map with no atoms moved -- peptide side only.

    ``--mutant`` scores specific substitutions rather than a scan.
    """
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    if alanine_scan == bool(mutant):
        raise typer.BadParameter("pass exactly one of --alanine-scan or --mutant")
    if interface == "complex" and alanine_scan:
        raise typer.BadParameter("--interface complex needs --mutant; the alanine scan is "
                                 "single-interface")
    if side not in ("peptide", "tcr", "both"):
        raise typer.BadParameter("--side must be one of peptide|tcr|both")
    if virtual and side != "peptide":
        raise typer.BadParameter(
            "--virtual is peptide-side only: truncating a receptor side chain without moving "
            "atoms would leave every contact it made in place"
        )
    from .energetics.mutation import alanine_scan as run_scan, neoantigen_ddg, tcr_alanine_scan


    pot = _load_potential(potential)
    frames = []
    # Batched: chain typing AND the MHC pass, two searches for the set. Without the MHC pass the
    # peptide:MHC interface comes out EMPTY, so `--interface peptide_mhc` returned 0.0 for every
    # mutant and `complex` would silently be the receptor term alone -- the same silent-zero the
    # `cpl` command annotates against.
    for s in _typed_batch(structures, organism, threads=threads):
        _pid = s.pdb_id
        cm = ContactMap.from_structure(s, cutoff=cutoff)
        if alanine_scan:
            parts = []
            if side in ("peptide", "both"):
                parts.append(
                    run_scan(cm, native, pot, interface=interface, tcr_regions=regions,
                             structure=None if virtual else s, cutoff=cutoff)
                    .with_columns(side=pl.lit("peptide"))
                )
            if side in ("tcr", "both"):
                parts.append(
                    tcr_alanine_scan(cm, s, pot, peptide=native, tcr_regions=regions,
                                     cutoff=cutoff)
                    .rename({"residue.index": "pos_index"})
                    .with_columns(side=pl.lit("tcr"))
                )
            df = pl.concat(parts, how="diagonal")
        else:
            df = neoantigen_ddg(cm, native, mutant, pot, interface=interface,
                                tcr_regions=regions,
                                mhc_potential=_load_potential(mhc_potential)
                                if mhc_potential else None)
        frames.append(df.with_columns(pl.lit(cm.pdb_id).alias("complex.id")))
    pl.concat(frames).write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command("cpl", rich_help_panel=_P_SCORE)
def cpl_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="template TCR:pMHC structure, directory, or .tar.gz (.pdb/.cif/.pdb.gz/.cif.gz)"),
    peptide: str = typer.Option(None, "--peptide", help="peptide to thread substitutions off (default: the template's own)"),
    position: int = typer.Option(None, "--position", help="1-based peptide position; restrict the output to this position"),
    mutation: str = typer.Option(None, "--mutation", help="one-letter residue; with --position, report just that cell"),
    to_mixture: bool = typer.Option(False, "--to-mixture", help="report the cost of giving a position up to the equimolar 1/20 mixture"),
    reference: str = typer.Option("both", "--reference", help="equimolar|wild_type|both (default: both)"),
    potential: str | None = typer.Option(None, "-p", "--potential", help="TCR:peptide potential: bundled name or CSV path (default: tcren2)"),
    mhc_potential: str | None = typer.Option(None, "--mhc-potential", help="peptide:MHC potential (default: Miyazawa-Jernigan)"),
    out: Path = typer.Option("cpl_matrix.csv", "-o", "--out"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Predict a combinatorial-peptide-library response matrix from a template TCR:pMHC structure.

    One row per (peptide position, amino acid) cell. Every cell carries BOTH peptide-bearing
    interfaces summed -- TCRen over TCR:peptide plus Miyazawa-Jernigan over peptide:MHC -- because
    the assay reads activation, which needs the peptide presented as well as the receptor engaged.

    Two reference states are reported, and a cell is only meaningful against one of them:
    ``effect_equimolar`` scores a residue against the 1/20 mixture, which is the CPL background and
    the right axis to compare with a measured matrix; ``effect_wild_type`` scores it against the
    residue the template carries, which is the mutation-scan / neoantigen question. Positive is
    favourable on both.

    Three narrower questions, all from the same matrix:

    \b
      --position 5                 every substitution at position 5, best first
      --position 5 --mutation W    just that one cell
      --position 5 --to-mixture    the cost of giving position 5 up to the 1/20 mixture
    """
    if reference not in ("equimolar", "wild_type", "both"):
        raise typer.BadParameter("--reference must be equimolar|wild_type|both")
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    if (mutation or to_mixture) and position is None:
        raise typer.BadParameter("--mutation and --to-mixture both need --position")
    if mutation and to_mixture:
        raise typer.BadParameter("pass at most one of --mutation or --to-mixture")
    from .cpl import equimolar_effect, mutation_effect, position_scan, response_matrix
    from .potential import mj

    pot = _load_potential(potential)
    mhc_pot = _load_potential(mhc_potential) if mhc_potential else mj()
    frames = []
    # Batched; the MHC pass is not optional here -- the peptide:MHC interface comes out EMPTY
    # without it, which would silently reduce every anchor cell to zero rather than failing.
    for s in _typed_batch(structures, organism, threads=threads):
        _pid = s.pdb_id
        cm = ContactMap.from_structure(s, cutoff=cutoff)
        rm = response_matrix(cm, peptide, tcr_potential=pot, mhc_potential=mhc_pot,
                             tcr_regions=regions)
        if to_mixture:
            df = pl.DataFrame({"pos": [position], "aa": [rm.wild_type_at(position)],
                               "effect_equimolar": [equimolar_effect(rm, position)]})
        elif mutation:
            df = pl.DataFrame({"pos": [position], "aa": [mutation.upper()], **{
                f"effect_{r}": [mutation_effect(rm, position, mutation, reference=r)]
                for r in (("equimolar", "wild_type") if reference == "both" else (reference,))}})
        elif position is not None:
            df = position_scan(rm, position,
                               reference="equimolar" if reference == "both" else reference)
        else:
            df = rm.to_frame(None if reference == "both" else reference)
        frames.append(df.with_columns(pl.lit(rm.structure_id).alias("complex.id")))
    pl.concat(frames, how="diagonal_relaxed").write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command(rich_help_panel=_P_SCORE)
def rank(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, directory, or .tar.gz (.pdb/.cif/.pdb.gz/.cif.gz)"),
    candidates: Path = typer.Option(None, "-c", "--candidates", help="peptides to rank; default: each structure's native peptide"),
    potential: str | None = typer.Option(None, "-p", "--potential", help="potential: bundled name (tcren2|native141226|native2026|released_tcren2|original_tcren|tcren2_em|karnaukhov2022|mj|keskin) or CSV path (default: tcren2)"),
    out: Path = typer.Option("rank.csv", "-o", "--out"),
    interface: str = typer.Option("tcr_peptide", "--interface", help="tcr_peptide|tcr_mhc|peptide_mhc"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    background: int = typer.Option(1000, "--background", help="number of random background peptides"),
    background_source: Path = typer.Option(None, "--background-source", help="FASTA/text of epitopes to sample the background from (default: uniform-random)"),
    seed: int = typer.Option(0, "--seed"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Percentile-rank peptides' TCRen energy against a random pMHC background.

    For each structure, scores the supplied candidate peptides (or the structure's own
    peptide when ``-c`` is omitted) together with ``--background`` random peptides of the
    same length and reports ``rank_pct`` — the fraction of background scoring at least as
    well (lower energy = better binder, so a small ``rank_pct`` means a strong binder).
    """
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    from .scoring_rank import percentile_rank

    from .structure.model import PEPTIDE_TYPE

    pot = _load_potential(potential)
    cands = _read_candidates(candidates) if candidates is not None else None
    pools = cands if isinstance(cands, dict) else None   # a per-template manifest, see _read_candidates
    src = str(background_source) if background_source is not None else None
    rows = []
    for s in _typed_batch(structures, organism, mhc=False, threads=threads):   # batched typing, not one per PDB
        _pid = s.pdb_id
        cm = ContactMap.from_structure(s, cutoff=cutoff)
        if pools is not None:
            peptides = pools.get(str(s.pdb_id).lower(), [])
        elif cands is not None:
            peptides = cands
        else:
            native = next((c.sequence() for c in s.chains if c.chain_type == PEPTIDE_TYPE), None)
            if native is None:
                raise typer.BadParameter(f"no peptide chain in {cm.pdb_id}; pass -c/--candidates")
            peptides = [native]
        for pep in peptides:
            bg = None
            if src is not None:
                from .scoring_rank import background_peptides
                bg = background_peptides(len(pep), n=background, seed=seed, source=src)
            res = percentile_rank(cm, pep, pot, interface=interface, n_background=background,
                                  seed=seed, tcr_regions=regions, background=bg)
            rows.append({"complex.id": cm.pdb_id, **res})
    pl.DataFrame(rows).write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command(rich_help_panel=_P_SCORE)
def surface(
    structures: str = typer.Option(..., "-s", "--structures", help="pMHC / TCR-pMHC file, directory, or .tar.gz"),
    out: Path = typer.Option("surface.csv", "-o", "--out", help="per-structure surface-topology descriptors"),
    organism: str = typer.Option("human", "--organism"),
    grid: str = typer.Option("64x32", "--grid", help="map cells as <n_y>x<n_x> (along groove x across)"),
    scale: str = typer.Option("kd", "--scale", help="hydropathy scale: kd (Kyte-Doolittle) or mj"),
    channel: str = typer.Option("h", "--channel", help="channel for --svg and --compare: h, phobic, charge"),
    side: str = typer.Option("pmhc", "--side", help="face to map: pmhc (the groove a TCR descends onto) or tcr (the receptor underside, same frame)"),
    complementarity: Path = typer.Option(None, "--complementarity", help="also map the TCR underside and write the per-structure shape/charge/hydropathy agreement between the two faces here"),
    region: str = typer.Option(None, "--region", help="restrict --compare to one source, e.g. peptide"),
    compare: Path = typer.Option(None, "--compare", help="also write the pairwise map-distance matrix here"),
    cells: Path = typer.Option(None, "--cells", help="also write the long per-cell table here"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
    svg: Path = typer.Option(None, "--svg", help="directory to write one SVG map per structure"),
) -> None:
    """Map the pMHC surface a TCR sees — height + hydropathy + charge over the groove.

    Emits, per structure, the scalars that say how *featured* the presented surface is: ``relief``
    (height spread over the peptide's footprint), ``peak_to_valley``, ``frac_above_ridge`` (how much
    peptide surface clears the MHC helix crests) and the mean/central hydropathy. A flat,
    MHC-dominated landscape — a "featureless" epitope — scores low on all of them.

    The groove frame is refit from each structure, so maps are comparable without prealigning the
    inputs: ``--compare`` writes the pairwise Manhattan map distance, which clusters structures of
    the same epitope together.

    ``--side tcr`` maps the receptor's underside in the same frame instead, and
    ``--complementarity`` builds both faces and reports how well they agree cell for cell — shape,
    charge and hydropathy — over the calibrated window and Z cutoff.
    """
    from .topology.surface import surface_complementarity, surface_distance, surface_map, surface_table

    try:
        n_y, n_x = (int(v) for v in grid.lower().split("x"))
    except ValueError as exc:
        raise typer.BadParameter(f"--grid must look like 64x32, got {grid!r}") from exc

    if n_x < 1 or n_y < 1:
        raise typer.BadParameter("--grid dimensions must be positive integers")
    threads = resolve_threads(threads)

    # MHC annotation is batched. Called per structure it spawns one mmseqs process each -- ~7 s
    # against 0.025 s when 40 structures share a single search -- which made a dataset-scale
    # `tcren surface` run look stalled while it was in fact 40x slower than it had to be.
    from .mhc import annotate_mhc_batch
    from .annotation import classify_chains
    from .annotation.batch import annotate_batch
    from .structure.io import resolve_sources

    maps, rows, comp, batch = [], [], [], []
    def parse_one(path, pdb_id):
        try:
            structure = parse_structure(path, pdb_id=pdb_id)
            if not structure.chains or not any(c.residues for c in structure.chains):
                raise ValueError("structure contains no residues")
            return structure
        except Exception as exc:
            rows.append({"structure.id": pdb_id, "error": f"parse: {type(exc).__name__}: {exc}"})
            return None

    for source in resolve_sources(structures):
        try:
            batch.extend(s for _, s in iter_structures(source, importer=parse_one) if s is not None)
        except Exception as exc:
            rows.append({"structure.id": str(source), "error": f"input: {type(exc).__name__}: {exc}"})
    if len({s.pdb_id for s in batch}) != len(batch):
        raise typer.BadParameter("duplicate structure IDs in surface inputs")
    if batch:
        try:
            orgs = (organism, "mouse" if organism == "human" else "human")
            records = annotate_batch(batch, organisms=orgs, threads=threads)
            if len(records) != len(batch):
                raise RuntimeError("annotation record count differs from input count")
            typed = []
            for structure, record in zip(batch, records):
                try:
                    classify_chains(structure, organism=organism, autodetect_species=True,
                                    precomputed_records=record)
                    typed.append(structure)
                except Exception as exc:
                    rows.append({"structure.id": structure.pdb_id,
                                 "error": f"typing: {type(exc).__name__}: {exc}"})
            batch = typed
            if batch:
                annotate_mhc_batch(batch, threads=threads)
        except Exception as exc:
            rows.extend({"structure.id": s.pdb_id, "error": f"annotation: {type(exc).__name__}: {exc}"}
                        for s in batch)
            batch = []
    for s in batch:
        try:
            m = surface_map(s, grid=(n_y, n_x), scale=scale, side=side)
            if complementarity is not None:
                other = surface_map(s, grid=(n_y, n_x), scale=scale,
                                    side="tcr" if side == "pmhc" else "pmhc")
                a, b = (m, other) if side == "pmhc" else (other, m)
                comp.append({"structure.id": s.pdb_id, "peptide": a.peptide,
                             **surface_complementarity(a, b)})
            maps.append(m)
        except Exception as exc:  # noqa: BLE001 - keep the batch resilient, report per structure
            rows.append({"structure.id": s.pdb_id, "error": f"{type(exc).__name__}: {exc}"})

    table = (surface_table(maps) if maps else
             pl.DataFrame(schema={"structure.id": pl.String, "error": pl.String}))
    if rows:
        table = pl.concat([table, pl.DataFrame(rows)], how="diagonal")
    table.write_csv(str(out))
    typer.echo(f"wrote {out} ({len(maps)} mapped, {len(rows)} failed)")

    if cells is not None and maps:
        pl.concat([m.to_frame() for m in maps], how="vertical").write_csv(str(cells))
        typer.echo(f"wrote {cells}")
    if compare is not None and maps:
        ids, dist = surface_distance(maps, channel=channel, region=region)
        pl.DataFrame({"structure.id": ids, **{i: dist[:, k] for k, i in enumerate(ids)}}
                     ).write_csv(str(compare))
        typer.echo(f"wrote {compare}")
    if complementarity is not None and comp:
        pl.DataFrame(comp).write_csv(str(complementarity))
        typer.echo(f"wrote {complementarity} ({len(comp)} structures)")
    if svg is not None and maps:
        from .viz.surface2d import render_surface_map
        svg.mkdir(parents=True, exist_ok=True)
        for m in maps:
            (svg / f"{m.structure_id}_{channel}.svg").write_text(render_surface_map(m, channel))
        typer.echo(f"wrote {len(maps)} SVG maps to {svg}")

    if not maps:
        raise typer.Exit(1)


@app.command(rich_help_panel=_P_SCORE)
def recognize(
    structures: str = typer.Option(None, "-s", "--structures", help="TCR-pMHC structure file, directory, .tar.gz, or glob"),
    features_table: Path = typer.Option(None, "--features", help="score a table already written by `tcren features` instead of re-reading the structures; emits Q, T and S"),
    out: Path = typer.Option("recognize.tsv", "-o", "--out", help="per-structure descriptor + score table (TSV)"),
    organism: str = typer.Option("human", "--organism"),
    full: bool = typer.Option(False, "--full", help="add the 18 CDR3-local frame descriptors (the FramePose strain layer) and the intra-peptide term Phi_pep_int/n_pep_int"),
    mechanics: bool = typer.Option(False, "--mechanics", help="also append the koff proxies from `tcren mechanics` (stiffness tensor, steered rupture, coupling residues) — same table, no second annotation pass"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores); one annotation batch per species"),
    autodetect_species: bool = typer.Option(True, "--autodetect-species/--no-autodetect-species", help="also search mouse to catch a mis-declared organism; --no- halves the annotation cost"),
) -> None:
    """Full interface descriptor table for each TCR-pMHC complex (one TSV row per PDB).

    One row per structure with the complete recognition feature set
    (``tcren.recognition.RECOGNITION_FEATURES``): docking geometry (pitch, crossing, the 6
    TCRdock rigid-body params), per-interface energies ``Phi_{tcr_pep,tcr_mhc,pep_mhc}`` and
    poly-alanine ``dPhi``, CDR-loop energies ``Phi_{cdr12,cdr3a,cdr3b}``, contact-type tallies, ΔSASA ``burial`` and the MHC-class
    indicator. ``--full`` also emits the 18 CDR3-local frame descriptors (the FramePose strain
    layer) and the intra-peptide term ``Phi_pep_int``/``n_pep_int`` — the peptide's contact energy
    with **itself**, which the three interface energies omit.

    This command emits **no fitted composite**. ``p_real``, ``p_real_bn``, ``p_bind``, ``p_forced``,
    ``q_bind`` and ``s_strain`` were removed in 2.26.0, and the reason was reproducibility rather
    than performance: their coefficients were frozen against training sets nobody could
    reconstruct, which made them the one part of the package a reader could not regenerate. What
    ``--features`` returns instead is ``Q``, ``T`` and ``S``, none of which fits anything at call
    time; the two-class read-outs are ``tcren assess``, whose frozen model refits from a manifest
    that ships in the wheel. Output is TSV.

    ``--mechanics`` appends the koff proxies ``tcren mechanics`` reports — stiffness tensor, steered
    rupture, coupling residues — to these same rows. Prefer it to running the two commands: they
    need the identical annotated structure, so the second command repeats the parse and both mmseqs
    searches to produce a second table in a different format (CSV) under a different key
    (``pdb.id``) that then has to be joined. One flag costs about a sixth of the descriptor pass and
    returns one table.

    Complementary scorer on the same inputs: ``tcren ddg`` (per-mutation alanine/neoantigen ΔΔG).

    Examples::

        tcren features  -s models/ -o feats.tsv                      # the descriptor pass, once
        tcren recognize --features feats.tsv -o scores.tsv           # Q, T, S
        tcren recognize -s models/ -o out.tsv                        # descriptors only, no feature file
        tcren recognize -s models/ --mechanics -t 0 -o out.tsv       # + the spring-network terms
    """
    from .recognition import recognition_table
    from .structure.io import import_structure

    if (structures is None) == (features_table is None):
        raise typer.BadParameter("pass exactly one of -s/--structures or --features")
    if features_table is not None:
        _score_feature_table(features_table, out)
        return

    items = list(iter_structures(structures, importer=import_structure))
    threads = resolve_threads(threads)
    rows = recognition_table(items, organism=organism, full=full,
                             autodetect_species=autodetect_species,
                             mechanics=mechanics,
                             threads=threads)
    table = pl.DataFrame(rows)
    table.write_csv(str(out), separator="\t")
    # stamped like `tcren features`: without this the same binary's `--features` reader refuses
    # its own output as written by something that does not stamp.
    from .provenance import annotation_indexes, stamp
    stamp(out, command=f"tcren recognize -s {structures} -o {out}", columns=table.columns,
          extra={"structures": table.height,
                 "searched_indexes": annotation_indexes(s for _, s in items)})
    typer.echo(f"wrote {out} ({len(rows)} rows)")


@app.command("fit-holdout", rich_help_panel=_P_DATA)
def fit_holdout_cmd(
    features_table: Path = typer.Option(..., "--features", help="descriptors for the hold-out structures, from `tcren features`"),
    manifest_file: Path = typer.Option(None, "--manifest", help="id, y, epitope (and optionally iptm) for those structures; defaults to the manifest shipped in the package"),
    out: Path = typer.Option("holdout_model.npz", "-o", "--out", help="where to write the frozen model"),
) -> None:
    """Refit the frozen model behind `tcren assess` from its hold-out, and write it out.

    The earlier fitted read-out in this project was withdrawn because its coefficients were frozen
    against a training set nobody could reconstruct. These are frozen against one that is named:
    the manifest ships inside the wheel, and every structure it names is deposited. Descriptors are
    not shipped -- 8,292 rows by 147 columns is 19 MB -- so the reproduction is three commands:

    \b
        tcren fetch-data                                  # the structure sets the manifest names
        tcren features -s <those structures> -o hold.tsv  # the descriptors
        tcren fit-holdout --features hold.tsv -o refit.npz

    and ``refit.npz`` matches the shipped model to a relative 1e-5, the bound the test suite
    asserts. It is not bit-identical across platforms: the Yeo-Johnson lambda comes from a Brent
    search that stops at its own tolerance of about 1.5e-8, and every array fitted through the
    transform inherits that. Pass your own ``--manifest`` to fit a different hold-out, then read it
    back with ``tcren assess --model``.
    """
    from .score import holdout_manifest
    from .score.fit import fit_holdout

    if not features_table.exists():
        raise typer.BadParameter(f"{features_table} is not present")
    if manifest_file is not None and not manifest_file.exists():
        raise typer.BadParameter(f"{manifest_file} is not present")
    man = (pl.read_csv(manifest_file, infer_schema_length=None) if manifest_file
           else holdout_manifest())
    sep = "," if str(features_table).lower().endswith(".csv") else "\t"
    meta = fit_holdout(pl.read_csv(features_table, separator=sep, infer_schema_length=None),
                       man, out=out)
    typer.echo(f"wrote {out} ({out.stat().st_size / 1024:.0f} kB)")
    typer.echo(f"  {len(meta['coordinates'])} coordinates "
               f"({len(meta['receptor_coordinates'])} receptor-safe), "
               f"{meta['n_pos']} binders / {meta['n_neg']} non-binders, "
               f"{meta['n_epitopes']} epitopes")
    typer.echo(f"  shrinkage {meta['alpha'][1]:.4f} / {meta['alpha'][0]:.4f}, "
               f"catalogue {meta['catalogue_digest'][:12]}")


@app.command(rich_help_panel=_P_SCORE)
def scoring(
    structures: list[str] = typer.Option(..., "-s", "--structures", help="structure file(s), directory, .tar.gz, glob, or a .txt manifest of paths; repeatable and comma-separable"),
    out: Path = typer.Option("scores.csv", "-o", "--out", help="per-structure interface-score table"),
    full_ids: bool = typer.Option(False, "--full-ids", help="preserve complete input filename stems, including archive members"),
    no_superimpose: bool = typer.Option(False, "--no-superimpose", help="skip canonical orientation"),
    db: Path = typer.Option(None, "--db", help="canonical database dir (default: data/Canonical2026)"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff", help="heavy-atom contact distance threshold (Å)"),
    tcr_peptide_potential: str = typer.Option(None, "--tcr-peptide-potential", help="potential for the TCR↔peptide interface: bundled name (tcren2|native141226|native2026|released_tcren2|original_tcren|tcren2_em|karnaukhov2022|mj|keskin) or CSV path (default: tcren2)"),
    tcr_mhc_potential: str = typer.Option(None, "--tcr-mhc-potential", help="potential for the TCR↔MHC interface: bundled name or CSV path (default: mj)"),
    peptide_mhc_potential: str = typer.Option(None, "--peptide-mhc-potential", help="potential for the peptide↔MHC interface: bundled name or CSV path (default: mj)"),
    regions: str = typer.Option("all", "--regions", help="TCR regions on the TCR side: all|cdr|cdr+fr (default: all)"),
    contact_weight: str = typer.Option("residue", "--contact-weight", help="residue (default, one per contacting pair) or atomic (weight by heavy-atom-pair count)"),
    intra_weight: float = typer.Option(0.0, "--intra-weight", help="weight of the intra-peptide term: report Phi_pep_int and add w x it to Phi_total (0 = off, the default)"),
    delta: bool = typer.Option(False, "--delta", help="report ΔΦ against a same-residue reference for the selected side"),
    reference_aa: str = typer.Option("A", "--reference-aa", help="reference residue for --delta (default: alanine)"),
    reference_side: str = typer.Option("peptide", "--reference-side", help="peptide (default), tcr, or both independent references"),
    reference_mode: str = typer.Option("virtual", "--reference-mode", help="structural: truncate to alanine and rebuild contacts; virtual: historical fixed-map substitution"),
    geometry: bool = typer.Option(False, "--geometry", help="also report the interface-geometry descriptors and the decorrelated quality score Q"),
    skip_errors: bool = typer.Option(False, "--skip-errors", help="drop structures that fail instead of writing an error row"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores); searches and workers run in separate phases"),
) -> None:
    """Score structures: per-interface contact energies Φ (and ΔΦ, and interface geometry).

    This is **scoring only** — it reads structures and writes numbers. The preparation steps
    (canonicalisation, region mapping, Cα / contact / atom-distance matrices) are separate
    commands: ``tcren annotate``, ``tcren superimpose``, ``tcren contacts``.

    Columns ``Phi_tcr_pep``, ``Phi_tcr_mhc``, ``Phi_pep_mhc`` are the three interface terms
    Φ_TP, Φ_TM, Φ_PM; ``Phi_total`` is their historical native-scale-weighted sum.
    With ``--delta`` each also gets its poly-alanine-referenced counterpart ``dPhi_*``
    (ΔΦ_TP, ΔΦ_TM≡0, ΔΦ_PM). ``dPhi_total`` retains those estimated native-scale weights.
    ``dPhi_peptide_sum`` reports the unweighted ΔΦ_TP + ΔΦ_PM in the supplied potential scales;
    it has no fitted combination weights or calibration to binding energy.
    Use ``--reference-side tcr`` to reference the TCR instead. The ``dPhi_tcr_ref_*``
    columns give the three interface differences (ΔΦ_PM≡0) and the weighted total.
    ``dPhi_tcr_sum`` is the unweighted ΔΦ_TP + ΔΦ_TM. ``--reference-side both``
    reports both sets of columns from independent substitutions.
    The peptide-reference names match ``tcren recognize``, so the two tables join on ``pdb.id``.
    ΔΦ is the score to use across candidates that each carry their **own** generated pose,
    where raw Φ partly reads the pose geometry rather than the peptide sequence.

    ``--intra-weight w`` adds the term the three interface sums omit — ``Phi_pep_int``, the peptide's
    contact energy with **itself** (5 Å, sequence separation >= 3, MJ) — and folds ``w x Phi_pep_int``
    into ``Phi_total`` after division by the intra-peptide potential's matrix scale.
    The ``Phi_pep_int`` column itself is reported raw.

    ``--geometry`` appends the interface descriptors (buried surface ``burial``, peptide
    coverage ``n_pep_contacted``, ``chain_balance``, ``n_hbond``, docking ``pitch``/``crossing``)
    and ``Q`` — the directional, decorrelated interface-quality score, standardised against the
    native-crystal reference so it is defined for a single structure (:func:`tcren.q_score`).
    For the complete descriptor catalogue, use ``tcren features``; for the scores built on it,
    ``tcren recognize`` (``Q``, ``T``, ``S``) and ``tcren assess`` (the score set).

    Each interface's potential can be overridden with a bundled name (``tcren2``,
    ``karnaukhov2022``, ``mj``, ``keskin``) or a CSV path; an unset option keeps the default
    family for that interface.

    Examples::

        tcren scoring -s complex.pdb.gz -o scores.csv
        tcren scoring -s a.pdb.gz -s b.pdb.gz --delta          # repeat -s, or comma-separate
        tcren scoring -s 'models/*.pdb.gz' --delta --geometry  # quote the glob
        tcren scoring -s models/ --delta -t 8                  # a directory, 8 workers
        tcren scoring -s models.txt --delta                    # one path per line
        tcren scoring -s models.tar.gz --regions cdr           # CDR contacts only

    Chain typing and MHC annotation are done ONCE for the whole input set, in one mmseqs search
    each, with mmseqs threading internally -- never per structure and never inside a worker pool.
    ``-t`` sets the mmseqs thread count for those two searches and the worker count for what is
    left, which is contact-map construction and the energy sums in numpy (``-t 0`` uses every core).
    """
    threads = resolve_threads(threads)

    if reference_side not in ("peptide", "tcr", "both"):
        raise typer.BadParameter("--reference-side must be peptide, tcr, or both")
    if reference_side != "peptide" and not delta:
        raise typer.BadParameter("--reference-side tcr or both requires --delta")
    if reference_mode not in ("virtual", "structural"):
        raise typer.BadParameter("--reference-mode must be virtual or structural")
    if reference_mode == "structural" and (not delta or reference_aa != "A"):
        raise typer.BadParameter("--reference-mode structural requires --delta --reference-aa A")
    if regions not in TCR_REGIONS:
        raise typer.BadParameter("--regions must be one of all|cdr|cdr+fr")
    if contact_weight not in ("residue", "atomic"):
        raise typer.BadParameter("--contact-weight must be residue or atomic")
    potentials = {
        "tcr_peptide": tcr_peptide_potential,
        "tcr_mhc": tcr_mhc_potential,
        "peptide_mhc": peptide_mhc_potential,
    }
    kw = dict(organism=organism, superimpose=not no_superimpose, db_dir=db, cutoff=cutoff,
              potentials=potentials, tcr_regions=regions, contact_weight=contact_weight,
              reference_aa=reference_aa if delta else None, intra_weight=intra_weight,
              reference_mode=reference_mode, reference_side=reference_side)

    # Chain typing is one mmseqs search per structure and dominated a cohort run. It is done
    # here for the whole cohort in a handful of searches (one per organism) and the scorer is
    # told not to repeat it -- threads only ever hid that cost behind more concurrent mmseqs
    # processes, each of which defaults to every core.
    structs = list(_iter_typed(structures, organism, full_ids=full_ids, threads=threads))
    # ... and MHC annotation the same way: ONE mmseqs search over every candidate MHC chain of
    # every structure, mmseqs threading internally. Without this `pipeline.run` called
    # `annotate_mhc` per structure and `superimpose` re-ran BOTH annotations again, so a
    # four-structure run made 48 mmseqs calls and spent 91% of its time in subprocess.poll.
    if structs:
        from .mhc import annotate_mhc_batch
        annotate_mhc_batch(structs, threads=threads)

    rows, failed, first_error = [], 0, None
    results = parallel_map(_score_pipeline_one, [(s, kw) for s in structs], threads)
    for r in results:
        if r.get("Phi_total") is None and "error" in r:
            failed += 1
            first_error = first_error or r["error"]
            if skip_errors:
                continue
        rows.append(r)
    if not rows:
        raise typer.BadParameter(f"no structures scored from {list(structures)}")
    table = pl.DataFrame(rows, strict=False)

    from .provenance import annotation_indexes, stamp
    indexes = annotation_indexes(structs)
    if geometry:
        # Reuse the recognition descriptors verbatim rather than recomputing geometry here:
        # `tcren recognize` stays the one definition of every descriptor.
        from .cohort import Q_FEATURES_GEOM, q_score
        from .recognition import recognition_table

        items = [(s.pdb_id, s) for s in structs]
        geo = pl.DataFrame(recognition_table(
            items, organism=organism,
            threads=threads, annotate=False))
        indexes = annotation_indexes((s for _, s in items), indexes)
        geo = geo.with_columns(pl.Series("Q", q_score(geo, features=Q_FEATURES_GEOM)))
        keep = ["complex.id", *Q_FEATURES_GEOM, "pitch", "crossing", "Q"]
        geo = geo.select([c for c in keep if c in geo.columns]).rename({"complex.id": "pdb.id"})
        table = table.join(geo, on="pdb.id", how="left")

    table.write_csv(str(out))
    stamp(out, command=f"tcren scoring -s {structures} -o {out}", columns=table.columns,
          extra={"structures": table.height, "searched_indexes": indexes,
                 "reference_mode": reference_mode if delta else None,
                 "reference_side": reference_side if delta else None,
                 "reference_aa": reference_aa if delta else None})
    typer.echo(f"wrote {out} ({table.height} rows"
               + (f", {failed} failed" if failed else "") + ")")
    if failed:  # an error buried in a column is an error nobody reads
        # --skip-errors drops the failed rows, so the message cannot come from the table.
        typer.secho(f"first failure: {first_error}", fg="red", err=True)
    if failed == len(structs):
        # Every structure failing is an environment fault, not a data one -- a missing reference,
        # a broken install. Exiting 0 with a table that has no score columns makes the caller die
        # later on a missing column, several stages downstream of the real cause.
        raise typer.Exit(1)


@app.command(rich_help_panel=_P_SCORE, hidden=True)
def pipeline(ctx: typer.Context) -> None:
    """Deprecated alias for ``tcren scoring`` (this command never ran the full pipeline)."""
    raise typer.BadParameter(
        "`tcren pipeline` is now `tcren scoring` — it scores structures, it does not run the "
        "preparation pipeline (see `tcren annotate`, `tcren superimpose`, `tcren contacts`)."
    )


@app.command(rich_help_panel=_P_SCORE)
def energy(
    structures: str = typer.Option(..., "-s", "--structures", help="structure file, directory, .tar.gz, or glob"),
    out: Path = typer.Option("energy.csv", "-o", "--out", help="per-structure DOPE interface-energy table"),
    relax: bool = typer.Option(False, "--relax", help="also report the energy after DOPE refinement + the gap"),
    shell: float = typer.Option(12.0, "--shell", help="partner atoms within this many Å of the peptide (DOPE range)"),
    organism: str = typer.Option("human", "--organism"),
    seed: int = typer.Option(0, "--seed", help="refinement seed (with --relax)"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """DOPE atom-level interaction energy across the peptide↔partner interface (the ``_relax`` kernel).

    Sums the DOPE potential over peptide↔partner heavy-atom pairs — the interface ΔG contribution of the
    peptide (lower = more favourable). With ``--relax`` it also reports the energy after a rigid-body DOPE
    refinement (:func:`tcren.refine_peptide`) and the relaxation ``gap`` = e_native − e_relax. This is the
    single-structure scorer behind the ΔΔG benchmark (``e_native``/``e_relax``).
    """
    from .refine import interface_energy, refine_peptide

    rows = []
    # Batched typing: `classify_chains` here spawned one mmseqs per structure. No MHC pass is
    # needed -- the DOPE kernel reads the peptide and its partner atoms, not the groove split.
    for s in _typed_batch(structures, organism, mhc=False, threads=threads):
        pid = s.pdb_id
        try:
            row = {"pdb.id": pid, "e_native": interface_energy(s, shell=shell)}
            if relax:
                row["e_relax"] = interface_energy(refine_peptide(s, seed=seed)[0], shell=shell)
                row["gap"] = row["e_native"] - row["e_relax"]
            rows.append(row)
        except Exception as exc:  # noqa: BLE001 - keep the batch resilient
            rows.append({"pdb.id": pid, "e_native": None,
                         "error": f"{type(exc).__name__}: {str(exc)[:80]}"})
    pl.DataFrame(rows).write_csv(str(out))
    typer.echo(f"wrote {out}")


@app.command(rich_help_panel=_P_SCORE)
def mechanics(
    structures: str = typer.Option(..., "-s", "--structures", help="structure file, directory, .tar.gz, or glob"),
    out: Path = typer.Option("mechanics.csv", "-o", "--out", help="per-structure interface-mechanics table"),
    cutoff: float = typer.Option(8.0, "--cutoff", help="heavy-atom contact cutoff (Å) defining a spring"),
    weight: str = typer.Option("invdist2", "--weight", help="spring stiffness model: unit|count|invdist2"),
    direction: str = typer.Option("tensile", "--direction", help="rupture pull: tensile|shear|auto"),
    break_strain: float = typer.Option(0.5, "--break-strain", help="fractional extension at which a spring breaks"),
    organism: str = typer.Option("human", "--organism"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores); searches and workers run in separate phases"),
    autodetect_species: bool = typer.Option(True, "--autodetect-species/--no-autodetect-species", help="also search mouse to catch a mis-declared organism; --no- halves the annotation cost"),
) -> None:
    """Interface mechanics — the koff proxies: stiffness tensor + steered rupture + coupling residues.

    Treats the TCR↔pMHC contact map as a network of breakable springs and reports, per structure:
    ``n_spring``, ``S_tot``/``K_tens``/``K_shear``/``aniso`` (stiffness tensor), ``rupture_force``/
    ``rupture_work`` (steered unbinding), and ``couple_pep``/``couple_total`` (coupling residues).
    Validated on ATLAS: the tensile stiffness / rupture resistance track the dissociation off-rate
    (koff) far better than the equilibrium ΔG/Kd (Bell–Evans; the TCR is a mechanosensor).
    """
    from .mechanics.springs import WEIGHTS

    if weight not in WEIGHTS:
        raise typer.BadParameter(f"--weight must be one of {'|'.join(WEIGHTS)}")
    if direction not in ("tensile", "shear", "auto"):
        raise typer.BadParameter("--direction must be one of tensile|shear|auto")
    # Stage 1: annotate the whole set in one mmseqs search per organism. One call per structure
    # rebuilds the arda index every time -- that is the difference between ~2/s and ~8/s on a
    # cohort, and it is why this command used to be the slow one.
    threads = resolve_threads(threads)
    items = list(iter_structures(structures, importer=parse_structure))
    _annotate_set([s for _, s in items], organism=organism,
                  autodetect_species=autodetect_species, threads=threads)
    # Stage 2: the spring network, which is where the time goes and is pure Python/numpy.
    # `threads` > 1 runs it in that many worker processes; the stages never overlap.
    work = [(pid, s, cutoff, weight, direction, break_strain) for pid, s in items]
    rows = parallel_map(_mechanics_one, work, threads)
    pl.DataFrame(rows).write_csv(str(out))
    typer.echo(f"wrote {out}")


def _mechanics_one(args) -> dict:
    """One annotated structure -> one mechanics row. Module-level so it pickles to a worker."""
    from .mechanics.springs import interface_mechanics

    pid, s, cutoff, weight, direction, break_strain = args
    try:
        return {"pdb.id": pid, **interface_mechanics(
            s, cutoff=cutoff, weight=weight, direction=direction, break_strain=break_strain)}
    except Exception as exc:  # noqa: BLE001 - keep the batch resilient
        return {"pdb.id": pid, "K_tens": None, "error": f"{type(exc).__name__}: {str(exc)[:80]}"}


def _annotate_set(structs, *, organism: str, autodetect_species: bool, threads: int = 0) -> None:
    """Chain-type and MHC-annotate a whole set in place: one mmseqs search per organism, within budget.

    mmseqs parallelises internally within the selected budget; it gets the whole set, not N concurrent
    batches. The previous shape ran a thread pool over 64-structure batches, and since arda leaves
    mmseqs at its all-cores default, N batches asked for N x cpu_count and the run thrashed. The
    MHC search was worse off still: it was called with no thread count at all, so it ran
    single-threaded over every batch.

    The MHC pass must stay AFTER chain typing, or the MHC interfaces come out silently empty.
    """
    from .annotation import classify_chains
    from .annotation.arda_adapter import _import_arda
    from .mhc import annotate_mhc_batch
    from .annotation.batch import annotate_batch

    structs = [s for s in structs if s is not None]
    if not structs:
        return
    cores = resolve_threads(threads)
    other = "mouse" if organism == "human" else "human"
    orgs = (organism, other) if autodetect_species else (organism,)
    recs = annotate_batch(structs, _import_arda(), organisms=orgs, threads=cores)
    for i, s in enumerate(structs):
        try:
            classify_chains(s, organism=organism, autodetect_species=autodetect_species,
                            precomputed_records=recs[i])
        except Exception:  # noqa: BLE001 - unannotatable chains stay unset
            pass
    annotate_mhc_batch(structs, threads=cores)


@app.command(rich_help_panel=_P_ORIENT)
def refine(
    structures: str = typer.Option(..., "-s", "--structures", help="structure file, directory, .tar.gz, or glob"),
    out: Path = typer.Option("refined", "-o", "--out", help="output directory for refined structures"),
    substitute: str = typer.Option(None, "--substitute", help="thread this peptide onto the backbone first"),
    organism: str = typer.Option("human", "--organism"),
    n_steps: int = typer.Option(2000, "--steps", help="Monte-Carlo steps"),
    restraint_w: float = typer.Option(0.5, "--restraint", help="harmonic restraint to the input pose"),
    seed: int = typer.Option(0, "--seed"),
    repack: bool = typer.Option(False, "--repack", help="also place each peptide side chain in the chi rotamer DOPE prefers (native _relax packer)"),
    max_chi: int = typer.Option(2, "--max-chi", help="chi angles sampled per residue when repacking"),
    mmcif: bool = typer.Option(False, "--mmCIF", help="write mmCIF (.cif) instead of PDB"),
    compress: bool = typer.Option(False, "--compress", help="gzip the output (.gz)"),
    threads: int = typer.Option(0, "-t", "--threads", help="CPU budget: 1 serial, 0 automatic (all allocated physical cores), or a positive count"),
) -> None:
    """Potential-guided rigid-body refinement of the peptide pose (knowledge-based, not physics).

    Optionally ``--substitute`` a new equal-length peptide first, then run a Monte-Carlo refinement
    scored by the DOPE atom-level statistical potential (restrained to the input pose; independent of
    the TCRen/MJ scoring potentials). Writes one structure per input and prints the final DOPE
    energy.

    ``--repack`` adds the side-chain half: the MC moves the peptide rigidly and leaves every χ where
    it found it, so a full-atom model whose side chains a predictor placed keeps them. The packer
    re-samples χ discretely, which is what a *local* minimiser structurally cannot do — measured on
    five crystals with χ1 deliberately rotated 120°, it recovers side-chain RMSD from 4.13 Å to
    2.36 Å in 6 ms, where OpenMM's restrained minimisation returns 4.13 Å (unchanged) in 3.1 s,
    because gradient descent cannot cross a torsional barrier. It rotates the side chains a model
    *has*; it cannot rebuild ones ``--substitute`` stripped.
    """
    from .refine import refine_peptide, substitute_peptide
    from .energetics.rotamers import repack as repack_sidechains
    from .structure.io import structure_output_path, write_structure

    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in _typed_batch(structures, organism, mhc=False, threads=threads):   # batched typing, not one per PDB
        pid = s.pdb_id
        try:
            if substitute:
                s = substitute_peptide(s, substitute)
            oriented, energy = refine_peptide(s, restraint_w=restraint_w, n_steps=n_steps, seed=seed)
            row = {"pdb.id": pid, "energy": energy}
            if repack:
                oriented, report = repack_sidechains(oriented, max_chi=max_chi)
                row["repack.energy"] = float(report["energy"].sum())
                row["repack.p_best.min"] = float(report["p_best"].min())
            write_structure(oriented, structure_output_path(out, pid, mmcif, compress))
            rows.append(row)
        except Exception as exc:  # noqa: BLE001 - keep the batch resilient
            rows.append({"pdb.id": pid, "energy": None,
                         "error": f"{type(exc).__name__}: {str(exc)[:80]}"})
    pl.DataFrame(rows).write_csv(str(out / "refine_energies.csv"))
    typer.echo(f"refined {sum(r.get('energy') is not None for r in rows)}/{len(rows)} -> {out}")


@app.command("substitute-tcr", rich_help_panel=_P_ORIENT)
def substitute_tcr_cmd(
    host: Path = typer.Option(..., "--host", help="host complex — keeps its peptide + MHC"),
    donor: Path = typer.Option(..., "--donor", help="donor complex — its TCR is grafted on"),
    out: Path = typer.Option("chimera.pdb", "-o", "--out",
                             help="output structure (format from the suffix: .pdb/.cif/.pdb.gz/.cif.gz)"),
    by: str = typer.Option("mhc", "--by",
                           help="superposition anchor: mhc (donor keeps native docking) | tcr (inherits host pose)"),
    organism: str = typer.Option("human", "--organism"),
) -> None:
    """Graft the donor TCR onto the host pMHC → a chimeric TCR:pMHC complex.

    Keeps the host peptide + MHC and the donor TCR. ``--by mhc`` superposes the donor MHC groove onto
    the host groove (the donor TCR keeps its native docking geometry); ``--by tcr`` superposes the
    donor TCR onto the host TCR (the donor TCR inherits the host's docking pose). Both inputs are
    chain-typed automatically (and, for ``--by mhc``, MHC-annotated).
    """
    if by not in ("mhc", "tcr"):
        raise typer.BadParameter("--by must be 'mhc' or 'tcr'")
    from .docking import substitute_tcr
    from .structure.io import import_structure, write_structure

    h = import_structure(host)
    classify_chains(h, organism=organism)
    d = import_structure(donor)
    classify_chains(d, organism=organism)
    if by == "mhc":
        from .mhc import annotate_mhc
        annotate_mhc(h)
        annotate_mhc(d)
    try:
        chimera = substitute_tcr(h, d, by=by)
    except ValueError as exc:
        raise typer.BadParameter(str(exc)) from exc
    write_structure(chimera, out)
    typer.echo(f"grafted {d.pdb_id} TCR onto {h.pdb_id} pMHC (by {by}) -> {out}")


def _score_feature_table(path: Path, out: Path) -> None:
    """`tcren recognize --features`: turn a `tcren features` table into cohort scores.

    The whole point of splitting the two commands is that the expensive pass runs once. Everything
    here is arithmetic over an existing table -- no structure is parsed and nothing is annotated.
    """
    import numpy as np

    from .cohort import Q_FEATURES_GEOM, q_score

    from .provenance import StaleTableError, check
    try:
        source_provenance = check(path)
    except StaleTableError as exc:
        raise typer.BadParameter(str(exc)) from exc

    sep = "," if path.suffix.lower() == ".csv" else "\t"
    t = pl.read_csv(path, separator=sep, infer_schema_length=None)
    if "complex.id" not in t.columns:
        raise typer.BadParameter(f"--features needs a 'complex.id' column; got {list(t.columns)[:6]}")
    scores = t.select("complex.id")

    try:
        scores = scores.with_columns(pl.Series("Q", q_score(t, features=Q_FEATURES_GEOM)))
    except KeyError as exc:
        typer.echo(f"  Q skipped: {exc.args[0].split(';')[0]}")

    from .reliability import t_score
    try:
        scores = scores.with_columns(pl.Series("T", t_score(t)))
    except KeyError as exc:
        typer.echo(f"  T skipped: {exc.args[0].split(';')[0]}")

    # S: the recommended single-structure score. It fits nothing at call time, so it is
    # defined for one row and its value does not depend on what else was scored alongside it. The energy term needs `tcren potts score`, so a features-only table gets the
    # two-block form and the message says which was emitted.
    from .reliability import PI_FROZEN, T_FEATURES_TOPO, s_score
    need = (*Q_FEATURES_GEOM, *T_FEATURES_TOPO)
    absent = [c for c in need if c not in t.columns]
    if absent:
        typer.echo(f"  S skipped: missing {', '.join(absent)}")
    else:
        e = t[PI_FROZEN].to_numpy() if PI_FROZEN in t.columns else None
        v = s_score(t, energy=e)
        scores = scores.with_columns(pl.Series("S", v))
        typer.echo(f"  S: Q + T{' + ' + PI_FROZEN if e is not None else ''} in native-sd "
                   f"units, {int(np.isfinite(v).sum())} of {len(v)} finite"
                   + ("" if e is not None else f"  (no {PI_FROZEN} column: run `tcren potts score`"
                      " and join it to get the energy term)"))

    scores.write_csv(str(out), separator="\t")
    from .provenance import stamp
    stamp(out, command=f"tcren recognize --features {path} -o {out}", columns=scores.columns,
          extra={"features_table": str(path), "rows": scores.height,
                 "searched_indexes": source_provenance.get("searched_indexes", {})})
    typer.echo(f"wrote {out} ({scores.height} rows, {len(scores.columns) - 1} scores)")


@app.command(rich_help_panel=_P_SCORE)
def assess(
    features_table: Path = typer.Option(None, "--features", "-f", help="a `tcren features` table (TSV/CSV); required unless --list-bands"),
    out: Path = typer.Option("assess.tsv", "-o", "--out", help="per-structure assessment (TSV)"),
    peptide: bool = typer.Option(False, "--peptide", help="the peptide varies across these structures (a combinatorial library or a mutational scan), so the presentation descriptors are signal rather than the cohort's name"),
    model_file: Path = typer.Option(None, "--model", help="an alternative frozen model, e.g. one you refitted with `tcren fit-holdout`"),
    iptm_column: str = typer.Option("iptm", "--iptm-column", help="column holding the generator's interface confidence, if the table carries one"),
    band: str = typer.Option("binder_bm|ipTM", "--band", help="frozen AlphaFold band table for the diagnostic"),
    budget: float = typer.Option(0.5, "--budget", help="recall budget for the expected-precision column"),
    list_bands: bool = typer.Option(False, "--list-bands", help="print the frozen band tables, then exit"),
) -> None:
    """Historical fitted assessment of modelled complexes; excluded from final fit-free models.

    Preserved for historical reproduction. Four blocks, one table.

    \b
    THE SCORE SET -- every one defined for a SINGLE structure, because the transform, the class
    means and the covariance are all frozen on a hold-out that ships with the package. Nothing is
    estimated from the rows you pass, so a score does not move depending on what was scored beside
    it. Higher is better throughout.

    pose_score

        Is this the kind of interface real complexes make? A one-class distance to the manifold
        hold-out binders occupy, reading NO binder label at all. This is the bad-pose channel.

    binder_score

        Log-odds that the complex is a genuine recognition interface.

    channel_*

        The same log-odds marginalized to one descriptor family, so a number can be attributed:
        placement (where the receptor sits), interface (how much it makes, of what chemistry),
        shape (the footprint free of its size), energetics (the contact chemistry in kT),
        mechanics (the interface as breakable springs).

    peptide_score

        The poly-alanine-referenced recognition energy, with nothing fitted in it. This ranks
        PEPTIDES for a fixed receptor and reads below chance on a receptor benchmark -- a property
        of the reference frame, not a fault.

    confidence_residual

        Reported ipTM minus what the coordinates say it should have been. A large positive
        residual is a model the generator is more certain of than its own geometry and chemistry
        warrant.

    binder_iptm

        binder_score + logit(ipTM): two log-odds added, no coefficient to fit. The recommended
        read when a confidence is available.

    \b
    THE PREDECESSOR TIER -- `S`, the reference-estimated composition of interface quality, footprint shape
    and contact energy in native-sd units. It leads the functionally validated receptor screen on
    its own and COMPOSES with binder_score rather than being replaced by it, so it is reported
    beside it rather than dropped.

    \b
    TRIAGE -- rank and percentile within the set on the recommended score, for when only the order
    matters, plus the expected mean score if you keep the top --budget fraction.

    \b
    GENERATOR DIAGNOSTIC -- with an ipTM column, `p_nonbinder_af` reads the frozen band table: how
    often a model this confident is a non-binder, and what `S` still separates inside that band.

    Pass ``--peptide`` when the peptide is what varies across the structures being compared.
    Otherwise the five descriptors computed without the receptor are marginalized out, because
    they are constant across every structure of one epitope on one allele and a model reading them
    reaches the cohort's name without reading an interface.

    Not to be confused with ``tcren score``, which is the other direction entirely: it threads
    candidate epitopes onto one template structure and ranks them by contact energy.

    Examples::

        tcren features -s models/ -o feats.tsv
        tcren assess --features feats.tsv -o assessed.tsv
        tcren assess --features cpl_feats.tsv --peptide -o cpl.tsv
    """
    import numpy as np

    from .cohort import Q_FEATURES_GEOM
    from .reliability import (PI_FROZEN, T_FEATURES_TOPO, af_band, available_bands,
                              inversion_flag, s_score, screening_yield)
    from .score import holdout_model, score_table

    if list_bands:
        typer.echo("band tables:")
        for k in available_bands():
            typer.echo(f"  {k}")
        return
    if features_table is None:
        raise typer.BadParameter("--features is required (or pass --list-bands on its own)")

    from .provenance import StaleTableError, check
    try:
        check(features_table)
    except StaleTableError as exc:
        raise typer.BadParameter(str(exc)) from exc

    sep = "," if features_table.suffix.lower() == ".csv" else "\t"
    t = pl.read_csv(features_table, separator=sep, infer_schema_length=None)
    ip = t[iptm_column].to_numpy() if iptm_column in t.columns else None

    m = holdout_model(str(model_file) if model_file else None)
    try:
        o = score_table(t, receptor=not peptide, iptm=ip, model=m)
    except KeyError as exc:
        raise typer.BadParameter(str(exc.args[0])) from exc
    n = o.height
    typer.echo(f"{n} structures; model tcren {m.tcren_version}, {m.n_pos} binders / "
               f"{m.n_neg} non-binders over {m.n_epitopes} hold-out epitopes")
    scored = int(np.isfinite(o["binder_score"].to_numpy()).sum())
    if scored < n:
        typer.echo(f"  {n - scored} row(s) missing a descriptor the model reads; a covariance "
                   f"cannot impute one, so they are NaN rather than filled in")

    # --- the historical predecessor tier, on the same rows ---------------------------------
    absent = [c for c in (*Q_FEATURES_GEOM, *T_FEATURES_TOPO) if c not in t.columns]
    if absent:
        typer.echo(f"  S skipped: missing {', '.join(absent)}")
    else:
        e = t[PI_FROZEN].to_numpy() if PI_FROZEN in t.columns else None
        o = o.with_columns(pl.Series("S", s_score(t, energy=e)))
        if e is not None:
            o = o.with_columns(pl.Series("inversion_flag", inversion_flag(t, energy=e)))

    # --- triage on the recommended score -------------------------------------------------
    lead = "binder_iptm" if "binder_iptm" in o.columns else "binder_score"
    v = o[lead].to_numpy()
    order = np.argsort(np.argsort(-np.where(np.isfinite(v), v, -np.inf)))
    o = o.with_columns(pl.Series("rank", order + 1),
                       pl.Series("percentile", 100.0 * (1 - order / max(n - 1, 1))))
    y = screening_yield(v, budget=budget)
    k = y["n_tested"]
    keep = np.argsort(-np.where(np.isfinite(v), v, -np.inf))[:k]
    typer.echo(f"  ranked on {lead}; top {budget:.0%} ({k} structures) mean "
               f"{np.nanmean(v[keep]):.3f} against {np.nanmean(v):.3f} overall")

    # --- generator diagnostic -------------------------------------------------------------
    if ip is not None:
        bands = af_band(ip, reference=band)
        o = o.with_columns(
            pl.Series("af_band", [b.get("band") for b in bands], dtype=pl.Int64),
            pl.Series("p_nonbinder_af", [b.get("p_nonbinder") for b in bands]),
            pl.Series("s_roc_in_band", [b.get("s_roc_in_band") for b in bands]))
        top = [b for b in bands if b.get("band") == 9]
        if top:
            typer.echo(f"  generator diagnostic ({band}): {len(top)} of {n} structures sit in the "
                       f"top confidence decile, where {top[0]['p_nonbinder']:.1%} "
                       f"[{top[0]['ci_lo']:.1%}, {top[0]['ci_hi']:.1%}] of benchmark models are "
                       f"NON-binders and S still reads "
                       f"{top[0]['s_roc_in_band']:.3f} ROC-AUC")
    else:
        typer.echo(f"  no '{iptm_column}' column: confidence_residual, binder_iptm and the "
                   f"generator diagnostic are skipped")

    o.write_csv(str(out), separator="\t")
    typer.echo(f"wrote {out} ({o.height} rows, {len(o.columns) - 1} columns)")


@app.command(rich_help_panel=_P_SCORE)
def features(
    structures: str = typer.Option(..., "-s", "--structures", help="TCR-pMHC structure file, directory, glob, or .tar.gz"),
    out: Path = typer.Option("features.tsv", "-o", "--out", help="per-structure descriptor table (TSV)"),
    include: str = typer.Option("placement,interface,topology,energetics", "-i", "--include", help="comma-separated feature families: placement, interface, topology, energetics, potts, kinetics"),
    all_families: bool = typer.Option(False, "--all", help="every family, kinetics included"),
    organism: str = typer.Option("human", "--organism"),
    radii: str = typer.Option("7,8", "--radii", help="Calpha thresholds for the footprint flag complex (topology family)"),
    threads: int = typer.Option(0, "-t", "--threads", min=0, help="CPU budget: 1 serial, 0 automatic (all allocated physical cores); one annotation batch then coarse descriptor workers"),
    autodetect_species: bool = typer.Option(True, "--autodetect-species/--no-autodetect-species", help="also search mouse to catch a mis-declared organism; --no- halves the annotation cost"),
    metadata: bool = typer.Option(True, "--metadata/--no-metadata", help="join the set's metadata.tsv (label, epitope, allele, ipTM/pLDDT) when one ships beside the structures"),
    chunk: int = typer.Option(
        0, "--chunk", min=0,
        help="featurise this many structures at a time from raw inputs. 0 (default) "
             "holds the whole set in memory, which is fine to a few thousand structures and is "
             "not fine at twenty thousand",
    ),
) -> None:
    """Raw per-structure descriptors, one row per structure, in six feature families.

    This command emits **features only** — no model, no probability, no cohort score. Its companion
    is ``tcren recognize``, which turns a feature table into scores and can read this file back with
    ``--features`` instead of re-reading the structures.

    The families are split by what each quantity is invariant under, which is also the axis along
    which they carry independent evidence:

    \b

    * ``placement`` -- where the receptor sits in the groove frame: docking angles, the TCRdock
      rigid-body parameters, ride height / shift / offset, and the CDR3 loop frames.
      Frame-DEPENDENT.
    * ``interface`` -- how much contact there is and of what chemical kind: buried area, contact
      counts and types, hydrogen bonds, clashes, chain and loop balance.
    * ``topology`` -- the SHAPE of the contact set, free of its size: coverage entropy and Hill
      numbers, the footprint's Betti numbers and persistence entropy, the canonical germline/CDR3
      preference.
    * ``energetics`` -- statistical-potential interface energies Phi and their poly-alanine
      reference differences dPhi. The ``d`` is the reference difference, never a derivative.
    * ``potts`` -- the same interface read against the partition function of the coupled contact
      model rather than against a poly-alanine one. Off by default; add it with --all or -i.
    * ``kinetics`` -- the interface as a spring network: stiffness, rupture, coupling residues.
      Off by default (it is the most expensive family); add it with --all or -i.

    Only what you ask for is computed: ``-i topology`` never builds the energies and ``-i placement``
    never runs the spring network. Whatever the selection, the whole set is annotated in **one**
    arda call per organism and **one** mmseqs MHC search, never one per structure.

    Every emitted column is catalogued in ``tcren.recognition.DESCRIPTORS``, so the families are a
    partition of the table rather than a label on it.

    Examples::

        tcren features -s models/ -o feats.tsv                       # the four default families
        tcren features -s models/ -i topology -o shape.tsv           # footprint shape alone
        tcren features -s models/ --all -t 0 -o feats.tsv            # everything, all cores
        tcren recognize --features feats.tsv -o scores.tsv           # score without re-reading structures
    """

    from .recognition import FAMILIES, recognition_table
    from .structure.io import import_structure

    fams = list(FAMILIES) if all_families else [f.strip() for f in include.split(",") if f.strip()]
    unknown = [f for f in fams if f not in FAMILIES]
    if unknown:
        raise typer.BadParameter(f"unknown feature families {unknown}; expected {list(FAMILIES)}")
    try:
        rr = tuple(float(v) for v in radii.replace(" ", "").split(",") if v)
    except ValueError as exc:
        raise typer.BadParameter(f"--radii must be comma-separated numbers, got {radii!r}") from exc

    n_threads = resolve_threads(threads)

    from .provenance import annotation_indexes
    indexes = {}

    def _featurise(batch: list) -> pl.DataFrame:
        result = pl.DataFrame(recognition_table(
            batch, organism=organism, include=fams, radii=rr,
            autodetect_species=autodetect_species, threads=n_threads))
        indexes.update(annotation_indexes((s for _, s in batch), indexes))
        return result

    if chunk > 0:
        # Chunking exists for memory, not for speed. A parsed complex is about a megabyte, so a
        # twenty-thousand-structure corpus projects past ten gigabytes if the whole set is held at
        # once. Annotation is still ONE batched call per chunk -- never one per structure -- which
        # is the property that must not be traded away for smaller chunks.
        parts: list[pl.DataFrame] = []
        batch = []
        for item in iter_structures(structures, importer=import_structure):
            batch.append(item)
            if len(batch) >= chunk:
                parts.append(_featurise(batch))
                batch = []
        if batch:
            parts.append(_featurise(batch))
        if not parts:
            raise typer.BadParameter(f"no structures found in {structures!r}")
        table = pl.concat(parts, how="diagonal_relaxed")
    else:
        items = list(iter_structures(structures, importer=import_structure))
        table = _featurise(items)
    n_meta = 0
    if metadata:                      # the set's own labels and generator confidences, if it ships them
        from .metadata import join_metadata, read_metadata
        m = read_metadata(structures)
        if m is not None:
            before = set(table.columns)
            table = join_metadata(table, structures)
            # count on a column the join actually ADDED: join_metadata renames `id` to the key and
            # prefixes any clashing name with `meta.`, so the metadata's own column names are not
            # the joined table's.
            added = [c for c in table.columns if c not in before]
            n_meta = len(added)
            hit = int(table[added[0]].is_not_null().sum()) if added else table.height
            typer.echo(f"  metadata.tsv: +{n_meta} columns, {hit}/{table.height} rows matched")
    table.write_csv(str(out), separator="\t")
    from .provenance import stamp
    stamp(out, command=f"tcren features -s {structures} -i {','.join(fams)} -o {out}",
          columns=table.columns,
          extra={"structures": table.height, "families": list(fams), "radii": list(rr),
                 "chunk": chunk or None, "searched_indexes": indexes})
    n_err = int(table["error"].is_not_null().sum()) if "error" in table.columns else 0
    typer.echo(f"features [{','.join(fams)}]: {table.height} structures, "
               f"{len(table.columns) - 1 - n_meta} descriptors -> {out}"
               + (f"  ({n_err} failed)" if n_err else ""))
    if table.height == 0 or n_err == table.height:
        raise typer.Exit(1)


@app.command(rich_help_panel=_P_SCORE, hidden=True)
def footprint(
    structures: str = typer.Option(..., "-s", "--structures", help="TCR-pMHC structure file, directory, glob, or .tar.gz"),
    out: Path = typer.Option("footprint.tsv", "-o", "--out", help="per-structure coverage + topology table (TSV)"),
    organism: str = typer.Option("human", "--organism"),
    cutoff: float = typer.Option(5.0, "--cutoff", help="heavy-atom contact threshold (A)"),
    radii: str = typer.Option("7,8", "--radii", help="Calpha thresholds for the footprint flag complex; b0 is most informative at 7 A and b1 at 8 A"),
    group: str = typer.Option(None, "--group", help="column to fit T within (e.g. epitope); needs --meta"),
    meta: Path = typer.Option(None, "--meta", help="TSV/CSV with a 'pdb.id' column plus --group, joined before scoring"),
    score: bool = typer.Option(False, "--score", help="append T, the reference-estimated directional shape score against the native crystal reference"),
) -> None:
    """Footprint shape: how a receptor's contacts are DISTRIBUTED, not what they score.

    Superseded by ``tcren features -i topology``, which emits the same columns from the shared
    feature pass; kept working, and hidden from the command list.

    One TSV row per structure with the coverage measures -- normalised Shannon entropy
    ``H_cell`` and the Hill numbers ``D1``/``D2`` over the 6 CDR loops x {peptide, MHC}, plus
    ``D2_pep24`` on the finer partition that splits the peptide into thirds -- the canonical
    docking preference (``L_canon``, ``p_germ_mhc``, ``p_cdr3_pep``), the alpha/beta contact
    imbalance, and the footprint's topology (``fp_b0_*`` patches, ``fp_b1_*`` holes, the Euler
    characteristic, and the H0 persistence entropy).

    None of these is an energy and none needs a potential, a reference structure or a fitted
    parameter. They are invariant under rigid motion, so the inputs do **not** have to be
    oriented -- only chain-typed with CDR region markup, which this command does for you in one
    batched annotation pass over the whole set.

    ``--score`` adds ``T``, the reference-estimated shape score: a directional score against the Native2026
    crystal reference, restricted to these descriptors. Nothing is fitted at call time, so it is
    **defined for a single input** and ``--group`` no longer changes any value -- the option is kept
    only because it carries the grouping column through. The cohort-fitted channel posterior this
    replaced went at 2.26.0.

    Complementary scorers on the same inputs: ``tcren recognize`` (the energies plus ``Q``, ``T``
    and ``S``) and ``tcren assess`` (the score set).
    """
    from .topology.footprint import footprint_batch

    try:
        rr = tuple(float(v) for v in radii.replace(" ", "").split(",") if v)
    except ValueError as exc:
        raise typer.BadParameter(f"--radii must be comma-separated numbers, got {radii!r}") from exc
    if not rr:
        raise typer.BadParameter("--radii needs at least one value")

    table = footprint_batch(structures, cutoff=cutoff, radii=rr, organism=organism)
    if table.height == 0:
        raise typer.BadParameter(f"no structures scored from {structures!r}")
    if meta is not None:
        sep = "," if meta.suffix.lower() == ".csv" else "\t"
        m = pl.read_csv(meta, separator=sep, infer_schema_length=None)
        if "pdb.id" not in m.columns:
            raise typer.BadParameter(f"--meta needs a 'pdb.id' column; got {list(m.columns)}")
        table = table.join(m, on="pdb.id", how="left")
    if score or group:
        # 2.12.0 replaced the fp_score z-sum with a cohort-fitted channel posterior; 2.26.0 replaced
        # THAT with `t_score`, which is directional against the native crystal reference and fits
        # nothing at call time -- so it is defined for a single structure and `--group` no longer
        # changes any value. The option is kept because it still carries the grouping column through.
        from .reliability import t_score  # noqa: PLC0415

        if group and group not in table.columns:
            raise typer.BadParameter(f"--group {group!r} is not a column; pass it via --meta")
        table = table.with_columns(pl.Series("T", t_score(table)))
    table.write_csv(out, separator="\t")
    typer.echo(f"footprint: {table.height} structures, {len(table.columns)} columns -> {out}")


def main() -> None:
    """Console-script entry point.

    Every command takes ``-s`` as a free-form spec (file, directory, glob, manifest, archive), so
    Typer cannot check it exists and a typo'd path surfaced as an 80-line Rich traceback out of
    Biopython. One line is what the user needs; ``typer.BadParameter`` covers the rest.
    """
    try:
        app()
    except (OSError, ValueError, RuntimeError) as exc:
        typer.secho(f"Error: {exc}", fg=typer.colors.RED, err=True)
        raise SystemExit(1) from None



# ------------------------------------------------------------------ potts (contact-map model)

potts_app = typer.Typer(
    add_completion=False,
    help="Coupled Potts model over the contact map: fit it, score a structure's contact map "
         "under it, read out per-residue-pair contact probabilities, and close them onto a "
         "contact-frequency map or a peptide residue-importance profile.",
)
app.add_typer(potts_app, name="potts", rich_help_panel=_P_SCORE)

#: Structures per annotation batch — one mmseqs search per chunk rather than one per structure,
#: with peak memory bounded on a set of a few thousand.
_POTTS_CHUNK = 150


def _is_alphabeta(s) -> bool:
    """The HARD RULE, as in ``derive-potential``: αβ TCR plus a peptide, or out of scope."""
    have = {(c.chain_type, r.region_type) for c in s.chains for r in c.regions}
    return (("TRA", "CDR3") in have and ("TRB", "CDR3") in have
            and any(c.chain_type == "PEPTIDE" for c in s.chains))


def _potts_markup(s) -> dict:
    """The redundancy-weighting inputs, exactly as ``annotate_structure_set`` builds them."""
    def region(chain_type: str, region_type: str):
        for c in s.chains:
            if c.chain_type == chain_type:
                for r in c.regions:
                    if r.region_type == region_type:
                        return r.sequence
        return None
    return {"pdb.id": s.pdb_id, "cdr3a": region("TRA", "CDR3"), "cdr3b": region("TRB", "CDR3"),
            "peptide": next((c.sequence() for c in s.chains if c.chain_type == "PEPTIDE"), None),
            "species": s.complex_species}


def _potts_structures(structures: Path, *, organism: str = "human", need_mhc: bool = False,
                      alphabeta: bool = True):
    """Chain-typed structures from a file, a folder or a glob, annotated one batch at a time.

    The single batched-annotation path every ``potts`` command shares. Annotating inside a
    per-structure loop would run one mmseqs search per file; ``_batch_annotate`` runs one per
    chunk, and ``annotate_mhc_batch`` (via ``_annotate_set``) is only paid when the groove
    regions are actually needed.

    Yields ``(structure, kept)`` for every structure that parsed, ``kept`` being False for one
    dropped by the alpha-beta rule, so a caller can count what it saw as well as what it used.
    """
    from .structure import structure_id_from_path, structure_paths

    paths = structure_paths(structures)
    for i in range(0, len(paths), _POTTS_CHUNK):
        batch = []
        for p in paths[i:i + _POTTS_CHUNK]:
            try:
                batch.append(parse_structure(p, pdb_id=structure_id_from_path(p)))
            except Exception:  # noqa: BLE001 - an unparseable file is skipped and counted
                yield None, False
        if need_mhc:
            _annotate_set(batch, organism=organism, autodetect_species=True)
        else:
            from .annotation.arda_adapter import _import_arda
            from .annotation.batch import _batch_annotate
            recs = _batch_annotate(batch, _import_arda())
            for k, s in enumerate(batch):
                try:
                    classify_chains(s, organism=organism, autodetect_species=True,
                                    precomputed_records=recs[k])
                except Exception:  # noqa: BLE001
                    pass
        for s in batch:
            yield s, not (alphabeta and not _is_alphabeta(s))


def _potts_pairs(structures: Path, partner: str, *, radius: float, cutoff: float,
                 receptor: str = "tcr", organism: str = "human", alphabeta: bool = True,
                 probe: float | None = None):
    """Available residue pairs for a structure, a folder or a glob — annotated in batches.

    ``partner="mhc"``, ``"both"`` and ``receptor="mhc"`` additionally need the MHC groove regions,
    which chain typing alone does not assign, so those paths pay one ``annotate_mhc_batch`` per
    chunk and require the allele reference (``tcren build-mhc-ref``). The TCR:peptide path does
    not.

    Returns ``(pairs, markup)``; the markup is carried out of the same pass rather than costing a
    second annotation of the whole set when ``--balance`` needs it.
    """
    from .potts import available_pairs
    kw = {} if probe is None else {"probe": probe}

    need_mhc = partner in ("mhc", "both") or receptor == "mhc"
    parts = [partner] if partner != "both" else ["peptide", "mhc"]
    frames, markup, kept, seen, empty = [], [], 0, 0, 0
    for s, ok in _potts_structures(structures, organism=organism, need_mhc=need_mhc,
                                   alphabeta=alphabeta):
        seen += 1
        if s is None or not ok:
            continue
        fr = [available_pairs(s, pt, receptor=receptor, radius=radius, cutoff=cutoff, **kw)
              for pt in parts]
        fr = [f for f in fr if not f.is_empty()]
        if not fr:
            empty += 1
            continue
        frames.append(pl.concat(fr))
        markup.append(_potts_markup(s))
        kept += 1
    if not frames:
        raise typer.BadParameter(f"no available residue pairs found in {structures}")
    df = pl.concat(frames)
    typer.echo(f"{seen} structures seen, {kept} kept" +
               (f" ({empty} with no residue pair inside {radius:.0f} A)" if empty else "") +
               f"; {df.height} available pairs, {int(df['sigma'].sum())} contacts at "
               f"{cutoff:.0f} A")
    return df, pl.DataFrame(markup)


#: The Potts models shipped in the wheel, addressable by name on the command line.
_BUNDLED_POTTS = ("potts_tcr_peptide", "potts_tcr_peptide_sc", "potts_tcr_mhc",
                  "potts_pep_mhc")


def _load_potts(spec):
    """Resolve ``-m`` from ``None`` (the default bundled model), a bundled name, or a JSON path."""
    from .potts import PottsModel

    if spec is None:
        return PottsModel.bundled()
    if str(spec) in _BUNDLED_POTTS:
        return PottsModel.bundled(str(spec))
    path = Path(spec)
    if path.exists():
        return PottsModel.from_json(path)
    raise typer.BadParameter(
        f"model not recognised: {spec!r} (use a bundled name {list(_BUNDLED_POTTS)} "
        f"or an existing JSON path)")


@potts_app.command("pairs")
def potts_pairs_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_pairs.tsv", "-o", "--out", help="output pair table"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    receptor: str = typer.Option("tcr", "--receptor", help="tcr|mhc"),
    radius: float = typer.Option(15.0, "--radius", help="availability radius, A (Calpha-Calpha)"),
    cutoff: float = typer.Option(5.0, "--cutoff", help="contact definition, A (closest heavy atom)"),
    probe: float | None = typer.Option(
        None, "--probe",
        help="measure the heavy-atom layer out to this radius, A; sigma is still called at "
             "--cutoff whatever this is set to. Default is --radius, so every available pair "
             "carries a real d_heavy. Set it to --cutoff to get the old behaviour, where "
             "d_heavy is null for every non-contact"),
    organism: str = typer.Option("human", "--organism"),
) -> None:
    """The residue pairs available to the coupled model, one row per pair per structure.

    This is the first and most expensive stage of ``potts fit``: it parses and annotates the whole
    set, builds each contact map and enumerates the pairs within the availability radius. Fitting,
    scoring and every downstream read-out consume that table and nothing else, so emitting it once
    and reusing it turns a repeated corpus pass into a single one.

    It was already the shape the work took --- two benchmark modules import the private helper
    behind this command directly --- and a private import is not a supported interface. Publishing
    the table makes the availability caches reproducible from a released command instead of from a
    checkout, which is what lets them be deposited alongside the other derived tables.
    """
    from .provenance import stamp

    pairs, _ = _potts_pairs(structures, partner, radius=radius, cutoff=cutoff,
                            receptor=receptor, organism=organism, probe=probe)
    pairs.write_csv(out, separator="\t")
    n_struct = pairs["pdb.id"].n_unique() if "pdb.id" in pairs.columns else 0
    typer.echo(f"wrote {out} ({pairs.height} pairs over {n_struct} structures, "
               f"receptor={receptor}, partner={partner}, radius={radius} A)")
    stamp(out, command="potts pairs", extra={"partner": partner, "receptor": receptor,
                                             "radius": radius, "cutoff": cutoff,
                                             "probe": probe})


@potts_app.command("fit")
def potts_fit_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts.json", "-o", "--out", help="model JSON"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    receptor: str = typer.Option("tcr", "--receptor", help="tcr|mhc; --receptor mhc --partner peptide fits the PRESENTATION arm, the groove's grip on the peptide"),
    radius: float = typer.Option(15.0, "--radius", help="availability radius, A (Calpha-Calpha)"),
    cutoff: float = typer.Option(5.0, "--cutoff", help="contact definition, A (closest heavy atom)"),
    couplings: bool = typer.Option(True, "--couplings/--no-couplings",
                                   help="fit the sigma-sigma kernel; --no-couplings gives the "
                                        "factorised model, whose log Z is then exact"),
    coupling_matrix: str | None = typer.Option(
        None, "--coupling-matrix",
        help="fix J to one scale on a bundled potential (tcren2|native141226|native2026|released_tcren2|original_tcren|tcren2_em|tcren|mj|mj1996|keskin) instead "
             "of fitting 400 free cells; competing matrices then carry identical parameter counts"),
    balance: str | None = typer.Option(
        None, "--balance", help="down-weight structure redundancy: epitope|tcr|both"),
    ridge: float = typer.Option(1.0, "--ridge", help="L2 penalty on every coefficient but the intercept"),
    pairs_out: Path | None = typer.Option(None, "--pairs-out", help="also write the site table"),
    em: bool = typer.Option(False, "--em", help="treat the borderline contact calls as latent and "
                                                "run Monte-Carlo EM around the pseudolikelihood fit"),
    em_margin: float = typer.Option(0.5, "--em-margin", help="half-width of the latent band around --cutoff, A"),
    em_draws: int = typer.Option(5, "--em-draws", help="completions per E-step"),
    em_steps: int = typer.Option(10, "--em-steps", help="maximum EM iterations"),
    em_trace_out: Path | None = typer.Option(None, "--em-trace-out", help="write the EM trace here"),
    seed: int = typer.Option(0, "--seed"),
) -> None:
    """Fit the coupled contact-map model to a set of structures.

    Penalised pseudolikelihood, then a projection to the zero-sum gauge. No partition function is
    needed to fit — the conditional of one site given the rest is an ordinary logistic regression
    whose extra covariates are counts of contacting neighbours.

    The αβ TCR:pMHC HARD RULE applies, as in ``derive-potential``: a structure missing either CDR3
    or the peptide is out of scope and is skipped.
    """
    if partner not in ("peptide", "mhc", "both"):
        raise typer.BadParameter("--partner must be one of: peptide, mhc, both")
    if receptor not in ("tcr", "mhc"):
        raise typer.BadParameter("--receptor must be one of: tcr, mhc")
    if receptor == "mhc" and partner != "peptide":
        raise typer.BadParameter("--receptor mhc pairs with --partner peptide")
    from .potts import MHC_RECEPTOR_REGIONS, fit_potts, kernel_table

    # EM needs to know how far a NON-contact missed by, so the heavy-atom layer is measured past
    # the cutoff. `sigma` is still called at `cutoff`, so the pair table is otherwise identical.
    pairs, markup = _potts_pairs(structures, partner, receptor=receptor,
                                 radius=radius, cutoff=cutoff,
                                 probe=cutoff + em_margin if em else None)
    weights = None
    if balance is not None:
        axes = {"epitope": (("peptide",),), "tcr": (("cdr3a", "cdr3b"),),
                "both": (("peptide",), ("cdr3a", "cdr3b"))}.get(balance)
        if axes is None:
            raise typer.BadParameter("--balance must be one of: epitope, tcr, both")
        from .potential import balanced_weights
        weights = balanced_weights(markup, axes=axes)   # markup came out of the same pass
    model = fit_potts(pairs, radius=radius, cutoff=cutoff, couplings=couplings,
                      coupling_matrix=coupling_matrix, weights=weights, ridge=ridge,
                      joint=(partner == "both") or None,
                      regions=MHC_RECEPTOR_REGIONS if receptor == "mhc" else None,
                      notes=str(structures))
    if em:
        from .potts import consistency, fit_potts_em
        pl_model = model
        model, trace = fit_potts_em(
            pairs, init=pl_model, margin=em_margin, draws=em_draws, steps=em_steps, seed=seed,
            radius=radius, cutoff=cutoff, couplings=couplings, coupling_matrix=coupling_matrix,
            weights=weights, ridge=ridge, joint=(partner == "both") or None,
            regions=MHC_RECEPTOR_REGIONS if receptor == "mhc" else None, notes=str(structures))
        with pl.Config(tbl_rows=25, tbl_hide_dataframe_shape=True):
            typer.echo(str(trace))
            typer.echo("EM against the pseudolikelihood fit, per parameter block:")
            typer.echo(str(consistency(pl_model, model)))
        if em_trace_out is not None:
            trace.write_csv(em_trace_out, separator="\t")
            typer.echo(f"wrote {em_trace_out}")
    model.to_json(out)
    if pairs_out is not None:
        pairs.write_csv(pairs_out, separator="\t")
        typer.echo(f"wrote {pairs_out}")
    typer.echo(f"{model.n_structures} structures, {model.n_sites} available pairs, "
               f"{model.n_contacts} contacts, {model.n_parameters()} parameters, "
               f"pseudo-logLik {model.pseudo_loglik:.1f}")
    if model.beta_matrix is not None:
        typer.echo(f"beta({coupling_matrix}) = {model.beta_matrix:+.3f}")
    if couplings:
        with pl.Config(tbl_rows=25, tbl_hide_dataframe_shape=True):
            typer.echo(str(kernel_table(model)))
    typer.echo(f"wrote {out}")


@potts_app.command("selfcon")
def potts_selfcon_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("TCRen_sc_potential.csv", "-o", "--out", help="the re-derived potential"),
    model_out: Path = typer.Option("potts_sc.json", "--model-out", help="the model pinned to it"),
    trace_out: Path | None = typer.Option(None, "--trace-out", help="per-step convergence trace, TSV"),
    margin: float = typer.Option(0.5, "--margin", help="resolution of the 5 A distance call, A; 0 is the hard crystal map and reproduces the plain derivation"),
    damping: float = typer.Option(0.5, "--damping", help="mixing weight on the newly derived matrix each step"),
    steps: int = typer.Option(15, "--steps", help="maximum iterations"),
    tol: float = typer.Option(5e-3, "--tol", help="convergence on the largest cell movement, natural-log units; the sampled E-step gives this a noise floor (~3.5e-3 on Native2026 at the default Gibbs settings), so lower it only alongside more --draws"),
    pseudocount: int = typer.Option(1, "--pseudocount", help="added to every aa-pair count; 1 is the shipped value"),
    radius: float = typer.Option(15.0, "--radius", help="availability radius, A (Calpha-Calpha)"),
    cutoff: float = typer.Option(5.0, "--cutoff", help="contact definition, A (closest heavy atom)"),
    balance: str | None = typer.Option(None, "--balance", help="down-weight structure redundancy: epitope|tcr|both (--balance both is what ships TCRen2)"),
    ridge: float = typer.Option(1.0, "--ridge", help="L2 penalty on the pseudolikelihood fit"),
    chains: int = typer.Option(64, "--chains", help="Gibbs chains per structure in the E-step"),
    burn: int = typer.Option(100, "--burn"),
    draws: int = typer.Option(100, "--draws"),
    thin: int = typer.Option(3, "--thin"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes for the E-step; default every core"),
    pairs_out: Path | None = typer.Option(None, "--pairs-out", help="also write the site table"),
) -> None:
    """Re-derive the potential from the contacts the model predicts, until it stops moving.

    The shipped potential is tallied from the contacts a crystal shows, and the contact model reads
    that finished matrix back as its pair term. Nothing carries the model's own view of which
    contacts formed into the tally. This closes the loop: each step recomputes the contact
    posterior under the current model, re-derives the potential from those contacts **weighted by
    their probability**, damps it against the previous matrix, and refits with the new matrix
    pinned as the pair term.

    Weighting whole contact configurations by their probability and tallying the amino-acid pairs
    they carry is, by linearity of expectation, exactly the sum of the per-site marginals — so no
    enumeration is needed to get the counts, and the log-odds estimator, its contact-fraction
    reference state and its pseudocount are the shipped ones, unchanged.

    ``--margin`` is the one knob. At ``0`` the crystal's distance read pins every site, the
    posterior is the observed map exactly, and the output reproduces ``derive-potential`` — which
    is the check that the two halves are wired to the same contacts, not an approximation of it.

    The αβ TCR:pMHC HARD RULE applies, as in ``derive-potential``, and withdrawn PDB entries are
    dropped by the same list.

    Convergence is declared on the largest cell movement, not on the pseudo-log-likelihood: the
    potential update is a re-derivation rather than the maximiser of any one objective, so this is
    EM-shaped but is not EM and the likelihood need not rise. The trace carries both.
    """
    from .potential import withdrawn_ids
    from .potts import fit_selfconsistent
    from .provenance import stamp

    if margin < 0:
        raise typer.BadParameter("--margin cannot be negative")
    if not 0.0 < damping <= 1.0:
        raise typer.BadParameter("--damping must be in (0, 1]")

    # The heavy-atom layer has to reach past the cutoff or `d_heavy` is null for every non-contact
    # and the observation field can only ever REMOVE contacts -- the same one-sidedness
    # `potts.em.latent_mask` refuses to fit. Three margins out, the field is already below -3.
    pairs, markup = _potts_pairs(structures, "peptide", radius=radius, cutoff=cutoff,
                                 probe=cutoff + 3.0 * margin if margin > 0 else None)
    drop = withdrawn_ids() & set(pairs["pdb.id"].unique())
    if drop:
        pairs = pairs.filter(~pl.col("pdb.id").is_in(list(drop)))
        markup = markup.filter(~pl.col("pdb.id").is_in(list(drop)))
        typer.echo(f"dropped {len(drop)} withdrawn PDB entries: {', '.join(sorted(drop))}")

    weights = None
    if balance is not None:
        axes = {"epitope": (("peptide",),), "tcr": (("cdr3a", "cdr3b"),),
                "both": (("peptide",), ("cdr3a", "cdr3b"))}.get(balance)
        if axes is None:
            raise typer.BadParameter("--balance must be one of: epitope, tcr, both")
        from .potential import balanced_weights
        weights = balanced_weights(markup, axes=axes)   # markup came out of the same pass

    pot, model, trace = fit_selfconsistent(
        pairs, margin=margin, damping=damping, steps=steps, tol=tol, pseudocount=pseudocount,
        weights=weights, ridge=ridge, chains=chains, burn=burn, draws=draws, thin=thin,
        seed=seed, workers=workers, radius=radius, cutoff=cutoff, notes=str(structures))

    with pl.Config(tbl_rows=40, tbl_cols=-1, tbl_hide_dataframe_shape=True):
        typer.echo(str(trace))
    last = trace.row(-1, named=True)
    if not last["converged"]:
        typer.secho(f"did not converge in {steps} steps: largest cell movement still "
                    f"{last['max_abs_de']:.4f} natural-log units (--tol {tol}). The matrix written "
                    f"is the last iterate, not a fixed point.", fg="yellow")

    pot.to_csv(out)
    model.to_json(model_out)
    typer.echo(f"beta(TCRen2-EM) = {model.beta_matrix:+.4f}, {model.n_parameters()} parameters, "
               f"pseudo-logLik {model.pseudo_loglik:.1f}")
    typer.echo(f"wrote {out} ({pot.matrix.height} cells) and {model_out}")
    stamp(out, command="potts selfcon",
          extra={"margin": margin, "damping": damping, "steps": int(last["step"]),
                 "converged": bool(last["converged"]), "max_abs_de": last["max_abs_de"],
                 "balance": balance, "pseudocount": pseudocount, "radius": radius,
                 "cutoff": cutoff, "structures": model.n_structures, "sites": model.n_sites,
                 "contact_mass": last["contact_mass"], "seed": seed})
    if trace_out is not None:
        trace.write_csv(trace_out, separator="\t")
        typer.echo(f"wrote {trace_out}")
    if pairs_out is not None:
        pairs.write_csv(pairs_out, separator="\t")
        typer.echo(f"wrote {pairs_out}")


@potts_app.command("score")
def potts_score_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_scores.tsv", "-o", "--out"),
    model: str | None = typer.Option(None, "-m", "--model", help="bundled name (potts_tcr_peptide|potts_tcr_peptide_sc) or a model JSON path; default: potts_tcr_peptide"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    particles: int = typer.Option(64, "--particles", help="AIS particles per structure"),
    steps: int = typer.Option(256, "--steps", help="AIS annealing steps"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes; default all cores"),
) -> None:
    """Energy, partition function and likelihood of each structure's observed contact map.

    ``log Z`` is estimated by annealed importance sampling from the uncoupled model, whose
    partition function is exact and closed form, so the reference is a verified model rather than
    an approximation. Check ``ais_ess``: close to ``--particles`` means the schedule was long
    enough. ``psi`` is the log-likelihood per available pair, and is the column to compare across
    interfaces of different size.
    """
    from .potts import score_sites

    m = _load_potts(model)
    pairs, _ = _potts_pairs(structures, partner, radius=m.radius, cutoff=m.cutoff)
    scores = score_sites(pairs, m, particles=particles, steps=steps, seed=seed,
                         workers=workers)
    scores.write_csv(out, separator="\t")
    med = float(scores["ais_ess"].median())
    typer.echo(f"AIS effective sample size: median {med:.0f} of {particles}"
               + ("  [LOW -- raise --steps]" if med < 0.3 * particles else ""))
    typer.echo(f"wrote {out} ({scores.height} structures)")








@potts_app.command("agreement")
def potts_agreement_cmd(
    table: Path = typer.Option(..., "-i", "--table", help="a scored site table from `potts contacts`"),
    out: Path | None = typer.Option(None, "-o", "--out", help="TSV; prints to the terminal when omitted"),
    column: str = typer.Option("p_model", "--column", help="probability column to score"),
) -> None:
    """How well a scored contact map agrees with the contacts the structure actually made.

    Reads any table carrying `sigma` and a probability column — `potts contacts` emits one — and reports, per `pdb.id`:

    - ``ratio`` -- sum(p) / sum(sigma): the LEVEL, one is the contact count reproduced.
    - ``js`` -- Jensen-Shannon similarity of the two maps normalised to distributions over sites,
      in bits, so 0 to 1: the PLACEMENT, and scale-free in the level.
    - ``auc`` -- the ordering read alone.

    Two numbers and not one because they answer different questions. `js = 1` needs the model to
    put all its mass on exactly the contacting cells in equal proportion — a deterministic map —
    so a calibrated probabilistic model cannot reach it against a single realisation. Read it
    against the same model on the structure's OWN Ca geometry, not against 1.

    R-squared is deliberately not offered: on a binary outcome it is the Brier skill score, so it
    is one number reported twice, and it scales with prevalence, which makes two maps of different
    site counts incomparable under it — exactly the comparison this command exists for.
    """
    from .potts import map_agreement

    if not table.exists():
        raise typer.BadParameter(f"table not found: {table}")
    sep = "," if table.suffix.lower() == ".csv" else "\t"
    d = pl.read_csv(table, separator=sep, infer_schema_length=None)
    for need in ("pdb.id", "sigma", column):
        if need not in d.columns:
            raise typer.BadParameter(f"{table} has no {need!r} column")
    res = map_agreement(d, column=column)
    if out is not None:
        res.write_csv(out, separator="\t")
        typer.echo(f"wrote {out} ({res.height} maps)")
    else:
        with pl.Config(tbl_rows=200, tbl_cols=10, float_precision=4):
            typer.echo(str(res))




@potts_app.command("contacts")
def potts_contacts_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_contacts.tsv", "-o", "--out"),
    model: str | None = typer.Option(None, "-m", "--model", help="bundled name (potts_tcr_peptide|potts_tcr_peptide_sc) or a model JSON path; default: potts_tcr_peptide"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    chains: int = typer.Option(64, "--chains", help="parallel Gibbs chains"),
    burn: int = typer.Option(100, "--burn"),
    draws: int = typer.Option(100, "--draws"),
    thin: int = typer.Option(3, "--thin"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes; default all cores"),
) -> None:
    """Per-residue-pair contact probability under the model, beside what the structure did.

    Three probabilities, and their differences are the couplings: ``p_independent`` is the one-body
    model alone; ``p_model`` is the marginal of the full coupled model, sampled by block Gibbs, and
    is the one to use; ``p_conditional`` is ``P(contact | the observed rest)``.
    """
    from .potts import contact_probabilities

    m = _load_potts(model)
    pairs, _ = _potts_pairs(structures, partner, radius=m.radius, cutoff=m.cutoff)
    probs = contact_probabilities(pairs, m, chains=chains, burn=burn, draws=draws, thin=thin,
                                  seed=seed, workers=workers)
    probs.write_csv(out, separator="\t")
    typer.echo(f"wrote {out} ({probs.height} residue pairs over "
               f"{probs['pdb.id'].n_unique()} structures)")


@potts_app.command("map")
def potts_map_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_map.tsv", "-o", "--out"),
    model: str | None = typer.Option(None, "-m", "--model", help="bundled name (potts_tcr_peptide|potts_tcr_peptide_sc) or a model JSON path; default: potts_tcr_peptide"),
    by: str = typer.Option("loop", "--by", help="grouping: loop|position|pair"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    chains: int = typer.Option(64, "--chains", help="parallel Gibbs chains"),
    burn: int = typer.Option(100, "--burn"),
    draws: int = typer.Option(100, "--draws"),
    thin: int = typer.Option(3, "--thin"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes; default all cores"),
) -> None:
    """Predicted contact-frequency map, and how engaged each peptide residue is.

    ``--by loop`` gives one row per (structure, CDR loop, peptide position): the frequency map an
    MD trajectory reports as the fraction of frames in which any residue of that loop touches that
    position. ``--by position`` collapses the loops and reads peptide residue importance -- how
    engaged the model expects each position to be, before any residue identity is scored.
    ``--by pair`` is the ungrouped table and is exactly ``tcren potts contacts``.

    ``p_any`` is ``1 - prod(1 - p)`` over the group's pairs, ``p_expected`` their sum, and
    ``observed`` the 0/1 the structure itself made. These are frequencies, not energies.
    """
    from .potts import contact_map

    if by not in ("loop", "position", "pair"):
        raise typer.BadParameter("--by must be one of loop|position|pair")
    m = _load_potts(model)
    pairs, _ = _potts_pairs(structures, partner, radius=m.radius, cutoff=m.cutoff)
    table = contact_map(pairs, m, by=by, chains=chains, burn=burn, draws=draws, thin=thin,
                        seed=seed, workers=workers)
    table.write_csv(out, separator="\t")
    typer.echo(f"wrote {out} ({table.height} rows, --by {by}, over "
               f"{table['pdb.id'].n_unique()} structures)")


@potts_app.command("ensemble")
def potts_ensemble_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_ensemble.tsv", "-o", "--out"),
    model: str | None = typer.Option(None, "-m", "--model", help="bundled name (potts_tcr_peptide|potts_tcr_peptide_sc) or a model JSON path; default: potts_tcr_peptide"),
    potential: Path | None = typer.Option(None, "-p", "--potential", help="TCR:peptide potential CSV; default TCRen2"),
    maps: Path | None = typer.Option(None, "--maps", help="also write the ranked configurations here"),
    by: str = typer.Option("position", "--by", help="configuration grouping: position|loop|pair"),
    top_k: int = typer.Option(20, "-k", "--top-k", help="configurations kept per structure"),
    beta: float = typer.Option(1.0, "--beta", help="inverse temperature in the free energy"),
    anchor: str = typer.Option("observed", "--anchor", help="chain start: observed|random"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    chains: int = typer.Option(64, "--chains", help="parallel Gibbs chains"),
    burn: int = typer.Option(100, "--burn"),
    draws: int = typer.Option(100, "--draws"),
    thin: int = typer.Option(3, "--thin"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes; default all cores"),
) -> None:
    """Ensemble read-outs of the interaction energy, and the contact configurations themselves.

    ``tcren potts contacts`` gives the per-site marginal, which settles the *mean* interaction
    energy and nothing else -- the energy is linear in the contact indicator, so
    ``<Phi> = sum_a p_a phi_a`` exactly. This command carries what the marginals cannot determine:
    ``phi_var``, the spread of the energy across the maps the interface actually visits;
    ``phi_free``, the Boltzmann free energy ``-1/beta log <exp(-beta Phi)>``; and ``map_entropy``,
    how many contact maps it is choosing between.

    ``--maps`` additionally writes the ranked configurations with their probabilities. They are
    coarse-grained by ``--by`` because a site-level map never recurs: on a 174-site interface every
    one of 6,400 draws is distinct, while the peptide-position engagement pattern collapses to 41
    with the most likely at 0.32.
    """
    from .potential import Potential, tcren2
    from .potts import energy_ensemble, map_ensemble
    from .provenance import stamp

    if anchor not in ("observed", "random"):
        raise typer.BadParameter("--anchor must be observed|random")
    if by not in ("position", "loop", "pair"):
        raise typer.BadParameter("--by must be one of position|loop|pair")
    m = _load_potts(model)
    pot = Potential.from_csv(potential) if potential else tcren2()
    pairs, _ = _potts_pairs(structures, partner, radius=m.radius, cutoff=m.cutoff)
    table = energy_ensemble(pairs, m, pot, beta=beta, anchor=anchor, chains=chains, burn=burn,
                            draws=draws, thin=thin, seed=seed, workers=workers)
    if not table.height:
        # Every row failing is an environment fault, not a data one; exiting 0 with an empty table
        # makes the caller die on a missing column several stages downstream of the real cause.
        typer.secho(f"no structure yielded an ensemble from {structures}", fg="red", err=True)
        raise typer.Exit(1)
    table.write_csv(out, separator="\t")
    stamp(out, command="potts ensemble", columns=table.columns,
          extra={"partner": partner, "beta": beta, "anchor": anchor, "potential": pot.name,
                 "chains": chains, "burn": burn, "draws": draws, "thin": thin, "seed": seed})
    typer.echo(f"wrote {out} ({table.height} structures)")
    if maps is not None:
        cfg = map_ensemble(pairs, m, pot, by=by, top_k=top_k, chains=chains, burn=burn,
                           draws=draws, thin=thin, seed=seed, workers=workers)
        cfg.write_csv(maps, separator="\t")
        stamp(maps, command="potts ensemble --maps", columns=cfg.columns,
              extra={"by": by, "top_k": top_k, "seed": seed})
        typer.echo(f"wrote {maps} ({cfg.height} configurations, --by {by})")


@potts_app.command("scan")
def potts_scan_cmd(
    structures: Path = typer.Option(..., "-s", "--structures", help="structure file, folder or glob"),
    out: Path = typer.Option("potts_scan.tsv", "-o", "--out"),
    model: str | None = typer.Option(None, "-m", "--model", help="bundled name (potts_tcr_peptide|potts_tcr_peptide_sc) or a model JSON path; default: potts_tcr_peptide"),
    partner: str = typer.Option("peptide", "--partner", help="peptide|mhc|both"),
    coupled: bool = typer.Option(False, "--coupled",
                                 help="linear response about the observed sequence"),
    chains: int = typer.Option(64, "--chains", help="parallel Gibbs chains, --coupled only"),
    burn: int = typer.Option(100, "--burn"),
    draws: int = typer.Option(100, "--draws"),
    thin: int = typer.Option(3, "--thin"),
    seed: int = typer.Option(0, "--seed"),
    workers: int | None = typer.Option(None, "-w", "--workers", help="processes; default all cores"),
) -> None:
    """Historical log-Z0 substitution effects; --coupled uses first-order linear response.

    ``map --by position`` reads how engaged a position is expected to be before any residue
    identity is scored; this reads what happens when the identity changes. The partner residue
    enters the field through both the partner propensity and the pair term, so threading a residue
    through position i moves every available pair carrying it, and ``log Z0`` moves with it.

    ``dF`` is the equimolar-referenced effect -- against the mean over the twenty residues at that
    position, the null a positional-scanning library holds its other positions at -- so it sums to
    zero down a position and is additive across them. Higher is more favourable. Unlike ``map``'s
    frequencies these are dimensionless log-partition units (nats), not calibrated binding energy.
    Positive log Z0 has the opposite sign to the uncoupled statistical free energy.
    With --coupled, log_z0 stores a frozen-marginal surrogate, not coupled log Z.
    This historical command does not reproduce all benchmark decomposition or normalized-weight arms.
    """
    from .potts import contact_probabilities, peptide_free_energy

    m = _load_potts(model)
    pairs, _ = _potts_pairs(structures, partner, radius=m.radius, cutoff=m.cutoff)
    marg = (contact_probabilities(pairs, m, chains=chains, burn=burn, draws=draws, thin=thin,
                                  seed=seed, workers=workers) if coupled else None)
    table = peptide_free_energy(pairs, m, coupled=coupled, marginals=marg)
    table.write_csv(out, separator="\t")
    typer.echo(f"wrote {out} ({table.height} rows, "
               f"{'coupled' if coupled else 'uncoupled'}, over "
               f"{table['pdb.id'].n_unique()} structures)")


@app.command(rich_help_panel=_P_SCORE)
def explain(
    structures: Path = typer.Option(..., "-s", "--structures", help="ONE structure file (.pdb/.cif/.pdb.gz/.cif.gz)"),
    out: Path = typer.Option("residue_deltas.tsv", "-o", "--out", help="output per-residue TSV"),
    score: str = typer.Option("binder", "--score", help="binder|pose|peptide or a channel: placement|interface|shape|energetics|mechanics"),
    chain_types: str = typer.Option("", "--chain-types", help="restrict to these chain types, comma separated, e.g. PEPTIDE"),
    interfaces: str = typer.Option("tcr_peptide,tcr_mhc", "--interfaces", help="which interfaces define the residue set"),
    organism: str = typer.Option("human", "--organism"),
) -> None:
    """Per-residue leave-one-out contribution to a whole-structure score.

    Writes one row per interface residue with ``delta`` = score(complex) - score(complex without
    that residue), which is what a per-residue confidence colouring shows: how much this residue
    carries. Defined for every read-out and every channel, so the same table colours a figure by
    any of them --- feed it to ``tcren.viz.pymol.importance_scene``.

    The peptide read-out has an EXACT decomposition already
    (``tcren.energetics.scoring.position_profile``, which sums to the score); prefer it there and
    use this for the read-outs that do not decompose. Chain typing and the MHC call run once for
    the whole structure, so cost is one descriptor pass per interface residue, a few minutes.
    """
    from .score.explain import residue_deltas

    ct = tuple(x.strip() for x in chain_types.split(",") if x.strip()) or None
    d = residue_deltas(structures, score=score, organism=organism, chain_types=ct,
                       interfaces=tuple(x.strip() for x in interfaces.split(",") if x.strip()))
    d.write_csv(out, separator="\t")
    typer.echo(f"wrote {out}  ({d.height} residues, score={score}, "
               f"full={d['score.full'][0]:.4f})")

@app.command("contact-summary", rich_help_panel=_P_ANNOT)
def contact_summary(
    contacts: Path = typer.Option(..., "-i", "--contacts", exists=True, dir_okay=False),
    output: Path = typer.Option(..., "-o", "--output"),
    accounting: Path | None = typer.Option(None, "--accounting"),
) -> None:
    """Reduce a complete contact-context CLI table; no structure searches or fitting."""
    import hashlib
    from .provenance import check, stamp
    from .topology.contact_context import summarize_contacts
    check(contacts)
    ledger = accounting or Path(str(contacts)+".accounting.tsv")
    table = summarize_contacts(pl.read_csv(contacts, separator="\t", infer_schema_length=None),
                               pl.read_csv(ledger, separator="\t", infer_schema_length=None))
    table.write_csv(output, separator="\t")
    stamp(output, command="contact-summary", columns=table.columns, extra={
        "input_sha256": hashlib.sha256(contacts.read_bytes()).hexdigest(),
        "accounting_sha256": hashlib.sha256(ledger.read_bytes()).hexdigest(),
        "reduction": "canonical residue-pair counts; fixed all/cycle/bulge/joint masks",
        "fitted": False})
    typer.echo(f"Wrote {table.height} complete model summaries to {output}")


@app.command("neighborhood-rules", rich_help_panel=_P_SCORE)
def neighborhood_rules(
    features: Path = typer.Option(..., "--features", exists=True, dir_okay=False),
    models: Path = typer.Option(..., "--models", exists=True, dir_okay=False,
                                help="TSV: pdb.id, iptm, topology, confidence_weight"),
    output: Path = typer.Option(..., "-o", "--output"),
) -> None:
    """Apply fixed experimental CDR3 rules; preserve prepared and every model row."""
    import hashlib
    from .provenance import check, stamp
    from .topology.neighborhood import neighborhood_scores, RULES, SEVERE_OVERLAP_A, CHARGE_DISTANCE_A

    check(features)
    baseline = pl.read_csv(models, separator="\t")
    counts = pl.read_csv(features, separator="\t")
    if baseline["pdb.id"].is_duplicated().any() or counts["pdb.id"].is_duplicated().any():
        raise typer.BadParameter("unique model and feature IDs required")
    if set(baseline["pdb.id"]) != set(counts["pdb.id"]):
        raise typer.BadParameter("features must cover exactly every model")
    result = neighborhood_scores(baseline.join(counts, on="pdb.id", validate="1:1"))
    result.write_csv(output, separator="\t")
    stamp(output, command="neighborhood-rules", columns=result.columns, extra={
        "inputs": {str(path.resolve()): hashlib.sha256(path.read_bytes()).hexdigest()
                   for path in (models, features)}, "rules": RULES,
        "severe_overlap_A": SEVERE_OVERLAP_A, "charge_distance_A": CHARGE_DISTANCE_A,
        "score_method": "fixed topology discounts and hard gates; no fits or outcomes",
        "n_models": result.height})
    typer.echo(f"wrote {output}")


@app.command("export", rich_help_panel=_P_ANNOT)
def export_exact(
    structures: list[str] = typer.Option(..., "-s", "--structures"),
    output: Path = typer.Option(..., "-o", "--output"),
    quantity: str = typer.Option("receptor-reference", "--quantity",
                                help="receptor-reference, position, residue, contacts, contact-context, contact-atoms, atom-inventory, placement, contact-topology, recognition-topology, recognition-betti, weighted-recognition-topology, cdr3-neighborhood, cdr3-contacts, persistence, backbone, pmhc, pmhc-cells, contact-exposure or surface-contacts"),
    potential: str = typer.Option(None, "--potential", help="Explicit TCR:peptide potential name or CSV; not needed for pmhc"),
    mhc_potential: str = typer.Option("mj", "--mhc-potential"),
    pmhc_potential: str | None = typer.Option(None, "--pmhc-potential",
        help="weighted-recognition-topology: explicit directed peptide-to-MHC potential"),
    graph_weighting: str = typer.Option("positive", "--graph-weighting",
        help="weighted graph edge transform: positive=max(-E,0) or boltzmann=exp(-beta*E)"),
    graph_beta: float = typer.Option(1.0, "--graph-beta", help="finite positive Boltzmann inverse scale"),
    reference_mode: str = typer.Option("virtual", "--reference-mode", help="receptor-reference only: structural alanine truncation or historical virtual identities"),
    interface: str = typer.Option("tcr_peptide", "--interface"),
    cutoff: float = typer.Option(5.0, "--cutoff"),
    organism: list[str] = typer.Option(["human", "mouse"], "--organism"),
    threads: int = typer.Option(0, "-t", "--threads"),
    register_reference_id: str = typer.Option(None, "--register-reference-id", help="Class-II reference ID included in this batch; exports all core correspondences"),
    register_p1: int = typer.Option(None, "--register-p1", help="Verified one-based P1 position in the reference peptide"),
    peptide_selection: Path = typer.Option(None, "--peptide-selection", help="Source-verified TSV: pdb.id, chain.id, first_pdb, last_pdb (inclusive author numbering)"),
) -> None:
    """Exact structural/virtual receptor reference or publication decomposition, with lineage and errors.

    Accepts files, directories, tar archives, globs and manifests. Writes accounting, physical
    residue identities, exact potential tables and provenance beside the output.
    """
    import math
    import shlex
    import sys

    from .exports import export_batch

    potential_free = {"pmhc", "pmhc-cells", "contact-topology", "recognition-topology", "recognition-betti", "weighted-recognition-topology", "cdr3-neighborhood", "cdr3-contacts", "persistence", "backbone", "contact-atoms", "atom-inventory", "contact-exposure", "surface-contacts"}
    if quantity not in potential_free and potential is None:
        raise typer.BadParameter("--potential is required except for --quantity pmhc, pmhc-cells, contact-topology, recognition-topology, recognition-betti, weighted-recognition-topology, cdr3-neighborhood, cdr3-contacts, persistence, backbone, contact-atoms, atom-inventory, contact-exposure or surface-contacts")
    if reference_mode not in ("virtual", "structural"):
        raise typer.BadParameter("--reference-mode must be virtual or structural")
    if reference_mode == "structural" and quantity != "receptor-reference":
        raise typer.BadParameter("structural reference requires --quantity receptor-reference")
    if pmhc_potential is not None and quantity != "weighted-recognition-topology":
        raise typer.BadParameter("--pmhc-potential requires --quantity weighted-recognition-topology")
    weighted = quantity == "weighted-recognition-topology"
    if graph_weighting not in {"positive", "boltzmann"} or not math.isfinite(graph_beta) or graph_beta <= 0:
        raise typer.BadParameter("graph weighting requires positive|boltzmann and finite beta > 0")
    if not weighted and (graph_weighting != "positive" or graph_beta != 1.0):
        raise typer.BadParameter("graph weighting options require weighted-recognition-topology")
    ledger = export_batch(structures, output, quantity=quantity,
                          peptide_potential=(_load_potential(potential) if potential is not None else None) if weighted
                          else (None if quantity in potential_free else _load_potential(potential)),
                          mhc_potential=_load_potential(mhc_potential) if weighted or quantity not in potential_free else None, interface=interface,
                          pmhc_potential=_load_potential(pmhc_potential) if pmhc_potential is not None else None,
                          graph_weighting=graph_weighting, graph_beta=graph_beta,
                          cutoff=cutoff, organisms=tuple(organism), threads=threads,
                          command=shlex.join(sys.argv), reference_mode=reference_mode,
                          register_reference_id=register_reference_id, register_p1=register_p1,
                          peptide_selection=peptide_selection)
    succeeded = ledger.filter(pl.col("status") == "ok").height
    typer.echo(f"{succeeded}/{ledger.height} structures exported; accounting: {output}.accounting.tsv")
    if succeeded == 0:
        raise typer.Exit(1)


from .prediction import inspect_models_command
app.command("inspect-models", rich_help_panel=_P_ANNOT)(inspect_models_command)


@app.command("compare-replays", rich_help_panel=_P_ANNOT)
def compare_replays(
    manifest: Annotated[Path, typer.Option("--manifest", exists=True, dir_okay=False)],
    output: Annotated[Path, typer.Option("--output", dir_okay=False)],
):
    """Compare exact sequence spans across declared model replays and references."""
    from .validation.replay import replay_manifest

    replay_manifest(manifest, output)

from .associations import association_command
app.command("associate", rich_help_panel=_P_SCORE)(association_command)

from .contacts.class_audit import audit_command as contact_class_audit_command
app.command("contact-class-audit", rich_help_panel=_P_ANNOT)(contact_class_audit_command)

from .contacts.prior_geometry import geometry_command
app.command("contact-prior-geometry", rich_help_panel=_P_ANNOT)(geometry_command)

from .contacts.penalty_export import register as register_contact_penalties
register_contact_penalties(app, _P_SCORE)

from .validation.md_exports import app as md_app
app.add_typer(md_app, name="md", rich_help_panel=_P_ANNOT)

from .ranking import rank_command

app.command("rank-epitopes", rich_help_panel=_P_SCORE)(rank_command)

from .contacts.saturation import export_command as saturation_export, score_command as saturation_score
app.command("saturation-export", rich_help_panel=_P_ANNOT)(saturation_export)
app.command("saturation-score", rich_help_panel=_P_SCORE)(saturation_score)

from .contacts.saturation import mock_command as saturation_mock
app.command("saturation-mock", rich_help_panel=_P_SCORE)(saturation_mock)

from .contacts.profile import command as contact_profile_command
app.command("contact-profile-evaluate", rich_help_panel=_P_SCORE)(contact_profile_command)
from .contacts.engagement import command as contact_engagement_command
app.command("contact-engagement-evaluate", rich_help_panel=_P_SCORE)(contact_engagement_command)

from .contacts.residue_surprise import counts_command as residue_surprise_counts
from .contacts.residue_surprise import fit_command as residue_surprise_fit
from .contacts.residue_surprise import score_command as residue_surprise_score
from .contacts.residue_surprise import evaluate_command as residue_surprise_evaluate
app.command("residue-surprise-counts", rich_help_panel=_P_SCORE)(residue_surprise_counts)
app.command("residue-surprise-fit", rich_help_panel=_P_SCORE)(residue_surprise_fit)
app.command("residue-surprise-score", rich_help_panel=_P_SCORE)(residue_surprise_score)
app.command("residue-surprise-evaluate", rich_help_panel=_P_SCORE)(residue_surprise_evaluate)

from .contacts.motif_mixture import fisher_command as motif_fisher
from .contacts.motif_mixture import fit_command as motif_mixture_fit
from .contacts.motif_mixture import score_command as motif_mixture_score
from .contacts.motif_mixture import diagnose_command as motif_mixture_diagnose
from .contacts.motif_mixture import fit_cohorts_command as motif_mixture_fit_cohorts
app.command("motif-fisher", rich_help_panel=_P_SCORE)(motif_fisher)
app.command("motif-mixture-fit", rich_help_panel=_P_SCORE)(motif_mixture_fit)
app.command("motif-mixture-score", rich_help_panel=_P_SCORE)(motif_mixture_score)
app.command("motif-mixture-diagnose", rich_help_panel=_P_SCORE)(motif_mixture_diagnose)
app.command("motif-mixture-fit-cohorts", rich_help_panel=_P_SCORE)(motif_mixture_fit_cohorts)

from .contacts.motif_optimize import command as motif_confidence_fit
from .contacts.motif_optimize import confidence_command as motif_confidence_inputs
from .contacts.motif_optimize import residue_audit_command as motif_residue_audit
from .contacts.motif_optimize import pair_counts_command as motif_pair_counts
from .contacts.motif_optimize import score_command as motif_confidence_score
from .contacts.motif_optimize import report_command as motif_confidence_report
app.command("motif-confidence-fit", rich_help_panel=_P_SCORE)(motif_confidence_fit)
app.command("motif-confidence-inputs", rich_help_panel=_P_SCORE)(motif_confidence_inputs)
app.command("motif-residue-audit", rich_help_panel=_P_SCORE)(motif_residue_audit)
app.command("motif-pair-counts", rich_help_panel=_P_SCORE)(motif_pair_counts)
app.command("motif-confidence-score", rich_help_panel=_P_SCORE)(motif_confidence_score)
from .contacts.confidence_proxy import score_command as motif_confidence_proxy
app.command("motif-confidence-proxy", rich_help_panel=_P_SCORE)(motif_confidence_proxy)
app.command("motif-confidence-report", rich_help_panel=_P_SCORE)(motif_confidence_report)

from .evaluation import command as evaluate_command
app.command("evaluate", rich_help_panel=_P_SCORE)(evaluate_command)
from .evaluation_diagnostics import command as evaluate_diagnostics_command
app.command("evaluate-diagnostics", rich_help_panel=_P_SCORE)(evaluate_diagnostics_command)
from .refine.substitute_cli import command as substitute_peptides_command
app.command("substitute-peptides", rich_help_panel=_P_ORIENT)(substitute_peptides_command)

from .calibration import command as cutoff_calibration_command
from .structure.repair import command as restore_modified_peptides_command
app.command("cutoff-calibration", rich_help_panel=_P_DATA)(cutoff_calibration_command)
app.command("restore-modified-peptides", rich_help_panel=_P_DATA)(restore_modified_peptides_command)

@app.command("potential-clusters", rich_help_panel=_P_DATA)
def potential_clusters(
    contacts: Path = typer.Option(..., exists=True, dir_okay=False),
    markup: Path = typer.Option(..., exists=True, dir_okay=False),
    output: Path = typer.Option(..., "--output", "-o"),
    distance: float = typer.Option(6.),
):
    """Export historical alpha-beta membership and complete-linkage sequence clusters."""
    from .potential.redundancy import cluster_command
    cluster_command(contacts, markup, output, distance)

from .ranking_summary import command as ranking_summary_command
app.command("ranking-summary", rich_help_panel=_P_SCORE)(ranking_summary_command)

from .historical_candidates import command as historical_candidates_command, markup_command as historical_markup_command
app.command("historical-candidates", rich_help_panel=_P_DATA)(historical_candidates_command)
app.command("historical-markup", rich_help_panel=_P_DATA)(historical_markup_command)

from .complementarity.command import complementarity_command

app.command("complementarity")(complementarity_command)
from .complementarity.summary import summary_command

app.command("complementarity-summary")(summary_command)

from .complementarity.view_export import views_command

app.command("complementarity-views")(views_command)

from .complementarity.view_plot import plot_command as complementarity_plot_command

app.command("complementarity-plot")(complementarity_plot_command)

from .complementarity.import_command import dashboard_app

app.add_typer(dashboard_app, name="dashboard")

# The __main__ guard belongs at the VERY END of the module, below the last @app.command.
# It has been moved twice for the same reason. It first sat just after `main()`, two thirds up,
# so `python -m tcren.cli` ran the app before the `potts` subcommands were registered and
# reported "No such command 'potts'"; it was then moved down only as far as `potts`, and the
# next command added below it, `explain`, was invisible to the module form in exactly the same
# way. The console script imports the module first and so never sees either failure, which is
# why this survives review. tests/unit/test_cli_entrypoints.py now asserts the two entry points
# expose identical command sets, so a third recurrence fails the build instead of shipping.
if __name__ == "__main__":
    main()
