"""End-to-end TCRen pipeline: structure → annotation → orientation → contacts → score.

One call takes a TCR-pMHC structure all the way through the tcren workflow:

1. **import** the structure (C-gene trimmed);
2. **annotate** chains — TCR loci/CDRs via arda, MHC allele/class/role + groove regions;
3. **superimpose** onto the canonical database (canonical Cα frame; optional);
4. **markup + contacts** — the per-residue region table and the 5 Å contact map;
5. **score** each interface with its potential: TCRen for TCR↔peptide, MJ for TCR↔MHC and
   peptide↔MHC, plus the total.

The interface energy is the sum of the residue-pair potential over the observed contacts of
that interface (the closest-atom contact per residue pair, as everywhere in tcren).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from .annotation import classify_chains
from .contactmap import ContactMap
from .contacts.table import residue_annotation
from .mhc import MhcCall, annotate_mhc
from .potential import Potential, keskin, mj, native2026, original_tcren, tcren, tcren2, tcren2_em
from .energetics.scoring import _interface_energy, _phi_scale
from .structure.io import import_structure
from .structure.model import PEPTIDE_TYPE, TCR_TYPES, Structure

# Interface → potential family (TCRen for the TCR↔peptide contact map; MJ elsewhere).
_INTERFACE_POTENTIAL = {"tcr_peptide": "tcren2", "tcr_mhc": "mj", "peptide_mhc": "mj"}

# Bundled potential loaders, keyed by the name accepted in the ``potentials`` spec. This is the
# ONE map -- the CLI imports it rather than keeping a second one, because when the two drifted
# apart `tcren2` resolved in `tcren score` and fell through to a path lookup in `tcren scoring`,
# which then reported "FileNotFoundError: tcren2" once per structure.
#
# `tcren2` is current; `karnaukhov2022` retains the May-2026 classic update.
# See SOURCES for the distinct original-paper table; the bare `tcren` alias stays absent.
_BUNDLED_POTENTIALS = {
    "tcren2": tcren2,
    "native141226": tcren2,
    "native2026": native2026,
    "released_tcren2": native2026,
    "original_tcren": original_tcren,
    "tcren2_em": tcren2_em,
    "karnaukhov2022": tcren,
    "mj": mj,
    "keskin": keskin,
}


def _resolve_potentials(
    spec: dict[str, str | Potential | None] | None,
) -> dict[str, Potential]:
    """Resolve a per-interface potential spec to ``{interface: Potential}``.

    Args:
        spec: Maps an interface name (``"tcr_peptide"``, ``"tcr_mhc"``, ``"peptide_mhc"``, or
            ``"peptide_internal"`` for the intra-peptide term) to a :class:`Potential`, a bundled
            name (``"tcren2"``/``"karnaukhov2022"``/``"mj"``/``"keskin"``), a CSV path, or ``None``.
            A missing or ``None``
            entry falls back to the default family for that interface.

    Returns:
        One resolved :class:`Potential` per key of :data:`_INTERFACE_POTENTIAL` plus
        ``"peptide_internal"``.
    """
    spec = spec or {}
    cache: dict[str, Potential] = {}

    def _load(value: str | Potential) -> Potential:
        if isinstance(value, Potential):
            return value
        if value in _BUNDLED_POTENTIALS:
            if value not in cache:
                cache[value] = _BUNDLED_POTENTIALS[value]()
            return cache[value]
        return Potential.from_csv(value)

    resolved: dict[str, Potential] = {}
    # The intra-peptide term is resolvable but is not an interface: it stays out of
    # _INTERFACE_POTENTIAL, which drives the three scores and the total. MJ, because TCRen is
    # derived from TCR↔peptide contacts and says nothing about a chain's contacts with itself.
    for iface, default_fam in {**_INTERFACE_POTENTIAL, "peptide_internal": "mj"}.items():
        value = spec.get(iface)
        resolved[iface] = _load(default_fam if value is None else value)
    return resolved




@dataclass(slots=True)
class PipelineResult:
    """Everything the pipeline produces for one structure.

    ``extra`` carries the interface-sanity flag when the complex was oriented
    (``superimpose=True``): ``real_interface`` (``bool`` — ``False`` marks assay noise /
    a failed dock; see :func:`tcren.binder.is_real_interface`), and the raw descriptors it
    was computed from (``n_contacts``, ``scanning_angle``, ``pitch_angle``). With
    ``superimpose=False`` the docking angles are unavailable, so ``real_interface`` is
    ``None`` (``scanning_angle``/``pitch_angle`` ``None``) while ``n_contacts`` is still set.
    """

    pdb_id: str
    mhc_calls: list[MhcCall]
    markup: pl.DataFrame
    contacts: pl.DataFrame
    scores: dict[str, float]
    oriented: Structure | None = None
    rmsd: float | None = None
    extra: dict = field(default_factory=dict)






def run(
    structure: str | Path | Structure,
    organism: str = "human",
    superimpose: bool = True,
    db_dir: str | Path | None = None,
    cutoff: float = 5.0,
    potentials: dict[str, str | Potential | None] | None = None,
    tcr_regions: str = "all",
    contact_weight: str = "residue",
    reference_aa: str | None = None,
    intra_weight: float = 0.0,
    typed: bool = False,
    reference_mode: str = "virtual",
    reference_side: str = "peptide",
    atom_contact_count: bool = False,
) -> PipelineResult:
    """Run the full pipeline on one structure (path or parsed :class:`Structure`).

    Args:
        structure: a structure file (any tcren-readable format) or an already-parsed structure.
        organism: organism for TCR annotation.
        superimpose: also orient onto the canonical database (sets ``oriented`` + ``rmsd``).
        db_dir: canonical database for ``superimpose`` (default ``data/Canonical2026``).
        cutoff: contact distance threshold (Å).
        potentials: optional per-interface potential override mapping an interface name
            (``"tcr_peptide"``, ``"tcr_mhc"``, ``"peptide_mhc"``) to a :class:`Potential`,
            a bundled name (``"tcren2"``/``"karnaukhov2022"``/``"mj"``/``"keskin"``), a CSV
            path, or ``None``.
            ``None`` (or a missing entry) keeps the default family for that interface, so
            the default output is unchanged.
        tcr_regions: which TCR regions to keep on the TCR side of the TCR-containing
            interfaces (``"all"`` default = no filter = legacy behaviour; ``"cdr"`` or
            ``"cdr+fr"`` to restrict).
        contact_weight: ``"residue"`` (default, legacy) weights each contacting residue
            pair by 1 on **all three** interfaces; ``"atomic"`` weights each pair by its
            ``n_atom_contacts`` heavy-atom-pair count (the contact map is then built with
            ``count_atoms=True``). Applies to ``tcr_peptide``, ``tcr_mhc`` and
            ``peptide_mhc`` alike.
        reference_aa: if set (typically ``"A"``), also report the reference-normalised
            energies ``delta_<interface>`` and ``delta_total`` --- each interface's
            :func:`tcren.ddg.reference_delta`, i.e. its energy minus the energy of a
            poly-``reference_aa`` peptide using the selected reference mode. Off by
            default, so the default ``scores`` dict is unchanged.
        reference_mode: ``structural`` truncates the selected side to alanine and
            rebuilds contacts; ``virtual`` uses fixed-map identity substitution.
            Structural mode requires alanine as the reference residue.
        typed: the structure's chains are already typed, so skip :func:`classify_chains`.
            Chain typing costs one ``mmseqs easy-search`` per structure and a caller scoring a
            whole cohort should have typed it in one batched call
            (:func:`tcren.paper.iter_annotated_set`) rather than paying that per structure.
            Only meaningful when ``structure`` is an already-parsed :class:`Structure`.
        intra_weight: weight of the intra-peptide term. Non-zero adds
            ``scores["peptide_internal"]`` — the peptide's contact energy with **itself**
            (:func:`tcren.intra_peptide_energy`), which every interface sum omits — and folds
            ``intra_weight *`` that energy into ``scores["total"]``. ``0.0`` (default) computes
            nothing and leaves ``scores`` unchanged. Its potential is MJ unless
            ``potentials["peptide_internal"]`` overrides it.
        reference_side: ``peptide`` keeps the historical peptide reference. ``tcr``
            substitutes all TCR residues independently of the peptide. ``both``
            reports the two independent reference differences.

        atom_contact_count: Include heavy-atom pair counts in the contact table independently
            of the contact weighting used for energy.

    Returns:
        A :class:`PipelineResult` with the markup, contacts, per-interface scores and (if
        requested) the canonical-frame oriented structure.
    """
    if reference_side not in ("peptide", "tcr", "both"):
        raise ValueError("reference_side must be peptide, tcr, or both")
    if reference_side != "peptide":
        from .potential.model import AA20

        if reference_aa not in AA20:
            raise ValueError("TCR reference requires a standard reference amino acid")
    if reference_mode not in ("virtual", "structural"):
        raise ValueError("reference_mode must be virtual or structural")
    if reference_mode == "structural" and reference_aa not in (None, "A"):
        raise ValueError("structural reference requires reference_aa='A'")
    if contact_weight not in ("residue", "atomic"):
        raise ValueError(f"contact_weight must be 'residue' or 'atomic', got {contact_weight!r}")
    s = structure if isinstance(structure, Structure) else import_structure(structure)
    # `typed` means chain-typed AND MHC-annotated already, by the batched path
    # (`tcren.annotation.batch.iter_typed` + `tcren.mhc.annotate_mhc_batch`). Both spawn mmseqs,
    # so repeating either here is one process per structure -- see CLAUDE.md 0-mmseqs.
    if not typed:
        classify_chains(s, organism=organism)
    calls = getattr(s, "mhc_calls", None) if typed else None
    if calls is None:
        calls = annotate_mhc(s)

    oriented = rmsd = None
    if superimpose:
        from .docking import superimpose as _superimpose

        # annotate=False: `s` is chain-typed and MHC-annotated above. Leaving it True made
        # superimpose run classify_chains AND annotate_mhc a SECOND time per structure -- two more
        # mmseqs processes each, and 8.0 s of the 10.1 s a four-structure run spent.
        oriented, info = _superimpose(s, db_dir=db_dir, organism=organism, annotate=False)
        rmsd = info.rmsd

    cm = ContactMap.from_structure(
        s, cutoff=cutoff, count_atoms=atom_contact_count or contact_weight == "atomic",
        peptide_internal=bool(intra_weight),
    )
    resolved = _resolve_potentials(potentials)
    scores = {
        iface: _interface_energy(
            cm.interface(iface, tcr_regions=tcr_regions),
            resolved[iface],
            contact_weight=contact_weight,
        )
        for iface in _INTERFACE_POTENTIAL
    }
    # Phi_TCRpMHC = c_TP Phi_TP + c_TM Phi_TM + c_PM Phi_PM. The three interfaces are scored with
    # DIFFERENT potentials -- TCRen2 for recognition, MJ or Keskin for presentation -- and those are
    # Boltzmann-inverted from different contact statistics, so their matrices are not on a common
    # scale (sd 0.4880 / 0.3270 / 1.3181). An unweighted sum is therefore a sum of three quantities
    # in three units. Each coefficient is 1 / the sd of that interface energy over the
    # corresponding native panel -- the scale the quantity actually realises on real complexes, which
    # absorbs both the matrix scale and the interface's size. These are estimated native-reference
    # weights, retained for historical reproduction and excluded from final fit-free scores.
    # See _phi_scale; the raw peptide-reference sum is exposed separately by score_row.
    legacy = resolved["tcr_peptide"].name == "Released TCRen2"
    weights = {i: 1.0 / _phi_scale(i, resolved[i], legacy=legacy) for i in _INTERFACE_POTENTIAL}
    scores["total"] = sum(weights[i] * scores[i] for i in _INTERFACE_POTENTIAL)

    if intra_weight:
        # The peptide's contacts with itself: reported raw, folded into the total at its weight,
        # so the term and the weight given to it stay separable in the output.
        from .energetics.scoring import intra_peptide_energy

        scores["peptide_internal"] = intra_peptide_energy(
            cm, resolved["peptide_internal"], contact_weight=contact_weight
        )
        scores["total"] += intra_weight * scores["peptide_internal"] / resolved["peptide_internal"].scale()

    if reference_aa is not None and reference_side in ("peptide", "both"):
        # ΔF = F(peptide) − F(poly-reference peptide) per interface. Structural mode
        # truncates the peptide and rebuilds contacts; virtual mode retains native contacts.
        # ΔF_tcr_mhc is identically 0 — the peptide is not in that interface.
        from .energetics.mutation import _mutant_map, _score_one, reference_delta

        peptide = next((c.sequence() for c in s.chains if c.chain_type == PEPTIDE_TYPE), None)
        if peptide is None:
            raise ValueError(f"{s.pdb_id}: no peptide chain, cannot compute a ΔF reference")
        reference = reference_aa * len(peptide)
        reference_map = (_mutant_map(s, reference, cutoff, False,
                                    count_atoms=contact_weight == "atomic")
                         if reference_mode == "structural" else None)
        for iface in _INTERFACE_POTENTIAL:
            if reference_map is not None:
                # One coordinate truncation/contact rebuild serves both peptide interfaces.
                scores[f"delta_{iface}"] = (
                    _score_one(cm, peptide, resolved[iface], iface, tcr_regions, contact_weight)
                    - _score_one(reference_map, reference, resolved[iface], iface,
                                 tcr_regions, contact_weight)
                    if iface != "tcr_mhc" else 0.0
                )
                continue
            scores[f"delta_{iface}"] = reference_delta(
                cm, peptide, resolved[iface], interface=iface, reference_aa=reference_aa,
                tcr_regions=tcr_regions, contact_weight=contact_weight,
                cutoff=cutoff,
            )
        scores["delta_total"] = sum(weights[i] * scores[f"delta_{i}"] for i in _INTERFACE_POTENTIAL)

    if reference_side in ("tcr", "both"):
        receptors = s.by_type(*TCR_TYPES)
        if not any(chain.residues for chain in receptors):
            raise ValueError(f"{s.pdb_id}: no TCR residues, cannot compute a TCR reference")
        reference_map = cm
        if reference_mode == "structural":
            from .refine.substitute import substitute_residues

            targets = {(chain.chain_id, residue.seq_index): reference_aa
                       for chain in receptors for residue in chain.residues}
            reference_map = ContactMap.from_structure(
                substitute_residues(s, targets), cutoff=cutoff,
                count_atoms=contact_weight == "atomic",
            )
        for iface in ("tcr_peptide", "tcr_mhc"):
            reference_contacts = reference_map.interface(iface, tcr_regions=tcr_regions)
            if reference_mode == "virtual":
                reference_contacts = reference_contacts.with_columns(
                    pl.when(pl.col("chain.type.from").is_in(TCR_TYPES))
                    .then(pl.lit(reference_aa)).otherwise(pl.col("residue.aa.from"))
                    .alias("residue.aa.from")
                )
            scores[f"delta_tcr_ref_{iface}"] = scores[iface] - _interface_energy(
                reference_contacts, resolved[iface], contact_weight=contact_weight,
            )
        scores["delta_tcr_ref_peptide_mhc"] = 0.0
        scores["delta_tcr_ref_total"] = sum(
            weights[i] * scores[f"delta_tcr_ref_{i}"] for i in _INTERFACE_POTENTIAL
        )

    # Interface-sanity (assay-noise) flag: a cheap pre-energy check that the TCR:peptide
    # interface is a plausible dock (enough contacts + in-range docking geometry). The docking
    # angles only exist once the complex is oriented, so this is a no-op (real_interface=None)
    # when superimpose=False or the geometry is degenerate — we flag, never drop or raise.
    n_contacts = cm.interface("tcr_peptide", tcr_regions=tcr_regions).height
    scanning_angle = pitch_angle = None
    real_interface = None
    if superimpose:
        from .binder.noise import is_real_interface
        from .docking.angles import docking_angles

        try:
            angles = docking_angles(s)
            scanning_angle, pitch_angle = angles.crossing_angle, angles.incident_angle
        except ValueError:  # missing receptor pair / degenerate frame -> geometry unknown
            pass
        real_interface = is_real_interface(n_contacts, scanning_angle, pitch_angle)

    return PipelineResult(
        pdb_id=s.pdb_id, mhc_calls=calls, markup=residue_annotation(s),
        contacts=cm.contacts, scores=scores, oriented=oriented, rmsd=rmsd,
        extra={
            "reference_mode": reference_mode if reference_aa is not None else None,
            "real_interface": real_interface,
            "n_contacts": n_contacts,
            "scanning_angle": scanning_angle,
            "pitch_angle": pitch_angle,
        },
    )


def score_row(result: PipelineResult) -> dict:
    """Flatten a :class:`PipelineResult` to a one-row scores dict (for a CSV table).

    ``Phi_total`` and ``dPhi_total`` retain historical native-scale weights.
    ``dPhi_peptide_sum`` is the unweighted sum of the TCR:peptide and peptide:MHC
    reference differences in their supplied potential scales (no calibration to binding energy).
    The ``dPhi_*`` reference-normalised columns are present only when the pipeline was run with
    ``reference_aa`` set, and ``Phi_pep_int`` only when it was run with a non-zero ``intra_weight``.
    """
    mhc = next((c for c in result.mhc_calls if c.chain_role == "MHCa"), None)
    row = {
        "pdb.id": result.pdb_id,
        "mhc.class": mhc.mhc_class if mhc else None,
        "allele": mhc.allele if mhc else None,
        "allele_candidates": ";".join(mhc.allele_candidates) if mhc else None,
        "mhc.representative_allele": mhc.representative_allele if mhc else None,
        "mhc.allele_source": mhc.allele_source if mhc else None,
        "mhc.supplied_support": mhc.supplied_support if mhc else None,
        "mhc.query_coverage": mhc.query_coverage if mhc else None,
        "mhc.exact_observed_match": mhc.exact_observed_match if mhc else None,
        "mhc.search_hit_limit_reached": mhc.search_hit_limit_reached if mhc else None,
        "rmsd": result.rmsd,
        # Same names as tcren.recognition.RECOGNITION_FEATURES, so the two tables join and the
        # project has ONE vocabulary for these quantities.
        "Phi_tcr_pep": result.scores["tcr_peptide"],
        "Phi_tcr_mhc": result.scores["tcr_mhc"],
        "Phi_pep_mhc": result.scores["peptide_mhc"],
        "Phi_total": result.scores["total"],
    }
    if "peptide_internal" in result.scores:
        row["Phi_pep_int"] = result.scores["peptide_internal"]
    if "delta_total" in result.scores:
        row.update({
            "reference_mode": result.extra.get("reference_mode", "virtual"),
            "dPhi_tcr_pep": result.scores["delta_tcr_peptide"],
            "dPhi_tcr_mhc": result.scores["delta_tcr_mhc"],
            "dPhi_pep_mhc": result.scores["delta_peptide_mhc"],
            "dPhi_total": result.scores["delta_total"],
            "dPhi_peptide_sum": (result.scores["delta_tcr_peptide"]
                                  + result.scores["delta_peptide_mhc"]),
        })
    if "delta_tcr_ref_total" in result.scores:
        row.update({
            "reference_mode": result.extra.get("reference_mode", "virtual"),
            "dPhi_tcr_ref_tcr_pep": result.scores["delta_tcr_ref_tcr_peptide"],
            "dPhi_tcr_ref_tcr_mhc": result.scores["delta_tcr_ref_tcr_mhc"],
            "dPhi_tcr_ref_pep_mhc": result.scores["delta_tcr_ref_peptide_mhc"],
            "dPhi_tcr_ref_total": result.scores["delta_tcr_ref_total"],
            "dPhi_tcr_sum": (result.scores["delta_tcr_ref_tcr_peptide"]
                             + result.scores["delta_tcr_ref_tcr_mhc"]),
        })
    return row
