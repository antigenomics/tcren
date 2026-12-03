"""Residue-level contact map and interface partitioning.

A :class:`ContactMap` wraps separate annotated endpoint views and selects the
biological interfaces (TCR↔peptide, TCR↔MHC, peptide↔MHC, and the TCR's own
α↔β chain pairing). The TCR↔peptide
interface is the central object for scoring and reproduces the schema of
``data/contact_maps_PDB.csv`` once chains and regions are annotated.
"""

from __future__ import annotations

import warnings

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import polars as pl

from .contacts.geometry import peptide_internal_contacts
from .contacts.table import tidy_contacts
from .structure.model import MHC_TYPES, PEPTIDE_TYPE, RECEPTOR_TYPES, Structure

Interface = Literal["tcr_peptide", "tcr_mhc", "peptide_mhc", "tcr_tcr"]
_INTERFACE_ROLES = {
    "tcr_peptide": (RECEPTOR_TYPES, (PEPTIDE_TYPE,)),
    "tcr_mhc": (RECEPTOR_TYPES, MHC_TYPES),
    "peptide_mhc": ((PEPTIDE_TYPE,), MHC_TYPES),
    # The receptor's own two chains. Receptor on both sides, so the role test alone would
    # also return each chain's contacts with itself; :func:`_cross_chain` removes those.
    "tcr_tcr": (RECEPTOR_TYPES, RECEPTOR_TYPES),
}

#: Interfaces whose two sides are drawn from the same role set, and which therefore need
#: the within-chain contacts removed before they mean anything.
_SELF_PAIRED = ("tcr_tcr",)


def _has_roles(from_types: tuple[str, ...], to_types: tuple[str, ...]) -> pl.Expr:
    return pl.col("chain.type.from").is_in(from_types) & pl.col("chain.type.to").is_in(to_types)


def _cross_chain() -> pl.Expr:
    """Keep residue pairs that span two different chains of the complex.

    Chain *id*, not chain *type*: a complex may carry two copies of one receptor, and a
    gamma-delta or TCR-mimic Fab pairs two chains whose types differ from the alpha-beta
    case. The id is what distinguishes one polypeptide from another in every one of them.
    """
    return pl.col("chain.id.from") != pl.col("chain.id.to")

#: TCR region sets selectable on the ``from`` (TCR) side of an interface. ``"all"`` (no
#: filter) is the default and reproduces the legacy behaviour byte-for-byte; ``"cdr"`` keeps
#: only the three CDRs; ``"cdr+fr"`` adds the FR1–FR3 framework regions (FR4 excluded).
TCR_REGIONS: dict[str, set[str] | None] = {
    "cdr": {"CDR1", "CDR2", "CDR3"},
    "cdr+fr": {"CDR1", "CDR2", "CDR3", "FR1", "FR2", "FR3"},
    "all": None,
}


@dataclass(slots=True)
class ContactMap:
    """Annotated endpoint views; interface selection retains binder→target only."""

    pdb_id: str
    contacts: pl.DataFrame
    peptide_length: int | None = None
    #: Annotated contacts the peptide makes with **itself** (:func:`peptide_internal_contacts`),
    #: with ``pos.from``/``pos.to`` added — populated only when built with
    #: ``peptide_internal=True``, and deliberately kept out of ``contacts`` so every interface
    #: selection and every score built on it is unchanged. ``None`` = not requested.
    peptide_internal: pl.DataFrame | None = None
    # Per-(interface, tcr_regions) result cache; the table is immutable and the recognition
    # path re-requests the same interface many times per structure.
    _iface_cache: dict = field(default_factory=dict, init=False, repr=False, compare=False)

    @classmethod
    def from_structure(
        cls,
        structure: Structure,
        cutoff: float = 5.0,
        count_atoms: bool = False,
        peptide_internal: bool = False,
        atom_pairs: bool = False,
        sidechain: bool = False,
    ) -> "ContactMap":
        """Build a contact map from an (annotated) structure.

        When ``count_atoms`` is set, the annotated table carries an ``n_atom_contacts``
        per-residue-pair heavy-atom count column (needed for atomic-weighted scoring).
        Default ``False`` keeps the contacts table byte-identical to the legacy output.

        When ``peptide_internal`` is set, the peptide's contacts with itself are collected
        into :attr:`peptide_internal` (at the 5 Å / 3-residue-separation defaults of
        :func:`tcren.peptide_internal_contacts` — call that directly to vary them). They are
        needed by the intra-peptide energy term (``intra_weight`` on
        :func:`tcren.score_peptides` and :func:`tcren.pipeline.run`) and are stored apart
        from ``contacts``, which is unaffected either way.

        When ``sidechain`` is set, ``contacts`` carries ``sc.from``, ``sc.to`` and ``n_sc_pairs``:
        which of the two residues put a side-chain heavy atom within the cutoff, and how many of
        the pair's atom pairs are side chain to side chain. A pair whose only atoms in range are
        the two backbones is not an interaction between those two residue identities.

        When ``atom_pairs`` is set, ``contacts`` holds every heavy-atom pair rather than each
        residue pair's closest one. Every interface selection works unchanged (it only filters
        and adds positions), so this is the map :mod:`tcren.contact_types` types from; energies
        must **not** be summed over it, since each residue pair then appears many times.
        """
        df = tidy_contacts(
            structure, cutoff=cutoff, count_atoms=count_atoms, atom_pairs=atom_pairs,
            sidechain=sidechain,
        ).with_columns(pl.lit(structure.pdb_id).alias("pdb.id"))
        peptide_length = next(
            (len(c.residues) for c in structure.chains if c.chain_type == PEPTIDE_TYPE),
            None,
        )
        internal = None
        if peptide_internal:
            # Position within the peptide, which is what a candidate sequence is indexed by.
            # replace_strict raises on a residue that is not in the peptide chain; by
            # construction there are none, so it costs nothing and pins the assumption.
            peptide = next((c for c in structure.chains if c.chain_type == PEPTIDE_TYPE), None)
            pos = {r.seq_index: i for i, r in enumerate(peptide.residues)} if peptide else {}
            internal = peptide_internal_contacts(
                structure, count_atoms=count_atoms
            ).with_columns(
                pl.col("residue.index.from").replace_strict(pos, return_dtype=pl.Int64).alias("pos.from"),
                pl.col("residue.index.to").replace_strict(pos, return_dtype=pl.Int64).alias("pos.to"),
            )
        return cls(pdb_id=structure.pdb_id, contacts=df, peptide_length=peptide_length,
                   peptide_internal=internal)

    def _warn_if_mhc_unannotated(self, which: str) -> None:
        """Warn on an MHC-side selection over a map whose MHC chains were never refined.

        ``classify_chains`` types an MHC chain ``"MHC"``; only ``annotate_mhc`` splits that into
        ``"MHCa"``/``"MHCb"``, which is what :data:`MHC_TYPES` matches. Without that second pass
        every MHC-side interface selects ZERO rows and the caller gets an empty frame rather than
        an error -- which is how ``tcren ddg --interface peptide_mhc`` returned 0.0 for every
        mutant and ``tcren contacts --interface peptide_mhc`` wrote a header and nothing else.
        A ``RuntimeWarning`` rather than an exception, matching :func:`tcren.footprint.cell_counts`,
        which has flagged the same condition since it was found there. Warn only when the evidence
        is unambiguous: unrefined ``"MHC"`` chains present and no refined one anywhere. The CLI
        commands that select an MHC interface now annotate up front, so this is the backstop and
        not the first line of defence.
        """
        types = set(self.contacts["chain.type.from"]) | set(self.contacts["chain.type.to"])
        if "MHC" in types and not (types & set(MHC_TYPES)):
            warnings.warn(
                f"{self.pdb_id}: MHC chains are not annotated (chain_type == 'MHC'); interface "
                f"{which!r} will select ZERO rows -- run tcren.mhc.annotate_mhc on the structure "
                "before building the contact map", RuntimeWarning, stacklevel=3)

    def _interface(self, from_types: tuple[str, ...], to_types: tuple[str, ...]) -> pl.DataFrame:
        sel = self.contacts.filter(_has_roles(from_types, to_types))
        # pos = residue.index - region.start (0-based position within a region).
        return sel.with_columns(
            (pl.col("residue.index.from") - pl.col("region.start.from")).alias("pos.from"),
            (pl.col("residue.index.to") - pl.col("region.start.to")).alias("pos.to"),
        )

    def interface(self, which: Interface, tcr_regions: str = "all") -> pl.DataFrame:
        """Return the contacts of one interface with within-region positions.

        Args:
            which: ``"tcr_peptide"``, ``"tcr_mhc"``, ``"peptide_mhc"`` or ``"tcr_tcr"``
                (the receptor's own two chains, within-chain pairs removed).
            tcr_regions: which TCR regions to keep on the ``from`` (TCR) side —
                ``"all"`` (default, no filter; legacy behaviour), ``"cdr"`` (CDR1–CDR3
                only), or ``"cdr+fr"`` (CDR1–CDR3 plus FR1–FR3). Has no effect on
                ``"peptide_mhc"`` (no TCR side). For ``"tcr_tcr"`` it filters the
                ``from`` side only, so an alpha-CDR1 to beta-FR3 contact survives
                ``"cdr"``: the partner chain keeps every region.

        Returns:
            Filtered contacts with added ``pos.from``/``pos.to`` columns.
        """
        if tcr_regions not in TCR_REGIONS:
            raise ValueError(f"unknown tcr_regions {tcr_regions!r}")
        key = (which, tcr_regions)
        cached = self._iface_cache.get(key)
        if cached is not None:
            return cached
        if which not in _INTERFACE_ROLES:
            raise ValueError(f"unknown interface {which!r}")
        if which not in ("tcr_peptide", "tcr_tcr"):
            self._warn_if_mhc_unannotated(which)
        sel = self._interface(*_INTERFACE_ROLES[which])
        if which in _SELF_PAIRED:
            sel = sel.filter(_cross_chain())
        if which == "peptide_mhc":
            self._iface_cache[key] = sel
            return sel

        keep = TCR_REGIONS[tcr_regions]
        if keep is not None:  # TCR is on the 'from' side for these interfaces
            sel = sel.filter(pl.col("region.type.from").is_in(list(keep)))
        self._iface_cache[key] = sel
        return sel

    def labeled_contacts(self) -> pl.DataFrame:
        """Label the biological interface of each existing view, in either direction.

        A self-paired interface carries its cross-chain restriction here too, so a
        residue pair within one receptor chain stays unlabelled rather than being called
        ``tcr_tcr``: the two sides of that interface are two polypeptides, not two
        regions of one.
        """
        return self.contacts.with_columns(pl.coalesce([
            pl.when((_has_roles(source, target) | _has_roles(target, source))
                    & (_cross_chain() if which in _SELF_PAIRED else pl.lit(True)))
            .then(pl.lit(which))
            for which, (source, target) in _INTERFACE_ROLES.items()
        ]).alias("interface"))

    def tcr_peptide(self) -> pl.DataFrame:
        """Convenience accessor for the TCR↔peptide interface."""
        return self.interface("tcr_peptide")

    def __repr__(self) -> str:
        return (f"ContactMap(pdb_id={self.pdb_id!r}, {self.contacts.height} contacts, "
                f"peptide_length={self.peptide_length})")

    def to_csv(self, path: str | Path) -> None:
        """Write the full annotated contact table to CSV."""
        self.contacts.write_csv(str(path))


# The ContactMap.tcr_peptide() columns the R benchmarks consume, in order.
_CONTACT_COLS = [
    "pdb.id", "chain.type.from", "region.type.from",
    "residue.index.from", "residue.index.to",
    "pos.from", "pos.to", "residue.aa.from", "residue.aa.to",
]


def contact_table(
    structure: Structure, cutoff: float = 5.0, count_atoms: bool = False,
    contact_types: bool = False, *, interface: str = "tcr_peptide",
) -> pl.DataFrame:
    """TCR↔peptide contact table for an annotated structure (the mir-replacement).

    ``interface="tcr_mhc"`` selects directed TCR→complete-MHC contacts, retaining
    physical chain IDs so class-II alpha/beta edges cannot collapse together.

    The structure must already be chain-typed (``classify_chains``) and MHC-annotated
    (``annotate_mhc``). Returns the columns the R benchmarks use:
    ``pdb.id, chain.type.from, region.type.from, residue.index.from, residue.index.to,
    pos.from, pos.to, residue.aa.from, residue.aa.to``.

    When ``count_atoms`` is set, an extra ``n_atom_contacts`` column (the heavy-atom-pair
    count per residue pair) is carried through for atomic-weighted scoring. Default
    ``False`` keeps the schema byte-identical to the legacy output.

    ``contact_types`` adds ``contact.type`` from :func:`tcren.contact_types.residue_pair_types`.
    Without it a cached contact table cannot be typed after the fact — ``atom.from``, ``atom.to``
    and ``dist`` are all dropped here — which is what blocked a type-aware potential derivation.
    """
    if interface not in {"tcr_peptide", "tcr_mhc", "peptide_mhc"}:
        raise ValueError("derivation interface must be tcr_peptide, tcr_mhc or peptide_mhc")
    tp = ContactMap.from_structure(
        structure, cutoff=cutoff, count_atoms=count_atoms
    ).interface(interface)
    cols = list(_CONTACT_COLS)
    if interface != "tcr_peptide":
        cols += ["chain.id.from", "chain.id.to", "chain.type.to", "region.type.to"]
    if count_atoms:
        cols.append("n_atom_contacts")
    out = tp.select(cols).unique()
    if contact_types:
        from .contact_types import residue_pair_types
        typed = residue_pair_types(structure, interface, cutoff=cutoff).select(
            "chain.id.from", "residue.index.from", "chain.id.to", "residue.index.to",
            "contact.type")
        keys = ["residue.index.from", "residue.index.to"]
        if interface != "tcr_peptide":
            keys += ["chain.id.from", "chain.id.to"]
        out = out.join(typed.select(keys + ["contact.type"]).unique(subset=keys),
                       on=keys, how="left")
    return out


# --- Graphon featurisation: CDR3xpeptide maps in normalised (x, y) coordinates -----------------
# These reduce a variable-size CDR3xpeptide Ca map to a fixed-shape descriptor so loops of different
# length live in one vector space. They are structure->geometry featurisation, NOT binder scores:
# the discriminative signal collapses to chance under epitope matching (see the algem monograph E13).

from dataclasses import dataclass as _dataclass  # noqa: E402


@_dataclass(slots=True)
class ModeCentroid:
    """Length-invariant binding-mode centroid in graphon coordinates (see :func:`binding_mode`)."""

    apex_x: float           #: contact-weighted mean loop position, pooled over both loops (~0.47)
    y_alpha: float          #: contact-weighted mean peptide position read by CDR3alpha (~0.41)
    y_beta: float           #: contact-weighted mean peptide position read by CDR3beta (~0.62)
    sigma_sum: float        #: ``y_alpha + y_beta`` — the sigma involution reads ~1.0
    footprint_width_alpha: float
    footprint_width_beta: float
    n_contacts_alpha: int
    n_contacts_beta: int


def _cdr3_ca(structure, ctype: str):
    """Resolved CDR3 Cα array for one TCR chain type (``"TRA"``/``"TRB"``), or ``None``."""
    import numpy as np
    for c in structure.chains:
        if getattr(c, "chain_type", None) != ctype:
            continue
        for reg in getattr(c, "regions", []) or []:
            if reg.region_type == "CDR3":
                pts = [r.ca for r in reg.residues if r.ca is not None]
                return np.asarray(pts, float) if len(pts) >= 3 else None
    return None


def _cdr3_peptide_dmaps(structure):
    """``{"cdr3a": (L_a x M) dist, "cdr3b": (L_b x M) dist}`` Cα maps against the peptide, via markup.

    Uses the region markup (``classify_chains``) for CDR3 spans — cleaner than substring matching —
    and :func:`tcren.docking.docking._chain_ca` for the peptide. Missing loops are omitted.
    """
    import numpy as np

    from .contacts.geometry import _chain_ca
    pep = _chain_ca(structure, (PEPTIDE_TYPE,))
    out: dict[str, np.ndarray] = {}
    if pep is None or len(pep) < 2:
        return out
    for loop, ctype in (("cdr3a", "TRA"), ("cdr3b", "TRB")):
        cas = _cdr3_ca(structure, ctype)
        if cas is not None:
            out[loop] = np.linalg.norm(cas[:, None, :] - pep[None, :, :], axis=2)
    return out


def _register(dmap, grid: int):
    """Resample an (L x M) map onto a (grid x grid) grid, ``"endpoint"`` graphon coordinates.

    Delegates to :func:`tcren.geometry.resample_graphon`; ``"endpoint"`` is what this has always
    done and what every published ``registered_map`` number was computed under.
    """
    from .geometry import resample_graphon
    return resample_graphon(dmap, grid, convention="endpoint")


def registered_map(structure, *, grid: int = 8, target: str = "peptide",
                   metric: str = "distance", cutoff: float = 5.0):
    """CDR3×``target`` Cα map resampled onto a fixed ``grid``×``grid`` graphon grid.

    Bilinearly resamples the variable-length CDR3α/β × peptide Cα distance map onto normalised
    coordinates ``(i/(L+1), j/(M+1))`` so loops of different length are directly comparable, averageable
    and linear-model-ready. **Featurisation, not a binder score** — the discriminative signal is
    epitope-identity provenance and collapses to chance under epitope matching (algem monograph E13).

    Args:
        structure: a chain-typed structure (``classify_chains`` run).
        grid: output grid size ``G`` per axis.
        target: ``"peptide"`` (only target currently supported).
        metric: ``"distance"`` (Cα distances) or ``"contact"`` (binary at ``cutoff`` Å).
        cutoff: contact threshold in Å when ``metric="contact"``.

    Returns:
        ``(2, G, G)`` stacking the α then β blocks when both loops resolve; ``(G, G)`` when only one
        does; ``None`` when neither loop or the peptide is available.
    """
    import numpy as np
    if target != "peptide":
        raise ValueError("registered_map currently supports target='peptide' only")
    if metric not in ("distance", "contact"):
        raise ValueError("metric must be 'distance' or 'contact'")
    dmaps = _cdr3_peptide_dmaps(structure)
    blocks = []
    for loop in ("cdr3a", "cdr3b"):
        if loop in dmaps:
            reg = _register(dmaps[loop], grid)                             # resample the continuous distance
            blocks.append((reg <= cutoff).astype(float) if metric == "contact" else reg)  # then threshold
    if not blocks:
        return None
    return blocks[0] if len(blocks) == 1 else np.stack(blocks)


def binding_mode(structure, *, contact: float = 8.0) -> ModeCentroid | None:
    """Length-invariant binding-mode centroid of the CDR3α/β × peptide contact map.

    Reduces each loop's contact map to graphon-coordinate centroids: ``apex_x = i/(L+1)`` (where on the
    loop the contacts sit, ~0.47 = the apex) and ``y = j/(M+1)`` (where on the peptide each loop reads).
    The σ involution shows up as ``y_alpha + y_beta ≈ 1`` (α reads the N-terminal half, β the
    C-terminal). The two loops are **never pooled** for ``y`` — the split is the point — but ``apex_x``
    is contact-weighted over both.

    **Characterises the mode, does not discriminate specificity** — the gross mode is universal across
    HLA-A*02:01 9-mers, so do not use it as a same-epitope classifier (algem monograph E19).

    Args:
        structure: a chain-typed structure.
        contact: Cα–Cα contact threshold in Å (the reference 8 Å Cα proxy). NOT comparable to the
            closest-heavy-atom 5 Å cutoff used by ``contacts``/``score``: at 5 Å between Cα atoms a
            genuine interface makes almost no contacts and this returns ``None``.

    Returns:
        A :class:`ModeCentroid`, or ``None`` if neither loop makes ``>= 3`` contacts with the peptide.
    """
    import numpy as np
    dmaps = _cdr3_peptide_dmaps(structure)
    stats: dict[str, tuple[float, float, float, int]] = {}
    for loop in ("cdr3a", "cdr3b"):
        if loop not in dmaps:
            continue
        d = dmaps[loop]
        L, M = d.shape
        C = (d <= contact).astype(float)
        n = int(C.sum())
        if n < 3:
            continue
        x = (np.arange(1, L + 1) / (L + 1))[:, None]
        y = (np.arange(1, M + 1) / (M + 1))[None, :]
        xc = float((C * x).sum() / n)
        yc = float((C * y).sum() / n)
        yvals = np.repeat(y.ravel(), C.sum(axis=0).astype(int))
        width = float(np.sqrt(((yvals - yc) ** 2).mean())) if len(yvals) else float("nan")
        stats[loop] = (xc, yc, width, n)
    if not stats:
        return None
    a, b = stats.get("cdr3a"), stats.get("cdr3b")
    n_a, n_b = (a[3] if a else 0), (b[3] if b else 0)
    apex_x = float(np.average([s[0] for s in (a, b) if s], weights=[n for n in (n_a, n_b) if n]))
    return ModeCentroid(
        apex_x=apex_x,
        y_alpha=a[1] if a else float("nan"), y_beta=b[1] if b else float("nan"),
        sigma_sum=(a[1] + b[1]) if (a and b) else float("nan"),
        footprint_width_alpha=a[2] if a else float("nan"),
        footprint_width_beta=b[2] if b else float("nan"),
        n_contacts_alpha=n_a, n_contacts_beta=n_b)
