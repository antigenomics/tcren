"""IMGT unique numbering for the V domain of a receptor chain in a structure.

A structure numbers its residues by author convention, which differs from one PDB entry to
the next: in the bundled contact set CDR1 residues land anywhere between 18 and 45. Nothing
measured per structure can be pooled across structures, or handed to a sequence-based
model, until those residues carry a numbering shared with germline sequence data. IMGT
unique numbering is that shared frame, and this module puts the structures into it.

The construction needs no aligner. IMGT's V-QUEST reference ships each V allele already
*gapped* into the unique numbering, so the index of a codon in the gapped reference **is**
its IMGT position: codon 27 is the first of CDR1 whatever the allele's real length, and the
dots are the positions that allele does not fill. Translating the gapped nucleotide
reference in frame therefore yields, per allele, a string in which position `i` is IMGT
position `i+1`.

The second half of the mapping is already done for us: ``arda`` has called each chain's V
allele and delimited its FR1/CDR1/FR2/CDR2/FR3 on the observed sequence. Walking a region's
gapped germline slice and consuming one observed residue per non-dot position assigns every
observed residue its IMGT position exactly, with no alignment and no scoring choice.

Only the V-REGION is numbered here. CDR3 and FR4 lie beyond IMGT position 104 (the conserved
second cysteine), are not germline-encoded across the junction, and are not in the gapped V
reference; a caller that needs them has to go through the junction, not through this module.
"""

from __future__ import annotations

import gzip
import hashlib

from pathlib import Path

#: IMGT unique numbering of the V domain: region -> (first position, last position).
#: FR3 ends at 104, the conserved second cysteine that opens the junction.
IMGT_REGIONS: dict[str, tuple[int, int]] = {
    "FR1": (1, 26),
    "CDR1": (27, 38),
    "FR2": (39, 55),
    "CDR2": (56, 65),
    "FR3": (66, 104),
}

#: The DE loop, IMGT 81-86 inside FR3. Not a region of its own in the AIRR vocabulary, but
#: it is loop structure between two strands and several receptor models score it apart.
CDR25 = (81, 86)

#: Where the V-QUEST reference keeps each supported organism.
ORGANISM_DIRECTORY = {"human": "Homo_sapiens", "mouse": "Mus_musculus"}

_BASES = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_CODONS = {
    a + b + c: _AA[i * 16 + j * 4 + k]
    for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)
}
_GAP_CODON = "..."

#: IMGT's invariant residues of the V domain, as (position, residue). They are what the
#: unique numbering is anchored on, and they are how a reference record's own frame is
#: checked rather than assumed.
ANCHORS = ((23, "C"), (41, "W"), (104, "C"))

#: How far either side of its nominal index an anchor is looked for.
_ANCHOR_WINDOW = range(-3, 6)


def translate_gapped(nucleotides: str) -> str:
    """Translate an IMGT-gapped V-REGION in frame, one character per IMGT position.

    A gap codon becomes ``"."`` and an ambiguous codon ``"X"``. A trailing partial codon is
    dropped: it is the start of the junction, which the V reference does not number.
    """
    sequence = nucleotides.upper()
    return "".join(
        "." if sequence[i:i + 3] == _GAP_CODON else _CODONS.get(sequence[i:i + 3], "X")
        for i in range(0, len(sequence) // 3 * 3, 3)
    )


def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    records: dict[str, str] = {}
    name, buffer = None, []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(buffer)
                name, buffer = line[1:].strip(), []
            else:
                buffer.append(line.strip())
    if name is not None:
        records[name] = "".join(buffer)
    return records


def reference_path(root: str | Path, organism: str, locus: str) -> Path:
    """Where the V-QUEST reference keeps one organism's V genes for one locus."""
    if organism not in ORGANISM_DIRECTORY:
        raise ValueError(f"no V-QUEST directory for organism {organism!r}")
    if not (len(locus) == 3 and locus.startswith("TR")):
        raise ValueError(f"expected a three-letter TR locus, got {locus!r}")
    return (Path(root) / ORGANISM_DIRECTORY[organism] / "TR" / f"{locus}V.fasta")


def gapped_v_alleles(root: str | Path, organism: str, locus: str) -> tuple[dict[str, str], str]:
    """Return ``{allele: IMGT-gapped amino acids}`` and the reference file's SHA-256.

    The digest is of the published reference as downloaded, which is what makes this an
    input fetch rather than a computed asset: nothing derived is ever written back beside
    it.
    """
    path = reference_path(root, organism, locus)
    if not path.exists():
        raise FileNotFoundError(f"V-QUEST reference not found: {path}")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    alleles = {}
    for header, sequence in _read_fasta(path).items():
        fields = header.split("|")
        if len(fields) < 5 or fields[4] != "V-REGION":
            continue
        alleles[fields[1]] = translate_gapped(sequence)
    if not alleles:
        raise ValueError(f"no V-REGION records in {path}")
    return alleles, digest


def _anchor_offset(gapped: str, position: int, residue: str) -> int | None:
    """Index shift that puts one invariant residue where IMGT puts it, or ``None``."""
    found = [k for k in _ANCHOR_WINDOW
             if 0 <= position - 1 + k < len(gapped) and gapped[position - 1 + k] == residue]
    return min(found, key=abs) if found else None


def anchor_offsets(gapped: str) -> tuple[int, int]:
    """``(front, back)``: the frame shift of a gapped record's two halves.

    A V-QUEST release does not always lay every locus out on the same frame. Measured on
    the bundled reference, every human TRAV/TRBV and mouse TRBV record sits exactly where
    the numbering says (shift zero on all three anchors), while **261 of 296 mouse TRAV
    records carry one extra leading position at Cys23 and Trp41 and two at Cys104** -- an
    un-dotted position inserted inside FR3. Reading the shift off the invariant residues,
    rather than trusting the record's own indexing, is what keeps the mouse atlas in the
    same frame as the human one. An anchor that cannot be found contributes nothing, and a
    record with no usable anchor keeps its own frame.
    """
    front = [_anchor_offset(gapped, position, residue) for position, residue in ANCHORS[:2]]
    back = _anchor_offset(gapped, *ANCHORS[2])
    present = [k for k in front if k is not None]
    # The two front anchors agree on all but 19 of the bundled records; where they differ,
    # Cys23 wins, being the one inside FR1 that CDR1's own boundary hangs off.
    return (present[0] if present else 0), (back if back is not None else 0)


#: Which half of the record a region is read from: FR3 ends at Cys104, everything earlier
#: sits between Cys23 and Trp41.
_REGION_ANCHOR = {"FR1": 0, "CDR1": 0, "FR2": 0, "CDR2": 0, "FR3": 1}


def region_slice(gapped: str, region: str, offsets: tuple[int, int] = (0, 0)) -> str:
    """The gapped germline characters occupying one region's IMGT span."""
    if region not in IMGT_REGIONS:
        raise ValueError(f"{region!r} is not a numbered V-domain region")
    first, last = IMGT_REGIONS[region]
    shift = offsets[_REGION_ANCHOR[region]]
    return gapped[first - 1 + shift:last + shift]


def region_positions(gapped: str, region: str, observed_length: int, *,
                     ragged_start: bool = False,
                     offsets: tuple[int, int] = (0, 0)) -> list[int | None] | None:
    """IMGT position of each observed residue of one region, or ``None`` if it does not fit.

    The returned list has one entry per observed residue; an entry is ``None`` where the
    residue falls outside the span IMGT numbers.

    The germline slice is walked left to right; every position the allele fills consumes one
    observed residue. A region whose observed length differs from the number of filled
    positions is refused rather than stretched: a receptor carrying an indel against its
    called allele has no one-to-one mapping here, and saying so is the point of the return
    value.

    ``ragged_start`` covers the two regions whose *C-terminal* end is the anchored one, where
    a length difference therefore has a known location rather than an unknown one. FR1 begins
    at the chain's own N-terminus, where crystallographic disorder routinely leaves the first
    residue or two unmodelled, and ends where CDR1 begins. FR3 ends at the conserved Cys104
    that opens the junction, and begins at a boundary the reference frame can shift (see
    :func:`anchor_offsets`). Both are therefore aligned at their last position and allowed to
    disagree at their first: a short region leaves the leading IMGT positions unused, and a
    long one leaves its leading residues unnumbered rather than numbering them wrongly. CDR1,
    FR2 and CDR2 are pinned at both ends and are offered nothing.
    """
    if observed_length < 0:
        raise ValueError("observed length must be nonnegative")
    first, _ = IMGT_REGIONS[region]
    filled = [first + offset
              for offset, residue in enumerate(region_slice(gapped, region, offsets))
              if residue != "."]
    if len(filled) == observed_length:
        return filled
    if not ragged_start or not observed_length or not filled:
        return None
    if observed_length < len(filled):
        return filled[len(filled) - observed_length:]
    # More observed residues than the span numbers: the surplus is at the unanchored end.
    return [None] * (observed_length - len(filled)) + filled


#: Regions whose observed residues are aligned to the end of their IMGT span rather than
#: the start, because that is the end IMGT anchors.
RAGGED_START = ("FR1", "FR3")

#: ``arda`` region keys, in N-to-C order, paired with the IMGT region they delimit.
ARDA_REGIONS = (("fwr1", "FR1"), ("cdr1", "CDR1"), ("fwr2", "FR2"),
                ("cdr2", "CDR2"), ("fwr3", "FR3"))


def map_record(record: dict, alleles: dict[str, str]) -> tuple[dict[int, int], str]:
    """Map one ``arda`` annotation record to IMGT positions by observed sequence index.

    Returns ``({0-based index into the annotated sequence: IMGT position}, status)``.
    ``status`` is ``"mapped"`` when every numbered region fit, ``"partial"`` when some did,
    ``"unfitted"`` when none did, ``"no_allele"`` when ``arda`` made no V call, and
    ``"unknown_allele"`` when the call is absent from the reference.
    """
    call = (record.get("v_call") or "").split(",")[0].strip()
    if not call:
        return {}, "no_allele"
    gapped = alleles.get(call) or alleles.get(f"{call}*01" if "*" not in call else call)
    if gapped is None:
        return {}, "unknown_allele"
    positions: dict[int, int] = {}
    fitted = refused = partial = 0
    for key, region in ARDA_REGIONS:
        start, end = record.get(f"{key}_start"), record.get(f"{key}_end")
        if not start or not end:
            continue
        # arda reports 1-based, end-inclusive coordinates into the annotated sequence.
        indices = range(int(start) - 1, int(end))
        imgt = region_positions(gapped, region, len(indices), offsets=anchor_offsets(gapped),
                                ragged_start=region in RAGGED_START)
        if imgt is None:
            refused += 1
            continue
        fitted += 1
        partial += any(position is None for position in imgt)
        positions.update((index, position) for index, position in zip(indices, imgt)
                         if position is not None)
    if not fitted:
        return {}, "unfitted"
    return positions, "mapped" if not (refused or partial) else "partial"


def chain_v_call(chain) -> str:
    """The V allele ``arda`` called for a chain, from its ``"v_call:j_call"`` label."""
    return (chain.allele_info or "").split(":")[0].split(",")[0].strip()


def map_chain(chain, alleles: dict[str, str]) -> tuple[dict[int, int], str]:
    """Map a structure chain's residues to IMGT positions by ``seq_index``.

    Works from the region markup ``arda`` already projected onto the structure, so the
    structure and the sequence annotation cannot drift apart. Returns
    ``({residue.seq_index: IMGT position}, status)`` with the statuses of :func:`map_record`.
    """
    call = chain_v_call(chain)
    if not call:
        return {}, "no_allele"
    gapped = alleles.get(call)
    if gapped is None:
        return {}, "unknown_allele"
    offsets = anchor_offsets(gapped)
    positions: dict[int, int] = {}
    fitted = refused = partial = 0
    for markup in chain.regions:
        if markup.region_type not in IMGT_REGIONS:
            continue
        residues = markup.residues
        imgt = region_positions(gapped, markup.region_type, len(residues), offsets=offsets,
                                ragged_start=markup.region_type in RAGGED_START)
        if imgt is None:
            refused += 1
            continue
        fitted += 1
        partial += any(position is None for position in imgt)
        positions.update((residue.seq_index, position)
                         for residue, position in zip(residues, imgt) if position is not None)
    if not fitted:
        return {}, "unfitted"
    return positions, "mapped" if not (refused or partial) else "partial"


def in_cdr25(position: int) -> bool:
    """Whether an IMGT position falls in the DE loop, IMGT 81-86."""
    return CDR25[0] <= position <= CDR25[1]
