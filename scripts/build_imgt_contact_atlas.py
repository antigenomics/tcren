#!/usr/bin/env python
"""Build the IMGT-positioned TCR contact atlas from the native structure set.

2026-12-03. Written for `vdjmatch`, which scores the receptor's germline-encoded loops by
summing a substitution cost over every aligned column at unit weight and then applying three
hand-set per-region corrections. Those corrections are in the deployed score, are not in the
paper, and disagree between its two code paths. This script replaces them with a measurement:
how often each IMGT position of the V domain actually touches the peptide, the MHC, or the
receptor's own opposite chain.

Everything is recomputed from the structures on every run. The only thing read rather than
derived is IMGT's published V-QUEST reference, whose digest is recorded.

Output, beside each other in one directory:

* ``imgt-contact-positions.tsv`` -- species x locus x mhc_class x IMGT position x partner,
  with the contact count, the number of distinct structures, and the number of structures in
  that stratum that could have contributed.
* ``imgt-contact-pairs.tsv`` -- the measured TRA-TRB contacting *position pairs*.
* ``imgt-contact-coverage.tsv`` -- per species/locus, how many chains mapped and how many did
  not, by status. A weight is only as trustworthy as this table.
* ``provenance.json`` -- inputs, digests, versions, counts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys

from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

# tcren sets the native thread budget at import and refuses to run behind an already
# initialized multi-threaded Polars pool, so it is imported before polars, not after.
from tcren.annotation.batch import iter_typed
from tcren.contactmap import ContactMap
from tcren.imgtmap import IMGT_REGIONS, gapped_v_alleles, map_chain
from tcren.mhc import annotate_mhc_batch

import polars as pl

#: Which interface each partner label is measured from.
PARTNERS = {"peptide": "tcr_peptide", "mhc": "tcr_mhc", "opposite_chain": "tcr_tcr"}

#: Receptor loci the gapped V reference numbers. Others (IG, TRG/TRD) are counted in the
#: coverage table and excluded from the atlas rather than silently numbered by a TRA/TRB frame.
LOCI = ("TRA", "TRB")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--structures", required=True, type=Path,
                   help="manifest listing one structure path per line")
    p.add_argument("--organism", default="human", choices=("human", "mouse"))
    p.add_argument("--reference", type=Path,
                   default=Path("data/imgt/reference/IMGT_V-QUEST_reference_directory"),
                   help="IMGT V-QUEST reference directory")
    p.add_argument("--cutoff", type=float, default=5.0,
                   help="heavy-atom contact cutoff in angstrom (default 5.0, the shipped set)")
    p.add_argument("--threads", type=int, default=0, help="0 = every allocated core")
    p.add_argument("--out", required=True, type=Path, help="output directory")
    return p.parse_args(argv)


#: ``Structure.complex_species`` as ``classify_chains`` sets it, to the organism key the
#: V-QUEST reference is laid out under. Allele *names* collide across species -- TRAV1-1*01
#: exists in both -- so the chain's own species is what resolves a call, never the flag the
#: run was started with.
SPECIES_KEY = {"Human": "human", "Mouse": "mouse"}


def load_alleles(reference: Path):
    """Every supported organism's gapped V alleles, keyed by species then allele."""
    alleles, digests = {}, {}
    for organism in SPECIES_KEY.values():
        table = {}
        for locus in LOCI:
            genes, digest = gapped_v_alleles(reference, organism, locus)
            table.update(genes)
            digests[f"{organism}/{locus}"] = digest
        alleles[organism] = table
    return alleles, digests


def mhc_class(structure) -> str:
    """``MHCI``/``MHCII`` from the annotated MHC chains, or ``unknown``."""
    classes = {c.chain_supertype for c in structure.chains
               if c.chain_type in ("MHCa", "MHCb") and c.chain_supertype}
    return classes.pop() if len(classes) == 1 else "unknown"


def collect(structures, alleles, cutoff):
    """Accumulate per-position and per-pair contacts over the whole structure set.

    One pass per structure; counts only are retained, so the memory cost does not grow with
    the set. Returns ``(positions, pairs, coverage, eligible)``.
    """
    positions = defaultdict(lambda: [0, set()])
    pairs = defaultdict(lambda: [0, set()])
    coverage = Counter()
    eligible = defaultdict(set)

    for structure in structures:
        klass = mhc_class(structure)
        species = SPECIES_KEY.get(structure.complex_species)
        if species is None:
            coverage[("-", "-", "unsupported_species")] += 1
            continue
        table = alleles[species]
        imgt, locus_of = {}, {}
        for chain in structure.chains:
            if chain.chain_type not in LOCI:
                if chain.chain_type and chain.chain_supertype in ("TRAB", "IG"):
                    coverage[(species, chain.chain_type, "unnumbered_locus")] += 1
                continue
            mapped, status = map_chain(chain, table)
            coverage[(species, chain.chain_type, status)] += 1
            if mapped:
                imgt[chain.chain_id] = mapped
                locus_of[chain.chain_id] = chain.chain_type
                for partner in PARTNERS:
                    eligible[(species, chain.chain_type, klass, partner)].add(structure.pdb_id)
        if not imgt:
            continue
        contacts = ContactMap.from_structure(structure, cutoff=cutoff)
        for partner, interface in PARTNERS.items():
            table = contacts.interface(interface, tcr_regions="all")
            if not table.height:
                continue
            columns = ["chain.id.from", "residue.index.from", "chain.id.to", "residue.index.to"]
            for from_chain, from_index, to_chain, to_index in table.select(columns).iter_rows():
                source = imgt.get(from_chain)
                if source is None:
                    continue
                position = source.get(from_index)
                if position is None:
                    continue
                key = (species, locus_of[from_chain], klass, position, partner)
                positions[key][0] += 1
                positions[key][1].add(structure.pdb_id)
                if partner != "opposite_chain":
                    continue
                target = imgt.get(to_chain)
                opposite = target.get(to_index) if target else None
                if opposite is None:
                    continue
                pair = (species, locus_of[from_chain], locus_of[to_chain], klass,
                        position, opposite)
                pairs[pair][0] += 1
                pairs[pair][1].add(structure.pdb_id)
    return positions, pairs, coverage, eligible


def region_of(position: int) -> str:
    for region, (first, last) in IMGT_REGIONS.items():
        if first <= position <= last:
            return region
    return "beyond_v"


def position_table(positions, eligible):
    rows = [{
        "species": species, "locus": locus, "mhc_class": klass,
        "imgt_position": position, "imgt_region": region_of(position),
        "partner": partner, "contacts": count, "structures": len(pdbs),
        "structures_eligible": len(eligible[(species, locus, klass, partner)]),
    } for (species, locus, klass, position, partner), (count, pdbs) in sorted(positions.items())]
    return pl.DataFrame(rows, schema_overrides={"imgt_position": pl.Int64})


def pair_table(pairs):
    rows = [{
        "species": species, "locus_from": a, "locus_to": b, "mhc_class": klass,
        "imgt_position_from": p, "imgt_position_to": q,
        "imgt_region_from": region_of(p), "imgt_region_to": region_of(q),
        "contacts": count, "structures": len(pdbs),
    } for (species, a, b, klass, p, q), (count, pdbs) in sorted(pairs.items())]
    return pl.DataFrame(rows)


def coverage_table(coverage):
    rows = [{"species": species, "locus": locus, "status": status, "chains": n}
            for (species, locus, status), n in sorted(coverage.items())]
    return pl.DataFrame(rows)


def digest_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main(argv=None):
    args = parse_args(argv)
    paths = [line.strip() for line in args.structures.read_text().splitlines() if line.strip()]
    if not paths:
        raise SystemExit(f"no structures listed in {args.structures}")
    alleles, digests = load_alleles(args.reference)

    structures = list(iter_typed(paths, args.organism, threads=args.threads))
    annotate_mhc_batch(structures, threads=args.threads)
    positions, pairs, coverage, eligible = collect(structures, alleles, args.cutoff)

    args.out.mkdir(parents=True, exist_ok=True)
    tables = {
        "imgt-contact-positions.tsv": position_table(positions, eligible),
        "imgt-contact-pairs.tsv": pair_table(pairs),
        "imgt-contact-coverage.tsv": coverage_table(coverage),
    }
    for name, table in tables.items():
        table.write_csv(args.out / name, separator="\t")

    import tcren
    provenance = {
        "built": date.today().isoformat(),
        "builder": "scripts/build_imgt_contact_atlas.py",
        "command": [sys.executable, *sys.argv],
        "organism_requested": args.organism,
        "organism_resolved": "per structure, from classify_chains species autodetection",
        "contact_cutoff_angstrom": args.cutoff,
        "structures_listed": len(paths),
        "structures_parsed": len(structures),
        "structure_manifest": str(args.structures),
        "structure_manifest_sha256": digest_of(args.structures),
        "imgt_reference": str(args.reference),
        "imgt_reference_sha256": digests,
        "imgt_v_alleles": {k: len(v) for k, v in alleles.items()},
        "numbering": "IMGT unique numbering, V-REGION positions 1-104",
        "regions": {k: list(v) for k, v in IMGT_REGIONS.items()},
        "partners": PARTNERS,
        "provenance": {
            "contacts": "measured (heavy-atom distance in the deposited structures)",
            "imgt_position": "derived (gapped V-QUEST reference, codon index = IMGT position)",
            "v_call": "derived (arda annotation of the chain's observed sequence)",
            "mhc_class": "derived (tcren MHC chain annotation)",
        },
        "versions": {"tcren": getattr(tcren, "__version__", "unknown"),
                     "polars": pl.__version__, "python": platform.python_version()},
        "rows": {name: table.height for name, table in tables.items()},
    }
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for name, table in tables.items():
        print(f"wrote {args.out / name} ({table.height} rows)")


if __name__ == "__main__":
    main()
