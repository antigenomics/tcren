# 2026-12-03  Stage 1: backbone coordinates and IMGT positions for every TCR V domain in
# the contact atlas's structure set, for a secondary-structure assignment in stage 2.
# Runs in tcren's venv (owns the structures); writes an npz the pydssp venv then reads.
import sys
from pathlib import Path

import numpy as np

from tcren.annotation.batch import iter_typed
from tcren.imgtmap import gapped_v_alleles, map_chain

MANIFEST, OUT = Path(sys.argv[1]), Path(sys.argv[2])
SPECIES_KEY = {"Human": "human", "Mouse": "mouse"}
BACKBONE = ("N", "CA", "C", "O")

paths = [line.strip() for line in MANIFEST.read_text().splitlines() if line.strip()]
REFERENCE = Path("data/imgt/reference/IMGT_V-QUEST_reference_directory")
alleles = {}
for organism in ("human", "mouse"):
    table = {}
    for locus in ("TRA", "TRB"):
        genes, _ = gapped_v_alleles(REFERENCE, organism, locus)
        table.update(genes)
    alleles[organism] = table

blocks, meta = [], []
for structure in iter_typed(paths, organism="human", threads=0, on_error="ignore"):
    species = SPECIES_KEY.get(structure.complex_species)
    if species is None:
        continue
    klass = ("MHCII" if any(getattr(c, "mhc_class", None) == "MHCII"
                            for c in structure.chains) else "MHCI")
    for chain in structure.chains:
        if chain.chain_type not in ("TRA", "TRB"):
            continue
        mapped, status = map_chain(chain, alleles[species])
        if not mapped:
            continue
        coords, positions = [], []
        for residue in chain.residues:
            atoms = {a.name: a.coord for a in residue.atoms}
            if not all(name in atoms for name in BACKBONE):
                continue          # DSSP needs a complete backbone; a gap breaks the chain
            coords.append([atoms[name] for name in BACKBONE])
            positions.append(mapped.get(residue.seq_index, -1))
        if len(coords) < 10:
            continue
        blocks.append((np.asarray(coords, dtype=np.float32),
                       np.asarray(positions, dtype=np.int32)))
        meta.append((structure.pdb_id, species, chain.chain_type, klass))

np.savez_compressed(
    OUT,
    coords=np.concatenate([b[0] for b in blocks]),
    positions=np.concatenate([b[1] for b in blocks]),
    lengths=np.array([len(b[1]) for b in blocks], dtype=np.int32),
    meta=np.array(meta, dtype=object), allow_pickle=True)
print(f"{len(blocks)} V domains from {len(set(m[0] for m in meta))} structures")
