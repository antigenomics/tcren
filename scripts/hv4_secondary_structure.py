# 2026-12-03  Stage 2: DSSP secondary structure per IMGT position, over the TCR V domains
# of the contact atlas's structure set. Answers whether IMGT 81-86 ("CDR2.5", HV4) is a
# loop by the Kabsch-Sander definition, and how it compares with the real CDR loops.
import sys
from collections import defaultdict

import numpy as np
import polars as pl
import pydssp

CODE = {0: "loop", 1: "helix", 2: "strand"}
# IMGT V-DOMAIN regions. 81-86 is the window TCRdist calls CDR2.5; IMGT itself places it
# inside FR3, and the immunology literature calls it HV4 -- a hypervariable region, not a CDR.
REGIONS = {"FR1": range(1, 27), "CDR1": range(27, 39), "FR2": range(39, 56),
           "CDR2": range(56, 66), "FR3": range(66, 105)}
WINDOW = range(81, 87)

data = np.load(sys.argv[1], allow_pickle=True)
coords, positions, lengths, meta = (data["coords"], data["positions"],
                                    data["lengths"], data["meta"])

rows = []
offset = 0
for (pdb, species, locus, klass), length in zip(meta, lengths):
    xyz = coords[offset:offset + length]
    pos = positions[offset:offset + length]
    offset += length
    states = pydssp.assign(xyz, out_type="index")
    for p, s in zip(pos, states):
        if p > 0:
            rows.append((pdb, species, locus, klass, int(p), CODE[int(s)]))

frame = pl.DataFrame(rows, schema=["pdb", "species", "locus", "mhc_class",
                                   "imgt_position", "dssp"], orient="row")
frame.write_csv("/tmp/ss_per_residue.tsv", separator="\t")


def region_of(p):
    for name, span in REGIONS.items():
        if p in span:
            return name
    return "beyond"


frame = frame.with_columns(
    pl.col("imgt_position").map_elements(region_of, return_dtype=pl.String).alias("region"),
    pl.col("imgt_position").is_in(list(WINDOW)).alias("in_window"))

print(f"{frame.height:,} residue assignments, {frame['pdb'].n_unique()} structures, "
      f"{len(lengths)} V domains\n")

print("=== loop fraction by IMGT region (Kabsch-Sander via pydssp) ===")
summary = (frame.group_by("region")
           .agg(pl.len().alias("residues"),
                (pl.col("dssp") == "loop").mean().alias("loop"),
                (pl.col("dssp") == "strand").mean().alias("strand"),
                (pl.col("dssp") == "helix").mean().alias("helix"))
           .sort("loop", descending=True))
print(summary)

print("\n=== the CDR2.5 / HV4 window, 81-86, against the real loops ===")
groups = {
    "CDR1 (27-38)": frame.filter(pl.col("region") == "CDR1"),
    "CDR2 (56-65)": frame.filter(pl.col("region") == "CDR2"),
    "81-86 (HV4)": frame.filter(pl.col("in_window")),
    "FR3 excl. 81-86": frame.filter((pl.col("region") == "FR3") & ~pl.col("in_window")),
    "all framework": frame.filter(pl.col("region").str.starts_with("FR") & ~pl.col("in_window")),
}
print(f"{'group':20s} {'residues':>9s} {'loop':>8s} {'strand':>8s} {'helix':>8s}")
for name, g in groups.items():
    print(f"{name:20s} {g.height:9,d} "
          f"{(g['dssp'] == 'loop').mean():8.3f} {(g['dssp'] == 'strand').mean():8.3f} "
          f"{(g['dssp'] == 'helix').mean():8.3f}")

print("\n=== per position across 79-88 ===")
per = (frame.filter(pl.col("imgt_position").is_in(list(range(79, 89))))
       .group_by("imgt_position")
       .agg(pl.len().alias("n"), (pl.col("dssp") == "loop").mean().alias("loop"),
            (pl.col("dssp") == "strand").mean().alias("strand"))
       .sort("imgt_position"))
print(per)
