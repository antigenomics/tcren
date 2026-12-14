"""Recompute population moments of raw interface scores on the full dated roster."""
import csv
import hashlib
import json
import sys
from pathlib import Path

from tcren.annotation.batch import iter_annotated_set
from tcren.mhc import annotate_mhc_batch
from tcren.pipeline import _INTERFACE_POTENTIAL, _resolve_potentials, run
import numpy as np

root = Path(sys.argv[1])
metadata = (root / "metadata.tsv").read_bytes()
assert hashlib.sha256(metadata).hexdigest() == "d8880ababe4a3999e271ea10905aa243b552b4de47b29a7db64d7c0bdd386dc2"
rows = list(csv.DictReader(metadata.decode().splitlines(), delimiter="\t"))
for row in rows:
    assert hashlib.sha256((root / row["structure_path"]).read_bytes()).hexdigest() == row["sha256"]
models = list(iter_annotated_set(root, on_error="raise", threads=0))
assert len(models) == 427 and {s.pdb_id for s in models} == {r["pdb_id"] for r in rows}
annotate_mhc_batch(models, threads=0)
scores = [run(s, typed=True, superimpose=False).scores for s in models]
phi = {}
potentials = _resolve_potentials(None)
for key in _INTERFACE_POTENTIAL:
    pot = potentials[key]
    values = np.asarray([s[key] for s in scores])
    assert np.isfinite(values).all() and values.std() > 0
    phi[f"{key}|{pot.name}"] = dict(mean=float(values.mean()), sd=float(values.std()), n=len(scores))
print(json.dumps(phi, indent=2))
