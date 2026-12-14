"""A real file-based call must work after an immutable caller pool initializes."""
import os
from pathlib import Path
import subprocess
import sys


def test_file_inspection_preserves_preinitialized_polars_pool(tmp_path):
    fixture=Path(__file__).parents[1]/'assets/pdb/1ao7.pdb'
    manifest=tmp_path/'manifest.tsv'
    manifest.write_text('complex.id\tstructure\tgenerator\npublic_fixture\t'+str(fixture)+'\tnative\n')
    code='''
import polars as pl
assert pl.thread_pool_size()==2
from tcren.clashes import DEFAULT_CLASH_TOLERANCE_A, DEFAULT_SEVERE_OVERLAP_A
from tcren.prediction import inspect_models_command
from tcren.provenance import read
from tcren.validation.prediction_comparison import contact_cutoff_from_provenance
from pathlib import Path
import sys
inspect_models_command(Path(sys.argv[1]),Path(sys.argv[2]),threads=1)
assert pl.thread_pool_size()==2
rows=pl.read_csv(Path(sys.argv[2])/'models.tsv',separator='\\t')
assert rows['complex.id'].to_list()==['public_fixture']
assert rows['descriptor_status'].to_list()==['available']
assert rows['n_severe'][0] >= 0
assert rows['max_overlap'][0] >= 0
model_meta = read(Path(sys.argv[2])/'models.tsv')
assert model_meta['clash_tolerance_A'] == DEFAULT_CLASH_TOLERANCE_A
assert model_meta['clash_severe_overlap_A'] == DEFAULT_SEVERE_OVERLAP_A
contacts = Path(sys.argv[2])/'contacts.tsv'
assert contacts.stat().st_size>100
assert contact_cutoff_from_provenance(read(contacts)) == 5.0
'''
    subprocess.run([sys.executable,'-c',code,str(manifest),str(tmp_path/'inspection')],
                   env=dict(os.environ,POLARS_MAX_THREADS='2'),check=True,timeout=180)
