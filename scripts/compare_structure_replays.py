"""Sequence-verified replay manifest self-check; scientific inputs stay local."""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'POLARS_MAX_THREADS'):
    os.environ[name] = '1'

import argparse
from pathlib import Path

from tcren.validation.replay import replay_manifest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    replay_manifest(args.manifest, args.output, legacy=True)


if __name__ == '__main__':
    main()
