#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
Rscript tests/smoke.R
python -m unittest discover -s tests -p 'test_*.py' -v
python scripts/qc.py --matrix test-output/input/counts.tsv --out test-output/python-qc
python -m pip freeze > test-output/python-freeze.txt
python scripts/manifest.py test-output
