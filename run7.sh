#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$(mktemp -d)"
Rscript --vanilla fetch.R
python3 empirical.py
python3 curvature.py
python3 recovery.py
python3 joint.py
python3 prospective.py
Rscript --vanilla verify7.R
python3 audit7.py
python3 plot7.py
