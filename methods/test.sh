#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/canonical"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash check.sh
./word_test 1
./word_test 2
python3 smoke.py
