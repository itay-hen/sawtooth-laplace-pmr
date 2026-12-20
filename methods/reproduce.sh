#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/canonical"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
bash check.sh
./word_test 1
./word_test 2
python3 smoke.py
python3 run.py
python3 run_trace.py
python3 run_factor.py
python3 controls.py
python3 run_hen.py
python3 serial.py > paired.txt
python3 report.py > new_estimates.txt
python3 paired_check.py > check_engine.txt
python3 figures.py
