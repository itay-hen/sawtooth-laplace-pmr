#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash check.sh
bash build_local.sh
if [ "${1:-}" = "run" ]; then
 python3 launch.py hen heat cycle bridge local
 python3 clocks.py
 python3 recheck.py
 python3 replicate.py
fi
./heat_test >validation.log
python3 validate_new.py >>validation.log
python3 report_new.py >production.txt
python3 uncertainty.py >uncertainty.txt
python3 repeat_analysis.py >repeat.txt
cat validation.log production.txt repeat.txt
