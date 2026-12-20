#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
(
 cd metric
 python3 analyze.py
 python3 margins.py >margins.txt
 python3 asymmetric.py >asymmetric.txt
 python3 mark_test.py >mark_test.txt
 cat mark_test.txt asymmetric.txt
)
(
 cd phase
 python3 analysis.py
 python3 plot.py
)
cp phase/{scan,order,response}.pdf .
python3 figure.py
python3 check_report.py
python3 secondary_checks.py
