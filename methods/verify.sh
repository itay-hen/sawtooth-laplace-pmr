#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
(
 cd examples
 python3 integrated.py
 python3 powers.py
 g++ -std=c++17 -O3 graph.cpp -o graph
 ./graph 71351 10000 32 6000 0 < edge.in | awk '{s+=$3} END {if(NR!=32 || s/(2*NR)<.34 || s/(2*NR)>.41)exit 1; print "single edge seed",s/(2*NR)}'
 python3 check.py
)
(
 cd canonical
 bash check.sh
 ./word_test 1
 ./word_test 2
 python3 smoke.py
 python3 paired_check.py
 python3 groups.py
 python3 weights.py
 ./shuffles 1
 ./shuffles 2
 python3 controls.py
 python3 report.py
 python3 serial.py
 python3 figures.py
)
python3 figures.py
cp canonical/cost.pdf figures/cost.pdf
# Reproduce the survey, the root controls and the independent 32-cell repeat.
bash canonical/production.sh
(
 cd canonical
 bash trial_build.sh
 python3 trial_analysis.py > trial_results.txt
 python3 trial_clocks.py
 python3 analyze32.py > check32.txt
 python3 trial_figures.py
 python3 trial_table.py
 python3 regression.py
)
# Check the two explicit examples of the section on other lattices (needs mpmath).
(cd examples && python3 -I catalog_checks.py)
