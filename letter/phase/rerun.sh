#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p rerun/data
cp *.py *.cpp rerun/
cd rerun
for code in worm worm2 mode; do
    g++ -std=c++17 -O3 "$code.cpp" -o "$code"
done
for driver in jobs launch cold add more bkt checks saturation deeper repeat mode; do
    python3 "$driver.py"
done
python3 analysis.py
python3 audit.py
python3 plot.py
