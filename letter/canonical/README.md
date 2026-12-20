# Whole-cycle study

## Reproduction

Run from the directory containing this README on Linux with GNU g++ (C++17), Python 3, NumPy, SciPy and Matplotlib. The C++ program uses GNU headers and extended-precision long double for the coefficient table. The data files are block means, not individual histories. To regenerate reports without rerunning QMC, run

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python3 audit.py > audit.txt
    python3 obstruction.py > obstruction.txt
    python3 precision.py > precision.txt
    python3 stats.py > results.txt
    python3 stressstats.py > stress.txt
    python3 coldstats.py > cold.txt
    python3 consistency.py > consistency.txt
    python3 figures.py

The reference files and script versions used are in versions.txt. Matrix checks may differ at roundoff level. The independent ED run uses dense matrices of dimension up to 1059. The seed and standard-library distribution routines determine the chains. Other implementations of the C++ distributions need not generate identical streams.

For fresh simulations work in a separate extraction and rename data to original_data before running

    g++ -O3 -std=c++17 gas.cpp -o gas
    python3 run.py
    python3 stress.py
    python3 cold.py

Then regenerate the reports above. The drivers skip files that exist and run up to eight subprocesses at once. A single example with 80 retained blocks of 50000 attempted moves and 10 discarded blocks is

    ./gas 6 3 4 .6 .45 1347 80 50000 .54

The positional inputs are L, N, beta, epsilon, g, seed, retained blocks, attempts per block, and the success probability for the geometric winding law. Fixed parameters are t=1, v=sqrt(2), omega=3. The tested settings are listed in the scripts. The numerical truncations are analyzed in Sec. X of the SI. Critical expressions in gas.cpp use the common energy shift described in Sec. IX.

## Data dictionary

Each row contains 15 space-separated fields, in this order.

1. L
2. N
3. beta
4. emitter energy before the common shift
5. coupling
6. seed
7. geometric success parameter
8. zero-based block number
9. mean photon line count m
10. mean emitter excitation density including untouched emitters
11. mean number of intersite lines
12. fraction of empty cycle sets
13. accepted move fraction
14. mean m squared
15. mean cycle count

The 172 chains comprise 1,958,400,000 retained proposal attempts across all runs. They are correlated observations. Zero observed empty fraction and zero empirical standard error are not evidence that its true probability vanishes.

- size00–size17 in run.py give the principal benchmark, size, and cooling sweeps. The index is the position in the cases list.
- int4 and int8 are independent quadratures at L=N=128, beta=2. The next index labels the increasing Legendre node.
- test0–test8 in stress.py include repeat runs at larger sizes and three additional ED tests. test5 supplies the L=1024 result in the Letter. test2–test4 and test5 use longer blocks than the initial size sweep.
- cold0 and cold1 are eight-chain runs at L=N=64 and beta=8,10. These supply the coldest two points in the original size scan, replacing the preliminary test0 and test1 estimates.
- The last index always identifies a chain. stats.py and coldstats.py implement the reported error estimates. The extra run-level diagnostics are in consistency.txt.
