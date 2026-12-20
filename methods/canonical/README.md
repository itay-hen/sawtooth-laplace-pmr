# Laplace-space PMR resummation and the directed sawtooth benchmark

The companion manuscript is Sign-free quantum Monte Carlo by Laplace-space resummation of closed walks. Sections VII through IX describe the canonical algorithms, controls and comparison. The archived cost.pdf can be regenerated with figures.py from calibrated.csv.

## Data and implementation

The benchmark uses a Linux CPU and C++17, GNU headers, double precision in the PMR code, and extended precision for the cycle coefficient table. Python scripts require Python 3, numpy, scipy, sympy and matplotlib. See versions.txt. RNG implementations can vary across compilers and library versions. Assertions should stay enabled.

Compile with

    bash check.sh

The build creates the following programs.

- hen runs the adapted general UPMR engine on the directed operator. Use epsilon and alpha in multiples of 0.2 and the same argument order as pmr.
- opitz provides the control without incremental divided-difference proposals.
- word_test tests the directed weights and density derivatives for the two load values and odd orders on a three-cell ring.

- pmr samples individual rooted PMR words in the directed Hamiltonian.
- trace evaluates the same directed PMR word after the exact sum over initial occupations.
- factor also sums relative time orderings across disconnected hopping components, with a uniform auxiliary shuffle.
- cycle implements the existing balanced atom-photon cycle sampler at the flat band. The gas.cpp file is the earlier benchmark source. cycle_instrument.py changes the accumulated statistics and timers to produce cycle.cpp. The comparison runs used the latter.
- weights and shuffles are small-sector verification programs.

The PMR variants share pmr.cpp. trace.hpp and factor.hpp are compiled in under SUMMED and FACTOR. The analytic results are for exact arithmetic. The code is tested for the parameter and size range in the note and does not implement arbitrary precision. The original pmr control recomputes divided differences. The new hen driver uses incremental updates. The cycle sampler inherits its finite numerical tails, including an approximation after 109 stopped-walk ticks, and should not be used as a proof of exact support.

An example of each command follows. Arguments in order are L, N, beta, emitter energy, coupling g, seed, retained blocks, attempts per block, and either alpha=v^2/t for PMR or geometric winding parameter p for the cycle sampler. Use 0<alpha<=2, L>=3, N>=1 and at least 16 attempts per block. Use block sizes divisible by 16. The energy units are t=1 and omega=3. Each run discards ten warmup blocks.

    ./pmr    6 3 4 .6 .45 5342 80 120000 2
    ./trace  6 3 4 .6 .45 5342 80 60000 2
    ./factor 6 3 4 .6 .45 5342 80 60000 2
    ./cycle  6 3 4 .6 .45 5342 80 60000 .65

## Reproduce tests

Run in a separate extraction if preserving the exact files is important.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python3 groups.py
    python3 weights.py
    ./shuffles 1
    ./shuffles 2
    python3 controls.py
    python3 run_hen.py
    python3 match.py

groups.py uses SymPy rationals for fixed-label resolvent traces. weights.py compares to scipy.linalg.expm_frechet, with an internal brute-force root sum in weights.cpp. shuffles.cpp enumerates interleavings and checks its additional pole expansion. audit.py constructs physical and directed Hamiltonians directly. controls.py reads the PMR control chains, starts any missing ones and compares to ED. match.py reruns one production chain per program and checks the results except timing columns, assuming the same compiler/RNG environment.

## Reproduce plots and benchmark

    python3 report.py
    python3 serial.py
    python3 paired_check.py
    python3 figures.py

comparison.csv gives actual production times with parallel chains. The principal ratios are in calibrated.csv and paired.txt. They use separate serial timers for comparability across implementations. The estimator is retained attempt count times median seconds per step times squared estimated error. The alt_ratio columns use elementary block errors only. Error bars and ratios are estimates. The normalized baseline is the cycle sampler.

To run all chains and timings again, move data and paired to backup locations in a separate extraction. Then run the following, followed by the four commands above.

    python3 run.py
    python3 run_trace.py
    python3 run_factor.py
    python3 run_hen.py
    python3 controls.py

The production launchers use up to seven processes. They skip completed output files. serial.py launches one process at a time only for missing timings. It randomly interleaves method, case and replicate choices.

## File conventions

Labels a to i index cases in run.py, j is the control below the flat band. Each data/ file stem includes a label, method and seed. The .json file records the executable and all arguments plus elapsed process time. The .log file records the PMR timer and move counts for proposals reaching the scoring step, and is empty for cycles. Each .txt file contains block means for ten columns.

1. Block index
2. Photon pair count m
3. Squared pair count
4. Emitter density
5. Squared estimator of emitter density
6. Emitter density at the time seam for PMR, count of lines between distinct sites for cycles
7. Indicator m=0
8. PMR transfer order or cycle count
9. Accepted moves per attempt
10. Block seconds

The PMR order includes photon-only hops. The pair count m includes absorptions only, matching the number of Wick lines in the cycle implementation. Columns 6 and 8 are diagnostic and have different meanings for the cycle sampler. Column 7 can be too rare to estimate. The density derivative is sampled every sixteenth step for PMR. In paired/ each file's first line is seconds per attempted step, followed by the individual calibration blocks.
