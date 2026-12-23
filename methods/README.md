# Laplace-space resummation of closed walks: code and data

This directory accompanies the paper *Sign-free quantum Monte Carlo by Laplace-space resummation of closed walks* by Amir Kalev and Itay Hen.

## Reproduction

Use Linux, Bash, g++ with C++17 and GNU headers, Python 3, NumPy, SciPy, SymPy, mpmath and Matplotlib. The recorded environment is in canonical/versions.txt. Run the following command in this directory:

    bash verify.sh

It runs the following, and regenerates the figures of the paper in figures/:
- the small examples;
- the word and Hamiltonian checks;
- the directed and cycle comparisons;
- the survey;
- the controlled analysis;
- the analysis of the separate 32-cell repeat.

It uses the supplied Monte Carlo blocks and serial calibrations and does not rerun the long chains. The verification log is verified.log. Reproduction rewrites derived files, so check SHA256SUMS in the repository root before starting.

Numerical details are in canonical/calibrated.csv and canonical/comparison.csv. The plots and tables in the paper use the common primary error rule. canonical/CONTROLLED.md describes the controlled experiment and the independent repeat. canonical/PRODUCTION.md describes the survey executables and the initial long comparisons. The optional python3 match.py in canonical compares selected trajectories and depends on the compiler, CPU and standard library.

## Implementation examples

- examples/integrated.py samples the two types of trace seam with Dirichlet intervals. The module uses a fixed seed, compares to a 5 by 5 Hermitian matrix, and prints the independent-draw error. See integrated.txt.
- examples/graph.cpp implements the graph worm. Input from standard input is vertex count, edge count and number of rest flags, followed by beta, epsilon, g, Omega and mu. Then give one undirected edge per row with zero-based endpoints and a positive rate. Supply one rest entry per row containing entry rate and resumption rate. The code assumes a connected graph, common coupling and on-site emitter energy, with mu below Omega. It receives the rates after the small matrix diagonalization in run.py. It does not read a physical Hamiltonian or calculate the free photon factor.
- examples/run.py specifies both the physical Hamiltonians and the rate construction. Side length 1 is a special label for one open edge. Other labels give square tori. The second label is the load a. The last is the replicate number. Each of the 80 raw files contains one row per bin. Columns are M, M squared, emitter occupation count, photon line count and head segments per worm, averaged over that bin. M excludes completely detached photons.
- examples/check.py supplies the free correction, checks both the projected heat kernel and determinant identity, and builds the original many-body dimer in number sectors. It prints ED comparisons and writes summary.csv containing density, emitter fraction, compressibility, lines per site, work and jackknife errors. See check.txt for the recorded run.
- examples/powers.py tests the separate spin filter of Appendix A. See powers.txt.
- examples/catalog_checks.py checks every explicit number in the section on other lattices at 50-digit precision with mpmath: the pi-flux ladder entries and the ring lengths at which negative entries first appear, the Creutz finite-ring results for eps_B < eps_A, and the sign change of the gauged sigma^x correlator. Modes with no weight on the emitter leg are removed exactly before long-time checks. It takes about 35 s, and verify.sh runs it last.

For a single C++ example:

    cd examples
    g++ -std=c++17 -O3 graph.cpp -o graph
    ./graph 71351 10000 32 6000 0 < edge.in > edge_output.dat
    awk '{s+=$3} END {print s/(2*NR)}' edge_output.dat

This gives an emitter fraction near 0.375 for one seed. The eight-seed mean and exact value are given in the paper. To repeat every graph chain, use a fresh directory containing graph.cpp, run.py and check.py, compile graph as above, then run python3 run.py and python3 check.py from there. The driver skips completed raw files. Seeds, warmup and bins are specified in run.py. The driver diagonalizes the photon energy matrix for the free correction. Take care with the threshold. A zero resumption rate describes a permanent stop.

## Canonical benchmark

The directed UPMR adaptation is in canonical/directed.hpp and upmr/. It is based on Itay Hen's general UPMR code at git commit 404536740f9080402473856bd0e02be3f3e193fb. See Directed_UPMR.md for a minimal example, software attribution and the scope of the changes. The adapted driver shares proposals and random streams with the baseline. Its density estimator uses repeated-node divided differences. The other four ring implementations and their production chains are retained. The archive contains all 60 UPMR runs and 162 new timing runs. The separate calibration-only Opitz control uses the same state windows and estimators. Each of the six programs was timed on a single core in randomized order. The upmr README describes the upstream package (https://github.com/itay-hen/upmr-qmc). Its optional regression suite is external to this snapshot. The checks include unequal Laplace arguments, exact sums over occupations, interleavings, thermal measurements and comparisons of the direct and contracted representations. See canonical/README.md for a full rerun. The reported ratios are estimates for those programs and timers. Finite precision, nonuniform convergence of rare events, and incomplete mixing can matter.

## Scope

The sign proofs describe exact representations. There is no claim of bounded mixing time, generic polynomial variance or a sign cure for general fermion Hamiltonians. The integrated Monte Carlo example is an intentionally small construction. The graph tests assess implementation and do not determine a thermodynamic phase diagram.

## Code provenance

The general UPMR sampler is based on itay-hen/upmr-qmc at 404536740f9080402473856bd0e02be3f3e193fb. This repository contains the adapted source in upmr and canonical; no other repository is needed. The current verification log includes the survey and controlled analyses. The additional validation, replay, sanitizer and production logs are under canonical.

## Checks

The timing controls are sensitive to compiler, host and load. Timing ranges describe observed runs. Short sanitizer runs disable leak detection. See canonical/PRODUCTION.md for details.

## Autocorrelation runs

The directory `autocorrelation` holds the block data and analysis for the section on autocorrelation times and cost scaling. See its `README.md`.
