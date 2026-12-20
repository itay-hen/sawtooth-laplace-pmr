# Directed UPMR on the sawtooth ring

This repository adapts [Itay Hen's general UPMR sampler](https://github.com/itay-hen/upmr-qmc/tree/404536740f9080402473856bd0e02be3f3e193fb/general) at commit 404536740f9080402473856bd0e02be3f3e193fb to the canonical auxiliary Hamiltonian of the Laplace-space PMR study by Amir Kalev and Itay Hen. The original repository is unchanged. The bundled upstream headers and driver are under upmr/. Its README describes the original generic program, including optional upstream tests outside this snapshot. The ring driver is in canonical/.

## Quick test

Use Linux, GNU C++17 with GNU headers, Python 3, NumPy, SciPy, SymPy and Matplotlib. From the top level run

    bash test.sh

This builds the executables, checks 9306 rooted words including odd orders against independent weights and compares short chains with common random numbers. For a production run,

    cd canonical
    ./hen 6 3 4 0.6 0.45 5342 80 120000 2

The inputs are L, N, beta, epsilon, g, seed, retained blocks, attempts per block and alpha. Ten warmup blocks are discarded. Keep asserts enabled. See canonical/README.md for column definitions.

## What was adapted

- The original general compiler insists on inverse labels. The dedicated ring model opts into one-way labels. It uses the operator compiler, stored occupations, amplitudes, root and window changes, acceptance test, DDState and Opitz routines of the general sampler. Generic move menus and Hermitian self-tests remain outside this path. Missing reverse hops never acquire amplitudes.
- canonical/pmr.cpp supplies shared, reversible Monte Carlo proposals for directed words. These include reciprocal pairs, one-way triangles, rotations, root transfers, replacements, separated insertions, ring windings and a rare global draw. The two direct implementations use the same uniform accept/reject draw on each scored proposal, including automatic acceptances. The branch compiled with HEN_UPMR calls canonical/directed.hpp.
- The local boson capacity is exactly the total number. On the benchmark grid the Hamiltonian is multiplied by five and beta is divided by five, so changes in diagonal energy are integral in binary arithmetic. All physical rates are rescaled together. The adaptation checks this grid and stops outside the tested DDState measurement range.
- Reference pmr replays the entire word and differentiates a positive series. The hen path tracks modified nodes and uses trial node duplication to measure occupation. The opitz timing control turns off incremental proposal updates within UPMR while retaining state windows, common-shift shortcuts and the same density measurement. The cost per attempted move includes the scheduled measurements and periodic checks.
- The full-replay and UPMR chains are paired controls. Do not treat them as independent statistics. Timings, blocking and measurement schedules matter. The different chain obtained by contracting photon lines is called cycle.

## Reproduction

Run the following from the top level in a clean checkout to generate all canonical chains, serial calibrations, reports and the cost plot. It requires substantial CPU time. Existing completed chains are reused.

    bash reproduce.sh

The repository includes compact reference summaries in canonical/. This repository additionally supplies the individual chain and timing files. Running reproduce.sh in a clean checkout regenerates these files. No account access is needed to build or run the code. These tests concern the directed ring. They do not certify arbitrary non-Hermitian inputs, floating-point precision outside the tested range, or equilibration.

## Attribution

The upstream code is copyright 2026 Itay Hen. See upmr/LICENSE for its MIT terms and upmr/divdiff.hpp for the separate CC BY 4.0 notice and original Gupta–Barash–Hen attribution. Changes to the upstream tree are confined to model.hpp and sampler.hpp. The other code comes from the sawtooth study or was written for this comparison. No publication license for additional manuscript materials is implied.
