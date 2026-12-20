# Independent numerical checks for the sawtooth Letter

These are follow-up calculations using the same worm code and fresh random seeds, with a new sparse Hamiltonian construction.

## Reproduce

In this directory use Python with NumPy, SciPy and pandas, plus GNU C++17. To analyze the 80 retained chains and compare with truncated Hermitian diagonalization through N=6 run

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python3 refine.py
    python3 compare.py

To regenerate the chains, first run the following in a fresh copy. These commands overwrite the 80 data files.

    g++ -std=c++17 -O3 worm2.cpp -o w
    python3 recheck.py
    python3 extra.py

Then run refine.py. The initial eight chains per alpha, and the additional 32 per alpha, are pooled with equal weights. recheck.py and extra.py use preliminary N<=5 ED for diagnostics only. The L=4 twisted Hamiltonian uses a uniform flux. Sparse diagonalization retains the 30 lowest eigenpairs for larger sectors. The printed tail value is the sector dimension times the smallest retained Boltzmann factor. It estimates a conservative bound on discarded intra-sector trace weight assuming convergence of the eigenpairs. The results in refined.txt are numerical controls, without rigorous derivative error bars. Columns after each observable are ED, QMC, estimated SE and (QMC minus ED)/SE. n, kap, atom, C1 and D are density, compressibility, emitter fraction, nearest-neighbor coherence and flux stiffness. The implementation averages 24 bins per seed of 5000 completed worms after 8000 warmup cycles. Errors are the larger of chain and half-chain jackknives. The first two columns of each data file are the first two raw moments of interacting excitation number, followed by emitter and photon time over beta, number of exchange pairs, winding and its square, probabilities of M=L, M<L, M=0, work, travel, emitter coherence by distance, pair density by distance, then three histograms of length 17. The histograms store frequency, winding second moment contribution, and emitter count contribution with the last bin including overflow.

## Large-density checks

inputs.csv is the subset of the original phase-study results with labels sat, off or deep at mu>=0.90. No new high-density runs were needed. B denotes beta and v denotes alpha in units of t=1. comparison.csv includes the leading asymptotic predictions and an independent coherent-state estimate. The residuals are in units of the measured observable's error, without a covariance adjustment for using the measured density in the leading formula. They are diagnostics of the size of omitted corrections, not a goodness-of-fit test of an asymptotic statement.

For a single Bloch-wave coherent state with wave number k, let A and B be its backbone and edge amplitudes. Minimize the grand energy per site over B and over the emitter spinor. The resulting expression is

    F(k,A) = [3-mu-2 cos(k)-2 alpha (1-cos(k))/(3-mu)] |A|^2
             + [epsilon-mu-sqrt((epsilon-mu)^2+4 g^2 |A|^2)]/2.

At k=0 the nonzero stationary intensity is g^2/[4(1-mu)^2]-(epsilon-mu)^2/(4 g^2). By evenness, the optimized curvature equals the partial curvature in k at that intensity. This gives D_coherent in compare.py. The emitter fraction follows by differentiation with respect to epsilon. The approximation neglects quantum fluctuations and temperature, and is less accurate for the emitter fraction. It provides no bound on the true curvature. Both formulas need an asymptotic rather than exact finite-density interpretation.
