# Sawtooth equilibrium study

All reported numbers refer to a ring with t=1, omega=3, epsilon=.6, g=.45. The parameter v in results.csv means alpha=(v_physical/t)^2. mu is measured in units of t. Data are binned Monte Carlo outputs, not individual configurations.

## Reproduce the numerical analysis

Use Python 3 with NumPy, SciPy, pandas and Matplotlib. In the extracted directory run

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python3 analysis.py
    python3 audit.py
    python3 plot.py
    python3 ed.py
    python3 mode_ed.py
    python3 edge_ed.py

Precomputed ED outputs are included. The sparse L=6 calculation may need several GB of RAM. ed.txt compares columns ED, QMC, blocked error, normalized difference. Rows are total density, compressibility, emitter occupation, emitter coherence at distance 1, emitter pair density at distance 1, P(M=L), and stiffness. For these particular ED runs the difference between M and N and the free contribution to stiffness are negligible. mode_ed.py inserts an independent uniform photon energy shift. edge_ed.txt gives L, N, dimension, energy, mean emitter occupation and residual norm, followed by sector differences. audit.txt includes split-chain diagnostics. Inspect tables with e.g.

    python3 view.py 'lab=="deep"' n D Ds
    python3 view.py 'lab=="comm"' Dj LD Sv
    python3 view.py 'lab=="mode"' U Frac

## Reproduce the chains

From the extracted directory run bash rerun.sh on a Linux machine with g++ and libstdc++. Reproduction uses fresh output under rerun/data. The launchers skip existing completed files. Seeds are CRC32 of the filename stem and initialization alternates empty/full emitters. Use the same standard library for matching random variates. Every invocation takes L, beta, epsilon, g, alpha, mu, seed, warmup worms, bins, worms per bin and initialization. Warmup, bin sizes and replicate counts are in the launchers. Each update ends on return to a closed configuration. Runtime can be substantial. Driver timing is wall time under variable CPU contention, unsuitable for benchmarking.

- jobs.py and launch.py run the first worm.cpp surveys (pilot, gap, mott, tip).
- cold.py, add.py, more.py, bkt.py, checks.py, saturation.py, deeper.py, repeat.py use worm2.cpp with number histograms. Labels ed, edge, hole and part refer to the Hermitian checks or the plateau edges. low and bkt scan frustration. eos and fluid are grand-canonical scans. comm, sat, off and deep target commensurate and high densities. repeat independently checks the odd winding mean in one fluid run.
- mode.py uses mode.cpp, a separate estimator of uniform photon occupation integrated along the worm path. It retains auxiliary histograms internally but writes only the additional mode estimator.

## Data dictionary

Each file in data is one seed. File stems are label_L_beta_epsilon_g_alpha_mu_rep. Each row is an equal-length bin. Columns starting at zero are M, M squared, emitter number, photon time divided by beta, pair count, W, W squared, indicators M=L, M<L, M=0, work and head travel. Next are floor(L/2)+1 equal-time emitter coherences and as many pair densities at distances starting at zero. Pair densities use a random time every 16 worms. For worm2 the final three blocks of length 4L+1 are frequencies for M, W squared times the indicators, and emitter number times the indicators. The last bucket contains all M>=4L. No high-density result uses that bucket for resolving particle numbers. M excludes detached free photon cycles. Results add the independent free background. mode files end with uniform occupation including its free term.

results.csv gives one row per scan setting, r independent runs and bins per run. n, atom, ph and kap are excitation, emitter and photon densities and compressibility. D, D0, Ds and Dn are total stiffness, free contribution, stiffness over sqrt(n), and stiffness over n. C1 and Cr are emitter coherences at one and floor(L/2) cells. Spi, Smax and Sv are the emitter structure factor at the largest independent momentum, maximum over nonzero momenta and Spi/L. PL is the raw M=L frequency. U and Frac are uniform photon occupation and its fraction of mean photon number. J gives the conditioned sector. Prob, lo, hi, gap, LD, Dj and K are its probability, neighboring chemical potentials, their difference, L times that difference, canonical response and the Luttinger diagnostic. Histograms are used only for accessible sectors. Empty entries include unavailable estimates. Sparse tails and zero-event estimates have unreliable errors. Values at numerical roundoff in the free response can have either sign.

Suffix _se denotes the larger of delete-one-chain and delete-one-contiguous-block jackknife errors (two blocks per chain or three for an odd number of bins). Suffix _drift is the signed difference between the late and early halves. The diagnostic ratio drift/(2 SE) is approximate. It does not test all possible autocorrelation or metastability. ed.py uses its own per-bin jackknife. Each scan label is a separate run group, so overlapping physical settings are retained.

See the Letter and SI in the parent directory for the analysis.
