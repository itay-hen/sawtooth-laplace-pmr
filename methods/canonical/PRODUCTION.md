# Production runs for the sawtooth ring

This extension compares five canonical samplers at the flat point. The reference is the original cycle sampler, with geometric winding parameter 0.65. The ring uses backbone hopping 1, emitter energy 0.6 and coupling 0.45. The code and the stored run parameters are intended for these benchmarks.

## Reproduction

Install the Linux dependencies in the top-level README. Run from the canonical directory. The complete paper package includes all raw blocks. A clean code-only checkout can generate them.

    bash production.sh run

The command builds all programs, runs missing production chains, calibrates missing timings serially on a single available CPU, repeats the selected comparisons and runs the analyses. Use an otherwise idle machine for timing. Existing chain and timing files are reused. For a completely fresh run use a clean checkout or move the directories prod, clock, recheck and repeat aside together. Wall times and speedups are hardware dependent. The shell command below compiles and reanalyzes existing raw blocks, with no production sampling.

    bash production.sh

For a shorter check after compilation run

    ./heat_test
    ./heat 4 4 2 .6 .45 120 8 6400 2
    ./local 4 4 2 .6 .45 120 8 6400 2

The inputs are L, N, beta, epsilon, g, seed, retained block count, attempts per block and alpha. For heat use a multiple of 64 attempts and keep assertions enabled. The final parameter for cycle is the geometric probability. Hybrid (local) and return test (bridge) require alpha exactly 2. Production comparisons here use the integer value 2. The two derivative columns are evaluated with fixed physical parameters, independently of any parameter dependence in the proposals.

## Programs

- Direct (hen) uses Itay Hen's general UPMR with the directed adapter. It samples rooted occupation words and measures density every 16 attempts.
- Redraw + average (heat) uses that same engine. Every 64 word proposals it measures a conditional density and redraws all spectators by the root heat bath. The root-only proposal is removed. Its clock includes the spectator draw. The acceptance column counts word proposals.
- Cycles (cycle) is the original sampler of all mixed cycles. It evaluates endpoint probabilities by uniformization.
- Return test (bridge) uses the same physical ensemble as cycle but generates every photon endpoint by an exponential race. It rejects an open last line. No conditioned bridge is needed.
- Hybrid (local) sums isolated one-arc cycles of any winding with the UPMR DDState kernel, then uses return tests and three kinds of moves on the residual cycles. Its main loop differs from direct UPMR. A single arc on a site may hide a photon excursion around the ring.

For local and bridge the ten columns are block index, mean pair estimator, mean square of that estimator, mean density estimator, mean square of that estimator, number of cycles handled by the main multi-arc move, number of explicit simples handled separately, explicit pair count, acceptance per attempt and block seconds. For local the squared estimators measure sampling dispersion. A square of a conditional mean does not estimate the physical second moment. For the other programs the column conventions are in README.md. For heat the seam is sampled after the redraw and the conditional density uses the pre-redraw word. Each chain discards ten blocks.

## Files and checks

- launch.py lists all 11 systems. The first number in the prod filename after the program is the case index. A log next to each data file gives the command, setup or state checks and runtime. There are 510 survey chains. Each of 255 clock files starts with the exact command as a comment.
- report_new.py writes production.csv, production.txt (via the shell driver) and production.pdf. The primary cost uses calibrated microseconds per attempt times the retained count and the squared maximum standard error, converted to seconds. In the CSV, single_m and single_rho are ratios using single-block errors. The half columns give the mean shift in units of twice the full standard error. uncertainty.py checks sensitivity to using blocks of eight. The recheck directory contains 26 further chains for the 16-cell heat-bath discrepancy.
- replicate.py generates 96 additional longer chains in repeat. repeat_analysis.py reports both the main estimate and a separate bootstrap using six batches of 20 blocks per chain. Intervals describe variation of that batch estimator. Resampling is at the whole-chain level with timings held fixed. The calibrated costs reuse clock data. The output also contains ratios using elapsed retained production time.
- heat_test.cpp enumerates roots and checks conditional means and normalization. validate_new.py integrates the return kernel via an independent spectral calculation in the physical basis, compares small systems to exact diagonalization and reads the audit logs. Run python3 replay_new.py for selected fixed-seed replays against supplied block files. Exact path agreement can depend on the compiler, random number library and processor.
- bash sanitizers.sh runs short AddressSanitizer and UndefinedBehaviorSanitizer checks with leak detection disabled. Do not use sanitizer builds for timing.

All conditional sums are identities in exact arithmetic. Winding and order draws, tables, series and exponential races use finite precision. The programs are research implementations for the documented range. No rapid-mixing guarantee is claimed.

See CONTROLLED.md for the additional factorial study, the doubled reference samples and the bootstrap of the actual maximum-error cost statistic.

The primary comparisons of the current manuscript use cycle_primary.csv, which is generated by trial_analysis.py. repeat_analysis.py and cycle_extended.csv preserve the sensitivity calculation including groups of 20 blocks. The survey plot in this directory is an intermediate output. The final figure is generated by trial_figures.py.
