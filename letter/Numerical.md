# Numerical archive

Use Python 3 with NumPy, SciPy, pandas, Matplotlib and GNU C++17. Use one BLAS thread for the diagonalizations. Paths are relative to this directory. Retain the included data, or use a clean copy for fresh simulations. Drivers may overwrite results. The manuscript sources are independent of all these steps.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    cd metric
    python3 analyze.py
    python3 drift.py
    python3 margins.py
    python3 asymmetric.py
    python3 mark_test.py
    cd ..
    python3 figure.py

The first two scripts regenerate summary.csv and print half-run and initial-state differences. The next three check the balanced and unequal endpoint calculations in Sec. F and the marked-line identity in Sec. D. The last command builds orbitals.pdf and metric.pdf from the saved results. To rerun the new simulations, work in a fresh copy of metric with empty data and checks subdirectories.

    g++ -std=c++17 -O3 graph.cpp -o graph
    g++ -std=c++17 -O3 sectors.cpp -o sectors
    python3 run.py
    python3 sectors.py
    python3 verify.py
    python3 converge.py

The two run drivers skip existing chains. verify.py generates check data afresh and tests the four-site Hamiltonian. converge.py uses those data and increases both spectral cutoffs. The on-disk reports are verify.txt and converge.txt. For the main data the filename columns give the ensemble label, L, inverse temperature, emitter energy, coupling, Delta, chemical potential, and seed index. In metric files each row averages 520 completed worms. Columns 0, 2, 5 and 6 are M, mean excited emitter count, W and W squared. In sector files each row records a single M and W. The ratio in summary.csv is stiffness divided by square root of density. Sector occupation of the emitters was not recorded and is marked NaN.

The phase directory contains the earlier equal-site-energy study and the figure generator for scan.pdf, order.pdf and response.pdf. Run analysis.py and plot.py there, then copy those figures to the root. Its field v is alpha, unlike Delta in metric. The phase/appraisal directory includes the separate four-site checks for alpha 1 and 2. The canonical directory contains the original whole-cycle tests. See the local README files in those three directories.

## Verification

From this directory, bash verify.sh checks the numerical material used in the Letter and its Supplemental Material. The script reads archived chains, recomputes both stiffness summaries, the finite-sector marking identity, the two endpoint calculations, the reblocking diagnostic at beta 10 and the five figures. It does not launch new production simulations. The verification output is in verified.log. Use an extracted working copy because the scripts rewrite derived files.
