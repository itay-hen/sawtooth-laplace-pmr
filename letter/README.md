# Saturation-Controlled Quantum-Geometric Stiffness in a Frustrated Polariton Lattice: numerical material

This directory accompanies the Letter by Amir Kalev and Itay Hen and its Supplemental Material (SM).

Equation (3) of the Letter is proved in SM Secs. A–E, and the finite matching calculation is in Sec. F. The equal-site-energy sign construction, the obstruction and the canonical tests occupy Secs. I–XII. The simulation details and physical tests follow in Secs. XIII–XX. The programs audit.py, obstruction.py and precision.py cited in the SM are in canonical/.

Run bash verify.sh in this directory to regenerate the tables used in the stiffness checks and the figures of the Letter and SM. Numerical.md lists the dependencies and the further tests.

## Secondary checks

Run python3 secondary_checks.py from this directory. It computes the fixed-intercept fits, the matched comparison at beta 192 and the reflection-symmetric endpoint calculation. The verification script includes these checks. The fit is descriptive and uses the three measured densities at each detuning. The figure shows the asymptotic prediction without a fitted curve.
