# Sawtooth polaritons and Laplace-space resummation: code and data

This repository contains the programs, numerical data and verification logs for two papers by Amir Kalev and Itay Hen:

- `letter/`: *Saturation-Controlled Quantum-Geometric Stiffness in a Frustrated Polariton Lattice* (Letter and Supplemental Material);
- `methods/`: *Sign-free quantum Monte Carlo by Laplace-space resummation of closed walks*.

The manuscripts are not part of this repository. Each directory has its own `README.md` and a `verify.sh`, which reanalyzes the archived data and performs the numerical checks quoted in the corresponding paper. Run `sha256sum -c SHA256SUMS` from the repository root before regenerating any output.

`methods/upmr/` is an adapted snapshot of the general UPMR sampler (https://github.com/itay-hen/upmr-qmc, commit 404536740f9080402473856bd0e02be3f3e193fb). `methods/Directed_UPMR.md` describes the changes.

The code is released under the MIT License (see `LICENSE`).
