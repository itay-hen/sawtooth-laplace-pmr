# Sawtooth polaritons and Laplace-space resummation: code and data

This repository contains the programs, numerical data and verification logs for two papers by Amir Kalev and Itay Hen:

- `letter/`: *Saturation-Controlled Quantum-Geometric Stiffness in a Frustrated Polariton Lattice* (Letter and Supplemental Material);
- `methods/`: *Sign-free quantum Monte Carlo by Laplace-space resummation of closed walks*.

The manuscripts are not part of this repository. Each directory has its own `README.md` and a `verify.sh`, which reanalyzes the archived data and performs the numerical checks quoted in the corresponding paper. Run `sha256sum -c SHA256SUMS` from the repository root before regenerating any output.

`methods/upmr/` is an adapted snapshot of the general UPMR sampler (https://github.com/itay-hen/upmr-qmc, commit 404536740f9080402473856bd0e02be3f3e193fb). `methods/Directed_UPMR.md` describes the changes.

The code is released under the MIT License (see `LICENSE`).

## Optional v37 proposals

Use the [UPMR general source at 516ad80](https://github.com/itay-hen/upmr-qmc/tree/516ad8072888e6a75753be344e20125e0c0623ae/general) from [upmr-qmc PR 1](https://github.com/itay-hen/upmr-qmc/pull/1). Set UPMR_GENERAL to that directory's absolute path. The usual build remains independent of it.

For the opt-in build, use C++17 or newer, add the flags below and link the indicated source as a separate translation unit. The tests below build directly from this path. No network access is needed at run time.

    -DPMR_V37 -I"$UPMR_GENERAL" "$UPMR_GENERAL/closed_proposal.cpp"

The extra step uses the v37 word moves, including separated pairs, group refresh and a head worm with open rotation, both block samplers, exchange clusters, bridges, split/join, composite edits and Euler tours where applicable. It samples an auxiliary closed-word law with weight 1/q!. The host tests the full native target ratio with the reverse proposal correction log(q_new!) − log(q_old!). Open endpoints and unsupported proposals are rejected. Keep the native moves for connectivity. The block and cluster proposals need suitable supports and are subject to the dimension caps in the linked implementation. These small-system checks establish no speedup.

The explicit-root canonical sampler attempts this step with probability 1/8. It conserves particle number, rejects missing inverse labels and evaluates the physical directed weight with either native scorer. The summed-root build has a different state space and cannot enable this option. The local directed headers stay separate from the general Hermitian v37 executable.

    make -C methods/upmr v37 UPMR_GENERAL="$UPMR_GENERAL"
    python3 methods/canonical/v37_ed.py "$UPMR_GENERAL"

The test compares thermal and seam spin density with dense diagonalization on a three-cell, one-particle ring for both implementations.
