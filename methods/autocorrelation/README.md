# Autocorrelation runs

Data and analysis for the section "Autocorrelation times and cost scaling" of the Laplace methods paper (R10).

- `analyze.py` computes all autocorrelation times from the block data; `results.txt` is its output.
- `ring/`: cycle, return-test (`bridge`) and hybrid (`local`) samplers, 16 chains of 80 blocks. File name `program_L_beta`. Blocks of 60000 attempts, 240000 for beta >= 6.
- `ring2/`: longer independent chains. File name `program_L_beta_attempts-per-block`. The paper uses these for L = 128 and 256 (cycle, local) and for the cycle sampler at L = 16, beta = 8. The file `local_16_8_1000000.txt` is an additional check, consistent with `ring/local_16_8.txt`, and is not used in the paper.
- `worm/`: two-energy graph worm, 12 chains of 40 blocks. File name `l_a_beta`.
- The first column of every file is the chain index. The last column of the ring files is elapsed wall time on a shared, loaded machine and must not be used for timing.
- `ring.py`, `ring3.py`, `worm.py` are the drivers with all seeds; they expect a directory `src/` containing `examples/run.py` and the compiled programs `cycle` (`canonical/cycle.cpp`), `local` (`canonical/local.cpp`), `bridge` (`canonical/local.cpp` with `-DRAW`) and `graph` (`examples/graph.cpp`), and output directories `ring/`, `ring2/`, `worm/`. `ana.py`, `ana2.py` work on the unpacked files and produced the figure.

Runs: Apple M3 Max, Clang, `-O3 -mcpu=native`, 22 December 2026.
