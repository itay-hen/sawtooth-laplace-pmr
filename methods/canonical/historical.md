# Initial six-chain benchmark

This table reports the mean emitter occupation per cell. Numbers in parentheses are estimated standard errors in the final digits. The UPMR column uses the directed adapter. Grouped PMR sums initial occupations and interleavings. Empty ED entries indicate omitted diagonalizations. For the full series see calibrated.csv and comparison.csv in this folder, and figures/cost.pdf in the manuscript directory.

| L | N | beta | ED | UPMR | Grouped | Cycles |
|---|---|---|---|---|---|---|
| 4 | 2 | 1 | .263055 | .26261(36) | .263011(71) | .263052(13) |
| 4 | 4 | 2 | .476748 | .47701(57) | .47665(12) | .476786(46) |
| 6 | 3 | 2 | .296297 | .29622(39) | .296297(99) | .296315(22) |
| 6 | 3 | 4 | .344141 | .34425(36) | .344103(119) | .344069(47) |
| 16 | 16 | 2 |  | .44037(59) | .440490(86) | .440412(45) |
| 32 | 32 | 2 |  | .43443(57) | .434972(87) | .434934(52) |
| 64 | 64 | 2 |  | .43134(61) | .432357(87) | .432264(46) |
| 16 | 16 | 4 |  | .53901(94) | .53925(21) | .53937(11) |

We interleaved three serial calibrations per implementation on one AMD EPYC 9V74 core (GCC 14.2, C++17, -O3 -march=native). At L=64 and beta=2 a full replay took 2.770 micros per attempt. Within the same UPMR driver, replacing an Opitz rebuild by incremental node updates reduced the time from 1.673 to 1.251 micros. This isolates a factor of 1.34 out of the overall factor of 2.21. Even so, for density the incremental program cost about 1732 times the cycle estimate on these six chains. Summing roots and shuffles reduced this ratio to 30. The archive gives all sizes and timings.
