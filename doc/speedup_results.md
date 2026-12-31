# Speedup, December 2026

Wall time of whole runs, in seconds:

| Case | Before, 4 ranks | Now, 4 ranks | Now, 1 rank with 10 threads | Speedup |
| --- | --- | --- | --- | --- |
| `529-JET-ql` (32x32) | 97.6 | 0.65 | 0.44 | **220** |
| `529-JET` (64x64) | 94.8 | 8.1 | 3.8 | **25** |
| Large JET with quasilinear (128x128) | 10.8 hours (extrapolated) | - | 190 | **200** |
| `529-JET-cql3d` (32x32) | 58.0 | 0.96 | 0.62 | 94 |
| `WHAM-mirror` (16x32) | 14.4 | 0.32 | 0.28 | 52 |
| `DIIID-helicon` (16x16, before on 1 rank) | 6.5 | 0.35 (1 rank) | 0.27 | 24 |
| `DIIID-whistler` (16x16, before on 1 rank) | 1.6 | 0.20 (1 rank) | 0.22 | 8 |

- **`529-JET` cannot reach 100 in double precision.** Its LU factorization needs 1.0 TFlop, at least 2.2 s here. See
  "Next steps".
- **0.2 s of each run is a launcher setting, not faster code.** With `OMPI_MCA_pml=ob1`, Open MPI does not look for a
  network. Without it, `529-JET-ql` takes 0.64 s (a speedup of 150) and `529-JET` 4.0 s.
- **Compiler flags and cores alone give little.** The old code with `-O3` takes 84 and 70 s on 4 ranks, and 57 and 48 s
  on 10 ranks (`529-JET-ql` and `529-JET`).
- "Before" is commit ebfa9c9, compiled without optimization as it was, with one run at a time.
- For the large case (velocity grid 65x129), the old quasilinear time was measured for 16, 24 and 32 modes per
  direction. a N^2 + b N^4 through the first and the last is 7 % off at 24, and gives 10.1 hours at 128. The other 0.7
  hours are the times of `529-JET`, scaled with the number of operations.

Machine: laptop with an i9-13900H (10 cores used, 5.0 to 5.5 GHz), WSL2, gfortran 11.4, OpenBLAS 0.3.20, Open MPI 4.1.2.
Times are medians of 7 runs (4 ranks: 3 runs; large case: 1 run). To repeat them:

```
test/bench.py 529-JET-ql 529-JET --grid 1x1 --threads 10 --repeat 7 --label new
test/bench.py --show new --top 20
```

## What made it faster

Seconds before (4 ranks) and now (1 rank, 10 threads):

| Part | Case | Before | Now | How |
| --- | --- | --- | --- | --- |
| Quasilinear operator and `wdot` | `529-JET-ql` | 88 | 0.072 | Sums over modes are collected on the nodes of the Bessel interpolation, then expanded for all u_perp at once |
| LU | `529-JET` | 27.9 | 2.5 | Only the points inside the plasma are unknowns: 7212 instead of 12288. Own threaded LU with `zgemm3m` |
| Matrix fill | `529-JET` | 18.0 | 0.30 | One vectorized kernel for all modes; Bessel and Z functions from tables of polynomials |
| Currents | `529-JET` | 20.4 | 0.31 | The same kernel |
| Electron Z table | `529-JET` | 16.1 | 0.016 | The same sums with shared factors, vectorized |
| Fields in real space | `529-JET` | 3.3 | 0.004 | Two matrix products |
| Row scaling, scans of k | `529-JET` | 2.5 | 0.017 | Local sums, vectorized |
| Conductivity with CQL3D distributions | `529-JET-cql3d` | 11 | 0.2 | Integrals over u_perp as matrix products (with the other species) |
| Text files, equilibrium, flux averages | `529-JET` | 0.5 | 0.07 | Own conversion between numbers and text; no repeated work |

All formulas are the old ones, and so are their discretizations.

## How close to the limit

Measured limits of this machine (`test/limits.f90`, rates in 10^9/s):

| | 1 thread | 10 threads |
| --- | --- | --- |
| `zgemm` | 83 GFlop/s | 320 to 365 GFlop/s |
| `zgemm3m`, counted as `zgemm` | | 447 GFlop/s |
| Memory, copy and triad | 29 and 34 GB/s | 69 and 68 GB/s |
| `exp` | 2.2 | 7.6 |
| Division | 2.8 | 12.5 |
| Square root | 1.9 | 8.3 |

Arithmetic in the cache gets only 3 to 4.4 times faster with 10 threads. Matrix fill and currents get 5 times faster, so
more threads or better scheduling would not help.

The goal was at most 1.2 times the limit for each part. "Share" is the part of the run time.

| Part | Case | Time | Limit | Ratio | Share |
| --- | --- | --- | --- | --- | --- |
| LU | large | 157.7 s | 143.2 s | **1.10** | 83 % |
| LU | `529-JET` | 2.5 s | 2.24 s | **1.13** | 67 % |
| Matrix norm | `529-JET` | 12.8 ms | 12 ms | **1.0** | 0.3 % |
| Condition number | large | 1.31 s | 1.1 s | **1.2** | 0.7 % |
| Triangular solve | `529-JET` | 17.2 ms | 13.9 ms | 1.24 | 0.5 % |
| LU | `529-JET-ql` | 48 ms | 35 ms | 1.4 | 11 % |
| Condition number | `529-JET` | 122 ms | 70 ms | 1.7 | 3 % |
| Quasilinear, resonant modes (64 u_perp) | 64x64 | 140 ns | 100 ns | 1.4 | |
| Quasilinear, sums over all modes | 64x64 | 9.3 ns | 6.2 ns | 1.5 | |
| Conductivity with a CQL3D distribution | `529-JET-cql3d` | 565 ns | 410 ns | 1.4 | |
| Conductivity of a Maxwellian | `529-JET` | 24.5 ns | 11 ns | 2.2 | |

The last four are times per mode on one core: per resonance, per harmonic, and twice per species.

**Where the limits come from**

- **LU:** 8/3 n^3 operations at the rate of ten independent `zgemm3m` streams, the fastest matrix product found.
- **Norm, condition number, triangular solve:** the matrix has to be read from memory once per solve, and the condition
  number takes 5 solves.
- **Quasilinear:** the resonant modes need a square root and a division for each u_perp, 56 ns for 64 of them. Another
  40 ns or so are the Bessel functions. For the sums, the arithmetic was counted in the source.
- **Conductivity:** 358 instructions per mode and species (counted with callgrind) at the 6 per cycle that the
  processor can start. This is a hard lower limit; real code rarely gets above 3 or 4.

**Why some parts miss 1.2**

- **LU of small matrices:** the factorization of the block columns cannot use all cores, and the blocks have to be
  small. Block sizes were tuned for n = 1000 to 7200.
- **Condition number in `529-JET`:** the triangular solves work on small blocks and wait for each other.
- **Quasilinear:** ends of loops, horizontal sums and data from the second level cache. The inner loops have no
  superfluous instructions.
- **Conductivity of a Maxwellian:** 2.7 instructions per cycle. Table lookups and the choice between the two formulas of
  the Z function (near and far) are different for each mode. This is the part with the most room left, but it is only
  12 % of `529-JET` and 5 % of the large case.

**Outside of this code**

- **Plots:** 0.08 s in `529-JET-ql` and 0.19 s in `529-JET`, nearly all of it inside the PGPLOT library.
- **Starting MPI:** `mpirun` with an empty program takes 0.08 s.
- **New memory:** the kernel needs 28 ms to clear the 832 MB of the matrix in `529-JET` (10 threads), which is a tenth
  of the matrix fill.

## Tried without success

- Keeping the conductivity of the matrix fill for the currents: 3.8 GB for `529-JET`, 16 times more for the large case.
- Collecting the resonant modes on the interpolation nodes: there are fewer modes per velocity bin than nodes.
- For CQL3D distributions: a series instead of logarithms far from the resonance (not faster), differences of
  logarithms (loses digits), tables of low rank (not faster).
- Block lengths of 64 and 256 instead of 128 modes in the quasilinear sums: no difference.
- gfortran 14.3 instead of 11.4: no gain in whole runs. With 10 threads `529-JET` takes 3.72 s with both (medians of 7
  runs), `529-JET-ql` 0.435 instead of 0.441 s, and the large case 185 instead of 181 s (1 run each; the difference is
  in the LU, which is OpenBLAS). On one thread the quasilinear operator is 7 to 9 % faster and the matrix fill 2 to 4 %.
  Results agree to 4e-9.
- `-mtune=alderlake` with gfortran 11, which uses `-mtune=generic` for this processor: no gain.

## Accuracy

`test/compare_dump.py` compares up to 131 arrays in full precision: the fields, currents, power, quasilinear
coefficients and flux averages. Largest differences from the old code, relative to the maximum of each array:

| Case | As it is | With exact pi in both |
| --- | --- | --- |
| `529-JET-ql` | 1.7e-8 | 3.7e-9 |
| `529-JET` | 4.3e-8 | 6.8e-9 |

- **Compiler flags alone** change the old code by up to 7e-9, so the right column is round-off.
- **Rounded pi:** `aorsa2dMain.F` uses pi = 3.141592654. The old solve and the new one are the same algebra only for
  exact pi. That explains the left column, and differences of up to 3e-6 in some mirror cases.
- **Repeatability:** results are identical for any number of threads. Between numbers of ranks they differ by up to
  2e-9.
- **Memory:** 0.95 GB for `529-JET` on one rank and 12.6 GB for the large case, whose matrix alone was 38.7 GB.

These commits changed results on purpose or fixed errors found on the way:

| Commit | Change |
| --- | --- |
| 65be5c9 | `z2_electron = 0` chose the wrong Z function because of the order of `.and.` and `.or.`. **Changed the gold file of `WHAM-mirror`**, the only gold file that changed |
| 12aec8f | `use_new_wdot = .true.` replaced the correct `wdot` of CQL3D species |
| 8e717dd | Electron Z table: round-off decided if modes on its edge were interpolated |
| 45eeeb4 | Two values were not set for `odd_order = 1` and `upshift = -2` |
| 8c9ddd3 | Crash with more than one toroidal mode |
| ca9177d | gfortran 11 with optimization leaves out values in some `write` statements |

## What still runs the old code

`nzfun` 2 and 3, `odd_order`, `z2_electron = 2`, slowing-down ions, and CQL3D distributions with `nkperp = 0` or an even
`nupar` still use the old conductivity routines, which take 6 to 20 times as long. No test covers them.

On several ranks the solve is ScaLAPACK, which is slower than the solver for one rank. Nothing was tested on Perlmutter
or with the Intel and AMD compilers.

## Next steps

The LU is 67 % of `529-JET` and 83 % of the large case, and is within 1.13 of its limit in double precision. Only single
precision or a GPU can make it much faster.

| | GFlop/s | LU of `529-JET` |
| --- | --- | --- |
| CPU, double precision (now) | 400 | 2.5 s |
| CPU, single precision, `cgetrf` | 540 | 1.9 s |
| GPU, double precision | 527 | 1.9 s |
| GPU, single precision | 7800 | 0.13 s |

The GPU is an RTX 5000 Ada (16 GB). The large case needs 6.7 GB in single precision and 13.3 GB in double.

1. **Single precision with refinement to double precision.** On a synthetic matrix like that of JET, 4 to 5 steps of
   flexible GMRES gave the accuracy of double precision. Simple refinement did not converge for condition numbers of
   1e8 and more. The next test is the real matrix.
2. **The same on the GPU.** Estimates: 1.5 s for `529-JET`, a speedup of 60, and 40 s for the large case.
3. **Then the rest:** the conductivity kernel, and the quasilinear operator for the large case.

Changes that would alter results, for later decisions:

- **Electron Z table near k_par = 0:** see "Open questions" in CLAUDE.md. Interpolating z2 / zetai would fix it, and
  then exact pi could be used.
- **Trapezoidal rule of the electron Z table:** estimated error 3e-4. A better rule would be more accurate, but not
  faster in a way that matters: the table takes 16 ms.
