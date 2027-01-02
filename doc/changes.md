# Changes in the turbo version

What has changed since commit bb6579f, in the order of implementation. Changes that are no longer in the code (attempts
that were dropped, corrections to code that was removed later) are left out. Each entry names its commits;
`git show <commit>` has the details and the checks.

"Results" says what a user notices. Where it says "none", the results agree with the old code to rounding, at most 7e-9 of
the maximum of each array, or are bitwise identical. Powers are in % of the absorbed or emitted power at that time; several
later changes act on the same numbers, so they cannot be compared across entries.

The cases in the table are those in `test/`: 529-JET (64x64 modes), 529-JET-ql (the same at 32x32, with `wdot` and
quasilinear coefficients), WHAM-mirror, DIIID-helicon, DIIID-whistler. "Audit" is the comparison of the code with the
papers in `doc/papers` in December 2026. What it confirmed, and the misprints in the papers, are in
[papers/README.md](papers/README.md).

Contents: [Summary](#summary) · [1 Build and tests](#1-build-tests-and-first-corrections-december-30) ·
[2 Mirrors](#2-mirrors-december-30) · [3 Speed](#3-speed-december-31) · [4 Structure](#4-structure-december-31) ·
[5 Symmetric operator](#5-symmetric-operator-december-31-to-january-1) · [6 Audit](#6-corrections-of-the-audit-january-1) ·
[7 Gradients and level B](#7-gradient-terms-in-wdot-and-level-b-january-1) ·
[8 Inputs, outputs, plots](#8-inputs-outputs-and-plots-january-1-and-2)

## Summary

- **Speed:** the JET test cases run 30 to 240 times faster, WHAM-mirror 50 times
  ([speedup_results.md](speedup_results.md)).
- **Mirrors:** `eqtype = 'mirror'` gives meaningful results: k_phi, the field near the axis, the gradient of B along B, and
  the field-line integral were wrong before.
- **Wave operator:** `symmetric_op` adds a conductivity whose reactive part absorbs no power, with the gradients of B along
  the field lines, and with agreement of E\*.J and `wdot` for each ion species
  ([symmetric_operator/](symmetric_operator/symmetric_operator.md)).
- **Corrections:** seven errors of first order and about fifteen smaller ones in quasilinear coefficients, toroidal field
  direction, integrals, and the sum over toroidal modes.
- **Files:** one netCDF file and binary coefficients for CQL3D instead of 40 to 60 text files and PGPLOT. Plots are made
  after the run, with Python.

## 1 Build, tests and first corrections (December 30)

| Commit | Change | Results |
|---|---|---|
| 52b7455 | Builds with gfortran 10 and newer. The regression tests compare each quantity with its own tolerance, so they pass on any machine | none |
| 8a81af2 | Half of the force on the plasma was missing in the quasilinear operator, for Maxwellian species | Forces and flows |
| 1801f97 | Quasilinear coefficients B, C, E and F were averaged with the wrong weight, and were too large by about R in meters | Quasilinear power over `wdot` in a JET case: 2.16, 1.95, 3.18 (e, D, He3) → 0.73, 0.69, 1.08 |
| 8c546bc | Regression tests for `wdot`, the quasilinear coefficients and a CQL3D distribution | |
| c0df6fb | Papers in `doc/papers` | |
| 6f1b372 | On Ubuntu the BLAS of the system is linked (OpenBLAS), not the slow reference BLAS | none. Solve 5 times faster |
| b7bd3be | Machine files in `machines/`, test runners in `test/` | |
| 685124e | The commit in the output is always that of the build | |
| 47b42ca to c3470ba, c64204d | Source files and routines that nothing used are removed | none |

## 2 Mirrors (December 30)

| Commit | Change | Results |
|---|---|---|
| 24b630f | k_phi was n/(1 mm) at every radius; now n/R. The field-line integral (`dldbavg`, a factor of B, C, E and F) lost its step size control. The Z function lost all digits for k_par = 0. The field lines end at the edge of the grid. Unset arrays | All mirror runs |
| 44035b0 | Regression test WHAM-mirror | |
| 410f82c | The field-line integral stopped at the first small maximum of B in the central cell | `dldbavg` was too small by a factor of 4 to 7 with ripples of 1 % |
| 9eb62d3 | Gradient of B along B from the field instead of a tokamak formula | It was 10 times too large. Quasilinear power over `wdot` of D: 0.43 → 0.92 |
| 8df5880 | B_R goes to 0 at the axis. It was constant below R = 2 cm | Quasilinear power over `wdot` of D: 0.92 → 0.99 |

## 3 Speed (December 31)

The formulas and their discretization did not change, except in 65be5c9. Times are for a laptop with 10 cores.

| Commit | Change | Speed, and results |
|---|---|---|
| f572e6a | Timers for every part of the code (`prof_mod.f90`), full-precision dump (`AORSA_DUMP`), `test/bench.py` | none |
| d69f56c | Compiled with `-O3 -march=native` on Ubuntu (there was no optimization) | 529-JET 95 → 70 s |
| 8a32ccb, 5fe1731, 6b0632e, 8e3416d | New quasilinear operator with `wdot` (`ql_operator.f90`, `ql_kernel.f90`): sums over modes on the nodes of the Bessel interpolation, vectorized, with threads | 78 → 0.07 s in 529-JET-ql |
| 65be5c9 | `z2_electron = 0` chose the wrong routine, because `.and.` binds more strongly than `.eqv.` | σ_zz of the electrons was wrong for k_par = 0. WHAM-mirror: E parallel up to 70 % in Fourier space, powers 1 % |
| 8e717dd | Table of the electron Z function: no jump at its edge, and no cancellation outside | E parallel no longer depends on rounding (2e-3 in 529-JET-ql) |
| 8c9ddd3 | Runs with several toroidal modes stopped with an error | |
| baf0c19 | The unknowns are the fields at the points inside the plasma, not the Fourier modes: exact, and 4.9 times fewer operations in 529-JET. One vectorized kernel for matrix and currents (`wave_solver.f90`, `sigma_kernel.f90`) | 529-JET 66 → 25 s. Results change by 4e-8, because the FFT has the exact pi |
| da6a684 | Table of the electron Z function (`electron_ztable.f90`), and fields in real space by matrix products | 41 → 0.07 s, 3.3 → 0.004 s |
| ca9177d | An optimization of gfortran 11 that leaves out output is turned off | |
| af10e3c, 3442ab9, a072c90 | Matrix fill, currents and their tables | 2.7 times faster |
| a0b3c6a, 0dd3c20 | Own threaded LU factorization for one rank (`lu_mod.f90`), for OpenBLAS | 1.35 times faster than `zgetrf` |
| e2ab2d0 | `nzeta_wdoti = 1` works with small k_perp ρ | It stopped |
| b32a1bd, b0688fc | Equilibrium and field lines | 3 times faster |
| 3ee1958 | Second flux surface average (now `fine_averages.f90`) | 18 times faster |
| 88ca363 | Conductivity of CQL3D distributions (`dist_kernel.f90`) | 20 times faster |
| 7c61f14 | Perlmutter, GNU: `-std=f2003` removed, because the code uses Fortran 2008. Not tested there | |

## 4 Structure (December 31)

| Commit | Change | Results |
|---|---|---|
| f0f83d6 | `ndisti2 = 1` read the distribution of ion 1 for ion 2 | Ion 2 with a CQL3D distribution |
| bb2b3f9 | Tests: several toroidal modes in DIIID-whistler | |
| 0d6d3fb | Copies of whole routines merged. The special equilibrium for Alcator C lower hybrid (`eqdsk_special`) removed | none |
| 45d682a, a4b303c, 96dba04, d787834 | Arrays and loops over the species (`xkt_sp(i, j, is)`) instead of one variable and one block of statements per species. The main program shrinks from 8500 to 6200 lines | none |

## 5 Symmetric operator (December 31 to January 1)

The conductivity used to be that of the point where the current flows. Its reactive part then absorbs or generates power:
-5.7 % of E\*.J in 529-JET-ql, -49 % in WHAM-mirror (error 1 of the audit). Derivation, measurements and open points are in
[symmetric_operator/](symmetric_operator/symmetric_operator.md). The default is still the old operator (`symmetric_op = 0`).

| Commit | Change | Results |
|---|---|---|
| 50ffa8d, 5815b58 | `symmetric_op = 1`: average with the conductivity at the point of the field. The curl and the artificial terms have a form that conserves power. The run prints a power balance | Emitted = absorbed power to 8 digits. The power of D in 529-JET-ql changed from 15 to 33 % at 64x64 |
| d944210 | The antenna current was divided by the complex frequency in the wave equation, not in the emitted power | With `xnuome` > 0: phase of the fields, power balance |
| 1aee202 | The antenna current is averaged over the grid cells | The antenna no longer depends on the grid, strap current within 7 % (31 % before). **All gold files.** 529-JET-ql (e, D, He3): 3.6, 18.3, 77.7 → 3.4, 22.0, 73.9 % |
| b846480, db5d5c7 | `symmetric_op` with `nzfun = 1`: gradients of B along the field line and the mirror force for Maxwellian ions (`gradient_z.f90`) | Error of the absorbed power against full orbits in 1D: 7 %, without these terms 23 % |
| 6d67016 | `symmetric_op`: no perpendicular field on the axis of a mirror for n = 0 | Electrons in WHAM-mirror with n = 0: 67 → 8 % |
| ad8b1a6 | Ubuntu 24.04 | |

## 6 Corrections of the audit (January 1)

They apply to all settings of `symmetric_op`, each with the gold files that it changed. The numbers of the errors are those
of the audit and are used in the notes on the symmetric operator.

| Commit | Error | Change | Results |
|---|---|---|---|
| 06153d5 | 6 | The sum over toroidal modes was scaled to `prfin`/R₀ | DIIID-whistler 0.60 → 1.03 MW for 1 MW. In a mirror it was not scaled at all |
| e0e67c3 | 7 | Integrals over rho are sums over the bins. The trapezoidal rule lost half of the first and last one | Integrated power relative to the total in 529-JET-ql: 1.09, 1.11, 1.02 → 1.00 |
| fef38f8 | 8 | Flux surface averages: grid points are in the centre of their cells, not at the corner | Integrated profiles were 1 to 2 % too small in JET, 11 % (volume) and 20 to 24 % (ions) in WHAM |
| 94aaa88 | 2 | Factor √(B/B_mid) in the mapping of B, C, E and F to the midplane (Jaeger 2006, Eq. 23) | They were too small: D 22 %, e 5 %, He3 4 % in 529-JET-ql; e 47 %, D 29 % in WHAM |
| 7cba8e1 | 3 | The toroidal field has the sign of F in the g-file. φ of AORSA is opposite to that of a g-file | For F > 0 the field was reversed, which is another plasma. Nothing changes for F < 0. New test 529-JET-reversed |
| 510d936 | 5 | Gradient of B along B from the field in tokamaks too. The old formula was centred at Z = 0 | Its error for ρ > 0.1: 32 to 43 % → 1 to 4 %. D in 529-JET-ql 22.2 → 21.1 % |
| 21d5c5f | 4 | Broadening of the ion resonances (`symmetric_op = 0`): with the sign of k_par l b·∇B, and for each harmonic | The direction was wrong in half of the plane. For the same field: D 1.32 → 1.17, He3 0.89 → 1.05 relative to the old power |
| 7334aa8 | | Volume integrals count the first column of the grid fully | WHAM absorbed 106 kW for `prfin` = 100 kW |
| 33f8ca0, 89c3712 | | Mode sum: toroidal modes above \|n\| = 50 had the weight 0, without a message | |
| 40019fa, ff2978e | | Viscosity and flow: minor radius from the magnetic axis, missing factors of R₀ | Largest toroidal flow in 529-JET-ql: 5e9 → 1.3e5 m/s |
| fe5d15b, d0a51e3, e73a9ff | | Driven current: minor radius from the axis, and integral over the area without the factor R | See 85e5f77 |
| bb9ee93 | | Field-line integral starts at the grid point | Its error against the g-file: 7.9 → 1.4 % in 529-JET-ql |
| a57859e, 699e81f | | Density outside of the plasma: ion 5 used the minimum of ion 6; 0/0 without an edge density | |
| 3c32f51 | | Single pass absorption only inside the plasma, and between 0 and 1 | It was -173 for the fast wave in 529-JET-ql |
| 409031b | | Labels: powers and forces that are integrals over R and Z are per radian | |
| 7cb4e3d | | Quasilinear coefficients: nearest midplane velocity bin, not the one below | Quasilinear power over `wdot` in 529-JET-ql: 0.78, 1.20, 1.30 → 0.84, 1.18, 1.23 |
| 8e1590f | | Negative B and F are kept. Setting them to zero added power, more on a finer mesh | The same: → 0.82, 0.97, 1.00 |

## 7 Gradient terms in `wdot`, and level B (January 1)

| Commit | Change | Results |
|---|---|---|
| ff3c78e | `wdot` and B, C, E, F have the gradients of B too, for Maxwellian ions with `symmetric_op > 0` and `nzfun = 1` (`ql_gradient.f90`) | E\*.J and `wdot` in 529-JET-ql: D 25.7 and 25.6, He3 69.1 and 68.2 % (88.5 before) |
| e200c8f | `rant = 0` uses `psiant`, as documented | It stopped in every tokamak |
| fc57535, 9f88809 | `examples/JET-minority`: hydrogen minority in JET, which converges with the number of modes | |
| bb84503 | `symmetric_op = 2` (level B): Bessel functions of both modes for Maxwellian ions, by iteration (`level_b.f90`) | E\*.J and `wdot` agree at the higher harmonics. D in WHAM-mirror: 88 and 867 % → 89.8 and 89.0 % |
| 89aa91c | `symmetric_op` on several ranks | |
| d17dfcd | `upshift` also acts on the gradient terms and on `use_new_wdot` | Only with `upshift` other than 1 |
| 3d35548 | Tests JET-minority-sym and 529-JET-cql3d-sym | |
| 8e95160 | Independent checks in `test/physics`: full orbits in 1D, and a second solver | Agreement of the fields with the code: 5e-5 |
| 9614858 | The symmetric operator does not need artificial absorption: `delta0 = 0` | |
| 427c88a | Derivation from the Vlasov equation, with a numerical check of its equations | |

## 8 Inputs, outputs and plots (January 1 and 2)

The results do not change, except where noted. Full-precision dumps of the ten test cases are bitwise the same as before
these changes, and agree to 1.8e-9 with a CQL3D distribution.

| Commit | Change | Results |
|---|---|---|
| 13ce750 | 84 inputs removed that had no effect or only one possible value. `nphi_number` and `signbz` follow from other inputs, `nprow` and `npcol` are optional. The run stops with a list of all mistakes in the input. `python/update_input.py` converts old files | Old input files have to be converted once |
| 24fd1f6 | Slowing-down ions (`eta_slo`), `nzfun = 2` and `3`, `odd_order` and `z2_electron = 2` removed, with the slow routines that only they used and 450 MB of tables. The last commit that has them is 13ce750 | |
| da2e6e6 | `aorsa2d.nc`: all results in double precision, for every toroidal mode | [outputs.md](outputs.md) |
| a49ca3f | CQL3D distribution read by one module (`cql3d_input.f90`) and sent to all ranks with all digits. The density of CQL3D was integrated with the pitch angles of the first surface, and `enorm_factor > 0` used the mean energies of the first time step | The two errors had no effect in the tests |
| c4417ab | Sum over toroidal modes in memory (`mode_sum.f90`). It failed for `nphi_array` = 1, 0, was multiplied by 0 with `prfin = 0`, and used fields with 5 digits | Powers of the sum in DIIID-whistler change by 3.5e-4 |
| c4417ab | `out_cql3d.coef1` and `coef2` are binary files in the format `CQLRDC01` of CQL3D_turbo. With `enorm_factor > 0` the head had the wrong velocity | CQL3D_turbo reads them without a change of its input |
| c4417ab | The tests compare `aorsa2d.nc` with `gold.nc` | |
| 9fb25ff | Plots, terminal output and files for other programs (VTK, `bharvey_3d`, `naoto_2d`) in Python. The old `bharvey_3d` had the wrong scale of E₋ and of the plasma current | |
| 87e1d9f | PGPLOT and all text output removed. `read_solution` reads the modes from an earlier `aorsa2d.nc` | The log is standard output |
| 30aae67 | Documentation of the inputs rewritten, with a test | |
| 85e5f77 | Driven current: the electron temperature was compared in joules, so the current was always zero | 7.5 kA in 529-JET-ql, before 0 |
