# Audit of AORSA2D against its references

Comparison of the code with the papers in `doc/papers`, mainly Jaeger 2001 (wave equation) and Jaeger 2006 (quasilinear operator), December 2026. The basic equations are implemented correctly. The errors are in how they are applied to an inhomogeneous plasma, in the mapping to the midplane, and in sums and averages.

**The most important finding is the one-point conductivity (error 1).** It has its own note, `symmetric_operator.md`, and a correction for one process (`symmetric_op`), which with `nzfun = 1` replaces the broadening of error 4 by the exact integral in the matrix and the currents. Errors 2 to 8 and the smaller errors were corrected in January 2027, each in its own commit, also for `symmetric_op = 0`. The effect is described below.

Line numbers are those of commit 484d4fc. Powers were measured before the antenna current was averaged over the grid cells (1aee202), which changed all cases, so they do not match the gold files exactly. Evidence: **M** measured with a patched copy or a separate program, **D** derived, **R** only read in the source. Bugs already listed in `CLAUDE.md` are not repeated.

## Errors

| | Error | Where | Effect | | State |
|---|---|---|---|---|---|
| 1 | The conductivity is evaluated at the observation point only, so its reactive part absorbs power | `wave_solver.f90:431` | False power -5.7 % of E\*·J in 529-JET-ql, -49 % in WHAM-mirror. The power of D in 529-JET-ql changes from 15 to 33 % at 64x64 modes | M | `symmetric_op = 1` |
| 2 | Factor √ψ missing when B, C, E and F are mapped to the midplane (Jaeger 2006, Eq. 23) | `ql_operator.f90:369`, `add_point` | Quasilinear power too small: D 22 %, e 5 %, He3 4 % in 529-JET-ql; WHAM e 47 %, D 29 % | M | **corrected** |
| 3 | The sign of F = R B_φ is dropped. For F > 0 the toroidal field is reversed | `eqdsk_setup.f:781-782`, `aorsa2dMain.F:2388` | Another plasma, see below. Of the test cases, only DIIID-helicon has F > 0 | M | **corrected** |
| 4 | The broadening of ion resonances uses \|Ω′\| and \|l\|, so its direction is wrong in half of the plane | `zfun_vec.f90`, `sigma.f` (`broadening`), `ql_kernel.f90:399` | For the same field in 529-JET-ql, D 704 kW. With the right sign 985 kW, without broadening 974 kW | M | **corrected** |
| 5 | The gradient of B along **b** is centred at Z = 0, not at the magnetic axis | `aorsa2dMain.F:2594` | Error of the gradient 79 % (rms) for ρ < 0.1, 36 % for ρ = 0.3-0.6. Power split changes by up to 1.3 %, quasilinear power of D by 4 % | M | **corrected** |
| 6 | The sum over toroidal modes is scaled to `prfin` / R₀ instead of `prfin` | `aorsa2dSum.f90:191` | DIIID-whistler: E\*·J is 0.60 MW for `prfin` = 1 MW, and 1.03 MW without the factor | M | **corrected** |
| 7 | The radial integral applies the trapezoidal rule to sums over bins, so it loses half of the first and last bin | `aorsa2dMain.F:6029`, `rhograte` | Integrated quasilinear power 6 % (He3) and 2 % (e) too small in 529-JET-ql, 10 % (D) in WHAM | M | **corrected** |
| 8 | The weights of the flux surface averages are shifted by half a cell | `rf2x_setup2.f:436, 444` | Integrated profiles 1 to 2 % too small in 529-JET-ql, 11 % (volume) and 20 to 24 % (ions) in WHAM. Total powers do not change | M | **corrected** |

### Error 6

With the factor removed, DIIID-whistler absorbs 0.97 MW (sum over the torus, `total_3d`) for `prfin` = 1 MW, before 0.57 MW. In a mirror R₀ = 0, so the sum was not scaled at all: WHAM-mirror-sym had 0.6 kW instead of 100 kW, now 99.6 kW. In both, the integral `total_3d` had the error of `total` (see the smaller errors) and left out the last of the 200 toroidal intervals. With that corrected too, WHAM-mirror-sym has 100.00 kW. DIIID-whistler still has 0.97 MW, because the fields come from `fpm` with 5 digits and the reactive power is 4e4 times the absorbed power. Its table in `out_swim`, from the powers of the modes, has 1.000 MW.

### Error 7

The flux average of a bin and its volume belong to the interval from `rhon(n)` to `rhon(n+1)`, so the integral is the sum over the bins before. The trapezoidal rule left out half of the first bin and added half of the one beyond the last surface. That one is mostly outside of the plasma, and its average is a copy of the last one inside. The error was larger than estimated above: E\*·J integrated over ρ, relative to the sum over the grid points with ρ < 1:

| | e | D | He3 or second ion |
|---|---:|---:|---:|
| 529-JET | 1.12 | 1.09 | 1.00 |
| 529-JET-ql | 1.09 | 1.11 | 1.02 |
| DIIID-whistler | 2.56 | 1.87 | 1.86 |
| WHAM-mirror | 0.94 | 0.98 | |
| All, corrected | 1.00 | 1.00 | 1.00 |

### Error 8

Grid point i is in the centre of cell i, at (i - 1/2) Δx. The weights (`flux_weights` in `rf2x_setup2.f`) had it at the corner. They also left out the outermost cells, and in a mirror the first column is next to the axis. Now all cells are included, with the values of the outermost points beyond them. Power integrated over ρ, relative to the sum over the grid points with ρ < 1 (with error 7 corrected):

| | e | First ion |
|---|---:|---:|
| 529-JET, before → now | 0.992 → 0.998 | 0.989 → 1.004 |
| 529-JET-ql | 0.984 → 0.995 | 0.983 → 0.998 |
| WHAM-mirror | -0.27 → 1.03 | 0.57 → 0.998 |
| DIIID-whistler (16x16) | 0.52 → 0.61 | 0.68 → 0.79 |

In DIIID-whistler much of the power is at the plasma boundary, which the interpolation moves across ρ = 1. A similar error remains in the volume: ρ has a kink at the separatrix, and the interpolation smooths it. In JET the volume is 1.0 % (64x64) and 2.1 % (32x32) too large, compared with the g-file. Before, the shift hid part of this (0.5 and 0.9 %). In WHAM the volume is now 2 % below the sum over the grid points, before 19 %.

### Error 2

Corrected in `add_point`. The factor follows from the number of local velocity mesh points in a midplane bin. Quasilinear power over `wdot` (sums over all grid points; 33 x 65 velocity mesh of the tests):

| | e | D | He3 |
|---|---:|---:|---:|
| 529-JET-ql, before | 0.71 | 0.87 | 1.20 |
| 529-JET-ql, corrected | 0.75 | 1.12 | 1.27 |
| WHAM-mirror, before → corrected | 0.12 → 0.22 | 0.50 → 0.69 | |

In WHAM half of the power of D and most of that of the electrons is at ρ > 1, where there are no coefficients. Inside ρ = 1 the ratio for D is 1.01 → 1.39.

**The ratios above 1 come from something else:** `ql_myra_write` sets negative B and F to zero after the flux surface average. The sum over modes is not positive at every velocity, and a finer velocity mesh resolves more of the negative parts, so the added power grows with the mesh. Without this step, and only inside ρ = 1, the corrected ratios go to 1:

| Velocity mesh | JET e | JET D | JET He3 | WHAM D |
|---|---:|---:|---:|---:|
| 33 x 65, as in the code | 0.75 | 1.12 | 1.27 | 1.39 |
| 129 x 257, as in the code | 0.96 | 1.54 | 1.89 | 1.77 |
| 33 x 65, negative values kept | 0.73 | 0.91 | 1.00 | 1.05 |
| 65 x 129, negative values kept | 0.82 | 0.97 | 1.03 | 1.02 |
| 129 x 257, negative values kept | 0.88 | 1.01 | 1.03 | 1.01 |

This step is no longer in the code since January 2027, because CQL3D accepts negative values. "As in the code" in the table means before that. An AORSA source of 2014 has the factor √ψ, but commented out (`factor = 1.0`).

### Error 3

AORSA's coordinates (R, Z, φ) are right-handed, so its φ is opposite to that of a g-file (R, φ, Z), and F has to enter as -F. The code used |F|:

- **F < 0** (JET, DIIID-whistler): right, and unchanged to the last digit by the correction.
- **F > 0** (DIIID-helicon): B_φ was reversed. This is the same as turning the plasma and the antenna upside down. Reversing F in the g-file changed nothing in the output.

Two lines had to change: F → -F in `eqdsk_setup.f`, and in `aorsa2dMain.F` Ω was multiplied by the sign of B₀, although **b** and the rotation matrix already have the direction of B. With only the first, the two reversals cancel: the result is the old one for the opposite sign of `nphi`, apart from the signs of E_φ and E_β.

Test: 529-JET-ql with F reversed, against the mirrored equilibrium and antenna in the code before the correction. Geometry and B agree exactly. Difference of the fields (rms; `delta0 = 0.03` to suppress waves that the grid does not resolve):

| | E_R | E_Z | E_φ |
|---|---:|---:|---:|
| Corrected | 7 % | 5 % | 5 % |
| Before | 183 % | 53 % | 199 % |

The power of e, D and He3 is 31.8, 31.8 and 36.5 %, in the mirror image 31.8, 31.8 and 36.4 %. The remaining differences are not explained in detail. The Nyquist mode, which the code has for +k only, and the radial position of the antenna are not mirrored, and errors 4 and 5 depend on the side of the midplane. With the `delta0` of the test case the fields are not resolved and differ by 40 to 50 %.

The new test case 529-JET-reversed (16x16) has F > 0.

The sign of psi in the g-file does not change the plasma, but it decides what the sign of `nphi` means: `nphi` > 0 is in the direction of the plasma current if psi increases outwards (all test cases), otherwise against it (D).

### Error 5

Tokamaks now use **b**·∇B from the derivatives of B on the grid, as mirrors did before. (`igeom = 2` cannot run and keeps the old form.) Difference from **b**·∇B of the g-file (rms, 64x64, with the smoothing that the code applies):

| ρ | 0 to 0.1 | 0.1 to 0.3 | 0.3 to 0.6 | 0.6 to 0.95 |
|---|---:|---:|---:|---:|
| Before | 76 % | 43 % | 32 % | 40 % |
| Corrected | 21 % | 4 % | 2 % | 1 % |

The rest near the axis comes from smoothing the absolute value, which is zero on a line through the axis. With the sign (error 4) it is 3 %, 3 %, 2 % and 1 %.

The power of D changes from 17.3 to 16.8 % in 529-JET and from 22.2 to 21.1 % in 529-JET-ql, He3 the other way. DIIID-whistler changes by less than 1e-3.

### Error 4

Along the orbit, ω - lΩ changes by -lΩ′v_par t. With x = k_par α t, the exponent of the time integral is -¼ x²(1 + γx)² with

γ = -lΩ′ / (2α k_par²),

so the gradient widens the resonance where k_par and -lΩ′ have the same sign, and narrows it where they do not. Now γ has this sign, and every harmonic (+l and -l) has its own. This applies to the matrix, the currents, `wdot` and the quasilinear coefficients, also for species with a CQL3D distribution. Before, `wdot`, the coefficients and the CQL3D species used l = 1 for all harmonics. The lower limit γ = 0.01 had no direction and is removed, so without gradients (`nzfun = 0`, l = 0) there is no broadening at all.

Checks:

- Against the integral over t, for both signs of k_par: rms error of Z, 1 + ζZ and ζ(1 + ζZ) for ζ = -3 to 3, in this order. "Before" is for the half of the cases that had the wrong direction. The other half was as good as now.

| \|γ\| | Widening, before | Widening, now | Narrowing, before | Narrowing, now |
|---|---:|---:|---:|---:|
| 0.01 | 3, 6, 7 % | 1, 2, 2 % | 3, 6, 7 % | 1, 2, 3 % |
| 0.03 | 10, 17, 21 % | 2, 5, 6 % | 10, 17, 22 % | 3, 7, 10 % |
| 0.1 | 37, 60, 71 % | 5, 13, 15 % | 64, 80, 75 % | 58, 72, 57 % |
| 1 | 13, 223, 38 % | 13, 35, 38 % | 54, 174, 100 % | 54, 137, 100 % |

- Brambilla's formula is good for widening, and for narrowing only up to \|γ\| of about 0.05. That is a limit of the approximation (`symmetric_op = 0`). `gradient_z.f90` does not have it.
- All eight combinations of the signs of l, k_par and Ω′ against `gradient_z.f90` for a vanishing mirror force: the sign in the kernel is right in each.
- The kernels and the routines in `sigma.f` and `mets2aorsa.f90` agree to 1.4e-9 in four cases.

Effect for the same field (`read_solution`, `wdot` in units of the value before):

| | D, without broadening | D, now | He3, without broadening | He3, now |
|---|---:|---:|---:|---:|
| 529-JET-ql | 1.32 | 1.17 | 0.89 | 1.05 |

This is less than the estimate in the table above (704 to 985 kW), which was made before error 5 was corrected. With the new fields the share of D in E\*·J goes from 21.1 to 21.5 % in 529-JET-ql and from 16.8 to 17.1 % in 529-JET, and that of the electrons in WHAM-mirror from 16.7 to 18.8 %. Quasilinear power over `wdot`: D 1.19 to 1.20 and He3 1.28 to 1.30 in 529-JET-ql, D 0.69 to 0.58 in WHAM-mirror.

## Smaller errors

| Error | Where | | State |
|---|---|---|---|
| `total` counts the first column by half. In a mirror this column is inside the plasma: WHAM-mirror absorbs 106 kW instead of `prfin` = 100 kW. Now the sum over the grid points, as in the power balance. Powers in WHAM-mirror are 6 % smaller, tokamaks do not change | `aorsa2dMain.F:5111` | M | corrected |
| The bins of the midplane velocity are rounded down instead of to the nearest, a shift of half a bin. Quasilinear power over `wdot` in 529-JET-ql: 0.84 (e), 1.18 (D), 1.23 (He3), before 0.78, 1.20 and 1.30. WHAM-mirror: 0.25 and 0.54 (D). What was left above 1 came from setting negative B and F to zero, see below | `ql_operator.f90`, `midplane_bins` | R | corrected |
| Toroidal modes with \|n\| > 50 have the weight 0, without a message. Now the range follows `nphi_array`, up to 1023. DIIID-whistler with the modes -62 and -65 had no power in the sum | `aorsa2dSum.f90:23` | R | corrected |
| Minor radius `a` uses `x(i) - r0`, but `x` is already relative to r0. For viscosity and flow. ν\* and the flows change by factors | `aorsa2dMain.F:2336` | R | corrected |
| Minor radius `a` in the current drive efficiency is centred at Z = 0, as in error 5. No test shows this, because the driven current is always zero (`CLAUDE.md`). In a copy that calculates it, the total in 529-JET-ql changes by 3 %, the profile by up to 7 % | `aorsa2dMain.F:3474, 5488` | R | corrected |
| `xjtot` integrates the driven current density with the factor R. No test shows this, as above. In the copy that calculates the current: 7.49 kA in 529-JET-ql, before 21.6 kA. The integral over the flux surfaces is 7.55 kA | `aorsa2dMain.F:3834` | R | corrected |
| The equation for the poloidal flow has lost factors of R₀ (the version with them is commented out). Restored from the source before 3a2fdf5, in tokamaks only, because R₀ = 0 in a mirror. With them the units are right. The largest toroidal flow in 529-JET-ql goes from 5e9 to 1.3e5 m/s. The part with B₀ now has the sign of the toroidal field, which error 3 made necessary | `aorsa2dMain.F:3935, 3944` | R | corrected |
| The antenna current was divided by the complex frequency ω(1 + iν), if `xnuome` > 0, but not in the emitted power. | `aorsa2dMain.F:2403` | M | corrected (d944210) |
| Field lines start at the corner of a grid cell (+dx/2, +dy/2), but the result is stored at the grid point. Also, the ratio of midplane B to local B was a spline through the jump to 0 at ρ = 1. On a field line the midplane B is a constant. Error of the integral of dl/B (`dldb_tot12`) for ψ < 0.9 against the g-file (rms): 7.9 to 1.4 % in 529-JET-ql, 4.0 to 1.4 % in 529-JET | `eqdsk_setup.f:1179` | R | corrected |
| `nmin_sp` scales with the edge density of each species, so it is 0 where that is not given. Without any edge density (`xnlim = 0`, the default) it was 0/0: the ion densities outside ρ = `rholim` were NaN, and with them 10 arrays in `out38`. Now the mixture of the centre is used then. A single species without an edge density still has none outside, which is consistent: ion 1 makes the plasma neutral | `aorsa2dMain.F:1976` | R | corrected |
| Single pass absorption is integrated over the whole width of the grid. Now only over the plasma (ψ ≤ `psilim`). Also with \|Im k_perp\|, because the sign depends on the root of the dispersion relation: `spa_fast` was -173 in 529-JET-ql, and is 0.99 now | `aorsa2dMain.F:2433, 3104` | R | corrected |
| Slowing-down ions: σ_xz and σ_yz have the wrong sign for k_par < 0, because only \|k_par\| is used. No case has such ions. A separate program compared the routine with direct quadrature over the distribution for both signs of k_par: 0.3 % in the elements on the diagonal and σ_xz, and the sign is right | `slowDown.f:123` | D | corrected |
| Slowing-down ions: always the mass of an alpha particle, and the critical energy is 59 T_e instead of 33 T_e. It was the value for a pure hydrogen plasma. Now the critical speed is calculated from the densities, charges and masses of the ions 1 to 6 at each point (Stix), and does not depend on the mass of the fast ions: 33.0 T_e for alpha particles in D-T. In WHAM-mirror with 2 % fast deuterium of 25 keV (added for the test) their power changes by 3 % | `slowDown.f:298, 308` | D | corrected |
| The fields on the (ρ, θ) grid (`eplus_flux`, `eminus_flux`, `xkperp_flux`, `bmod_flux`) are taken half a cell away from their position, as in error 8. Found in January 2027. Error of B there: 1.2 % in 529-JET-ql, 9 % in WHAM-mirror, now below 0.01 %. Only for plots and `mchoi` | `aorsa2dMain.F:3100` | M | corrected |
| The mode sum integrates the driven current with the area times R/R₀, the main program with the area. In a mirror R₀ = 0, so the current became NaN. Found in January 2027. No effect in the tests otherwise, because the driven current is zero there | `aorsa2dSum.f90:290` | R | corrected |
| Wrong labels: "watts/m" for W, "antenna current". These powers and forces are integrals over R and Z only, so they are per radian: now W/rad and N/rad. The antenna current is the integral of \|J\| around the whole torus | output | R | corrected |

**Quasilinear power after all corrections.** `ql_operator.f90` used to set negative B and F to zero after the flux surface average. Quasilinear power over `wdot` (bins with ρ < 1) with this step, and without it, as it is now:

| Case | Velocity mesh | e, D, He3 | The same with negative B and F |
|---|---|---:|---:|
| 529-JET-ql | 33x65 | 0.84, 1.18, 1.23 | 0.82, 0.97, 1.00 |
| | 65x129 | 0.92, 1.37, 1.48 | 0.88, 1.00, 1.02 |
| WHAM-mirror (e, D) | 33x65 | 1.07, 1.09 | 0.83, 0.93 |
| | 65x129 | 1.31, 1.27 | 0.91, 0.96 |

So the operator is consistent with `wdot`, and the step added power that grows with the velocity mesh. It was removed, because CQL3D accepts negative values. Another Fokker-Planck code may need B and F ≥ 0.

## Inconsistencies inside the code

Each part may be justified, but together they prevent E\*·J, `wdot` and the quasilinear power from agreeing:

- The matrix uses the Z table with dk_par/dl for electrons. `wdot` uses the plain Z function.
- The quasilinear operator, and the matrix for CQL3D distributions, broaden all harmonics as if l = 1.
- `delta0` and the collisions in the core and in mirrors are in E\*·J, but not in `wdot`.
- For species with a CQL3D distribution, the matrix uses k_φ in U, the quasilinear operator the true k_par.
- Collisions of electrons apply only for ρ > 1 in tokamaks, those of ions everywhere.
- **`use_new_wdot` contains the one-point reactive terms.** It then agrees with E\*·J and hides error 1.
- **The discrete curl term does not conserve power.** With `delta0` and `damping` inside E\*·J, emitted minus absorbed power is exactly the power of the curl term: 2 % in 529-JET-ql, 67 % in WHAM-mirror.

## Differences from the papers

| Paper | Code |
|---|---|
| Frank 2022, Eq. 4: mirror force in the parallel motion | Only with `symmetric_op` and `nzfun = 1`, with the coefficient -1/4 (printed: +1/2) |
| Berry 2016: dk_par/dl for all harmonics | Electron table for l = 0 only, with limited range |
| Brambilla 1994, Smithe: broadening of k_par | Cut off with y₀ = 1.5, which is in no paper |
| Jaeger 2001: collocation with all modes | One Nyquist mode (+k only). E = 0 at the plasma boundary for all three components |
| Lau 2018: setup for helicon and whistler waves | Other defaults: `z2_electron = 0`, `use_new_wdot = .false.`, `lmax = 5`, `n_prof_flux = 0`, `nboundary = 1`, `scrape = 100` |
| Not in any paper | `damping` at high k_perp (multiplies all of σ_zz of the electrons by up to 501), `delta0`, `upshift` |

None of the papers discusses the symmetry of the operator, or compares emitted with absorbed power.

### Misprints in the papers, where the code is right

- Jaeger 2001, Eq. 16: σ₄ and σ₅ need the signed k_par.
- Jaeger 2006: element (2,1) in Eq. 12, the limits of the angle in Eq. 20 and 21, and the order of E₊ and E₋ in Eq. 8 and 13.
- Brambilla 1994, Eq. 12 is inverted.

## What agrees

| Part | How it was checked |
|---|---|
| Curl-curl coefficients, rotation matrix and its derivatives | D |
| Hot conductivity, Jaeger 2001 Eq. 15-16 | M: integral along the orbits, 2e-6 |
| Fields of the whole solver | M: separate Python program, 0.1 % for E_α and E_β and 0.8 % for E_b in 529-JET-ql; about 2 % in WHAM-mirror |
| Curl-curl applied to a smooth field | M: 0.2 to 0.9 % |
| Electron table with dk_par/dl, Berry 2016 Eq. A6-A9, and the sign of dk_par/dl | D |
| Local quasilinear operator and `wdot`, Jaeger 2006 Eq. 14-22, Berry 2016 Eq. B11 | D |
| B from psi (except for the sign of F), cold S, D, R, L, volumes and averages apart from errors 7 and 8 | D |
| Power scaling for one mode, emitted power, Poynting vector, Ehst-Karney efficiency, Coulomb logarithm, definitions of E₊ and E₋ | D |

The wave B has the opposite sign of ∇×E/(iω), and the Poynting vector compensates for it.

**Not checked:** `orbit.f`, `CQL3D_SETUP/`, `mets2aorsa.f90` in detail, the root finder in `fourier.f`, plots, and results on several toroidal modes beyond the total power.

## Order of corrections

1. **6, 7, 8 and `total`:** small changes, clear tests. They change the gold files of sums and averages.
2. **2:** one line. Changes all coefficients for CQL3D.
3. **3:** two lines. Needs a test case with F > 0 that is better than DIIID-helicon, whose fields are nearly zero.
4. **1, 4 and 5 together:** the symmetric operator, which uses the exact gradient with its sign, makes 4 and 5 unnecessary for the matrix. Before it can be the default, it needs several processes, and a converged test case to compare with. `wdot` and the quasilinear operator still have errors 4 and 5. All open points are at the end of `symmetric_operator.md`.
