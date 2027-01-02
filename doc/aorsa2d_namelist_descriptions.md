# Inputs of AORSA2D

The file `aorsa2d.in` has the namelist group `&aorsa2din`, and for `iprofile = 5` or `6` also the group `&state`. Inputs
that are not given have the default value. `src/aorsa2din_mod.f90` declares and checks all of them. The run stops with a
list of all mistakes, for example inputs that do not exist any more.

Files for older versions: `python/update_input.py OLD NEW` takes out the inputs that were removed, keeps comments and
layout, and says what needs a look. `test/check_inputs.py` checks that this page, the source and that script agree.

The smallest useful input has `nmodesx`, `nmodesy`, `eqdsk`, `freqcy`, `nphi_array`, the species and their profiles, and
the position of the antenna. The cases in `test/` and `examples/` are good starting points: `examples/JET-minority`
(tokamak), `test/WHAM-mirror-sym` (mirror), `test/529-JET-cql3d` (distribution from CQL3D).

Contents: [Grid](#grid-and-processes) · [Equilibrium](#equilibrium) · [Wave and antenna](#wave-and-antenna) ·
[Strap array](#toroidal-array-of-straps) · [Species](#species) · [Profiles](#profiles) · [Group state](#group-state) ·
[Conductivity](#conductivity) · [Power and coefficients](#absorbed-power-and-quasilinear-coefficients) ·
[Current and flow](#driven-current-and-flow) · [Dispersion relation](#dispersion-relation)

## Grid and processes

| Input | Default | Meaning |
|---|---|---|
| `nmodesx` | 128 | Number of Fourier modes in R, and of grid points. Fast for products of small primes. At most `nmodesmax` in `src/size_mod.f90` |
| `nmodesy` | 128 | The same in Z (`mmodesmax`) |
| `nprow` | 0 | Rows of the process grid. `nprow*npcol` has to be the number of MPI ranks. 0: the most square grid is chosen |
| `npcol` | 0 | Columns of the process grid |
| `rwleft` | 0.0 | R of the left side of the box (m). Without `rwleft`, `rwright`, `ybottom` or `ytop` (0), that side is put just outside of the last closed flux surface. In a mirror `rwleft = 0` is the axis |
| `rwright` | 0.0 | R of the right side (m) |
| `ybottom` | 0.0 | Z of the lower side (m). In a mirror the box must not extend beyond the throats: the field lines are followed to its edge |
| `ytop` | 0.0 | Z of the upper side (m) |
| `nboundary` | 1 | 1: E = 0 outside of the flux surface `psilim`. 0: E = 0 at the edge of the box |
| `psilim` | 0.99 | Normalized poloidal flux (of rho² if `n_prof_flux = 1`) of the boundary for `nboundary = 1` |
| `rhomax` | 1.0 | End of the rho mesh of the flux surface averages. The mesh has `nmodesx/2` points |

## Equilibrium

| Input | Default | Meaning |
|---|---|---|
| `eqtype` | 'tokamak' | `'tokamak'` or `'mirror'`. A mirror has no toroidal field, R = 0 is the left side of the box, and rho = sqrt(psi) |
| `eqdsk` | 'g1080408021.txt' | Name of the g-file, in the run directory. The signs of the current and of the toroidal field are taken from it |
| `n_prof_flux` | 0 | Radial coordinate rho: square root of the normalized poloidal flux (0), or of the toroidal flux for rho < 1 (1) |
| `nsmooth` | 4 | Number of times that the derivatives of B are smoothed. 0: not smoothed |
| `qavg0` | 1.0 | Safety factor of the collisional poloidal viscosity. Only for the flow calculation |

## Wave and antenna

The antenna is a sheet of current in the poloidal plane. Its amplitude along phi is exp(i n phi). The fields are
calculated for the current given here and then scaled to `prfin`.

| Input | Default | Meaning |
|---|---|---|
| `freqcy` | 3.2e7 | Frequency (Hz) |
| `nphi_array` | (none) | Toroidal mode numbers n. Each one is a full calculation, all go to `aorsa2d.nc`. With several modes the run also makes the sum over them, with the weights of the [strap array](#toroidal-array-of-straps) |
| `prfin` | 0.0 | Absorbed power to which fields, powers and coefficients are scaled (W). 0: not scaled. With several modes the sum is scaled to it |
| `norm` | 1 | Power that is set equal to `prfin`: E\*.J (1), `wdot` (2), or the one of the quasilinear coefficients B and C (3) |
| `i_antenna` | 1 | Current along the strap, with the distance d from its middle: the Gaussian exp(-(2 d/`antlen`)²) (0), or cos(k0 `antlc` d) for d < `antlen`/2 (1) |
| `nant` | 1 | Number of straps in the poloidal plane, at most 8 |
| `yant` | 0.0 | Z of the middle of each strap (m): `nant` values |
| `phaseant` | 0.0 | Phase of each strap (radians) |
| `ampant` | 1.0 | Amplitude of each strap |
| `antlen` | 1.0 | Length of a strap (m) |
| `antlc` | 0.0001 | Speed of light over the phase velocity of the current along the strap. 0: constant current |
| `rant` | 0.0 | R of the antenna (m). 0: it is at `psiant`. With `curved_ant` the antenna is on the flux surface of the grid point next to `rant`, so it moves with the grid by up to half a cell. Several toroidal modes need `rant > 0` |
| `curved_ant` | .true. | The antenna follows a flux surface. .false.: it is vertical |
| `psiant` | 0.95 | Normalized flux of the antenna if `rant = 0` |
| `dpsiant0` | 0.05 | Thickness of the current sheet, in normalized flux, or in m with `curved_ant = .false.`. It may be smaller than a grid cell: the current is averaged over each cell |
| `antang` | 0.0 | Angle between the current and the poloidal direction (degrees) |
| `curdnx` | 1.0 | Current in R (A per m of toroidal length). Only the ratios of the three matter if `prfin > 0` |
| `curdny` | 1.0 | Current in Z |
| `curdnz` | 1.0 | Current in phi |

## Toroidal array of straps

Weights of the modes in the sum, if `nphi_array` has several values. `aorsa2d.nc` has them as `antenna_weight`.

| Input | Default | Meaning |
|---|---|---|
| `nstrap` | 4 | Number of straps along phi, at most 12. They have to fit on the circumference |
| `xlt` | 0.2 | Width of a strap (m) |
| `wd` | 0.5 | Distance between the middles of two straps (m) |
| `phase_array` | 0.0 | Phase of each strap (degrees): `nstrap` values |

## Species

Electrons and up to six ion species. Ion 1 has no density input: its density follows from charge neutrality. Species
with density 0 are left out.

| Input | Default | Meaning |
|---|---|---|
| `amu1` | 2.0 | Mass of ion 1 over the mass of hydrogen. Ion 2: `amu2` = 1.0. Ions 3 to 6: `amu3` `amu4` `amu5` `amu6` = 12.0 |
| `z1` | 1.0 | Charge number of ion 1. Ion 2: `z2` = 1.0. Ions 3 to 6: `z3` `z4` `z5` `z6` = 6.0 |
| `ndisti1` | 0 | Distribution of ion 1: Maxwellian (0), or from the CQL3D file `netcdf_file1` (1). Conductivity and `wdot` then use it. Such a species has no gradient terms and level A of `symmetric_op`. Do not use it with an anisotropic distribution in a mirror yet, see the known bugs in `CLAUDE.md` |
| `ndisti2` | 0 | The same for ion 2 and `netcdf_file2` |
| `netcdf_file1` | 'phillips_nstx3.5.2.nc' | netCDF file of CQL3D with the distribution `f`. The last time step is used |
| `netcdf_file2` | 'phillips_nstx3.5.2.nc' | The same for ion 2 |
| `enorm_factor` | 0.0 | 0: the velocity mesh of CQL3D. > 0: the mesh ends at this factor times the largest energy of CQL3D. Also for the quasilinear coefficients |

## Profiles

| Input | Default | Meaning |
|---|---|---|
| `iprofile` | 3 | 1: Gaussian in psi. 2: parabola in psi. 3: edge + (axis - edge) (1 - rho^beta)^alpha. 5: from the group `&state`, with an edge layer outside. 6: from `&state` only |
| `xn0` | 3.11e19 | Density of the electrons on the axis (1/m³) |
| `xn2` | 0.0 | Density of ion 2 on the axis (`iprofile = 3`). Ions 3 to 6: `xn3` `xn4` `xn5` `xn6` |
| `eta` | 0.0 | Density of ion 2 over that of the electrons (`iprofile = 1`, `2`, `5`, `6`) |
| `eta3` | 0.0 | The same for ions 3 to 6 (`iprofile = 1`, `2`): `eta3` `eta4` `eta5` `eta6` |
| `xnlim` | 0.0 | Density of the electrons at the edge (1/m³). Ions 2 to 6: `xn2lim` `xn3lim` `xn4lim` `xn5lim` `xn6lim` |
| `alphan` | 1.0 | Exponent alpha of the electron density (`iprofile = 3`). Ions 2 to 6: `alphan2` `alphan3` `alphan4` `alphan5` `alphan6` |
| `betan` | 2.0 | Exponent beta of the electron density. Ions 2 to 6: `betan2` `betan3` `betan4` `betan5` `betan6` |
| `te0` | 4290.0 | Temperature of the electrons on the axis (eV) |
| `ti0` | 7070.0 | Temperature of ion 1 on the axis (eV). Ions 2 to 6: `ti02` `ti03` `ti04` `ti05` `ti06` |
| `telim` | 0.0 | Temperature of the electrons at the edge (eV) |
| `tilim` | 0.0 | Temperature of ion 1 at the edge (eV). Ions 2 to 6: `ti2lim` `ti3lim` `ti4lim` `ti5lim` `ti6lim` |
| `alphate` | 1.0 | Exponent alpha of the electron temperature |
| `alphati` | 1.0 | Exponent alpha of the temperature of ion 1. Ions 2 to 6: `alphati2` `alphati3` `alphati4` `alphati5` `alphati6` |
| `betate` | 2.0 | Exponent beta of the electron temperature |
| `betati` | 2.0 | Exponent beta of the temperature of ion 1. Ions 2 to 6: `betati2` `betati3` `betati4` `betati5` `betati6` |
| `psipne` | 0.5 | Width of the Gaussian in psi (`iprofile = 1`) |
| `psimol` | 1.0 | Not 1: the profiles get the factor 1/(1 + (psi/`psimol`)^16) (`iprofile = 2`, `3`) |
| `scrape` | 100.0 | Decay length of density and temperature in rho outside of the plasma (`iprofile = 3`, `5`) |
| `nmin` | 1.0e18 | Density of the electrons far outside (1/m³). The ions have it in proportion to their density at the edge |
| `Temin` | 0.015 | Temperature of the electrons far outside (keV, `iprofile = 5`) |

## Group state

Profiles for `iprofile = 5` and `6`. The names are those of the plasma state of SWIM, of which only these four are read.

| Input | Default | Meaning |
|---|---|---|
| `S_nrho_n` | 0 | Number of points in rho, 2 to 181 |
| `S_rho_n_grid` | 0.0 | rho, increasing. Density and temperature are on the same points |
| `S_n_s` | 0.0 | Density (1/m³): `S_n_s(:, 0)` electrons, `S_n_s(:, 1)` to `S_n_s(:, 6)` ions |
| `S_T_s` | 0.0 | Temperature (keV), in the same way |

## Conductivity

| Input | Default | Meaning |
|---|---|---|
| `isigma` | 1 | 1: hot plasma, all orders in the gyroradius. 0: cold plasma |
| `lmax` | 5 | Largest harmonic of the ions. Also the largest order of the Bessel functions, so it has to be larger than the highest harmonic that absorbs |
| `lmaxe` | 1 | The same for the electrons |
| `symmetric_op` | 0 | 0: the conductivity at the point where the current is. 1: average of this with the conductivity at the point of the field. The reactive part then absorbs no power, and the curl and the artificial terms conserve power. 2: as 1, with the Bessel functions of both modes for Maxwellian ions, so that E\*.J and `wdot` agree for each ion species; solved by iteration, 3 to 10 times as long. Recommended: 2 for mirrors and wherever ions absorb at the second or a higher harmonic, 1 for the first harmonic. See `doc/symmetric_operator/symmetric_operator.md` |
| `nzfun` | 1 | `symmetric_op = 0`: Z function broadened by the gradient of B (Brambilla) (1), or not (0). `symmetric_op > 0`: gradients of B along the field line for Maxwellian ions (1), or not (0) |
| `z2_electron` | 0 | 1: Landau damping of the electrons (harmonic 0) from a table that includes the change of k_par along the field line |
| `upshift` | 1 | k_par of a mode. 1: its component along B. 0: n/R for all. -1: n/R above `xkperp_cutoff`. -2: as 1, but not too close to 0 |
| `nkperp` | 201 | Points in k_perp of the tables for distributions from CQL3D |
| `xnuome` | 0.0 | Collision frequency of the electrons over omega. Ignored without a message unless the profiles come from `&state`: with `nboundary = 1` it applies to `iprofile = 5` and `6`, with `nboundary = 0` only to `iprofile = 5` outside of the plasma |
| `xnuomi` | 0.0 | The same for the ions |
| `delta0` | 0.0 | Artificial absorption of short waves, for `symmetric_op = 0` about 1e-4. It is added for each species. Leave it at 0 with `symmetric_op > 0` |
| `damping` | 0.0 | Artificial conductivity of the electrons along B for k_perp above `xkperp_cutoff` (order 100) |
| `xkperp_cutoff` | 0.75 | k_perp of `damping` and of `upshift = -1`, as a fraction of the largest k_perp of the grid |
| `anti_alias` | .false. | Modes above 2/3 of the largest mode number are removed from the solution |
| `read_solution` | .false. | Do not solve the wave equation, read the modes from `solution.nc`. This is the `aorsa2d.nc` of an earlier run with the same grid, which has all values of `nphi_array`. To repeat the power or the coefficients with other settings |

## Absorbed power and quasilinear coefficients

E\*.J is always calculated. These inputs are for `wdot`, which has only the resonant particles and is positive, and for
the quasilinear coefficients B, C, E and F.

| Input | Default | Meaning |
|---|---|---|
| `nzeta_wdote` | 51 | Points in the argument of the Bessel functions, for the electrons. 1: no interpolation (slow). 0: no `wdot` and no coefficients |
| `nzeta_wdoti` | 51 | The same for the ions |
| `use_new_wdot` | .false. | .true.: `wdot` with the non-resonant terms too. Only for Maxwellian species and `symmetric_op = 0` |
| `nuper` | 65 | Points in u_perp of the coefficients |
| `nupar` | 129 | Points in u_par. Odd with a distribution from CQL3D |

## Driven current and flow

| Input | Default | Meaning |
|---|---|---|
| `zeffcd` | 2.5 | Zeff in the current drive efficiency of Ehst and Karney |
| `ftrap` | 1 | Effect of trapped particles on the driven current: yes (1) or no (0) |
| `taue` | 0.05 | Energy confinement time (s) from which the flow calculation takes the diffusion |

## Dispersion relation

Only for the plots of the dispersion relation.

| Input | Default | Meaning |
|---|---|---|
| `ydisp` | 0.0 | Z (m) at which the determinant D(R, k_R) is calculated |
| `xkydisp` | 0.0 | k_Z (1/m) for it |
| `xkx_ono` | -30.0 | k_R (1/m) for the electrostatic dispersion relation of Ono |
| `xky_ono` | 0.0 | k_Z (1/m) for it |
