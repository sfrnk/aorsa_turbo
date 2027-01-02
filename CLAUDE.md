# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

AORSA2D solves for the RF wave electric field in a 2D magnetized plasma cross-section (tokamak or mirror) with an
all-orders hot-plasma conductivity, then computes power absorption, driven current and quasilinear diffusion
coefficients. It is MPI Fortran and uses ScaLAPACK, netCDF and PGPLOT (or giza).

## Build

```
make -j8        # produces ./xaorsa2d, objects in obj/, modules in mod/
make clean      # exits with an error if nothing has been built yet
```

- The makefile picks a `machines/makeopts.<system>` file from `lsb_release`, `uname`, `LMOD_SYSHOST`/`PE_ENV` or the
  hostname, and stops if none matches. Ubuntu 20.04, 22.04 and 24.04 use `makeopts.ubuntu20.04`. Flags common to a
  compiler family are in `machines/compileropts.{gnu,intel,aocc}`. make runs in the top directory, so these files
  include each other with `$(MACHINE_DIR)/`.
- On Ubuntu, PGPLOT is looked for in `$PGPLOT_DIR` (if set) and then `/usr/lib`.
- On Ubuntu, `-lblas` is OpenBLAS if `libopenblas-dev` is installed, otherwise the reference BLAS, whose solve is about
  5 times slower. Changing `machines/*` does not relink: run `make clean` first.
- Each run writes the git commit of the build to `out15` and standard output (`-dirty`: uncommitted changes). `make`
  compiles only `git_version.F90` again when the commit changes.
- `-DDEBUG` enables extra output. `-DGIZA` (set on macOS) makes plots `.pdf` instead of `.ps`.
- `make cleanrepo` is broken; use the `cleanrun.sh` in a case directory.

## Test

Build first. Each case runs in a scratch `test/<case>/run/` (recreated every time, git-ignored) and its output is
compared to the `gold-*` files. test/README.md has the details.

```
(cd test && ctest -j6 --output-on-failure)   # all: Helicon, Whistler, JET*, Mirror*, Minority-sym
test/runtests.sh                    # the same, one after the other
test/DIIID-helicon/test.sh          # one case: 1 rank, seconds (also DIIID-whistler: 2 toroidal modes)
test/529-JET/test.sh                # 4 ranks, 8 seconds, 1.6 GB of memory
test/529-JET-ql/test.sh             # 4 ranks, 1 second: wdot and quasilinear power (also 529-JET-cql3d)
test/529-JET-reversed/test.sh       # 1 rank, 1 second: 529-JET-ql at 16x16 with F > 0
test/WHAM-mirror/test.sh            # 4 ranks, 1 second: eqtype = 'mirror', no electron Z table
test/WHAM-mirror-sym/test.sh        # 1 rank, 12 seconds: symmetric_op = 1 and nzfun = 1, nphi = 0 and 1
test/JET-minority-sym/test.sh       # 4 ranks, 2 seconds: symmetric_op = 2, upshift = -1
test/529-JET-cql3d-sym/test.sh      # 1 rank, 1 second: symmetric_op = 1, nzfun = 0, CQL3D, collisions
```

- `GRID=1x1 OMP_NUM_THREADS=10 test/runtests.sh` runs all cases on one rank with threads, which has its own solver. Do
  this as well after a change to the solver or the kernels.
- `XAORSA=/path/to/exe` tests another binary; `RUNDIR=run_name` uses another scratch directory; `MPIRUN` sets the
  launcher. On failure, see `test/<case>/run/logfile`.
- `out38` is compared quantity by quantity using `test/out38.layout`, so a failure names the arrays that changed. The
  layout must match the order of the writes to unit 38. `out_cql3d.coef1` (B, C, E, F of species 1) has its own layout.
- WHAM-mirror splits its deuterium over ions 1-6: `wdot` of each must be proportional to its density. 529-JET-ql,
  529-JET-cql3d and WHAM-mirror are not resolved and not meant to be physical. They only show that results
  changed. Total quasilinear power over `wdot` in the gold files: JET cases 0.8 (e), 0.9-1.0 (D), 1.0 (He3); WHAM
  0.19 (e), 0.46 (D), because much of its power is at rho > 1. Do not tune the code to close these gaps. B and F can be
  negative at some velocities. CQL3D accepts that; setting them to zero added 20 to 50 % of power.
- WHAM-mirror is a cavity on the side of a sharp resonance (`doc/symmetric_operator.md`). Small changes of the grid,
  the density or the operator move its powers a lot. Do not use it to study convergence.
- For a change that should not alter results, compare all output files with those of the old binary: `test/bench.py CASE
  --ref OLD --same`, with both built with `OPTIMIZATION="-O1 -ffp-contract=off"` (see test/README.md). `--set` reaches
  options that no case uses.
- Regenerate gold files (copy from `run/`) only for an intended change in results, and say why in the commit message.
  Plot-only changes must leave `out38` and `out138` unchanged.
- CI: Ubuntu runs `ctest`, macOS `test/runtests.sh`. Off for the `turbo` branch (`branches-ignore` in the workflows).

### Test coverage gaps (to be filled)

Passing tests say nothing about the code below. 9 of the 256 quantities in `out38` are zero in every gold file (driven
current, `vyavg`, `dvydrho` and the slowing-down ions). Add a case before overhauling any of these, and remove the entry
here once it is covered.

- [ ] Sum over toroidal modes (`aorsa2dSum.f90`, `plot.f`, `nphi_sum_only`): DIIID-whistler has 2 modes and compares the
      power from E*.J (`out_swim`), which was checked against two runs with one mode; WHAM-mirror-sym also has 2. The
      sums of `wdot`, the fields and the quasilinear coefficients are not compared.
- [ ] Mirror geometry beyond WHAM-mirror, which has only deuterium, flat profiles, Maxwellian distributions, a
      domain that ends before the throats and no ripples of B in the central cell.
- [ ] Non-Maxwellian distributions beyond 529-JET-cql3d, which reads an isotropic Maxwellian for species 1 from a
      synthetic file: anisotropic f (first a bi-Maxwellian, it shows the k_phi bug below), species 2 (`ndisti2 = 1`), a
      real CQL3D file, `mets2aorsa.f90`.
      The netCDF output of `dql_write.f` is written but not compared.
- [ ] Driven current (`xjprl*`, zero because of a bug, see below) and `vyavg`: zero in every case.
- [ ] Options never varied: `read_ztable`, `isigma = 0`, `nzfun` other than 1, `odd_order`,
      slowing-down ions (`eta_slo`), `plot_only`, `read_solution`, `upshift` 0 and -2, `nzeta_wdoti = 1`, `nkperp`.
- [ ] DIIID-helicon is a weak test: its fields are only about 1e-10 and absorbed powers about 1e-23. Check whether that
      input is what was intended.

New gold files record what the code does now, not that it is right; check the physics before adding one.

### Known bugs (not fixed)

Fix each in its own commit, with the gold files it changes. Remove the entry here once it is fixed.

- Driven current is always zero. `aorsa2dMain.F` computes `c_ehst` only if `xkte >= 100.*epsilon`, but `xkte` is in
  joules, so the test needs Te above about 139 keV. Since 92f37e0.
- `wdot*_ql_int` is integrated before `pscale` is applied and never scaled, so it is not in watts as labelled.
- `eqdsk_setup.f` adds `0.5 * dl_bratio(nphi)` at the end of the field-line sum, where `nphi` looks like a typo for
  `n_phi`. Probably a small error in `dldbavg` for tokamaks.
- `xnuome` and `xnuomi` are ignored without a warning unless `iprofile = 5`; with `nboundary = 0` they apply only
  outside `rholim`.
- For Maxwellian species `ql_myra_write` returns `vc_mks` of the last grid point on each rank, and the conversion of B,
  C, E and F to cgs units uses the one of rank 0. So these coefficients (`fpm`, not the test outputs) depend on the
  number of ranks: up to 15 % between 4 and 10 ranks in 529-JET-ql.
- `aorsa2dMain.F` sets `eminus` from `eplus` (after `eplus` was scaled by `sqrt(pscale)`) in the power scaling. It goes
  to `bharvey_3d`.
- The currents of electrons are always those of a Maxwellian, also with `ndiste = 1`.
- After an ion species with a CQL3D distribution, the matrix (not the currents) uses its broadened k_par for the next
  ion species. Reproduced on purpose, see `operator_at` in `wave_solver.f90`. No effect with `symmetric_op = 1`, which
  has no broadening.
- Without gradient terms, `ql_point` in `ql_kernel.f90` puts a resonant mode in the local u_par bin below it, not in the
  nearest one: a shift by half a bin. Found by reading, its effect was not measured.
- With a CQL3D distribution, sigma_xz and sigma_yz have the wrong sign for a negative charge (`mets2aorsa.f90` and
  `dist_kernel.f90`; compared with a Maxwellian). No effect yet, because the code reads no electron distribution.
- With a CQL3D distribution, the matrix and the currents use k_phi = n/R instead of k_par in the driving term
  df/du_perp - n_par (u_par df/du_perp - u_perp df/du_par): `npar0` in `dist_kernel.f90`, `kpara0` in `mets2aorsa.f90`
  ("no upshift version"). No effect for isotropic f, which is all that the tests have. For anisotropic f it is an
  approximation in a tokamak with F < 0, has the wrong sign with F > 0 (b_phi < 0), and is wrong in a mirror, where k_phi
  is perpendicular to B. Found by reading; rough estimate for resonant ions in a mirror: 0 to 17 % of the weight at 5 keV
  and T_perp/T_par = 2, up to a factor of several for beam ions. `wdot` does not have it (`general` in
  `ql_kernel.f90`). Fix: "Non-Maxwellian ions" below. Do not use an anisotropic f in a mirror before.
- The conductivity of a species with a CQL3D distribution is 0.8 % too large: `wp2fact` is not consistent with the
  rounded constants (`q`, `eps0`, `xm`) used elsewhere.
- The sum over toroidal modes stops with "unexpected format in fpm" if `nphi_array` contains 0 but not as its first mode
  (`1, 0` fails, `0, 1` works). `aorsa2dMain.F` writes the head of `fpm` if `nphi .eq. nphi1 .or. nt .eq. 1`, so for
  `nphi1` (0 by default) once more. `nt .eq. 1` alone should be right.
- `nphi_number > 1`: with `prfin = 0` each mode keeps its amplitude, but the sum is multiplied by 0.
- The lower hybrid frequency and the slow and fast wave k_perp (`xkperp2_slow`, `xkperp2_fast`) use the density of ion
  species 1 only.
- `fourier.f` uses `vthi`, which is never set. Only for `root = 'slow'` or `'fast'` and the `Ono_disp` file.
- `ql_operator.f90` sets `bratio` (midplane B over local B) to 1 without a warning where B is below its midplane value.
  In a mirror with ripples in the central cell this can be half of the volume. B, C, E and F are wrong there: particles
  trapped away from the midplane have no midplane pitch angle.
- `zmid` in the head of the g-file (the vertical centre of its grid) is read and ignored, without a message. For
  `g_p90753_t51` this is right: it says 0.125 m, but psi has its axis at the Z of the head only with 0.
- `rho_ant` in `aorsa2dMain.F` divides by `min(capr(i), 1.e-3)`; `max` was meant. No effect now, `rho_ant` is not used.
- With one toroidal mode, the plasma current `xjpx`, `xjpy`, `xjpz` in `fpm` and `bharvey_3d` and the Poynting vector
  `spx`, `spy`, `spz` (plots, `Poynting_2D.vtk`) are not scaled to `prfin`, unlike the fields next to them.
- `aorsa2dSum.f90`: the Poynting vector in `E_sum_3D.vtk` is calculated before the fields are scaled to `prfin`;
  `kshift` is one grid point (1.8 degrees) too large in half of the plane, so the toroidal pictures have a jump. Both are
  marked in the source.
- The mode sum reads fields with 5 digits from `fpm`. Where the reactive power is much larger than the absorbed power
  (4e4 times in DIIID-whistler), `ptotal` in `out16` is a few percent off. The table in `out_swim` is right.
- The velocity in the head of `out_cql3d.coef3` and `coef4` is never set. It is that of CQL3D for species 2 to 4, but
  that of `ql_myra_write` for electrons and species 1.
- `igeom = 2` (Solovev) cannot run: it uses `capr`, `y` and `rlim` before they are set.
- `old_sigma` sets the namelist inputs `xnuome` and `xnuomi` to the values at its last point, so a second toroidal mode
  starts from other values than the first.
- `i_antenna` 2 to 4 use `random_number`, so results differ from run to run.
- With `curved_ant` and `rant` > 0 the antenna is at the flux surface of the grid point next to `rant`, not at `rant`.
  It moves by up to half a cell from one grid to the next (1 to 2 cm in 529-JET). `rant = 0` with `psiant` avoids this.

### Errors from the audit

`doc/audit.md` compares the code with the papers. All errors are corrected except error 1, the conductivity at one point,
which is corrected only with `symmetric_op = 1`.

### Symmetric operator and mirrors (to do)

`symmetric_op = 2` (level B) with `nzfun = 1` is the recommended setting for a wave run in a mirror, and wherever ions
absorb at the second or a higher harmonic. `wdot` and B, C, E, F of Maxwellian ions have the gradient
terms too (`ql_gradient.f90`), and `wdot` agrees with E*.J of each ion species within 1 %. `symmetric_op = 1` (level A)
is 3 to 10 times faster and enough for the first harmonic (529-JET-ql), but for D in WHAM-mirror it has 867 % in `wdot`
against 88 % in E*.J, because of harmonic 4. The two columns of the block "Power balance" show it. What is missing, in
order, is at the end of `doc/symmetric_operator.md`. More points, not only for this operator:

- The density is a function of the flux surface. In a mirror it should also drop towards the throats, for example as
  sqrt(1 - B/Bmax) with an empty loss cone. Tested in a scratch copy: harmless with the symmetric operator, makes the
  noise of `symmetric_op = 0` worse. There is no input for it yet.
- With a new mirror case, first vary `nmodesx` and `nmodesy`, and look at |E+| beyond the last resonance and at the axis.
  Also vary the frequency by a few percent at fixed antenna current: a weakly damped central cell is a cavity, and its
  powers then depend on details.
- There is no mirror case for convergence studies yet. It needs stronger damping than WHAM-mirror.
- `examples/JET-minority` (D(H) in JET, `run.py` and `plot.py`, not a test) is a tokamak case that converges: each
  species within 1 point from 64x64 to 96x96 modes. Its D absorbs at the second harmonic: 8 to 9 % with level B, but
  5 to 6 % in E*.J and 12 to 15 % in `wdot` with level A.
- The gradient terms have the mirror force, but not the second derivative of B nor dk_par/ds of the ions, which are
  formally of the same order: W/kappa is about 1 % in JET and 14 to 23 % in WHAM-mirror (l = 1 and 3). In the 1D test
  the second derivative did not help. Not tested: a resonance at the minimum of B, where it decides.
- `doc/symmetric_operator_derivation.tex` derives all of this from the Vlasov equation.
  `test/physics/derivation_check.py` checks its equations.

### Non-Maxwellian ions: gradient terms and level B (to do)

Species with a CQL3D distribution have level A, no gradient terms and the k_phi bug above. The equations here are for all
three. Tested only in small programs: the gradient terms at one v_perp and without the mirror force.

Write the driving term of harmonic l with constants of the motion, without k_par. `wdot` already does:

    g_l = (l Omega/omega) (1/v_perp) df/dv_perp + (1 - l Omega/omega) (1/v_par) df/dv_par

It is constant along the orbit and takes the place of -(m/T) F0, so the two halves of the symmetric operator stay as they
are. What is left over has no resonance and is a local current (reactive, zero for isotropic f), to be added once:
J_perp = -i q**2/(m omega) E_perp int 1/2 v_perp**2 [(1/v_perp) df/dv_perp - (1/v_par) df/dv_par] d3v.

The phase is linear in v_par. So in `gradient_z.f90` the Fourier transform of v_par**n g_l over v_par, at
y = k_par t - 1/2 L' t**2, replaces exp(-y**2/4) and its factors, for each v_perp. This works on the mesh of CQL3D, also
with a loss cone. The contour of Frank 2022 gives the same numbers (with the corrected signs), but needs f at complex
v_par, so a fit. It is an option only if the phase is not linear in v_par: dk_par/ds (electrons, l = 0), relativistic.

- [ ] Test case with an anisotropic f. E*.J and `wdot` of the species should agree (at the first harmonic, or with
      level B), and a Maxwellian f should give the results of the Maxwellian kernels.
- [ ] g_l and the local current in `dist_kernel.f90` (fixes the k_phi bug). The weight then depends on l, so the
      tables can no longer be shared between harmonics.
- [ ] B, C, E, F with gradients: the resonant sums in `ql_gradient.f90` do not contain f. `with_grad` in
      `ql_operator.f90` only switches them off for these species.
- [ ] `wdot` with gradients: the same sums with the weight g_l instead of the Maxwellian tables (`all_terms`).
- [ ] Matrix: level B with its own table of G_n for each v_perp node instead of exp(-u**2) times one table. Level A stays
      the matrix for GMRES. If f is not even in v_par, the source half needs another table: that of f(-v_par) at -k_par.
- [ ] Fast ions stay in resonance over a longer distance, so a linear B fails earlier than for thermal ions, and the
      cutoff of the echo (5 to 7, in thermal units) should depend on the velocity. Ions that turn near the resonance need
      the full orbit.

### Open questions

- `delta0` (artificial absorption) is added once for every species in the plasma, so its effect grows with the number of
  species. In WHAM-mirror, splitting the deuterium in six at the same `delta0` changed the fields by 10 to 20 %; with
  `delta0 = 0` they agree to 1e-12.
  With `symmetric_op` 1 or 2 leave it at 0, the default: item 8 in section 10 of `doc/summary_mirror_symmetric_operator.md`.
  The regression cases with the symmetric operator keep a value so that the term is tested.
- The Z table of the electrons is interpolated linearly. At k_par = 0, z2 should be 0 but comes out as up to 1e-6
  (529-JET), and sigma_zz is z2 / k_par. Its error is 1 % at k_par = 1e-3 / m, 100 % at 1e-5 / m, and a factor of 50 for
  the one mode in 529-JET with k_par = 2e-7 / m. Because of this mode, E parallel changes by 4e-4 at a few points when
  pi changes in the 10th digit. So `pi` in `aorsa2dMain.F` still is 3.141592654, which limits the residual of the
  solution to about 1e-8. Interpolating z2 / zetai would fix it, but changes the results.
- k_phi near the axis of a mirror. R is never 0 on the grid (the first point is at dx/2), but `xkphi` still has a floor
  at R = 1 mm, reached in WHAM-mirror's domain above `nmodesx = 80`. The curl terms, `sigma.f` and `ql_operator.f90` use
  1/R without a floor, so the two disagree there. Proposed, not done: remove the floor and stop if any R <= 0.
- The conductivity uses k_phi = n/R as a local plane wave, which is not valid within about a gyroradius of the axis (1.7
  cm for 5 keV D at 0.85 T). Idea: n/sqrt(R**2 + a**2) in the conductivity only, exact n/R in the curl terms. A
  modelling choice for the user; first compare a few values of `a` in WHAM-mirror.

## Run

Run `mpirun -n N /path/to/xaorsa2d` in a directory containing `aorsa2d.in` and the eqdsk file it names. PGPLOT needs
`grfont.dat`, in the run directory or through `PGPLOT_FONT`. `Ztable` is read only with `read_ztable = .true.`,
`ZTABLE.TXT` only with `nzfun = 3`. N must equal `nprow*npcol` from the namelist. README.md recommends
`ulimit -s unlimited`, and lists the output files and the pages of the plot files.

Fastest on one machine: one rank (`nprow = npcol = 1`) and `OMP_NUM_THREADS` = number of cores. Always set it: without
it the kernels use one thread per rank, but OpenBLAS one per core in every rank. `OMPI_MCA_pml=ob1` saves the 0.2 s that
Open MPI 4 takes to look for a network (not for runs on several nodes). `run_case.sh` and `bench.py` set both. For
threads on one or two ranks, `mpirun` needs `--bind-to none` or `--map-by slot:PE=<threads>`: its default is one core.

## Architecture

`src/aorsa2dMain.F` (about 6000 lines) is one main program that does nearly everything in sequence. Its internal
routines are at the end, after `contains`:

1. Read the namelist, set up the BLACS grid, loop over toroidal modes (`nsum_loop` over `nphi_array`).
2. Equilibrium: `eqdsk_setup` (`eqdsk_setup.f`), then profiles, flux averages, and the rotation matrix `urot` from the
   lab frame to the local B frame with its derivatives `durot` (`rotation_mod.f90`).
3. Optional non-Maxwellian distributions (`ndisti1`/`ndisti2 = 1`): `CQL3D_SETUP/` converts CQL3D netCDF to the
   text file `cql3d.out` (species 2: `cql3d_f2.out`), which all ranks read back (`read_distribution`).
4. Electron Z-function table (`electron_ztable.f90`, or read from `Ztable`). It must give the same sums as
   `znew_integral1` in `zfunction.f`, which is only kept for `test/ztable_check.f90`.
5. Matrix fill (`wave_solver.f90`): the unknowns are E at the grid points inside the plasma. A 2D FFT over the modes
   turns each row of the Fourier collocation matrix into real space, exactly, and the points where E = 0 drop out. The
   conductivity is from `sigma_kernel.f90` (`species_sums`), vectorized over the modes, or from `dist_kernel.f90` for
   species with a CQL3D distribution. The transpose is stored. With `symmetric_op` (`symmetric_fill`) the conductivity
   is the average of two points, and `gradient_z.f90` has the gradients of B for the ions. `symmetric_op = 2` keeps this
   matrix and adds the difference to level B (`level_b.f90`) by iteration in step 6 (`level_b_solve`).
6. Solve: `lu_mod.f90` on one rank (own threaded LU with `zgemm3m` if the BLAS is OpenBLAS, otherwise `zgetrf`),
   ScaLAPACK on several. The printed condition number is that of this matrix. Then transform back to modes, and to real
   space (`wave_field`; `fourier.f` only for `root` other than `'none'`).
7. Post-processing: plasma currents (`wave_currents`), quasilinear coefficients, power and `wdot` (`ql_operator.f90`
   with the kernels in `ql_kernel.f90`, modes sorted by Bessel interpolation node, and `ql_gradient.f90` for Maxwellian
   ions with `symmetric_op = 1` and `nzfun = 1`), CQL3D coefficient files
   (`dql_write.f`).
8. Plots on rank 0 (`eqdsk_plot.f90`, `scale.f`, `fieldws.f90`), then `aorsa2dSum.f90` sums over the toroidal modes and
   `plot.f` plots the sum if `nphi_number > 1`.

Options that the kernels do not have (`nzfun` 2 and 3, `odd_order`, `z2_electron = 2`, slowing-down ions, and CQL3D
distributions with one of these, with `nkperp = 0` or an even `nupar`) go through `old_sigma` in `aorsa2dMain.F`, which
calls the routines in `sigma.f` for one mode at a time and takes 6 to 20 times as long. No test covers them. Compare
changes with an older build: `test/bench.py CASE --set name=value --dump --exe OLD`, then `test/compare_dump.py`.

`plot_only` jumps to step 8 using existing output files; `nphi_sum_only` does only the mode sum.

**Species** are the last index of arrays with the suffix `_sp`: 0 electrons, 1 to 6 ions, 7 slowing-down ions, for
example `xn_sp(i, j, is)`. Only the namelist inputs have one name per species (`xn2`, `ti03`); they are copied to the
arrays once, after the namelist is read. Not all species are treated alike. Such exceptions have a comment in the
source, for example: the temperature of the slowing-down ions is that of ion 1, `nboundary = 1` resets the edge density
of e, 3 and 7 only, and the order in `out38` and `out36` is not 0 to 6.

Shared code, to be used instead of another copy:

- `species_io.f90`: the table of absorbed power, and files with quasilinear coefficients (main program and mode sum).
- `text_io.f90`: numbers in text files, and VTK files (`vtk_head`, `vtk_scalar`).
- `plot_lib.f90`: every kind of page in the plot files. The comment at the top lists them.
- `sigma.f`: `z_functions`, `broadening`, `rotate`, `maxwellian_sigma` and `cql3d_sigma` for the old options.
- In `aorsa2dMain.F`: `total` (volume integral), `favg` (flux average), `echo` (a value to standard output and `out15`),
  `ql_species` (quasilinear operator for one species).

## Speed

Results, limits of the hardware, what was tried without success and next steps are in doc/speedup_results.md. Before
and after a change to a kernel, run `test/bench.py` with both builds in turn (see test/README.md), with nothing else
running. A benchmark of a kernel alone can mislead: check the machine code of the real build (`objdump -d
obj/<file>.o`). gfortran 11 turned `v = v*d + t(:, j)` for 4 elements into scalar code, and short copies into calls of
`memcpy`.

## Perlmutter (to do there)

The OpenMP threads and the new solver have only run on one laptop: up to 10 ranks, and 4x2, 2x5 and 5x2 ranks x
threads, which agree with one rank to 4e-9. Ranks exchange data only through MPI, so several nodes should work, but
nobody has tried. Several ranks solve with ScaLAPACK; the faster `lu_mod.f90` is for one rank only.

- [ ] GNU: `-std=f2003` was removed from `makeopts.perlmutter.gnu`, because the code uses Fortran 2008. The other flags
      in that file build the code on Ubuntu, but it has not been built on Perlmutter. Try `-O3` instead of `-O2`.
- [ ] AOCC: `makeopts.perlmutter.aocc` still has `-std=f2003`. `zfun_vec.f90` and `sigma_kernel.f90` make their tables
      with 80-bit reals (`selected_real_kind(18)`), which this compiler may not have.
- [ ] `aorsa2dMain.F` calls `mpi_init`. With threads, MPI requires `mpi_init_thread` with `MPI_THREAD_FUNNELED` (all
      MPI calls are outside of the parallel regions).
- [ ] `batchscript.perlmutter` starts 4 ranks on one node and does not set `OMP_NUM_THREADS`. Its comment says 16 cores,
      but a CPU node has 128 in 8 memory domains. First try 8 ranks x 16 threads per node, then 1, 2 and 4 nodes.

## Things that break easily

- **Plot data goes through text files.** `aorsa2dMain.F` writes `out38` and `fieldws.f90` reads it back; `eqdsk_setup.f`
  writes `out138` and `eqdsk_plot.f90` reads it; the mode sum reads `fpm` and `fpm2`, and `plot.f` its `out36`. Reads
  are positional, so change the write and the read together, in the same order. For `out38`, update `test/out38.layout`
  as well. Use `put_reals` and `get_reals` (`src/text_io.f90`), which give the same characters and values as `write` and
  `read` 20 times faster. `get_open` holds one file at a time.
- **Default `real` differs by file.** Most files are compiled with 8-byte default reals. `plot.f`, `fieldws.f90`,
  `plot_lib.f90`, `scale.f`, `eqdsk_plot.f90` and `dql_write.f` use the `COMPILE_r4` rule (4-byte, for PGPLOT). Convert
  arguments when calling them (`REAL(x, real32)`), and do not use `real` variables from `aorsa2din_mod` in them.
- **Locals are SAVEd in files built with the default `COMPILE90` rule** (`-fno-automatic`), so an uninitialized local
  keeps its value from the last call. The 4-byte files above, `orbit.f`, `rf2x_setup2.f`, `profile_setup.f` and
  `CQL3D_SETUP/` have their own rules without it.
- **Input/output lists with a bound that depends on another index**, like `(((f(i,j,k), i = 1, n(k)), j = 1, m),
  k = 1, l)`: optimized gfortran 11 leaves out values. `-fno-frontend-optimize` in `compileropts.gnu` prevents it.
- **Unset arrays look like zeros.** Large allocations usually start as zeros, so an array that is never set can pass
  every test. Check a new case or code path with `MALLOC_PERTURB_=10` (fills memory with huge numbers; 90 gives tiny
  ones and hides the problem) or with valgrind on a small grid.
- **Threads.** `wave_solver.f90`, `ql_operator.f90` and the kernels run OpenMP threads (one per rank unless
  `OMP_NUM_THREADS` is set) and have their own rules, `COMPILE_OMP` and `COMPILE_FAST` (with `-ffast-math`: no NaN tests
  there). SAVEd locals are not safe in them, so they must not call routines built with `COMPILE90`.
- **Allocatable locals of the internal procedures in `aorsa2dMain.F` are SAVEd too.** Deallocate them at the end, or the
  second toroidal mode stops.
- **Few interfaces are checked.** Most routines are external with long positional argument lists. Check every call
  site when changing a signature.
- **Module dependencies are listed by hand** in the makefile. A new file needs an `OBJ_FILES` entry; a new `use`
  needs a dependency line, or `make -j` fails.
- **Grid limits are compile-time**: `nmodesmax`/`mmodesmax` in `size_mod.f90`. Do a clean rebuild after changing them.
  The arrays in `aorsa2dMain.F` have this size whatever the grid, so a rank needs about 0.2 GB even for a small one.
- **New namelist inputs** need a default and comment in `aorsa2din_mod.f90`, an entry in its `namelist` statement,
  and an entry in `doc/aorsa2d_namelist_descriptions.md`.
- `eqtype = 'mirror'` has special branches throughout (R=0 on the grid, no toroidal field). Search for `eqtype` when
  changing geometry, flux averages or plots. The grid must not extend beyond the throats, because the field-line trace
  goes on to its edge.
- In plots, use `plot_lib.f90`, which has wrappers for `pgswin`, `pgwnad` and `pgenv`; giza rejects zero-width windows.
  4-byte reals end at 3.4e38: B in cgs units can be larger.
- In a comparison of plots (`bench.py --same`), a page can differ only because the lines are drawn in another order.
- `zfun_hilbert_mod.f90`, an unused alternative Z function (Hilbert transform with FFTs), was removed in 6bf4f6b with
  `types_mod.f90`, which it needs. Its FFT library, `fftpack5.1d.f90`, was removed later. To get them back:
  `git checkout 6bf4f6b~1 -- src/zfun_hilbert_mod.f90 src/types_mod.f90 src/fftpack5.1d.f90`, add all three to
  `OBJ_FILES` with the dependency line (see `git show 6bf4f6b -- makefile`), and uncomment the `zfun_hil*` lines in
  `aorsa2dMain.F`, `zfunction.f` and `sigma.f`.
- `trace_plot`, `fdtau` and `cauchy_ppart2` are only called from code that is switched off in the source (a `go to`
  around the call, or `use_ppart6 = .true.`). They are kept on purpose; the linker reports them as unused.
- `.f` and `.F` files are fixed form with the 72-column limit; all files go through the preprocessor.
