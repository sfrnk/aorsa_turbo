# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

AORSA2D solves for the RF wave electric field in a 2D magnetized plasma cross-section (tokamak or mirror) with an
all-orders hot-plasma conductivity, then computes power absorption, driven current and quasilinear diffusion
coefficients. It is MPI Fortran with OpenMP and uses ScaLAPACK and netCDF. A run writes one netCDF file, `aorsa2d.nc`;
Python scripts in `python/` make the plots. README.md is for users. Other documents are in `doc/`:

- `changes.md`: all changes of the turbo version in order. Add an entry for every change that a user notices.
- `outputs.md`, `aorsa2d_namelist_descriptions.md`: variables of `aorsa2d.nc`, and all inputs.
- `symmetric_operator/`: the symmetric wave operator and the gradients of B along the field lines.
- `speedup_results.md`: speed. `papers/README.md`: what comes from which paper, and misprints there.

## Build

```
make -j8        # produces ./xaorsa2d, objects in obj/, modules in mod/
make clean      # exits with an error if nothing has been built yet
```

- The makefile picks a `machines/makeopts.<system>` file from `lsb_release`, `uname`, `LMOD_SYSHOST`/`PE_ENV` or the
  hostname, and stops if none matches. Ubuntu 20.04, 22.04 and 24.04 use `makeopts.ubuntu20.04`. Flags common to a
  compiler family are in `machines/compileropts.{gnu,intel,aocc}`. make runs in the top directory, so these files
  include each other with `$(MACHINE_DIR)/`.
- On Ubuntu, `-lblas` is OpenBLAS if `libopenblas-dev` is installed, otherwise the reference BLAS, whose solve is about
  5 times slower. Changing `machines/*` does not relink: run `make clean` first.
- Each run writes the git commit of the build to standard output and `aorsa2d.nc` (`-dirty`: uncommitted changes). `make`
  compiles only `git_version.F90` again when the commit changes.
- `-DDEBUG` enables extra output in `eqdsk_setup.f`.

## Test

Build first. Each case runs in a scratch `test/<case>/run/` (recreated every time, git-ignored), and `test/compare.py`
compares its `aorsa2d.nc` with `gold.nc`. Needs numpy and scipy. test/README.md has the details.

```
(cd test && ctest -j6 --output-on-failure)   # all 11: Inputs, Helicon, Whistler, JET*, Mirror*, Minority-sym. 15 seconds
test/runtests.sh                    # the same, one after the other
test/check_inputs.py                # every input is used, documented and has a default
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
- Variables are compared one by one, each with the largest value of its species and mode as scale. `LOOSE` in
  `compare.py` has the exceptions. A new or removed variable in `aorsa2d.nc` is an error until the gold files are new.
- WHAM-mirror splits its deuterium over ions 1-6: `wdot` of each must be proportional to its density. 529-JET-ql,
  529-JET-cql3d and WHAM-mirror are not resolved and not meant to be physical. They only show that results
  changed. Total quasilinear power over `wdot` in the gold files: JET cases 0.8 (e), 0.9-1.0 (D), 1.0 (He3); WHAM
  0.19 (e), 0.46 (D), because much of its power is at rho > 1. Do not tune the code to close these gaps. B and F can be
  negative at some velocities. CQL3D accepts that; setting them to zero added 20 to 50 % of power.
- WHAM-mirror is a cavity on the side of a sharp resonance (`doc/symmetric_operator/symmetric_operator.md`). Small changes
  of the grid, the density or the operator move its powers a lot. Do not use it to study convergence.
- For a change that should not alter results, compare with the old binary: `test/bench.py CASE --ref OLD --same`, with
  both built with `OPTIMIZATION="-O1 -ffp-contract=off"`, or the full-precision dumps (`AORSA_DUMP`,
  `test/compare_dump.py`). `--set` reaches options that no case uses. Builds from before 13ce750 need their own input
  files, see test/README.md.
- Regenerate gold files (`test/compare.py --make run/aorsa2d.nc gold.nc`) only for an intended change in results, and say
  why in the commit message.
- CI: Ubuntu runs `ctest`, macOS `test/runtests.sh`. Off for the `turbo` branch (`branches-ignore` in the workflows).

### Test coverage gaps (to be filled)

Passing tests say nothing about the code below. Add a case before overhauling any of these, and remove the entry here once
it is covered.

- [ ] Sum over toroidal modes: the two cases with 2 modes compare all results of each mode and its weight. The sum of B, C,
      E and F for CQL3D is not covered (it needs a CQL3D species and 2 modes), nor that of the fields (`Run.total` in
      `python/aorsa_io.py`).
- [ ] `read_solution`. Checked by hand in January 2027: three cases reproduce their run to 1.2e-14.
- [ ] The Python tools, except `aorsa_io.py`. At least run all pages of `plot_aorsa.py`, all commands of `aorsa_post.py`
      and the exports for a tokamak, a mirror, a CQL3D and a two-mode case, and see that none stops.
- [ ] Mirror geometry beyond WHAM-mirror, which has only deuterium, flat profiles, Maxwellian distributions, a
      domain that ends before the throats and no ripples of B in the central cell.
- [ ] Non-Maxwellian distributions beyond 529-JET-cql3d, which reads an isotropic Maxwellian for species 1 from a
      synthetic file: anisotropic f (first a bi-Maxwellian, it shows the k_phi bug below), species 2 (`ndisti2 = 1`), a
      real CQL3D file, `enorm_factor > 0`.
- [ ] Options never varied: `isigma = 0`, `anti_alias`, `norm` other than 1, `upshift` 0 and -2, `nzeta_wdoti = 1`,
      `nkperp`, `iprofile` 1, 2 and 6, several straps in the poloidal plane (`nant`).
- [ ] DIIID-helicon is a weak test: its fields are only about 1e-10 and absorbed powers about 1e-23. Check whether that
      input is what was intended.

New gold files record what the code does now, not that it is right; check the physics before adding one.

### Known bugs (not fixed)

Fix each in its own commit, with the gold files it changes. Remove the entry here once it is fixed.

Antenna and sum over toroidal modes:

- **The spectrum of the strap array is inaccurate** (`antenna_weight` in `mode_sum.f90`). The torus is sampled at 2048
  points: 3 % error in the factors of the fields and 6 % in those of the powers in DIIID-whistler. A strap is moved by at most
  one circumference and not wrapped at phi = 0, so in a mirror with a small `rant` straps are lost (WHAM-mirror-sym: 4
  straps with a distance of 0.5 m on 0.6 m). Exact: c_n = xi0/(2 pi rant) sinc(n xlt/(2 rant)) sum_s exp(i (phase_s - n
  z_s/rant)). Changes the results of all runs with several modes, so the user has to decide.
- With `curved_ant` and `rant` > 0 the antenna is at the flux surface of the grid point next to `rant`, not at `rant`.
  It moves by up to half a cell from one grid to the next (1 to 2 cm in 529-JET). `rant = 0` with `psiant` avoids this.

Equilibrium, profiles and averages:

- `eqdsk_setup.f` adds `0.5 * dl_bratio(nphi)` (`nphi` = 33) at the end of the field-line sum, which looks like a typo for
  `n_phi`. Probably a small error in `dldbavg` for tokamaks.
- `xnuome` and `xnuomi` are ignored without a warning unless the profiles come from `&state`: with `nboundary = 1` they
  apply to `iprofile` 5 and 6, with `nboundary = 0` only to `iprofile = 5` outside `rholim`.
- `fluxavg` (and `fluxavg2` in `fine_averages.f90`) replaces every average that is exactly 0 by the mean of its
  neighbours. Meant are empty bins, so it should test `vol(n)`. Seen in `fz0avg` of 529-JET-reversed.
- `zmid` in the head of the g-file (`ymideqd`, the vertical centre of its grid) is read and ignored, without a message.
  For `g_p90753_t51` this is right: it says 0.125 m, but psi has its axis at the Z of the head only with 0.

Quasilinear operator:

- Without gradient terms, `ql_point` in `ql_kernel.f90` puts a resonant mode in the local u_par bin below it, not in the
  nearest one: a shift by half a bin. Found by reading, its effect was not measured.
- `ql_operator.f90` sets `bratio` (midplane B over local B) to 1 without a warning where B is below its midplane value.
  In a mirror with ripples in the central cell this can be half of the volume. B, C, E and F are wrong there: particles
  trapped away from the midplane have no midplane pitch angle.

Distributions of CQL3D:

- The matrix and the currents use k_phi = n/R instead of k_par in the driving term
  df/du_perp - n_par (u_par df/du_perp - u_perp df/du_par): `npar0` in `dist_kernel.f90`. No effect for isotropic f, which
  is all that the tests have. For anisotropic f it is an approximation in a tokamak with F < 0, has the wrong sign with
  F > 0 (b_phi < 0), and is wrong in a mirror, where k_phi is perpendicular to B. Found by reading; rough estimate for
  resonant ions in a mirror: 0 to 17 % of the weight at 5 keV and T_perp/T_par = 2, up to a factor of several for beam ions.
  `wdot` does not have it (`general` in `ql_kernel.f90`). Fix: "Non-Maxwellian ions" below. Do not use an anisotropic f in
  a mirror before.
- After an ion species with a CQL3D distribution, the matrix (not the currents) uses its broadened k_par for the next
  ion species. Reproduced on purpose, see `operator_at` in `wave_solver.f90`. No effect with `symmetric_op > 0`, which
  has no broadening.
- sigma_xz and sigma_yz have the wrong sign for a negative charge (`dist_kernel.f90`; compared with a Maxwellian). No
  effect yet, because the code reads no electron distribution.
- The conductivity of such a species is 0.8 % too large: `wp2fact` in `dist_kernel.f90` is not consistent with the
  rounded constants (`q`, `eps0`, `xm`) used elsewhere.

Diagnostics:

- The slow and fast wave k_perp (`xkperp2_slow`, `xkperp2_fast`) use the density and the charge of ion species 1 only. In
  `ono_dispersion.f90` the thermal correction `delta` is 0, because the old code never set the thermal velocity for it.

### Errors from the audit

In December 2026 the code was compared with the papers. All errors are corrected except error 1, the conductivity at one
point, which is corrected only with `symmetric_op > 0`. What was checked, and the remaining differences from the papers, are
in `doc/papers/README.md`; the corrections in section 6 of `doc/changes.md`. With `symmetric_op = 0` these parts of the
code do not fit to each other, so E\*.J, `wdot` and the quasilinear power cannot agree exactly:

- The matrix uses the Z table with dk_par/dl for electrons (`z2_electron = 1`), `wdot` the plain Z function.
- `use_new_wdot` contains the one-point reactive terms. It agrees with E\*.J and hides error 1.
- The discrete curl term does not conserve power: 2 % in 529-JET-ql, 67 % in WHAM-mirror.
- `delta0` and the collisions are in E\*.J, not in `wdot` (also with the symmetric operator).

### Symmetric operator and mirrors (to do)

`symmetric_op = 2` (level B) with `nzfun = 1` is the recommended setting for a wave run in a mirror, and wherever ions
absorb at the second or a higher harmonic. `wdot` and B, C, E, F of Maxwellian ions have the gradient
terms too (`ql_gradient.f90`), and `wdot` agrees with E\*.J of each ion species within 1 %. `symmetric_op = 1` (level A)
is 3 to 10 times faster and enough for the first harmonic (529-JET-ql), but for D in WHAM-mirror it has 867 % in `wdot`
against 88 % in E\*.J, because of harmonic 4. The two columns of the block "Power balance" show it. What is missing, in
order of importance, is at the end of `doc/symmetric_operator/symmetric_operator.md`. In short:

- [ ] Decide whether the symmetric operator becomes the default (user).
- [ ] A mirror case for convergence studies. It needs stronger damping than WHAM-mirror, or averages over frequencies.
      With a new mirror case, first vary `nmodesx` and `nmodesy`, and look at |E+| beyond the last resonance and at the
      axis. Also vary the frequency by a few percent at fixed antenna current: a weakly damped central cell is a cavity, and
      its powers then depend on details. `examples/JET-minority` (D(H) in JET) is a tokamak case that converges: each
      species within 1 point from 64x64 to 96x96 modes. Its D absorbs at the second harmonic: 8 to 9 % with level B, but 5
      to 6 % in E\*.J and 12 to 15 % in `wdot` with level A.
- [ ] Noise of E parallel at high radial resolution in a mirror: a factor of 14 between 32 and 96 radial modes. The cause
      is not known.
- [ ] Conditions at the axis of a mirror for toroidal modes other than 0.
- [ ] Density that drops towards the throats of a mirror, for example as sqrt(1 - B/Bmax) with an empty loss cone. Now it is
      a function of the flux surface. Tested in a scratch copy: harmless with the symmetric operator, makes the noise of
      `symmetric_op = 0` worse. There is no input for it yet.
- [ ] Gradient terms that are missing: the mirror force is in, but not the second derivative of B nor dk_par/ds of the
      ions, which are formally of the same order: W/kappa is about 1 % in JET and 14 to 23 % in WHAM-mirror (l = 1 and 3). In
      the 1D test the second derivative did not help. Not tested: a resonance at the minimum of B, where it decides.
- [ ] Level B for electrons and for species with a CQL3D distribution (see below).
- [ ] Comparison with another code or a measurement. Power balance and convergence do not show that a result is right.

`doc/symmetric_operator/symmetric_operator_derivation.tex` derives all of this from the Vlasov equation (build with
`tectonic` or `pdflatex`, commit the PDF too). `test/physics/derivation_check.py` checks its equations.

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

- [ ] Test case with an anisotropic f. E\*.J and `wdot` of the species should agree (at the first harmonic, or with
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
  With `symmetric_op` 1 or 2 leave it at 0, the default: item 8 in section 10 of
  `doc/symmetric_operator/summary_mirror_symmetric_operator.md`.
  The regression cases with the symmetric operator keep a value so that the term is tested.
- The Z table of the electrons is interpolated linearly. At k_par = 0, z2 should be 0 but comes out as up to 1e-6
  (529-JET), and sigma_zz is z2 / k_par. Its error is 1 % at k_par = 1e-3 / m, 100 % at 1e-5 / m, and a factor of 50 for
  the one mode in 529-JET with k_par = 2e-7 / m. Because of this mode, E parallel changes by 4e-4 at a few points when
  pi changes in the 10th digit. So `pi` in `aorsa2dMain.F` still is 3.141592654, which limits the residual of the
  solution to about 1e-8. Interpolating z2 / zetai would fix it, but changes the results.
- k_phi near the axis of a mirror. R is never 0 on the grid (the first point is at dx/2), but `xkphi` still has a floor
  at R = 1 mm, reached in WHAM-mirror's domain above `nmodesx = 80`. The curl terms, the kernels and `ql_operator.f90` use
  1/R without a floor, so the two disagree there. Proposed, not done: remove the floor and stop if any R <= 0.
- The conductivity uses k_phi = n/R as a local plane wave, which is not valid within about a gyroradius of the axis (1.7
  cm for 5 keV D at 0.85 T). Idea: n/sqrt(R**2 + a**2) in the conductivity only, exact n/R in the curl terms. A
  modelling choice for the user; first compare a few values of `a` in WHAM-mirror.

## Run

Run `mpirun -n N /path/to/xaorsa2d` in a directory containing `aorsa2d.in` and the g-file it names. Without `nprow` and
`npcol` the most square process grid is used, otherwise N must equal `nprow*npcol`. `ulimit -s unlimited` may be needed.

Fastest on one machine: one rank and `OMP_NUM_THREADS` = number of cores. Always set it: without
it the kernels use one thread per rank, but OpenBLAS one per core in every rank. `OMPI_MCA_pml=ob1` saves the 0.2 s that
Open MPI 4 takes to look for a network (not for runs on several nodes). `run_case.sh` and `bench.py` set both. For
threads on one or two ranks, `mpirun` needs `--bind-to none` or `--map-by slot:PE=<threads>`: its default is one core.

Look at the results with `python/aorsa_post.py summary RUN` (terminal) and `python/plot_aorsa.py RUN` (PDF). Both have
`--help`.

## Architecture

`src/aorsa2dMain.F` (about 3500 lines) is one main program that does nearly everything in sequence. Its internal
routines are at the end, after `contains`:

1. `read_inputs` (`aorsa2din_mod.f90`) reads and checks the inputs. Set up the BLACS grid, loop over toroidal modes
   (`nsum_loop` over `nphi_array`).
2. Equilibrium: `eqdsk_setup` (`eqdsk_setup.f`), then profiles, flux averages, and the rotation matrix `urot` from the
   lab frame to the local B frame with its derivatives `durot` (`rotation_mod.f90`).
3. Optional distributions of CQL3D (`ndisti1`/`ndisti2 = 1`): `cql3d_input.f90` on rank 0, sent to all ranks with MPI
   (`read_distribution`).
4. Electron Z-function table (`electron_ztable.f90`).
5. Matrix fill (`wave_solver.f90`): the unknowns are E at the grid points inside the plasma. A 2D FFT over the modes
   turns each row of the Fourier collocation matrix into real space, exactly, and the points where E = 0 drop out. The
   conductivity is from `sigma_kernel.f90` (`species_sums`), vectorized over the modes, or from `dist_kernel.f90` for
   species with a CQL3D distribution. The transpose is stored. With `symmetric_op` (`symmetric_fill`) the conductivity
   is the average of two points, and `gradient_z.f90` has the gradients of B for the ions. `symmetric_op = 2` keeps this
   matrix and adds the difference to level B (`level_b.f90`) by iteration in step 6 (`level_b_solve`).
6. Solve: `lu_mod.f90` on one rank (own threaded LU with `zgemm3m` if the BLAS is OpenBLAS, otherwise `zgetrf`),
   ScaLAPACK on several. The printed condition number is that of this matrix. Then transform back to modes, and to real
   space (`wave_field`). `read_solution` takes the modes from `solution.nc` instead of steps 5 and 6.
7. Post-processing: plasma currents (`wave_currents`), quasilinear coefficients, power and `wdot` (`ql_operator.f90`
   with the kernels in `ql_kernel.f90`, modes sorted by Bessel interpolation node, and `ql_gradient.f90` for Maxwellian
   ions with `symmetric_op > 0` and `nzfun = 1`), driven current (`ehst_efficiency`), scaling to `prfin`.
8. Output on rank 0: `write_inputs` and `write_results`, with one call of `put` (`nc_out.f90`) per quantity.
   `mode_sum.f90` adds the powers and coefficients of the toroidal modes and writes the coefficients for CQL3D.

**Species** are the last index of arrays with the suffix `_sp`: 0 electrons, 1 to 6 ions, for example
`xn_sp(i, j, is)`. Only the namelist inputs have one name per species (`xn2`, `ti03`); they are copied to the
arrays once, after the namelist is read. Not all species are treated alike. Such exceptions have a comment in the
source, for example: `nboundary = 1` resets the edge density of e and 3 only.

Python (`python/`): `aorsa_io.py` reads the files and calculates derived quantities (E+, E-, sums over modes). In
`plot_aorsa.py` every page is a generator of plain data (`Page`, `Panel`) that is entered in `PAGES`; drawing is separate,
and `aorsa_post.py` shows the same data in the terminal (`termplot.py`, a copy of the file in CQL3D_turbo).
`export_aorsa.py` writes VTK files, `bharvey_3d` (MCGO) and `naoto_2d`.

## Speed

Results, limits of the hardware, what was tried without success and next steps are in doc/speedup_results.md. Before
and after a change to a kernel, run `test/bench.py` with both builds in turn (see test/README.md), with nothing else
running; times of different days differ by up to 20 %. A benchmark of a kernel alone can mislead: check the machine code
of the real build (`objdump -d obj/<file>.o`). gfortran 11 turned `v = v*d + t(:, j)` for 4 elements into scalar code, and
short copies into calls of `memcpy`.

- [ ] The next large step is the LU: single precision with refinement, then the same on a GPU.

## Other machines (to do there)

Everything of the turbo version has only run on one laptop: up to 10 ranks, and 4x2, 2x5 and 5x2 ranks x
threads, which agree with one rank to 4e-9. Ranks exchange data only through MPI, so several nodes should work, but
nobody has tried. Several ranks solve with ScaLAPACK; the faster `lu_mod.f90` is for one rank only. The machine files of
Perlmutter, Engaging and macOS were edited in January 2027 to take out PGPLOT, and not tried since.

- [ ] Perlmutter, GNU: `-std=f2003` was removed from `makeopts.perlmutter.gnu`, because the code uses Fortran 2008. The
      other flags in that file build the code on Ubuntu, but it has not been built on Perlmutter. Try `-O3` instead of `-O2`.
- [ ] Perlmutter, AOCC: `makeopts.perlmutter.aocc` still has `-std=f2003`. `zfun_vec.f90` and `sigma_kernel.f90` make
      their tables with 80-bit reals (`selected_real_kind(18)`), which this compiler may not have.
- [ ] `aorsa2dMain.F` calls `mpi_init`. With threads, MPI requires `mpi_init_thread` with `MPI_THREAD_FUNNELED` (all
      MPI calls are outside of the parallel regions).
- [ ] `batchscript.perlmutter` starts 4 ranks on one node and does not set `OMP_NUM_THREADS`. Its comment says 16 cores,
      but a CPU node has 128 in 8 memory domains. First try 8 ranks x 16 threads per node, then 1, 2 and 4 nodes.
- [ ] macOS and Engaging: build and run the tests. Then turn CI on for `turbo`.

## Things that break easily

- **New output:** one `put` in `write_results`, its name in `doc/outputs.md`, and new gold files for all cases. Only rank 0
  may call `put`. A quantity of each toroidal mode needs the dimension `mode`. If it belongs to the sum over modes, add it
  to `FIELDS` or `POWERS` in `python/aorsa_io.py`.
- **New input:** a default and comment in `aorsa2din_mod.f90`, an entry in its `namelist` statement, a check of its values
  in `read_inputs`, and a line in `doc/aorsa2d_namelist_descriptions.md`. A removed input goes to the list of old names
  there and in `python/update_input.py`. `test/check_inputs.py` finds what is missing.
- **Default reals have 8 bytes** (compiler flag). Files with the constants `r8` or `real64` do not depend on it.
- **Locals are SAVEd in files built with the default `COMPILE90` rule** (`-fno-automatic`), so an uninitialized local
  keeps its value from the last call. `orbit.f`, `ceez.f`, `profile_setup.f` and `cql3d_input.f90` have their own rules
  without it.
- **Allocatable locals are SAVEd too**, also in the internal procedures of `aorsa2dMain.F`. Deallocate them at the end, or
  the second toroidal mode stops.
- **Unset arrays look like zeros.** Large allocations usually start as zeros, so an array that is never set can pass
  every test. Check a new case or code path with `MALLOC_PERTURB_=10` (fills memory with huge numbers; 90 gives tiny
  ones and hides the problem) or with valgrind on a small grid.
- **Threads.** `wave_solver.f90`, `ql_operator.f90` and the kernels run OpenMP threads (one per rank unless
  `OMP_NUM_THREADS` is set) and have their own rules, `COMPILE_OMP` and `COMPILE_FAST` (with `-ffast-math`: no NaN tests
  there). SAVEd locals are not safe in them, so they must not call routines built with `COMPILE90`.
- **Few interfaces are checked** in the `.f` files and the main program. Many routines there are external with long
  positional argument lists. Check every call site when changing a signature.
- **Module dependencies are listed by hand** in the makefile. A new file needs an `OBJ_FILES` entry; a new `use`
  needs a dependency line, or `make -j` fails.
- **Grid limits are compile-time**: `nmodesmax`/`mmodesmax` in `size_mod.f90`. Do a clean rebuild after changing them.
  The arrays in `aorsa2dMain.F` have this size whatever the grid, so a rank needs about 0.2 GB even for a small one.
- **Input/output lists with a bound that depends on another index**, like `(((f(i,j,k), i = 1, n(k)), j = 1, m),
  k = 1, l)`: optimized gfortran 11 leaves out values. `-fno-frontend-optimize` in `compileropts.gnu` prevents it.
- `eqtype = 'mirror'` has special branches throughout (R=0 on the grid, no toroidal field). Search for `eqtype` when
  changing geometry or flux averages, and for `mirror` in `python/`. The grid must not extend beyond the throats, because
  the field-line trace goes on to its edge.
- In `eqdsk_setup.f`, `fdtau` and the blocks after `go to 200` are switched off. They are kept on purpose.
- Code that was removed and may be wanted again: slowing-down ions, the Z functions of Smithe (`nzfun` 2 and 3),
  `odd_order` and electron orbits (`z2_electron = 2`) in 13ce750; PGPLOT plots in 9fb25ff; a Z function with Hilbert
  transforms (`zfun_hilbert_mod.f90`) in 6bf4f6b~1.
- `.f` and `.F` files are fixed form with the 72-column limit; all files go through the preprocessor.
