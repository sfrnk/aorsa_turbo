# Regression tests

Each case directory has the inputs for one run and `gold-*` files with the expected output. `run_case.sh` runs
`xaorsa2d` in a scratch directory `<case>/run/` and compares the output with `compare.py`.

```
cd test
./runtests.sh                  # all cases, one after the other
ctest -j6 --output-on-failure  # the same through ctest, cases in parallel
ctest -R Helicon               # one case: Helicon, Whistler, JET$, JET-ql, JET-cql3d, JET-reversed, Mirror ...
DIIID-helicon/test.sh          # one case directly
```

| case           | ranks | modes | time       |
| -------------- | ----- | ----- | ---------- |
| DIIID-helicon  | 1     | 16x16 | 1 second   |
| DIIID-whistler | 1     | 16x16 | 1 second   |
| 529-JET        | 4     | 64x64 | 8 seconds  |
| 529-JET-ql     | 4     | 32x32 | 1 second   |
| 529-JET-cql3d  | 4     | 32x32 | 1 second   |
| 529-JET-reversed | 1   | 16x16 | 1 second   |
| WHAM-mirror    | 4     | 16x32 | 1 second   |
| WHAM-mirror-sym | 1    | 16x32 | 12 seconds |
| JET-minority-sym | 4   | 24x24 | 2 seconds  |
| 529-JET-cql3d-sym | 1  | 24x24 | 1 second   |

DIIID-whistler has two toroidal modes. `out38`, `out138` and `rho` are those of the last one; `out_swim` has the power
of each species summed over the modes.

All except the first three turn on `wdot` and the quasilinear coefficients. They are too coarse to be physical, and are only there
to show when results change.

- `529-JET-ql`: Maxwellian species. Compares `out38`, which has `wdot` and the quasilinear power.
- `529-JET-cql3d`: the same, with deuterium read from `cql3d_maxwellian.nc`. Also compares the coefficients B, C, E
  and F in `out_cql3d.coef1`.
- `529-JET-reversed`: 529-JET-ql with the sign of F = R B_phi changed in the g-file (`g_reversed`). This is the mirror
  image in Z of a plasma with F < 0. Compares `out38`.
- `WHAM-mirror`: mirror geometry (`eqtype = 'mirror'`), deuterium with flat profiles, a 26 MHz loop antenna at the
  second harmonic, and the domain cut at |Z| of about 0.85 m. The deuterium is split over all six ion species in unequal
  parts, so a mistake with a species index shows: `wdot` of a species must be proportional to its density. Uses the Z
  function directly (`z2_electron = 0`) instead of the electron table. Compares `out38` and `out138`. The central cell
  is a cavity with a resonance close to 26 MHz, so do not use this case to study convergence or to compare operators
  (see `doc/symmetric_operator.md`).
- `WHAM-mirror-sym`: the same with the symmetric operator (`symmetric_op = 1`, `nzfun = 1`), for `nphi` = 0 and 1. To save
  time it has two deuterium species, `lmax = 3` and a smaller velocity mesh. Most of the time goes to the quasilinear
  coefficients with the gradient terms (`src/ql_gradient.f90`).
  Compares `out38` (`nphi = 1`) and `out_swim` (power of both).
- `JET-minority-sym`: the case of `examples/JET-minority` on a coarse grid. The symmetric operator with the Bessel
  functions of both modes (`symmetric_op = 2`, `src/level_b.f90`), with the gradient terms and `upshift = -1`, on 2x2
  processes. Compares `out38`.
- `529-JET-cql3d-sym`: 529-JET-cql3d with the symmetric operator without gradient terms (`symmetric_op = 1`,
  `nzfun = 0`) and with collisions (`xnuome`, `xnuomi`). Compares `out38` and `out_cql3d.coef1`.

In the last three E\*.J plus the artificial absorption has to be 100.0000 % of the emitted power (block "Power balance"
in `out15`).

`cql3d_maxwellian.nc` is a synthetic CQL3D file with the same Maxwellian. To change it, edit `make_cql3d.py` in the case
directory and run it (needs numpy and scipy); the test itself only needs the `.nc` file.

## Tolerances

`out38` is compared quantity by quantity using `out38.layout`, which lists the arrays in the order the code writes
them. A value passes if it is within one unit of the last printed digit, or within 1e-5 of the largest value in its
array. A few quantities that are sensitive to rounding have a looser `tol=`; the layout file says why.
`out_cql3d.coef1` is compared the same way. Files without a layout (`out138`, `rho`) are compared number by number with
a relative tolerance of 1e-6.

This is loose enough for the gold files to hold across compilers and machines (fused multiply-add alone changes the
last digits), so a failure means the results changed. If you add, remove or move a write to unit 38, update
`out38.layout` and the gold files.

All cases on one rank with threads, instead of the process grid in `aorsa2d.in` (one rank has its own solver):

```
GRID=1x1 OMP_NUM_THREADS=10 test/runtests.sh
```

## Checking that a change does not alter results

On one machine with one compiler the output is repeatable to the last digit, so a refactoring can be checked more
strictly than the gold files allow. Keep a build from before the change and compare the two runs, here from the top
directory:

```
test/bench.py DIIID-whistler WHAM-mirror 529-JET-ql --ref /path/to/old/xaorsa2d --same
test/bench.py WHAM-mirror --set nzfun=2 --set nmodesx=8 --set nmodesy=8 --ref /path/to/old/xaorsa2d --same
```

This compares all output files, plots and the full-precision dump byte for byte, and only mentions differences in
printed text. The second line shows how to reach options that no case uses. Build both with

```
make OPTIMIZATION="-O1 -ffp-contract=off"
```

With the normal flags the compiler may round a loop differently from the same statements written out.

`out38` has only 5 digits. For changes that alter rounding, compare full-precision dumps instead:

```
AORSA_DUMP=dump mpirun -n 4 /path/to/xaorsa2d           # or test/bench.py --dump
test/compare_dump.py new/dump old/dump
```

The fast text files and the electron Z table are checked against the plain versions by `text_io_check.f90` and
`ztable_check.f90`, the gradient terms of the symmetric operator against direct integration by `gradient_z_check.f90`
(commands at the top of each file). `physics/ql_gradient.py` checks the resonance along the orbit that `wdot` and the
quasilinear coefficients use with these gradient terms. `physics/orbit1d.py` compares the local operators with full orbits
along the axis of a mirror, and `physics/solver.py` solves the wave equation of a run again with separate formulas
(JET-minority at 24x24: same powers to 1e-4 %, same field to 4e-5). They need numpy and scipy and are not part of `ctest`.

`compare_dump.py` prints the largest difference of each array relative to its maximum. Compiler flags alone give up to
7e-9 (parallel electric field in the JET cases), so the default limit is 1e-8. Builds from before the new solver
(baf0c19) differ by more, because of the rounded pi in `aorsa2dMain.F`: set it to 3.14159265358979324 in both copies.
Add new quantities to `src/dump_results.inc`.

## Timing

Every run ends with a table of the time in each part of the code, also written to `profstat.dat`. The self time of a
timer excludes the timers inside it; "total (untimed)" is what no timer covers. Timers are in `src/prof_mod.f90`: add
`call profstart('name')` and `call profend('name')` around new code.

`bench.py` runs cases one after the other in `test/work/` and keeps the results:

```
test/bench.py 529-JET-ql 529-JET --ref /path/to/old/xaorsa2d --repeat 3
test/bench.py --show ref new --top 10
test/bench.py 529-JET-ql --set nmodesx=128 --set nmodesy=128 --set nuper=65 --set nupar=129 --label large
```

The last line is the large JET case, close to production size (3 minutes and 13 GB with `--grid 1x1 --threads 10`). The
results so far are in [doc/speedup_results.md](../doc/speedup_results.md). `limits.f90` measures what the machine can do
(matrix product, LU, memory, exp, text output), to judge how far a part of the code is from its limit. Run nothing else
at the same time, and use at most one thread per core.

## Updating the gold files

Only for an intended change in results: copy the file from `<case>/run/` over `<case>/gold-<file>` and explain the
change in the commit message.

## Not covered

Large parts of the code are not exercised by these cases, including real CQL3D distributions. The list to work through
is in CLAUDE.md, "Test coverage gaps".

`pyctest-runner.py` runs the same cases through pyctest.
