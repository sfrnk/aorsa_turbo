# Regression tests

Each case directory has the inputs of one run and `gold.nc` with the expected results. `run_case.sh` runs `xaorsa2d` in a
scratch directory `<case>/run/`, and `compare.py` compares `aorsa2d.nc` with the gold file, variable by variable. Needed:
numpy and scipy.

```
cd test
ctest -j6 --output-on-failure  # all cases in parallel, 15 seconds
./runtests.sh                  # the same, one after the other
ctest -R Helicon               # one case: Helicon, Whistler, JET$, JET-ql, JET-cql3d, JET-reversed, Mirror ...
DIIID-helicon/test.sh          # one case directly
```

| Case | Ranks | Modes | Time |
|---|---|---|---|
| DIIID-helicon | 1 | 16x16 | 1 second |
| DIIID-whistler | 1 | 16x16 | 1 second |
| 529-JET | 4 | 64x64 | 8 seconds |
| 529-JET-ql | 4 | 32x32 | 1 second |
| 529-JET-cql3d | 4 | 32x32 | 1 second |
| 529-JET-reversed | 1 | 16x16 | 1 second |
| WHAM-mirror | 4 | 16x32 | 1 second |
| WHAM-mirror-sym | 1 | 16x32 | 12 seconds |
| JET-minority-sym | 4 | 24x24 | 2 seconds |
| 529-JET-cql3d-sym | 1 | 24x24 | 1 second |

All except the first three turn on `wdot` and the quasilinear coefficients. They are too coarse to be physical, and are
only there to show when results change.

- `DIIID-whistler`: two toroidal modes, and their sum scaled to `prfin`.
- `529-JET-ql`: Maxwellian species.
- `529-JET-cql3d`: the same, with deuterium read from `cql3d_maxwellian.nc`. Also compares the coefficients B, C, E and F
  in `out_cql3d.coef1`.
- `529-JET-reversed`: 529-JET-ql with the sign of F = R B_phi changed in the g-file (`g_reversed`). This is the mirror
  image in Z of a plasma with F < 0.
- `WHAM-mirror`: mirror geometry (`eqtype = 'mirror'`), deuterium with flat profiles, a 26 MHz loop antenna at the second
  harmonic, and the domain cut at |Z| of about 0.85 m. The deuterium is split over all six ion species in unequal parts,
  so a mistake with a species index shows: `wdot` of a species must be proportional to its density. Uses the Z function
  directly (`z2_electron = 0`) instead of the electron table. The central cell is a cavity with a resonance close to
  26 MHz, so do not use this case to study convergence or to compare operators (see
  [doc/symmetric_operator](../doc/symmetric_operator/symmetric_operator.md)).
- `WHAM-mirror-sym`: the same with the symmetric operator (`symmetric_op = 1`, `nzfun = 1`), for `nphi` = 0 and 1. To save
  time it has two deuterium species, `lmax = 3` and a smaller velocity mesh. Most of the time goes to the quasilinear
  coefficients with the gradient terms (`src/ql_gradient.f90`).
- `JET-minority-sym`: `examples/JET-minority` on a coarse grid. The symmetric operator with the Bessel functions of both
  modes (`symmetric_op = 2`, `src/level_b.f90`), with the gradient terms and `upshift = -1`, on 2x2 ranks.
- `529-JET-cql3d-sym`: 529-JET-cql3d with the symmetric operator without gradient terms (`symmetric_op = 1`, `nzfun = 0`)
  and with collisions (`xnuome`, `xnuomi`). Also compares `out_cql3d.coef1`.

In the last three, E\*.J plus the artificial absorption has to be 100.0000 % of the emitted power (block "Power balance"
in `run/logfile`).

`cql3d_maxwellian.nc` is a synthetic CQL3D file with the same Maxwellian. To change it, edit `make_cql3d.py` in the case
directory and run it.

`check_inputs.py` (the test "Inputs") checks that every input is used in the source and is described in
`doc/aorsa2d_namelist_descriptions.md` with its default, and that the input files have no others.

## Tolerances

A value passes if it is within 1e-5 of the largest value of its array, for one species and toroidal mode, or within 3e-5
of itself. A few quantities that are sensitive to rounding have a looser limit; `LOOSE` in `compare.py` says why. Timers,
the text of the inputs and the number of ranks are not compared. A variable that is only in one of the two files is an
error.

This is loose enough for the gold files to hold across compilers and machines (fused multiply-add alone changes the
last digits), so a failure means that the results changed. On failure the variables with the largest differences are
listed; the log of the run is `<case>/run/logfile`.

All cases on one rank with threads, instead of the process grid in `aorsa2d.in` (one rank has its own solver):

```
GRID=1x1 OMP_NUM_THREADS=10 test/runtests.sh
```

`XAORSA=/path/to/exe` tests another executable, `RUNDIR=run_name` uses another scratch directory, and `MPIRUN` sets the
launcher.

## Updating the gold files

Only for an intended change in results. Explain the change in the commit message.

```
test/compare.py --make test/<case>/run/aorsa2d.nc test/<case>/gold.nc
cp test/<case>/run/out_cql3d.coef1 test/<case>/gold-out_cql3d.coef1       # the two cases with CQL3D
```

A new variable in `aorsa2d.nc` needs new gold files too.

## Checking that a change does not alter results

On one machine with one compiler the output is repeatable to the last digit, so a refactoring can be checked more
strictly than the gold files allow. Keep a build from before the change and compare the two, here from the top directory:

```
test/bench.py DIIID-whistler WHAM-mirror 529-JET-ql --ref /path/to/old/xaorsa2d --same
test/bench.py WHAM-mirror --set nmodesx=8 --set nmodesy=8 --set upshift=-2 --ref /path/to/old/xaorsa2d --same
```

This compares `aorsa2d.nc` variable by variable and the other files byte for byte, and mentions differences in the
printed text. The second line shows how to reach options that no case uses. Build both with

```
make OPTIMIZATION="-O1 -ffp-contract=off"
```

With the normal flags the compiler may round a loop differently from the same statements written out.

For changes that alter rounding, compare full-precision dumps instead:

```
AORSA_DUMP=dump mpirun -n 4 /path/to/xaorsa2d           # or test/bench.py --dump
test/compare_dump.py new/dump old/dump
```

`compare_dump.py` prints the largest difference of each array relative to its maximum. Compiler flags alone give up to
7e-9 (parallel electric field in the JET cases), so the default limit is 1e-8. Add new quantities to
`src/dump_results.inc`.

**Builds from before January 2, 2027** (before 13ce750) also write a dump, but they need the old input (with
`nphi_number`), the file `grfont.dat` of that version in `PGPLOT_FONT`, and for some options the tables `Ztable` and
`ZTABLE.TXT`. So `bench.py --ref` does not work with them: take the whole old version with `git worktree add`, run the
case there, and compare the dumps. `eminus` differs, because of an error in the old code.

New code that leaves something unset often passes all tests, because new memory is usually zero. Run the cases once with
`MALLOC_PERTURB_=10`, which fills it with huge numbers.

## Other checks

Not part of `ctest`. The commands are at the top of each file.

| File | Checks |
|---|---|
| `ztable_check.f90` | Table of the electron Z function against the direct sums |
| `gradient_z_check.f90` | Integrals with the gradients of B against direct integration |
| `physics/ql_gradient.py` | The resonance along the orbit that `wdot` and the quasilinear coefficients use with these gradients |
| `physics/orbit1d.py` | The local operators against full orbits along the axis of a mirror |
| `physics/solver.py` | Solves the wave equation of a run again with separate formulas. JET-minority at 24x24: same powers to 1e-4 %, same field to 4e-5 |
| `physics/derivation_check.py` | The equations of the derivation in `doc/symmetric_operator` |

## Timing

Every run ends with a table of the parts of the code that took more than 0.01 s. All timers are in `aorsa2d.nc`
(`python/aorsa_post.py timers RUN`). The self time of a timer excludes the timers inside it; "total (untimed)" is what no
timer covers. Timers are in `src/prof_mod.f90`: add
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

## Not covered

Large parts of the code are not exercised by these cases, including real CQL3D distributions. The list to work through
is in CLAUDE.md, "Test coverage gaps".

`pyctest-runner.py` runs the same cases through pyctest.
