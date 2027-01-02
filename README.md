# AORSA2D

AORSA2D calculates radio-frequency waves in a hot, magnetized plasma: the electric field in the poloidal plane of a
tokamak or along a mirror, for given toroidal mode numbers. The conductivity keeps all orders in k_perp rho. From the
field it calculates the absorbed power of each species, the driven current, and the quasilinear diffusion coefficients
for a Fokker-Planck code (CQL3D), whose distribution functions it can read back.

It is a parallel Fortran program (MPI, OpenMP, ScaLAPACK). All results go to one netCDF file, and Python scripts make the
plots. The methods are described in the papers in [doc/papers](doc/papers/README.md).

```
make -j8                                     # build ./xaorsa2d
cd examples/JET-minority
./run.py                                     # hydrogen minority in JET, half a minute on 16 cores
../../python/aorsa_post.py summary run_base  # absorbed power by species, in the terminal
../../python/plot_aorsa.py run_base          # all plots: run_base/aorsa2d.pdf
```

Contents: [Build](#build) · [Run](#run) · [Input](#input) · [Output](#output) · [Plots](#plots) ·
[Which settings](#which-settings) · [Coupling to CQL3D](#coupling-to-cql3d) · [Tests](#tests) · [Files](#files)

## Build

Needed: a Fortran compiler (2008), MPI, ScaLAPACK with BLAS and LAPACK, netCDF with its Fortran interface. For the Python
scripts and the tests: Python 3.8 or newer with numpy, scipy and matplotlib; plots in the terminal need plotext 5.3.

| System | Install first | State |
|---|---|---|
| Ubuntu 20.04, 22.04, 24.04 | `apt-get install gfortran libopenmpi-dev libscalapack-openmpi-dev libnetcdff-dev libopenblas-dev` | 22.04 is used for development |
| macOS | `brew install gfortran open-mpi scalapack netcdf-fortran` | Not tested since the plot library was removed |
| Perlmutter (GNU, AOCC) | modules `cray-hdf5`, `cray-netcdf` | Not tested with this version |
| Engaging (eofe7) | `source machines/modules.eofe7` | Not tested with this version |

Then `make -j8` in this directory. The makefile recognizes the system and includes `machines/makeopts.<system>`. For
another computer, copy the file of a similar one and add a test for it in the makefile.

On Ubuntu, `libopenblas-dev` is important: with the reference BLAS the solution takes 5 times as long. After a change in
`machines/`, run `make clean` first.

## Run

The run directory needs `aorsa2d.in` and the equilibrium (a g-file) that it names.

```
cp -r examples/DIIID-helicon my_run && cd my_run
ulimit -s unlimited
OMP_NUM_THREADS=1 mpirun -n 1 ../xaorsa2d
```

- **On one machine, one rank with threads is fastest.** `OMP_NUM_THREADS` is the number of cores:

  ```
  OMPI_MCA_pml=ob1 OMP_NUM_THREADS=10 mpirun -n 1 --bind-to none ../xaorsa2d
  ```

  Without `--bind-to none`, Open MPI keeps all threads on one core. `OMPI_MCA_pml=ob1` (shared memory only) makes it
  start 0.2 s faster.
- **Several ranks** share the matrix, for grids that do not fit on one node. Without `nprow` and `npcol` in the input the
  most square process grid is used. Set `OMP_NUM_THREADS` here too.
- **Memory:** the matrix has 16 bytes times (3 times the number of grid points in the plasma) squared: 0.8 GB for
  64x64 modes in JET, 13 GB for 128x128.
- **Perlmutter:** `sbatch machines/batchscript.perlmutter` in this directory is a starting point.

## Input

`aorsa2d.in` is a Fortran namelist. All inputs with their defaults are in
[doc/aorsa2d_namelist_descriptions.md](doc/aorsa2d_namelist_descriptions.md). The smallest useful input has the grid
(`nmodesx`, `nmodesy`), the equilibrium (`eqdsk`), the frequency and toroidal mode numbers (`freqcy`, `nphi_array`), the
species with their profiles, and the antenna.

**Inputs of older versions** have names that no longer exist. The run stops and lists them. Convert such a file once:

```
python/update_input.py old/aorsa2d.in aorsa2d.in      # without the second name: only shows the changes
```

## Output

| File | Contents |
|---|---|
| `aorsa2d.nc` | All results in SI units (temperatures in eV) and double precision, for every toroidal mode, with the input file and the git commit |
| `out_cql3d.coef1`, `out_cql3d.coef2` | Quasilinear coefficients B, C, E and F of ion species 1 and 2, if they have a distribution of CQL3D |
| standard output | Short log: main parameters, absorbed power, timers |

[doc/outputs.md](doc/outputs.md) describes the variables, and what has become of the files and plots of older versions.
To read the results in Python:

```python
from aorsa_io import Run               # in python/
run = Run('my_run')
m = run.mode(0)                        # first toroidal mode. run.total(): sum over the modes
m['R'], m['Z'], m['eb']                # E parallel, complex, (R, Z)
m['wdotavg'][:, 2], run.names          # absorbed power of ion species 2 against rhon
```

## Plots

Each script explains its options with `--help`. `RUN` is the directory of a run.

| Command | Shows |
|---|---|
| `python/plot_aorsa.py RUN` | One PDF with 40 to 50 pages: summary, power, equilibrium, profiles, cold plasma, fields, absorption, Fourier spectrum, coefficients. `--pages power,wave` selects |
| `python/plot_aorsa.py RUN --summary` | The most important results on one page |
| `python/plot_aorsa.py RUN --pages power` | E\*.J against `wdot` and the quasilinear power, for each species |
| `python/plot_aorsa.py RUN --movie eb.gif` | The field in the course of one period |
| `python/aorsa_post.py summary RUN` | Parameters, absorbed power and power balance, in the terminal |
| `python/aorsa_post.py compare RUN1 RUN2` | Absorbed power of several runs |
| `python/aorsa_post.py power RUN`, also `profiles`, `fields`, `map`, `spectrum`, `equil`, `timers`, `list` | Plots and tables in the terminal |
| `python/export_aorsa.py vtk RUN` | Files for ParaView and VisIt. Also `mcgo` and `naoto` (synthetic diagnostic) |

**Look at every new case:** the spectrum page (the Fourier modes have to decay towards the edge), and the power page. A
species whose E\*.J and `wdot` disagree is not to be trusted, and neither are its coefficients for CQL3D. Then repeat the run
with more modes.

## Which settings

| Case | Setting |
|---|---|
| Mirror, or ions that absorb at the second or a higher harmonic | `symmetric_op = 2`, `nzfun = 1`, `delta0 = 0` |
| Ions at the first harmonic | `symmetric_op = 1`, `nzfun = 1`, `delta0 = 0`: 3 to 10 times faster |
| To compare with older results | `symmetric_op = 0`, the default. Its reactive currents absorb or generate power: 6 % in a JET case, 49 % in a mirror |
| Electrons (Landau damping, TTMP) in a tokamak | `z2_electron = 1` |
| Waves in the scrape-off layer too | `nboundary = 0`, with values of density and temperature at the edge |

The reasons, with measurements, are in [doc/symmetric_operator](doc/symmetric_operator/symmetric_operator.md); a longer
introduction is [the summary for mirrors](doc/symmetric_operator/summary_mirror_symmetric_operator.md).

## Coupling to CQL3D

- **From CQL3D:** with `ndisti1 = 1` (or `ndisti2 = 1`) ion species 1 (or 2) has the distribution function in the netCDF
  file `netcdf_file1` (`netcdf_file2`). It needs `nkperp > 0` and an odd `nupar`.
- **To CQL3D:** with `nzeta_wdoti` (and `nzeta_wdote` for electrons) the run calculates B, C, E and F. For these species
  they go to `out_cql3d.coef1` and `coef2`, in the binary format `CQLRDC01` of CQL3D_turbo, which recognizes it by itself
  (`docs/rdc_binary_format.md` there). Older versions of CQL3D cannot read it.

## Tests

```
cd test
ctest -j6 --output-on-failure        # 15 seconds. ./runtests.sh: one after the other
```

[test/README.md](test/README.md) describes the cases, and how to check that a change of the code does not change results.

## Files

| File or folder | Contents |
|---|---|
| `src` | Source code. `aorsa2dMain.F` is the main program |
| `python` | Plots, terminal output, export, conversion of old inputs |
| `machines` | Options for each computer and compiler |
| `test` | Regression tests, comparison and timing of runs, independent checks of the physics (`test/physics`) |
| `examples` | Inputs. To start with: [examples/JET-minority](examples/JET-minority/README.md), with a script to change inputs and compare runs |
| `doc` | [Inputs](doc/aorsa2d_namelist_descriptions.md), [outputs](doc/outputs.md), [all changes of the turbo version](doc/changes.md), [speed](doc/speedup_results.md), [symmetric operator and gradients along B](doc/symmetric_operator/symmetric_operator.md), [papers](doc/papers/README.md) |
| `CLAUDE.md` | Notes for developers: structure of the code, known bugs, what is left to do |

AORSA was developed at Oak Ridge National Laboratory (https://github.com/ORNL-Fusion/aorsa). This is the turbo version.
