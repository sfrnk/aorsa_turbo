[![Actions Status](https://github.com/ORNL-Fusion/aorsa/workflows/CI%20on%20Mac/badge.svg)](https://github.com/ORNL-Fusion/aorsa/actions)
[![Actions Status](https://github.com/ORNL-Fusion/aorsa/workflows/CI%20on%20Ubuntu/badge.svg)](https://github.com/ORNL-Fusion/aorsa/actions)

# Build & Run
## Dependencies

* netcdf / netcdff
* scalapack / blas / blacs
* mpi
* pgplot and X11
* cmake > 3.15

## Cori
### Build
```
git clone https://github.com/ORNL-Fusion/aorsa.git
cd aorsa
source machines/env.cori
make clean
make
```
### Run
```
source machines/env.cori
ulimit -s unlimited
cp -r examples $SCRATCH/
cd $SCRATCH/examples
cd DIIID-helicon
```
#### batchscript
```
sbatch batchscript.cori
```
#### interative
```
salloc -N 1 -C haswell -q interactive -t 01:00:00
srun -n 1 /path/to/xaorsa2d
```

## Ubuntu 18.04
### Build
```
apt-get install gfortran libblacs-openmpi1 libblacs-mpi-dev libopenmpi-dev pgplot5 libnetcdff-dev libscalapack-openmpi-dev libpng-dev libblas-dev libopenblas-dev libx11-dev
```
### Run
```
cd examples/DIIID-helicon
OMP_NUM_THREADS=1 mpirun -n 1 ../../xaorsa2d
```
Fastest on one machine: one rank (`nprow = npcol = 1` in `aorsa2d.in`), with threads on all cores:
```
OMPI_MCA_pml=ob1 OMP_NUM_THREADS=10 mpirun -n 1 --bind-to none ../../xaorsa2d
```
`OMP_NUM_THREADS` is the number of cores. Without `--bind-to none`, Open MPI keeps all threads of the rank on one core.
`OMPI_MCA_pml=ob1` (shared memory only) makes Open MPI start 0.2 s faster.

## osx-mojave
### Build
```
brew cask install xquartz
brew install open-mpi scalapack pgplot netcdf
git clone https://github.com/ORNL-Fusion/aorsa.git
cd aorsa
make 
cd test
ctest
```

# Tests
```
make
cd test
ctest -j6 --output-on-failure   # all cases, or ./runtests.sh to run them one after the other
```
Takes about 15 seconds with OpenBLAS (`libopenblas-dev` on Ubuntu). The cases and what they cover are described in
[test/README.md](test/README.md). CI is currently off for the `turbo` branch.

# Inputs
  - `ZTABLE.TXT` - numerical lookup table for Plasma Dispersion function 
  - `grfont.dat` - needed for graphics in both AORSA and CQL3D
  - `Ztable` - numerical lookup table for Plasma Dispersion function
  - `geqdsk` - EFIT G-EQDSK file for tokamak equilibrium, name is given in aorsa2d.in
  - `aorsa2d.in` - fortran namelist file for code parameters
    + processors: nprow,npcol - processor grid. Typically equal. nprow x npcol = nproc requested for batch job
    + profiles: iprofile=3 doubly parabolic, iprofile=5 numerical in STATE block
      - doubly parabolic options

# Outputs
  - `out15` - run time logging messages
  - `profstat.dat` - time in every part of the code (min, mean and max over the ranks); the same table is printed at the
    end of the standard output
  - `bharvey, bharvey_3d` - also aorsa\_flds\_xyz.dat in mcgo for nphi=2,nphi>1
  - `log_aorsa2d` - run time logging messages
  - `out237` - f(v) in polar and cartesian mesh for plotting
  - `cql3d.out` - f, df/vperp, df/dvpar for aorsa2dMain
  - vtk files (viewed with Visit or paraview or mayavi). 2D and 3D plots
    - `Bql_avg_2D.vtk`, Cql\_avg\_2D.vtk - Quasilinear diffusion coefficients, optional with flag
    - `E_kicks_2D.vtk` - for monte carlo kicks. optional with flag, 
    - `Eb_spectrum.vtk` - RF electric field Poynting\_2D.vtk
    - `Bfield_2D.vtk` - magnetic equilibrium or RF?
    - `Efield_2D.vtk`  - electric field from RF 
    - `capd.vtk` - contour plots of dispersion relation D(k,x)
  - misc text files
    - `fpm` power profiles and quasilinear coefficients for each nphi
    - `fpm2` bx,by,bz
  - Postscript output (from pgplot). When using the giza library these are pdf files.
    - `aorsa2d.ps` - main output. 1D and 2D field and power plots
    
      Colors for curves for species specific profiles are electrons: red, ions: cyan (majority), blue, green, magenta, orange, yellow 
      in order of species index from aorsa2d.in
      + slide p1+  - contour plots of the Ztable
      + slide p15+ - density and temperature profiles
      + slide p80+ - 2D contour plots of alpha, beta, and b components of rf electric fields and currents
      + slide p92+ - 1D plots of Eplus,Eminus,Eparallel. 2D contours of J.E and Wdot (power deposition)
      + slide p111+ - 1D and 2D plots of power spectra; useful for testing convergence
      + slide p123+ - 2D plots of absolute value of components of E
      + slide p130+ - 2D Btor and Bpol equilibria and dl/B
      + slide p133+ - power from quasilinear, J.E, and Wdot comparisons
    - `movie.ps` - frames of 2D electric field as a time harmonic movie to show phase velocity
    - `disper.ps` - dielectric properties of the wave. kperp for branches, location of resonances, etc.
    - `eqdsk_setup.ps` - show equilibrium properties from EFIT G-EQDSK file

# Other Notes
This directory contains the stable release of AORSA. 

| File or folder | Contents |
|---|---|
| `makefile` | Builds everything, run `make` in this directory |
| `src` | Source code. `src/CQL3D_SETUP` reads CQL3D distribution functions |
| `machines` | One `makeopts.<system>` for each computer, the `compileropts.<compiler>` they share, and module and batch scripts. Run `sbatch machines/batchscript.perlmutter` from this directory |
| `test` | Regression tests, see [test/README.md](test/README.md) |
| `examples` | Example inputs. To start with: [examples/JET-minority](examples/JET-minority/README.md), a tokamak case with scripts to change inputs, compare runs and plot them |
| `doc` | The inputs in `aorsa2d.in` ([doc/aorsa2d_namelist_descriptions.md](doc/aorsa2d_namelist_descriptions.md)), errors found in a comparison with the papers ([doc/audit.md](doc/audit.md)), the symmetric wave operator and what is missing there ([doc/symmetric_operator.md](doc/symmetric_operator.md)), and publications on AORSA and its methods (`doc/papers`) |
