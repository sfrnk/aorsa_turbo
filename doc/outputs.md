# Outputs of AORSA2D

| File | Contents |
|---|---|
| `aorsa2d.nc` | All results. Written by rank 0 at the end of the run |
| `out_cql3d.coef1`, `out_cql3d.coef2` | Quasilinear coefficients of ion species 1 and 2 for CQL3D, only for species with a distribution of CQL3D (`ndisti1`, `ndisti2`) |
| standard output | Short log: main parameters, table of the absorbed power, timers. With `symmetric_op > 0` also the block "Power balance", before the scaling to `prfin` |

With the environment variable `AORSA_DUMP=name` the run also writes its main arrays to `name`, in full precision. This is
for `test/compare_dump.py`, which compares two versions of the code.

Contents: [Reading aorsa2d.nc](#reading-aorsa2dnc) · [Variables](#variables) ·
[Coefficients for CQL3D](#quasilinear-coefficients-for-cql3d) · [Files of older versions](#files-of-older-versions) ·
[Plots of older versions](#plots-of-older-versions)

## Reading aorsa2d.nc

- **Format:** netCDF with 64-bit offsets. `scipy.io.netcdf_file`, `ncdump`, Matlab and everything that uses the netCDF
  library can read it. Reals have 8 bytes.
- **Units:** SI, and eV for temperatures. Every variable has the attributes `long_name` and `units`.
- **Order of the indices:** `(R, Z, species, mode)` as in the Fortran code. `ncdump` and plain Python show them reversed.
- **`species`:** only those in the plasma. The variable `species` has their numbers: 0 electrons, 1 to 6 ions.
- **`mode`:** the toroidal modes in the order of `nphi_array`. With several modes each is stored on its own, and the
  factors for their sum with it. `Run.total()` in `python/aorsa_io.py` adds them.
- **Complex fields** are two variables, `ealpha_re` and `ealpha_im`.
- **Scaling:** with `prfin > 0` fields, currents and powers are scaled to this power. `pscale` is the factor of the powers.
  With several toroidal modes each mode is stored as it is for the given antenna current, and only the sum is scaled:
  `mode_weight` is the factor of the fields of a mode, `sum_scale` that of the powers of the sum.
- **Flux surface averages:** the value with index n is the average between `rhon(n)` and `rhon(n+1)`.
- **Power densities** are in W/m³, integrated powers in W for the whole torus.

```python
import sys; sys.path.insert(0, 'aorsa_turbo/python')
from aorsa_io import Run

run = Run('my_run')                          # the directory or the file
print(run.names)                             # ['e', 'D', 'He3']
m = run.mode(0)                              # one toroidal mode
t = run.total(phi=0.)                        # the sum of all modes at a toroidal angle
m['eplus'], m['ealpha']                      # complex, (R, Z). E+ is calculated here
m['redotjavg'][:, 1], run['rhon']            # E*.J of the first ion against rho
run.inputs()['freqcy']                       # an input of the run
```

`python/aorsa_post.py list RUN` prints all variables of a file with their description, `list RUN wdot` only those with this
text.

## Variables

(R, Z) stands for the poloidal plane, rho for `rhon`, s for species, m for mode.

| Group | Variables |
|---|---|
| **Run** | Attributes: git commit, `eqtype`. `input_file`, `namelist` (text: the input file, and all inputs with defaults), `freq`, `omgrf`, `prfin`, `ranks`, `timer_*`, `counter_*` |
| **Grid** | `R`, `Z`, `kx`, `ky`, `box`, `rhon`, `thetam`, `R_flux`, `Z_flux` (R and Z of rho and theta), `jmid` (index of the midplane), `xk_cutoff` |
| **Species** | `species`, `charge`, `mass`, `cql3d` (1: distribution of CQL3D) |
| **Equilibrium** (R, Z) | `rho`, `rho_pol`, `rho_tor`, `theta`, `bmod`, `bxn`, `byn`, `bzn` (direction of B), `bmod_mid`, `qsafety`, `gradprlb`, `dldb`. Numbers: `psilim`, `R_axis`, `Z_axis`, `b0`. Of the g-file: `psi_eqdsk`, `rho_tor_eqdsk`, `q_eqdsk`. One field line: `R_line`, `Z_line` |
| **Plasma** | (R, Z, s): `density`, `temperature`. (R, Z): `nu_star` |
| **Antenna** | `xjx`, `xjy`, `xjz` (R, Z), `i_antenna`, `p_antenna` |
| **Fields** (R, Z, m), complex | `ealpha`, `ebeta`, `eb` (across and along B), `ex`, `ey`, `ez` (R, Z, phi), `bxwave`, `bywave`, `bzwave`, `ntilda_e`. Fourier modes (kx, ky, m): `ealphak`, `ebetak`, `ebk` |
| **Plasma current** (R, Z, m), complex | `xjpx`, `xjpy`, `xjpz`, and those of the electrons `xjpxe`, `xjpye`, `xjpze` |
| **Absorbed power** | (R, Z, s, m): `redotj` (from the currents, 1/2 Re E\*.J), `wdot` (quasilinear). Averages (rho, s, m): `redotjavg`, `wdotavg`, `wdot_ql` (from the coefficients B and C). Totals (s, m): `p_redotj`, `p_wdot`, `p_wdot_ql`; (m): `p_redotj_edge`, `p_wdot_edge` (at rho > 1), `p_artificial` |
| **Force, flow, driven current** | `fz0`, `fz0avg`, `fpsi0`, `ftheta0`, `xjhat`, `xkhat`, `gpsi_avg`, `kpsi_avg`, `omgexb`, `uzeta`, `utheta`, `xjprlavg`, `i_driven` |
| **Averages** (rho) | `dvol`, `darea` (volume and area between two surfaces), `density_avg`, `temperature_avg`, `dldbavg`, `bmod_midavg`, `capr_bpol_mid`, `gradprlb_avg`, `ipsi_avg`, `muhat_avg`, `nu_star_avg`. On a finer grid in theta, as a check: `*_fine` |
| **Dispersion** | Cold plasma: `acold`, `bcold`, `ccold`, `xkperp_cold2`. Slow and fast wave: `xkperp2_slow`, `xkperp2_fast`, `xkprl_ono`, `p_ono`. At Z = `ydisp`: `capd`, `xkb`. Single pass absorption: `spa_cold`, `spa_slow`, `spa_fast` |
| **Toroidal modes** | `nphi`, `kphi`, `pscale`. With several modes: `mode_weight`, `sum_scale`, `antenna_n`, `antenna_weight` (spectrum of the antenna) |
| **Matrix** | `unknowns`, `rcond`, `anorm` |
| **Distribution of CQL3D** | `uperp`, `upara`, `vc`, and for ion 1 `cql1_*`, for ion 2 `cql2_*`: `f` on the mesh of CQL3D, `fcart` on that of AORSA, mean energies |

The absorbed power of AORSA has three forms, which should agree where the solution is good:

- **`redotj`** follows from the field and the plasma current. It is the power that the wave loses, but it contains the
  reactive currents, which absorb no power only with `symmetric_op > 0`.
- **`wdot`** is the power that resonant particles take from the field. Collisions are not in it.
- **`wdot_ql`** is the power that the coefficients B and C give to the distribution. This is what CQL3D will see.

## Quasilinear coefficients for CQL3D

Format `CQLRDC01`, described in `docs/rdc_binary_format.md` of CQL3D_turbo: a head with the sizes and the velocity
`vc`, the meshes in rho, u_par/vc and u_perp/vc, and the coefficients B, C, E and F in cgs units. CQL3D_turbo recognizes
it by itself, with the same inputs as for the old text files. With several toroidal modes the coefficients are those of
the sum. They are on the velocity mesh of AORSA, and CQL3D interpolates.

In Python: `run.coefficients(1)` for ion species 1. `plot_aorsa.py --pages velocity` plots them.

## Files of older versions

A run used to write 40 to 60 files. What they had is now here:

| Old file | Now |
|---|---|
| `out15`, `log_aorsa2d` | Standard output |
| `out38`, `out138`, `rho`, `fpm`, `fpm2`, `out36`, `out16` | `aorsa2d.nc` |
| `out_swim`, `out_edotj`, `aorsa_wdot` | `aorsa2d.nc`: `redotjavg`, `wdotavg`, `p_redotj`, `p_wdot` |
| `profstat.dat` | `timer_*`; `aorsa_post.py timers` |
| `namelist_input` | `namelist`; `aorsa_post.py input` shows the input file |
| `fields_fourier`, `fields_local`, `out_fields`, `E_lab_frame` | `ealphak`, `ebetak`, `ebk`; `ealpha`, `ebeta`, `eb`; `ex`, `ey`, `ez` |
| `movie_ealpha`, `movie_eb`, `movie_wdot` | `plot_aorsa.py --movie` |
| `Ono_disp`, `bertelli`, `swain`, `murakami`, `mchoi*`, `ryan`, `zowens`, `bharvey`, `bharvey3_3d` | Nothing read them. Their data are in `aorsa2d.nc` |
| `cql3d.out`, `cql3d_f2.out`, `out237` | `cql1_*`, `cql2_*` |
| `out_cql3d.coef1`, `coef2` (text) | The same names, binary |
| `out_cql3d.coef3`, `coef4`, `out_cql3d.coef*.nc` | Not written. Species 3 and higher cannot have a distribution of CQL3D |
| `*.vtk` | `export_aorsa.py vtk`. Now binary, on a rectilinear grid |
| `bharvey_3d`, `bharvey2_3d` | `export_aorsa.py mcgo` |
| `naoto_2d`, `naoto` | `export_aorsa.py naoto` |
| `Ztable`, `ZTABLE.TXT`, `grfont.dat` (inputs) | Not needed |

To restart from the solution of an earlier run (only the steps after the solution of the wave equation), copy its
`aorsa2d.nc` to `solution.nc` in the new run directory and set `read_solution = .true.`.

Scripts that read the old files need a change. For the quantities of `out38`, the names in `aorsa2d.nc` are mostly those
of the code, with a dimension for the species in place of a number in the name: `wdoti2` is `wdot[:, :, s]` with
`species[s] = 2`.

## Plots of older versions

`plot_aorsa.py` draws what the PGPLOT files had, with one page for all species where there was one page for each.

| Old file | Pages of `plot_aorsa.py` |
|---|---|
| `aorsa2d.ps` | `equilibrium`, `averages`, `flow`, `midplane`, `wave`, `absorption`, `spectrum`, `modulus`, `fine`, `velocity`, `wave_b`, `surfaces` |
| `aorsa_wdot.ps` | `power`, `absorption` |
| `disper.ps` | `cold`, `dispersion` |
| `eqdsk_setup.ps` | `equilibrium`, `derivatives` (only if named) |
| `movie.ps` | `--movie` |
| `aorsa2dSum.ps` | All pages, for the sum over the modes, and `modes` |

Not one to one:

- The map of R B_pol at the midplane is a profile, and pages with two vertical axes are two panels.
- The lower hybrid resonance is S = 0 with all species. It used the density of ion 1 only.
- The plot of the Z function table is gone, and `vyavg`, which was always zero.
- The inputs `rmin_zoom`, `rmax_zoom` and `yplot` are the options `--zoom` and `--height`.
