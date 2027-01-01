# Hydrogen minority heating in JET

An example to play with. 5 % hydrogen in deuterium, 3.2 T, 2 MA, 49 MHz, dipole phasing (`nphi = -27`), 4 MW. The fast
wave comes from the antenna on the right, and the hydrogen absorbs it at its cyclotron resonance next to the magnetic
axis. It uses the symmetric operator with the gradient terms (`symmetric_op = 1`, `nzfun = 1`).

The equilibrium is that of the JET test cases. The profiles are simple formulas and not those of a discharge.

## Run

Build first (`make` in the top directory). Then, in this directory:

```
./run.py                                 # as in aorsa2d.in: 8 seconds on 16 cores
./plot.py                                # run_base/summary.png, needs numpy and matplotlib
./run.py H10 xn2=4e18 xn2lim=0.8e18      # any input of aorsa2d.in can be changed, this is 10 % hydrogen
./plot.py H10
./run.py --list                          # all runs in one table
```

Each run has its own directory `run_<name>`, with all output files and the input that was used. The plots of the code
itself are in `aorsa2d.ps` there.

The table has the absorbed power in % of the emitted power, for each species from E\*·J and from `wdot`. `balance` is
E\*·J plus the artificial absorption. It has to be 100.000 with the symmetric operator.

## Things to try

| Change | e | D | H |
|---|---:|---:|---:|
| none | 6.4 / 6.0 | 5.4 / 11.2 | 86.1 / 85.5 |
| 1 % H: `xn2=0.4e18 xn2lim=0.08e18` | 11.3 / 10.9 | 18.6 / 65.0 | 65.5 / 65.5 |
| 2 % H: `xn2=0.8e18 xn2lim=0.16e18` | 8.3 / 8.0 | 14.5 / 26.9 | 74.2 / 74.0 |
| 10 % H: `xn2=4e18 xn2lim=0.8e18` | 8.6 / 8.1 | 0.1 / 29.1 | 87.4 / 86.5 |
| 20 % H: `xn2=8e18 xn2lim=1.6e18` | 18.4 / 17.3 | 1.1 / 8.0 | 75.5 / 75.8 |
| Resonance on the low-field side: `freqcy=45e6` | 3.8 / 3.6 | 5.4 / 15.0 | 89.4 / 88.7 |
| Resonance on the high-field side: `freqcy=53e6` | 8.7 / 8.1 | 2.2 / 16.5 | 85.7 / 85.1 |
| Hot electrons: `te0=10e3` | 13.7 / 13.3 | 5.0 / 10.1 | 79.3 / 78.8 |
| Hot minority: `ti02=50e3` | 5.0 / 4.6 | 5.8 / 7.2 | 87.5 / 87.1 |
| `nphi_array=-35` | 7.7 / 7.6 | 5.0 / 10.1 | 85.2 / 84.9 |
| `nphi_array=-20` | 4.9 / 4.2 | 3.6 / 19.9 | 88.9 / 88.1 |
| `nphi_array=-14` (**D is wrong**, see below) | 4.1 / 3.4 | -20.8 / 97.1 | 109.2 / 106.0 |
| Old operator: `symmetric_op=0` | 6.7 / 6.2 | 4.3 / 11.6 | 89.1 / 92.2 |

(E\*·J / `wdot`. January 2027, 64x64 modes.) Above 5 to 10 % H the power moves to the electrons, because more of the
fast wave converts to short waves on the high-field side of the resonance.

Change the density of H at the centre and at the edge together (`xn2`, `xn2lim`). The density of D follows from charge
neutrality.

## What to trust

E\*·J in % of the emitted power on different grids:

| Modes | e | D | H |
|---|---:|---:|---:|
| 32x32 | 7.5 | 5.3 | 84.9 |
| 48x48 | 6.4 | 5.2 | 86.2 |
| 64x64 | 6.4 | 5.4 | 86.1 |
| 80x80 | 6.5 | 5.7 | 85.7 |
| 96x96 | 6.4 | 5.6 | 85.5 |

- **Hydrogen and electrons** do not depend on the grid, and both ways to calculate their power agree.
- **Deuterium, at its second harmonic, is uncertain by a factor of 2.** E\*·J converges to 5 to 6 % and `wdot` has 11 to
  14 %. The same happens without gradient terms and with the old operator. The likely reason is that the operator has the
  Bessel functions of one mode where `wdot` has those of two (level A, `doc/symmetric_operator.md`). So do not use the
  quasilinear coefficients of D.
- **At low `nphi`** the hydrogen resonance is narrow, and short waves that the grid does not resolve appear at the
  high-field side of it. At `nphi = -14` D gets negative power in E\*·J and 30 to 100 % in `wdot`, depending on the grid.
- The antenna is a given current just inside the plasma edge (`psiant`), and the wall is at the plasma edge. So nothing
  here says how much power the antenna couples.
