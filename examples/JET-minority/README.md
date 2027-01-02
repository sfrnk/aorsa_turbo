# Hydrogen minority heating in JET

An example to play with. 5 % hydrogen in deuterium, 3.2 T, 2 MA, 49 MHz, dipole phasing (`nphi = -27`), 4 MW. The fast
wave comes from the antenna on the right, and the hydrogen absorbs it at its cyclotron resonance next to the magnetic
axis. It uses the symmetric operator with the Bessel functions of both modes and the gradient terms
(`symmetric_op = 2`, `nzfun = 1`).

The equilibrium is that of the JET test cases. The profiles are simple formulas and not those of a discharge.

## Run

Build first (`make` in the top directory). Then, in this directory:

```
./run.py                                 # as in aorsa2d.in: half a minute on 16 cores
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
| none | 6.4 / 6.0 | 8.5 / 8.5 | 83.0 / 82.9 |
| 1 % H: `xn2=0.4e18 xn2lim=0.08e18` | 10.5 / 10.2 | 28.1 / 27.9 | 57.3 / 57.2 |
| 2 % H: `xn2=0.8e18 xn2lim=0.16e18` | 8.2 / 7.9 | 18.1 / 17.9 | 70.9 / 70.8 |
| 10 % H: `xn2=4e18 xn2lim=0.8e18` | 7.5 / 7.2 | 5.8 / 5.7 | 84.3 / 84.2 |
| 20 % H: `xn2=8e18 xn2lim=1.6e18` | 18.0 / 17.0 | 3.9 / 3.9 | 74.0 / 73.9 |
| Resonance on the low-field side: `freqcy=45e6` | 3.7 / 3.5 | 10.3 / 10.3 | 84.6 / 84.5 |
| Resonance on the high-field side: `freqcy=53e6` | 8.6 / 8.1 | 8.1 / 8.1 | 80.1 / 79.9 |
| Hot electrons: `te0=10e3` | 13.6 / 13.2 | 7.8 / 7.7 | 76.6 / 76.5 |
| Hot minority: `ti02=50e3` | 5.0 / 4.6 | 6.6 / 6.6 | 86.7 / 86.5 |
| `nphi_array=-35` | 7.7 / 7.5 | 7.7 / 7.6 | 82.6 / 82.5 |
| `nphi_array=-20` | 4.8 / 4.1 | 10.8 / 10.7 | 82.1 / 82.0 |
| `nphi_array=-14` (not converged, see below) | 3.0 / 2.4 | 20.3 / 20.1 | 72.9 / 72.8 |
| Faster operator: `symmetric_op=1`, 8 seconds | 6.4 / 6.0 | 5.4 / 11.2 | 86.1 / 85.5 |
| Old operator: `symmetric_op=0`, 4 seconds | 6.7 / 6.2 | 4.3 / 11.6 | 89.1 / 92.2 |

(E\*·J / `wdot`. January 2027, 64x64 modes.) Above 5 to 10 % H the power moves to the electrons, because more of the
fast wave converts to short waves on the high-field side of the resonance.

Change the density of H at the centre and at the edge together (`xn2`, `xn2lim`). The density of D follows from charge
neutrality.

## What to trust

E\*·J in % of the emitted power on different grids:

| Modes | e | D | H |
|---|---:|---:|---:|
| 32x32 | 7.4 | 10.8 | 79.6 |
| 48x48 | 6.4 | 9.6 | 81.8 |
| 64x64 | 6.4 | 8.5 | 83.0 |
| 80x80 | 6.5 | 8.3 | 83.2 |
| 96x96 | 6.4 | 8.9 | 82.5 |

- **From 64x64 on** each species changes by less than 1 point, and both ways to calculate the power agree.
- **The operator matters for deuterium,** which absorbs at its second harmonic. With `symmetric_op = 1` (the Bessel
  functions of one mode) its E\*·J is 5 to 6 % and its `wdot` 11 to 14 %, on all grids. The old operator has the same
  problem. With `symmetric_op = 2` both are 8 to 9 % (`doc/symmetric_operator.md`, "Level B against level A").
- **At low `nphi`** the hydrogen resonance is narrow, and short waves appear at the high-field side of it. At
  `nphi = -14` D has 16, 20 and 15 % at 48x48, 64x64 and 80x80 modes. So this is not converged.
- The antenna is a given current just inside the plasma edge (`psiant`), and the wall is at the plasma edge. So nothing
  here says how much power the antenna couples.
