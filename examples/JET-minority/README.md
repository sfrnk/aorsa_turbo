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
../../python/plot_aorsa.py run_base --summary   # run_base/summary.png, without --summary all pages
./run.py H10 xn2=4e18 xn2lim=0.8e18      # any input of aorsa2d.in can be changed, this is 10 % hydrogen
../../python/plot_aorsa.py run_H10 --summary
../../python/aorsa_post.py compare run_base run_H10      # in the terminal
./run.py --list                          # all runs in one table
```

Each run has its own directory `run_<name>`, with the results (`aorsa2d.nc`) and the input that was used.

The table has the absorbed power in % of the emitted power, for each species from E\*·J and from `wdot`. `balance` is
E\*·J plus the artificial absorption (`delta0`, zero here). It has to be 100.000 with the symmetric operator.

## Things to try

| Change | e | D | H |
|---|---:|---:|---:|
| none | 6.5 / 6.1 | 8.8 / 8.7 | 84.7 / 84.6 |
| 1 % H: `xn2=0.4e18 xn2lim=0.08e18` | 10.8 / 10.5 | 29.4 / 29.2 | 59.8 / 59.7 |
| 2 % H: `xn2=0.8e18 xn2lim=0.16e18` | 8.4 / 8.1 | 18.6 / 18.5 | 73.0 / 72.9 |
| 10 % H: `xn2=4e18 xn2lim=0.8e18` | 7.7 / 7.3 | 6.1 / 6.1 | 86.2 / 86.1 |
| 20 % H: `xn2=8e18 xn2lim=1.6e18` | 18.7 / 17.6 | 4.5 / 4.5 | 76.8 / 76.7 |
| Resonance on the low-field side: `freqcy=45e6` | 3.8 / 3.6 | 10.5 / 10.4 | 85.7 / 85.6 |
| Resonance on the high-field side: `freqcy=53e6` | 8.8 / 8.3 | 8.5 / 8.5 | 82.7 / 82.5 |
| Hot electrons: `te0=10e3` | 13.8 / 13.4 | 8.0 / 8.0 | 78.2 / 78.1 |
| Hot minority: `ti02=50e3` | 5.0 / 4.7 | 6.8 / 6.7 | 88.2 / 88.1 |
| `nphi_array=-35` | 7.8 / 7.6 | 7.9 / 7.8 | 84.3 / 84.2 |
| `nphi_array=-20` | 4.8 / 4.2 | 11.2 / 11.1 | 84.0 / 83.8 |
| `nphi_array=-14` (not converged, see below) | 3.1 / 2.5 | 21.4 / 21.3 | 75.5 / 75.4 |
| Faster operator: `symmetric_op=1`, 8 seconds | 6.5 / 6.1 | 5.5 / 11.6 | 88.0 / 87.4 |
| Old operator: `symmetric_op=0 delta0=4e-5`, 4 seconds | 6.7 / 6.2 | 4.3 / 11.6 | 89.1 / 92.2 |

(E\*·J / `wdot`. January 2027, 64x64 modes.) Above 5 to 10 % H the power moves to the electrons, because more of the
fast wave converts to short waves on the high-field side of the resonance.

Change the density of H at the centre and at the edge together (`xn2`, `xn2lim`). The density of D follows from charge
neutrality.

## What to trust

E\*·J in % of the emitted power on different grids:

| Modes | e | D | H |
|---|---:|---:|---:|
| 32x32 | 7.5 | 11.1 | 81.4 |
| 48x48 | 6.5 | 9.9 | 83.6 |
| 64x64 | 6.5 | 8.8 | 84.7 |
| 80x80 | 6.6 | 8.5 | 84.9 |
| 96x96 | 6.5 | 9.1 | 84.4 |

- **From 64x64 on** each species changes by less than 1 point, and both ways to calculate the power agree.
- **The operator matters for deuterium,** which absorbs at its second harmonic. With `symmetric_op = 1` (the Bessel
  functions of one mode) its E\*·J is 5 to 6 % and its `wdot` 12 to 15 %, on all grids. The old operator has the same
  problem. With `symmetric_op = 2` both are 8 to 9 % from 64x64 on (`doc/symmetric_operator/symmetric_operator.md`, "Level B against level A").
- **At low `nphi`** the hydrogen resonance is narrow, and short waves appear at the high-field side of it. At
  `nphi = -14` D has 17, 21 and 15 % at 48x48, 64x64 and 80x80 modes. So this is not converged.
- The antenna is a given current just inside the plasma edge (`psiant`), and the wall is at the plasma edge. So nothing
  here says how much power the antenna couples.
