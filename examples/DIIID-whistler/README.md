# Whistler waves in DIII-D

135 MHz, n = -15, equilibrium of shot 171089, on a coarse grid of 16x16 modes. Lau et al. 2018 (`doc/papers`) describe
calculations of this kind. Ask Cornwall for the origin of the input.

```
OMP_NUM_THREADS=1 mpirun -n 1 ../../xaorsa2d
../../python/plot_aorsa.py
```

`test/DIIID-whistler` is the same case with two toroidal modes.
