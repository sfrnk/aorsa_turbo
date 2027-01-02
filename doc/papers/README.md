# Papers behind the code

| File | What the code takes from it |
|---|---|
| `Jaeger2001.pdf` | Jaeger et al., Phys. Plasmas 8, 1573 (2001): all-orders wave equation with Fourier modes and collocation, hot conductivity (Eq. 15-16) |
| `Jaeger_2006_Nucl._Fusion_46_S397.pdf` | Jaeger et al., Nucl. Fusion 46, S397 (2006): quasilinear operator, `wdot`, coefficients B, C, E, F and their bounce average (Eq. 12-23), coupling to CQL3D |
| `Brambilla_1994_phys_lett_a.pdf` | Brambilla, Phys. Lett. A 188, 376 (1994): broadening of the resonance by the gradient of B (`nzfun = 1` with `symmetric_op = 0`) |
| `Berry_PoP_2016.pdf` | Berry et al., Phys. Plasmas 23, 102504 (2016): Z functions of the electrons with dk_par/dl (`z2_electron = 1`, `electron_ztable.f90`) |
| `Lau_2018_Nucl._Fusion_58_066004.pdf` | Lau et al., Nucl. Fusion 58, 066004 (2018): helicon and whistler waves with AORSA |
| `PhysRevLett.107.145001.pdf` | Green et al., Phys. Rev. Lett. 107, 145001 (2011): high harmonic heating in NSTX, with the scrape-off layer in the calculation (`nboundary = 0`) |
| `Wright_2014_Plasma_Phys._Control._Fusion_56_045007.pdf` | Wright et al., Plasma Phys. Control. Fusion 56, 045007 (2014): time-dependent coupling with CQL3D |
| `frank_2022_inhomogeneous_dielectric.pdf` | Frank, Wright and Bonoli (2022): conductivity with the gradients along B, also for non-Maxwellian distributions. The terms of `symmetric_op > 0` have their own derivation in [`../symmetric_operator`](../symmetric_operator) |

## Misprints

In these places the code is right and the paper is not:

- Jaeger 2001, Eq. 16: σ₄ and σ₅ need k_par with its sign.
- Jaeger 2006: element (2,1) in Eq. 12, the limits of the angle in Eq. 20 and 21, and the order of E₊ and E₋ in Eq. 8 and 13.
- Brambilla 1994, Eq. 12 is inverted.
- Frank 2022, Eq. 4: the coefficient of the mirror force is -1/4, not +1/2.

None of the papers discusses the symmetry of the operator, or compares emitted with absorbed power.

## Where the code differs from the papers

| Paper | Code |
|---|---|
| Jaeger 2001: conductivity at the observation point | Also as a symmetric average (`symmetric_op`) |
| Jaeger 2001: collocation with all modes | One Nyquist mode (+k only). E = 0 at the plasma boundary for all three components |
| Berry 2016: dk_par/dl for all harmonics | Only for l = 0 of the electrons, in a table with limited range |
| Brambilla 1994: broadening of k_par | Cut off with y₀ = 1.5, which is in no paper. Good for resonances that get wider; for narrower ones only up to \|γ\| of about 0.05 |
| Lau 2018: setup for helicon and whistler waves | The defaults of `z2_electron`, `use_new_wdot`, `lmax`, `n_prof_flux`, `nboundary` and `scrape` are others |
| In no paper | `damping` at high k_perp (up to 1 + `damping` times σ_zz of the electrons), `delta0`, `upshift` |

## What was checked

In December 2026, M: with a separate program or a changed copy of the code, D: derived.

| Part | |
|---|---|
| Curl-curl coefficients, rotation matrix and its derivatives | D |
| Curl-curl applied to a smooth field | M: 0.2 to 0.9 % |
| Hot conductivity, Jaeger 2001 Eq. 15-16 | M: integral along the orbits, 2e-6 |
| Fields of the whole solver | M: separate Python program, 0.1 % (E_α, E_β) and 0.8 % (E_b) in 529-JET-ql. With full-precision input (`test/physics/solver.py`): 5e-5 |
| Electron table with dk_par/dl, Berry 2016 Eq. A6-A9 | D |
| Local quasilinear operator and `wdot`, Jaeger 2006 Eq. 14-22, Berry 2016 Eq. B11 | D |
| B from psi, cold plasma parameters S, D, R, L, volumes and averages | D |
| Power scaling for one mode, emitted power, Poynting vector, current drive efficiency (Ehst-Karney), Coulomb logarithm | D |

The wave B has the opposite sign of ∇×E/(iω), and the Poynting vector compensates for it. Not checked: `orbit.f` and the
root finder of `ono_dispersion.f90`.
