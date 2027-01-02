# Mirrors, resonance broadening, symmetric operator, axis and antenna: what was done and what is left

Status of 2027-01-01: branch `symmetric-operator`, commit c3793f3. This note is for a reader who has not looked at the code for a while. Section 2 is a refresher with all symbols, sections 3 to 7 describe the changes, section 8 says what was checked again for this note, and section 10 lists what is left to do.

**Since then** the inputs, outputs and plots have changed: text files such as `out15` and `out38` are gone, and so are the old conductivity routines. The results are in `aorsa2d.nc`, and the block "Power balance" is in the standard output and in `python3 python/aorsa_post.py summary`. The list of all changes, with the errors of the audit by number, is [`../changes.md`](../changes.md).

The full derivations and all measurements are in `symmetric_operator.md`. This note explains them, and adds two defects that were found while checking (section 8.3).

Papers are cited by first author and year. The files are in `doc/papers`, and section 11 lists what is used from each. Where a number was reproduced for this note it says "checked"; all other numbers are from the notes and commit messages of the sessions that did the work.

## 1. Summary

### 1.1 The five changes, compared with what you remembered

| What you remembered | What the code does now | Active by default? |
|---|---|---|
| Broadening of the resonances by the variation of B along the orbits was added for mirrors | Two separate steps. **(a)** The broadening that the code always had (Brambilla's effective k_par) used a tokamak formula for the gradient of B, which was about 10 times too large in WHAM. Since 9eb62d3 it uses the true b·∇B in a mirror, and since January 2027 also in a tokamak, with its sign. **(b)** With the new symmetric operator, the broadening of the Maxwellian ions is replaced by the resonance integral itself, with the sign of the gradient and with the mirror force (`gradient_z.f90`). Section 3 | (a) yes, with `nzfun = 1` and the old operator. (b) no |
| The dielectric operator was symmetrized | New input `symmetric_op`. With 1 (until January 2027: 2) the plasma current uses the average of the conductivity at the two points that it connects, so its reactive part absorbs no power, and the curl-curl term and the artificial terms conserve power exactly. The operator is not Hermitian: the damping stays. Section 4 | No. `symmetric_op = 0` is the old operator, with unchanged results |
| The boundary condition at the axis was changed to E_perp = 0 in a mirror | Only for `nphi = 0`, only with `symmetric_op = 1`, and at the first radial grid point (R = Δx/2), not at R = 0. Other toroidal modes have no condition. Section 5 | No |
| The antenna boundary conditions were changed so that the grid resolves them | The antenna is not a boundary condition. It is a given current on the right-hand side of the wave equation. Its profile is now averaged over each grid cell instead of sampled at the grid points, so a layer thinner than a cell no longer has a different current on every grid. A second change: the antenna term uses the real frequency. Section 6 | Yes, for every run. All gold files changed |
| Various smaller bug fixes | One in these commits (the real frequency). About a dozen in the days before, several of them for mirrors. The audit found 8 errors and 14 smaller ones, and **all except error 1 are corrected since January 2027** (error 1 only with `symmetric_op`). Section 7 | |

### 1.2 Six things to know before using it

1. **Recommended setting for a wave run in a mirror, or where ions absorb at a harmonic above the first:** `symmetric_op = 2` (or 1, which is 3 to 10 times faster, for the wave field alone at the first harmonic), `nzfun = 1`, `use_new_wdot = .false.`. Fastest on one machine: `nprow = npcol = 1` with threads. Take the power of each species from the block "Power balance" in the standard output (E\*·J), not from `wdot`. Section 9.
2. **`wdot` and the quasilinear coefficients B, C, E, F contain the gradient terms since January 2027** (section 3.8), for Maxwellian ions. In the tokamak case 529-JET-ql `wdot` and E\*·J now agree within 1 point for each ion species (2 at 48x48 modes). **In WHAM-mirror they do so only with `symmetric_op = 2`** (90 and 89 % of the emitted power for D). With 1 it is 88 against 867 %, because of the fourth harmonic and not because of the gradients. The second harmonic of D in the new example `examples/JET-minority` is the same: 8.5 and 8.5 % with 2, 5.4 and 11.2 % with 1. Before using B, C, E, F, compare the two columns of the block "Power balance".
3. **Exact power balance does not mean that a result is right.** Only `examples/JET-minority` is converged (since January 2027, each species within 1 point from 64x64 to 96x96 modes). In 529-JET-ql the power of D changes by a factor of 2 from grid to grid with every operator. WHAM-mirror is a cavity next to a sharp resonance and cannot show convergence at all.
4. **The option works on several processes since January 2027** (section 10, item 6). It has run on one machine only, with up to 6 processes.
5. **Both defects with CQL3D species are gone** (section 8.3). With `nkperp = 0` or an even `nupar` the symmetric operator left the species out of the matrix without a message; now the run stops. The power balance, which was off by 0.7 to 1.3 %, is 100.000000 with `nzfun` 0 and 1 since 21d5c5f. A species with a CQL3D distribution has no gradient terms, neither in the matrix nor in `wdot` and B, C, E, F.
6. **The work is merged into `turbo`** (January 2027), not into `master`. See 1.3.

### 1.3 State of the repository

- Branch `symmetric-operator`, based on `turbo` at 484d4fc, merged into `turbo` in January 2027 as a fast-forward. Not merged into `master`.
- All ten regression cases pass on their own process grids and on one process with threads (January 2027).
- The table below is the work before this clean up. What came after it is listed in `git log c3793f3..symmetric-operator`, one commit per correction: the errors of the audit (7.3), the gradient terms in `wdot` and B, C, E, F (3.8), level B (4.2, 4.7), several processes, the new regression cases and the evidence (section 10).

| Commit | Date | What | Gold files changed |
|---|---|---|---|
| 24b630f | Dec 30 | Mirror runs: k_phi, field-line averages, Z function for k_par = 0, unset arrays | none |
| 410f82c | Dec 30 | Field-line trace does not stop at small maxima of B in a mirror | none |
| 9eb62d3 | Dec 30 | Exact parallel gradient of B for the broadening in mirrors | WHAM-mirror |
| 8df5880 | Dec 30 | B_R goes to zero linearly at the axis of a mirror | WHAM-mirror |
| 65be5c9 | Dec 31 | Choice of the electron Z function with `z2_electron = 0` | WHAM-mirror |
| 50ffa8d | Dec 31 | Option `symmetric_op` | none (default 0) |
| 5cef353 | Dec 31 | `symmetric_operator.md`, and the audit of the code against the papers | |
| d944210 | Jan 1 | Antenna term with the real frequency | DIIID-helicon |
| 1aee202 | Jan 1 | Antenna current averaged over the grid cells | all |
| b846480 | Jan 1 | Gradient terms with their signs, mirror force; case WHAM-mirror-sym | new case |
| 6d67016 | Jan 1 | E_perp = 0 next to the axis for `nphi = 0` | WHAM-mirror-sym |
| 340ecc9, c3793f3 | Jan 1 | Documentation: open points, the cavity in WHAM-mirror | |

The first five are on `turbo` already. They are listed because they belong to the same subject.

## 2. Refresher: how AORSA solves the wave equation

### 2.1 Equation, unknowns and the Fourier basis

All fields vary in time as exp(-iωt). AORSA solves (Jaeger 2001, Eq. 1, divided by k₀²):

```math
\mathbf E-\frac{1}{k_0^2}\,\nabla\times\nabla\times\mathbf E+\frac{i}{\varepsilon_0\omega}\sum_s\mathbf J_s=-\frac{i}{\varepsilon_0\omega}\,\mathbf J_{ant},\qquad k_0=\frac{\omega}{c}
```

**E** is the wave electric field, **J**_s the current of species s (0: electrons, 1 to 6: ions), and **J**_ant the given antenna current.

The coordinates are cylindrical, (R, Z, φ), with x = R - R₀ and y = Z. The field is a sum of Fourier modes in x and y, for one toroidal mode number n_φ (`nphi`) at a time (Jaeger 2001, Eq. 3 and 7):

```math
\mathbf E(x,y,\varphi)=e^{in_\varphi\varphi}\sum_{n,m}\mathbf E_{n,m}\,e^{i(k_nx+k_my)},\qquad k_\varphi=\frac{n_\varphi}{R}
```

The curl-curl term in these coordinates is Eq. 6 of Jaeger 2001. It contains 1/R, which matters at the axis of a mirror.

The plasma current is where the physics is. In a homogeneous plasma each mode drives a current σ(**k**)·**E**_k. AORSA uses this formula with the local plasma parameters (Jaeger 2001, Eq. 4; the same form is Eq. 1d of Wright 2014):

```math
\mathbf J_s(\mathbf r)=\sum_{\mathbf k}\sigma_s(\mathbf r,\mathbf k)\cdot\mathbf E_{\mathbf k}\,e^{i\mathbf k\cdot\mathbf r}
```

Jaeger 2001 calls this "a description of an inhomogeneous plasma to lowest order in ρ/L". Note where σ is evaluated: at **r**, the point where the current flows. This choice is the subject of section 4.

The equation is imposed at every grid point (collocation, Jaeger 2001, Eq. 5). There are as many grid points as modes, N = `nmodesx` × `nmodesy`. Since the speedup work the unknowns are the field at the grid points inside the plasma, which is the same problem after a Fourier transform (header of `wave_solver.f90`).

### 2.2 The local frame, k_par and k_perp

The conductivity is simple only in a frame aligned with the magnetic field (Jaeger 2001, Eq. 9 to 12):

- **b** = **B**/B,
- **e**_α: the part of the x direction that is perpendicular to **B**,
- **e**_β = **b** × **e**_α.

The rotation matrix U (`urot`) turns lab components into (E_α, E_β, E_b). The unknowns of the code are E_α, E_β and E_b. The three equations of a grid point are the x, y and φ components of the wave equation.

Each mode has a wave number along and across **B** (Jaeger 2001, Eq. 17 to 19):

```math
k_\parallel=\mathbf k\cdot\mathbf b=k_nb_x+k_mb_y+k_\varphi b_\varphi,\qquad k_\perp=\sqrt{k_\alpha^2+k_\beta^2}
```

So k_par of a given Fourier mode is different at every grid point. It can be zero, and it has both signs.

The ions respond to the left-hand circular component E₊ = (E_α + iE_β)/√2 (Jaeger 2006, Eq. 8).

### 2.3 The conductivity and the Z function

σ is Eq. 15 and 16 of Jaeger 2001. Every element is a sum over the cyclotron harmonics l (up to `lmax`) of a Bessel factor exp(-λ)I_l(λ), with λ = ½k_perp²ρ², times one of three functions of

```math
\zeta_l=\frac{\omega-l\Omega}{k_\parallel\alpha}
```

These three functions are called z0, z1 and z2 in the code, and Z⁽⁰⁾, Z⁽¹⁾, Z⁽²⁾ in Berry 2016 (Eq. 10):

```math
z_0=Z(\zeta_l),\qquad z_1=1+\zeta_lZ(\zeta_l),\qquad z_2=\zeta_l\,[1+\zeta_lZ(\zeta_l)],\qquad Z(\zeta)=i\int_0^\infty e^{i\zeta x-x^2/4}\,dx
```

Z is the plasma dispersion function (the integral is for k_par > 0; Berry 2016, Eq. A10). Its two parts have different meanings, and the whole of section 4 depends on this:

- **Im Z** = √π exp(-ζ²) comes from the particles that are in resonance, v_par = (ω - lΩ)/k_par. It gives the **damping** (the resistive part of σ).
- **Re Z** comes from all other particles. They take energy from the wave and give it back. This is the **reactive** part of σ. It bends and slows the wave, and should absorb nothing.

The resonance ω = lΩ is a surface in space. Im Z is large in a layer around it where abs(ω - lΩ) is less than about abs(k_par)α. **For k_par → 0 this layer becomes infinitely thin**, and σ goes to the cold-plasma pole 1/(ω - lΩ). No grid resolves that. This is the problem that "broadening" solves (section 3).

### 2.4 Two ways to calculate the absorbed power

- **E\*·J**, the "wave view": P_s = ½ Re ∫ **E**\*·**J**_s dV. It uses the same σ as the matrix, including the reactive part.
- **`wdot`**, the "particle view" (Jaeger 2006, Eq. 10 to 17): the work done on the resonant particles along their orbits. It keeps only the residue at the resonance (Jaeger 2006, Eq. 9 and 17), and its kernel has the product J_l(k_perp,1 v_perp/Ω) J_l(k_perp,2 v_perp/Ω) of two different modes (Jaeger 2006, Eq. 12).
- The **quasilinear coefficients** B, C, E, F for CQL3D come from the same kernel as `wdot` (Jaeger 2006, Eq. 22), mapped to the midplane and averaged over the flux surface (Eq. 23).

Locally E\*·J and `wdot` may differ, by the divergence of the energy flux that the particles carry (Jaeger 2006, section 4). Integrated over the plasma they should agree for each species. Together with the antenna:

```math
P_{ant}=-\tfrac12\,\mathrm{Re}\!\int\!\mathbf E^*\!\cdot\mathbf J_{ant}\,dV\;=\;\sum_s\tfrac12\,\mathrm{Re}\!\int\!\mathbf E^*\!\cdot\mathbf J_s\,dV\;+\;P_{artificial}
```

The left side is the **emitted** power. This balance follows from the wave equation if the curl-curl term conserves energy. Whether the code fulfils it is the simplest test of an operator.

`use_new_wdot = .true.` adds the non-resonant terms to `wdot` (Berry 2016, appendix B; Lau 2018 uses it). It is not allowed with the symmetric operator (section 4.6).

### 2.5 Artificial terms

Two inputs add terms that are in no paper. They keep short waves from growing that the grid cannot resolve.

- `delta0`: absorption proportional to `delta0` k_perp²/k₀². It is added once for every species.
- `damping`: multiplies σ_zz of the electrons by up to 1 + `damping` above a cutoff. The cutoff is `xkperp_cutoff` times the largest k_perp of the grid, so it moves when the grid changes.

### 2.6 A mirror in this code

`eqtype = 'mirror'` uses the same coordinates. R = 0 is the axis of the mirror, Z is along it, and φ is the azimuthal angle.

- There is no toroidal field: b_φ = 0. So k_par = k_x b_x + k_y b_y, and k_φ = n_φ/R is purely perpendicular.
- The grid starts at the axis if `rwleft = 0`. The first grid point is at R = Δx/2, never at R = 0.
- **B changes a lot along every field line**, from B₀ at the midplane to the throat. In a tokamak the change along a field line is of the order of the inverse aspect ratio. This is why the subject of section 3 is a small correction in a tokamak and a main effect in a mirror.

### 2.7 Symbols

| Symbol | Meaning | In the code |
|---|---|---|
| ω, k₀ | Angular frequency of the wave; ω/c | `omgrf`, `xk0` |
| R, Z, φ; x, y | Cylindrical coordinates; x = R - R₀, y = Z | `capr(i)`, `y(j)` |
| n_φ, k_φ | Toroidal (in a mirror: azimuthal) mode number; n_φ/R | `nphi`, `xkphi(i)` |
| **b**, **e**_α, **e**_β; U | Local frame; rotation matrix | `urot` |
| k_par, k_perp | Wave number along and across **B**, per mode and grid point | `md%kz`, `md%kp` |
| Ω | Cyclotron frequency qB/m, with the sign of the charge | `omgc_sp` |
| ω_p | Plasma frequency | `omgp2_sp` (squared) |
| α | Thermal speed √(2T/m) | `sp%alpha` |
| ρ, λ | Gyroradius α/Ω; ½k_perp²ρ² (Γ in Jaeger 2001) | |
| l | Cyclotron harmonic | up to `lmax` |
| ζ_l, Z | (ω - lΩ)/(k_par α); plasma dispersion function | z0, z1, z2 |
| W | **b**·∇B/B, the relative gradient of B along the field line, with its sign | `geom%dlnb` |
| Ω′ | **b**·∇Ω = ΩW | |
| κ | √(abs(lΩ′)/(2α)), the inverse of the length over which one particle stays in resonance | `g%kap(l)` |
| γ | lΩ′/(2αk_par²) = ±(κ/k_par)². Brambilla 1994, Eq. 10, but with its sign | |
| ν | Collision frequency over ω | `xnuome`, `xnuomi` |
| p, q | Grid points: p where the current flows (observation point), q where the field acts (source point) | |
| N, V | Number of modes = number of grid points; volume weight of a point, proportional to R | `nmodes`, `rpt` |
| σ(**r**, **k**) | Conductivity of a homogeneous plasma with the parameters at **r** | `species_sums`, `full_sigma` |

## 3. Resonances where B changes along the field line

### 3.1 The physics

σ of section 2.3 assumes that a particle sees a constant cyclotron frequency. Looking back a time t along its orbit, a particle with velocity (v_par, v_perp) was at the distance

```math
s(-t)=-v_\parallel t-\frac{v_\perp^2}{4}\,W\,t^2
```

from where it is now. The second term is the **mirror force**, dv_par/dt = -(v_perp²/2) W. On the way it saw the cyclotron frequency Ω + Ω′s. The phase between the particle and harmonic l of the wave is then, to second order in the orbit,

```math
\phi_l(t)=\underbrace{(\omega-l\Omega)\,t-k_\parallel v_\parallel t}_{\text{homogeneous plasma}}\;+\;\underbrace{\tfrac12\,l\Omega'\,v_\parallel\,t^2}_{\text{change of }\Omega}\;+\;\underbrace{\frac{v_\perp^2}{4}\,W\left(-k_\parallel t^2+\tfrac13\,l\Omega'\,t^3\right)}_{\text{mirror force}}
```

- The first part alone gives Z(ζ_l).
- The second part is the **broadening** of Smithe 1988 and Brambilla 1994 (Eq. 2, 7 and 9). A particle stays in resonance only over the length 1/κ, however small k_par is. So the resonance layer keeps a finite width for k_par → 0 (Brambilla 1994, Eq. 13). Berry 2016 describes the motivation in its introduction.
- The third part is in Frank 2022, Eq. 4 (the term with v_perp²). Brambilla 1994 leaves it out: his Eq. 9 is "equivalent to assuming that ions cross the resonance layer with constant velocity".
- A fourth term, ½v_par² dk_par/dl t², describes the change of k_par along the field line. It is the subject of Berry 2016 (Eq. 6 to 10) for the electrons. The code has it only for the electrons (l = 0), as a table, if `z2_electron = 1`.

How large is this? It matters for modes with abs(k_par) below a few κ. In a tokamak κ is of the order of 1/m. In WHAM-mirror, between the two resonances (B/B₀ = 2 at Z = 0.58 m and 4 at 0.72 m) the mean gradient is W ≈ 5/m, which gives κ ≈ 24/m for the second harmonic of deuterium at 5 keV: a particle stays in resonance over 4 cm. The grid spacing of the test case is 5.3 cm, and its largest k_par is 59/m = 2.5 κ. (These are estimates from the inputs of the case, made for this note.) So in this mirror **every** Fourier mode is in the range where the gradient decides the result, and the resonance is as thin as a grid cell.

**A remark on Frank 2022, Eq. 4.** The code uses the signs and factors that follow from the orbit above: +½ v_par lΩ′ for l > 0, and -¼ k_par v_perp² W for the mirror force. The preprint has -½ and +½. The list of corrections, checked against exact orbits, is in the TORIC repository (`doc/Frank_2022_corrections.md`, for arXiv version 1; the published version was not compared). The derivation above was done again for this note and gives the same signs.

### 3.2 What the code did, and what it does now with `symmetric_op = 0`

`nzfun = 1` (the default) selects the approximation of Brambilla 1994, Eq. 11 and 12: keep the ordinary Z function, but with another effective k_par. In the code until January 2027 (`broadening` in `zfun_vec.f90`):

```math
(k_\parallel)_{eff}=k_\parallel\,\frac{1+\sqrt{1+4y_0\gamma}}{2},\qquad\gamma=\max\!\Big(\frac{|l\,\Omega'|}{2\alpha k_\parallel^2},\,0.01\Big),\qquad y_0=1.5
```

Notes:

- Eq. 12 of Brambilla 1994 is printed as the inverse of this. The form above is the one that gives his Eq. 13 for k_par → 0.
- y₀ = 1.5 and the lower limit 0.01 are in no paper. The limit is removed.
- **The formula uses the absolute values of Ω′ and l.** The true effect depends on the sign of lΩ′ relative to k_par: it shifts the response to one side of the resonance. The code distinguishes only the sign of k_par (for k_par < 0 and 4y₀γ ≤ 1 it uses √(1 - 4y₀γ), which narrows the resonance). That fits where lΩ′ has one sign and not where it has the other: in half of the poloidal plane of a tokamak, and on one side of the midplane of a mirror. This is **error 4** of `audit.md`. Corrected in January 2027: γ = -lΩ′/(2αk_par²), and (k_par)_eff = k_par s(1 + √(1 + 4s y₀γ sign(k_par)))/2 with s = -1 if 4y₀γ sign(k_par) < -1, else 1. Each harmonic has its own value. The formula is good where the resonance widens, and where it narrows only for abs(γ) < 0.05.
- In a tokamak the gradient is taken from the formula abs(Ω′) = Ω/R · abs(b_pol sin θ), where b_pol is the poloidal part of **b** and θ the poloidal angle. θ is measured from the point (R₀, Z = 0), not from the magnetic axis. This was **error 5**, corrected in January 2027: **b**·∇B from the derivatives on the grid, as in a mirror.
- `wdot` and the quasilinear operator used the same effective k_par, but as if l = 1 for all harmonics (`parallel_index` in `ql_kernel.f90`). Now each harmonic has its own.

### 3.3 Step 1 (9eb62d3): the true gradient in a mirror

The tokamak formula B/R · abs(b_pol sin θ) was also used in mirrors, where R is the distance from the axis. In WHAM it was typically 10 times too large. Now, for `eqtype = 'mirror'`,

```math
|\mathbf b\cdot\nabla B|=\Big|b_x\frac{\partial B}{\partial x}+b_y\frac{\partial B}{\partial y}\Big|
```

from centred differences of B on the grid (`gradprlb` in `aorsa2dMain.F`). Tokamaks are unchanged.

Effect in WHAM-mirror at that time: emitted over absorbed power went from 0.08 to 0.44, and the quasilinear power of D from 0.43 to 0.92 of `wdot`. The next commit (8df5880, B_R linear at the axis) brought them to 0.64 and 0.99.

This step kept the absolute value, so error 4 remained in it until January 2027.

### 3.4 Step 2 (b846480): the resonance integral itself, with its signs and the mirror force

Only with `symmetric_op = 1` and `nzfun = 1`, and only for the harmonics l ≠ 0 of Maxwellian ions.

Instead of an effective k_par, the code integrates the phase of section 3.1 over a Maxwellian. The integral over v_par can be done by hand. The integral over v_perp is done with the weight v_perp^(2 abs(l)), which is the Bessel factor for small gyroradii. The result replaces z0/k_par:

```math
G_0(k_\parallel)=i\alpha\int_0^\infty\!dt\;\exp\!\Big[i(\omega-l\Omega)\,t-\frac{\alpha^2}{4}\Big(k_\parallel t-\tfrac12\,l\Omega'\,t^2\Big)^{2}\Big]\;\Big[1-\frac{i\alpha^2}{4}\,W\Big(-k_\parallel t^2+\tfrac13\,l\Omega'\,t^3\Big)\Big]^{-(|l|+1)}
```

G₁ and G₂ have the additional factors -iy/2 and ½ - y²/4, with y = α(k_par t - ½lΩ′t²). Without gradients k_par G_n is exactly z_n of section 2.3. With collisions ω becomes ω(1 + iν).

Three properties:

1. **The sign is kept.** γ enters as (1 - γτ)² with τ = k_par α t, where Brambilla 1994 (Eq. 9 and 10) has (1 + abs(γ)τ)². This removes error 4 for the matrix and the currents. The gradient is the exact **b**·∇B/B (`dlnb`), so error 5 is gone as well.
2. **The formula above is for the observation point.** If σ is evaluated at the source point instead, the particle is followed in the other direction, and Ω′ and W change sign. The symmetric operator uses both points (section 4.2), so it needs both forms. They are related by G_n(source, k_par) = (-1)ⁿ G_n(-k_par), so one table serves both.
3. **The echo.** The exponent vanishes again at t = 2k_par/(lΩ′): particles that crossed the resonance come back into phase with the wave. For sign(lΩ′) k_par/κ above 7 they would have flown farther than B is linear, and the echo is left out, with a smooth transition between 5 and 7.

The electrons keep their table with dk_par/dl (Berry 2016, Eq. A6 to A9), if `z2_electron = 1`. Its dk_par/dl also changes sign at the source point.

### 3.5 How it is calculated (`gradient_z.f90`)

- For every grid point, every Maxwellian ion species and every harmonic ±l, a table of G₀, G₁, G₂ as functions of k_par (`gradz_make`). The nodes are b = k_par/κ = 6 sinh(u/6), with a step of 0.05 in u: even spacing near zero, logarithmic far out.
- The integral over t uses Filon's rule (exact for the oscillation exp(i(ω - lΩ)t)), with a step of 0.15 in units of 1/(α√(k_par² + κ²)) and at most 400 steps.
- `gradz` interpolates the table with cubic polynomials and returns z0, z1, z2 for a block of modes. `species_sums` in `sigma_kernel.f90` calls it in place of the Z function.
- `gradient_tables` in `wave_solver.f90` makes the tables. It is called for every point in the matrix fill and once more for the currents.
- Where the gradient is almost zero, κ has the lower limit 0.002 times the largest k_par of the grid. This keeps the table small. It matters only for modes with abs(k_par) below about 7 times this limit, at points where **b**·∇B ≈ 0. It is a numerical choice and is not mentioned in the other notes.

### 3.6 Checks

| Check | Result | |
|---|---|---|
| Tables against direct integration with 100000 steps, 5 sets of parameters (`test/gradient_z_check.f90`) | Largest error 1.6e-4 to 4.3e-4, for values of 1.5 to 2.3 | checked |
| 1D test along the axis of a mirror against full orbits with the mirror force: error of the absorbed power of random wave packets with k_par < 3.2 κ | No gradients 23 %. Brambilla's broadening in both halves 23 %. Opposite signs 11 %. With the mirror force 7 % | notes |
| The same test, k_par < 1.3 κ | 26 %, 11 %, 2.2 %, 1.7 % | notes |
| WHAM-mirror, 16x32 and 32x64 modes | E\*·J of all species is positive on both grids only with `symmetric_op = 1` and `nzfun = 1` | notes |

The rows marked "notes" are from programs that were never in git. `test/physics/orbit1d.py` repeats the 1D test (January 2027, a mirror cell with W = 0.16 κ at the resonance; finer steps of the orbits change the powers by 0.1 to 0.2 %). Error of the absorbed power in %, and smallest over largest eigenvalue of the damping:

| Operator | k_par < 1.3 κ | k_par < 3.2 κ | Eigenvalue |
|---|---:|---:|---:|
| One point, no gradients (`symmetric_op = 0`, `nzfun = 0`) | 30.6 | 37.5 | -0.264 |
| Average, no gradients (`symmetric_op = 1`, `nzfun = 0`) | 29.0 | 32.9 | -0.069 |
| Average, always broader, in both halves | 19.6 | 35.7 | -0.008 |
| Average, gradient with the same signs in both halves | 11.2 | 22.6 | -0.117 |
| Average, opposite signs | 2.6 | 18.2 | -0.060 |
| The same with the mirror force (`symmetric_op = 1`, `nzfun = 1`) | 1.5 | 8.9 | -0.014 |
| Full orbits | | | -0.016 |

The order is the same as in the notes. The numbers differ, because the profile of B and the wave packets of the old program are not known. The test has l = 1 and small gyroradii, so it says nothing about level B.

### 3.7 What this does not cover

- **`symmetric_op = 0`:** it has Brambilla's approximation, since January 2027 with the right sign and gradient (errors 4 and 5).
- **Species with a CQL3D distribution:** no gradient terms.
- **Ions, l = 0, and dk_par/dl of the ions:** not included.
- **Electrons:** no mirror force. With `z2_electron = 0` (as in the WHAM cases) not even dk_par/dl.
- **The mirror-force factor assumes small gyroradii.** The rest of σ keeps all orders in k_perp ρ.
- **A resonance at the minimum of B.** There Ω′ = 0 and the next term of the expansion (the second derivative of B) decides. Brambilla 1994 excludes this case explicitly for his Eq. 9 ("magnetic surface tangent to the cyclotron resonance layer"). In a mirror it is the midplane. The second derivative was tried in the 1D test at an ordinary crossing and did not help; the tangent case was not tested.
- **Ions that turn near the resonance.** Their v_par goes to zero and the expansion to second order fails. They need the exact orbit.
- **Particles that bounce through the resonance many times.** The whole approach assumes that a particle has lost its phase before it comes back (Brambilla 1994, section 2; Frank 2022, conclusions).

### 3.8 The same terms in `wdot` and in B, C, E, F

**The idea.** `wdot` and the quasilinear coefficients took each mode as resonant at one velocity, π δ(ω - lΩ - k_par v_par). In the symmetric operator the two one-sided time integrals (past of the particle at the current point, future at the field point) join to one integral over all times, ½∫exp(iφ)dt, with the phase φ of section 3.4. Without gradients this is the delta function again. So only the resonance function had to change. The derivation is in `symmetric_operator.md`, "wdot and the quasilinear coefficients with gradients".

**`wdot`:** the sums over the modes take ½[z_obs - conj(z_src)] from the tables of `gradient_z.f90` instead of i Im z.

**B, C, E, F:** these need the resonance for every velocity of the mesh.

1. Sum the modes to the field that a particle sees along the field line, E(σ), for each harmonic and each node of the Bessel functions. This uses the FFT of `fft_mod.f90`. Modes with \|k_par\| > 7 κ and all modes of l = 0 keep the delta function.
2. For each u_par and u_perp, integrate E(σ(τ)) exp(iφ(τ)) over the time τ. The times and weights are in tables that are calculated once for the run. A table of the finished integral has three parameters and would have to be read for each mode and velocity, which is more work than the sum.
3. Average over the linear elements of the u_par mesh, calculate B, C, E, F and add them to the bins of the midplane velocity.

**Files and lines** (in the commit that added this section):

| File, line | What |
|---|---|
| `src/ql_gradient.f90` | New file |
| `src/ql_gradient.f90:68`, `src/ql_gradient.f90:78` | Tables of times and weights |
| `src/ql_gradient.f90:116` | One grid point: `wdot`, force and B, C, E, F |
| `src/ql_gradient.f90:198` | Modes with the delta function |
| `src/ql_gradient.f90:236` | Loop over the velocities |
| `src/ql_gradient.f90:317` | Integral over τ for one velocity |
| `src/ql_gradient.f90:412` | Sum over the modes, with the FFT |
| `src/ql_gradient.f90:515` | B, C, E, F from the sums |
| `src/ql_kernel.f90:658`, called at `src/ql_kernel.f90:621` | ½[z_obs - conj(z_src)] for `wdot` |
| `src/ql_operator.f90:74` | Which species: Maxwellian ions |
| `src/ql_operator.f90:178` | Call for each grid point |
| `src/ql_operator.f90:415` | Sum into the bins of the midplane velocity |
| `src/aorsa2dMain.F:5339` | **b**·∇B/B is kept for the quasilinear operator |
| `src/aorsa2dMain.F:5045` | It is passed on, with the switch `sym_grad` (`symmetric_op = 1` and `nzfun = 1`) |
| `src/aorsa2dMain.F:5056` | The warning that `wdot` has no gradient terms is removed |
| `makefile` | New file and its dependencies |
| `test/physics/ql_gradient.py` | Check of the derivation with numpy, not part of `ctest` |

**Powers before and after**, in % of the emitted power. E\*·J does not change:

| Case | Species | E\*·J | `wdot` before | `wdot` now | QL / `wdot` now |
|---|---|---:|---:|---:|---:|
| 529-JET-ql, 32x32 | e | 3.0 | 2.8 | 2.8 | 0.83 |
| | D | 25.7 | 25.4 | 25.6 | 0.97 |
| | He3 | 69.1 | 88.5 | 68.2 | 0.96 |
| WHAM-mirror, 16x32 | e | 6.0 | 28.9 | 28.9 | 0.91 |
| | D, six species | 88.2 | 627 | 867 | 1.04 |
| WHAM-mirror with `lmax = 3` | e | 4.1 | | 85.5 | 0.94 |
| | D, six species | 87.7 | | 81.0 | 0.94 |

(QL / `wdot`: power from B, C, E, F over `wdot`, both summed over the flux bins. With all points in the denominator it is 0.26 and 0.15 in WHAM-mirror, because most of `wdot` is at rho > 1, where there are no bins.)

**What is left:**

- **The mirror.** With `lmax = 3` the ions agree within 7 points, with the fourth harmonic they do not (section 4.7). The same happens without gradient terms, so it is the operator of level A and not this change. With level B (`symmetric_op = 2`, section 4.2) they agree.
- **The second harmonic in a tokamak.** In `examples/JET-minority` E\*·J and `wdot` of D are 5.4 and 11.2 % with level A, without gradient terms 5.2 and 13.6 %. With level B both are 8.5 %. H and the electrons agree within 1 point with both.
- **Electrons** keep the old resonance in `wdot` and in B, C, E, F. In WHAM-mirror they do not agree with E\*·J.
- **Species with a CQL3D distribution** have no gradient terms anywhere. When a species changes from Maxwellian to CQL3D in an iteration, its resonances change too.
- **B and F can be negative.** They are written as they are, since CQL3D accepts that.
- **Time:** 6.3 s for WHAM-mirror on 8 threads (six ion species), 5.8 s of them here; 1.2 s for 529-JET-ql, 0.6 s here. It was 0.1 to 0.2 s. It grows with the number of ion species, grid points, harmonics and velocities.

## 4. The symmetric operator

### 4.1 The error of the one-point conductivity

Write the power of the plasma current as a sum over pairs of modes, **k**₁ for the test function and **k**₂ for the field:

```math
P=\frac12\,\mathrm{Re}\int dV\sum_{\mathbf k_1,\mathbf k_2}\mathbf E^*_{\mathbf k_1}\cdot W(\mathbf r;\mathbf k_1,\mathbf k_2)\cdot\mathbf E_{\mathbf k_2}\,e^{i(\mathbf k_2-\mathbf k_1)\cdot\mathbf r}
```

AORSA has W = σ(**r**, **k**₂): the conductivity belongs to the mode of the field only. Take the reactive part, σ_react = iη with a Hermitian η. For one mode it gives no power. For a pair of modes the two cross terms cancel only if η(**k**₁) = η(**k**₂), which is not the case. In a homogeneous plasma the cross terms vanish in the integral over the volume. In an inhomogeneous plasma they do not. To first order in the gradients the false power is

```math
\Delta P=-\frac14\int dV\;\mathbf E^H\cdot\Big[\frac1R\,\frac{\partial}{\partial\mathbf r}\cdot\Big(R\,\frac{\partial\eta}{\partial\mathbf k}\Big)\Big]\cdot\mathbf E
```

So **the reactive part of the plasma absorbs or generates power where η changes quickly with both k and r**: at the cyclotron resonances, where Re Z has its steep flank.

Three consequences:

- For the field of 529-JET-ql (4 MW) the false power was -42.5 kW for D and -82.1 kW for He3, and 6e-13 and 4e-12 kW with the average of section 4.2 (notes).
- **The output of the old code does not show it.** The matrix and E\*·J contain the same error, so E\*·J still adds up to the emitted power. Only the comparison with `wdot`, which has the resonant particles only, shows a difference. And `use_new_wdot = .true.` adds the same one-point reactive terms to `wdot`, which makes the two agree again and hides the error.
- In the old code, emitted minus absorbed power is therefore not a measure of this error. It is exactly the power of the curl term (section 4.3).

None of the papers in `doc/papers` discusses where to evaluate σ, or compares emitted with absorbed power.

### 4.2 The correction: average of both points (level A)

The reactive part absorbs nothing, for any field, if W_react(**r**; **k**₁, **k**₂) = -[W_react(**r**; **k**₂, **k**₁)]ᴴ. The cheapest form with this property is the average

```math
W_A=\tfrac12\big[\sigma(\mathbf r,\mathbf k_2)+\sigma(\mathbf r,\mathbf k_1)\big]
```

In real space the second term is the conductivity evaluated at the point of the field instead of the point of the current. On the grid, the current at point p is the sum over q of S(p,q)·**E**(q), with

```math
S(p,q)=\tfrac12\Big[s(\mathbf r_p;\mathbf r_p-\mathbf r_q)+\frac{R_q}{R_p}\,s(\mathbf r_q;\mathbf r_p-\mathbf r_q)\Big],\qquad s(\mathbf r;\mathbf d)=\frac1N\sum_{\mathbf k}\sigma(\mathbf r,\mathbf k)\,e^{i\mathbf k\cdot\mathbf d}
```

Two details are essential, and both were sources of mistakes during the work:

- **The factor R_q/R_p** is the ratio of the volumes of the two grid points. Without it the operator is symmetric for a slab, not for a torus or a mirror.
- **σ must be in the local frame:** the first index belongs to the frame (α, β, b) at p, the second to the frame at q. Averaging the matrix in the lab frame is wrong.

This is the same correction that TORIC received in December 2026 (½[M(W) + M(W\*)ᴴ] there).

With the gradient terms of section 3.4 the first term uses the form for the observation point and the second the form for the source point. With the same form in both, the first-order error comes back (notes: error of the complex power 2.0 to 2.6 % instead of 0.00 % in a 1D test).

In the code: `symmetric_fill` in `wave_solver.f90`. For each grid point it calculates σ for all modes, and nine FFTs give one row of the matrix (first term) and one column (second term).

Better forms exist:

- **Level B:** the product of the two Bessel functions J_l(k_perp,1) J_l(k_perp,2), as in `wdot` (Jaeger 2006, Eq. 12). With it E\*·J equals `wdot` for each species, not only in total. **In the code since January 2027 as `symmetric_op = 2`** (`src/level_b.f90`, and `level_b_solve` and `level_difference` in `src/wave_solver.f90`), for Maxwellian ions. The matrix is still that of level A, and the difference of the two is added by iteration (GMRES, 7 to 45 steps).
- **Level C** (not in the code): the Z function at the mean of both k_par, which is exact for a linear gradient.

### 4.3 The curl-curl term

The coefficients of the old curl term are right (checked in the audit), but it is applied with smoothed derivatives of the rotation matrix, for which the product rule does not hold exactly on the grid. So the discrete term absorbs or generates power: 2 % of the emitted power in 529-JET-ql, 67 % in WHAM-mirror (notes).

The symmetric operator replaces it by the form

```math
\mathbf E-\frac{1}{k_0^2}\,V^{-1}K^HVK\,\mathbf E
```

where K is the spectral curl of the lab components on the whole grid and V = R the volume weight. The power of this term is zero for any field, by construction. It needs no derivatives of the rotation matrix and is cheaper than the old form. The matrix elements are in `symmetric_operator.md`; the code is `add_conservative`.

Until January 2027 there was also an option with the symmetric plasma term and the old curl term (`symmetric_op = 1` then; the operator described here was 2). Its balance was not exact: 95.9 % in 529-JET-ql and 164 % in WHAM-mirror (section 4.7, "plasma term only"). So it was removed, and the numbers changed.

### 4.4 The artificial terms

In the old code `delta0` and `damping` are part of σ. An average of two damping rates can generate power. The symmetric operator takes them out of σ and adds them in a form that cannot:

| Term | Old form | With `symmetric_op = 1` |
|---|---|---|
| `delta0` | `delta0` k_perp²/k₀² in σ_xx, σ_yy and σ_zz of every species | `delta0` k²/k₀², with k_φ², times the number of species, on all three components. Absorbs. Its power is printed as "artificial" |
| `damping` | Multiplies all of σ_zz of the electrons, with its reactive part, by up to 1 + `damping` = 501 | An extra inertia of cold electrons along **b** above the cutoff. Reactive: absorbs nothing |

These are **not the same terms as before.** Values of `delta0` and `damping` that were tuned for the old operator have to be chosen again. Both are choices, not derived from anything.

### 4.5 Currents and the printed power balance

The currents of the species are calculated with the same two halves (`wave_currents`, `source_modes`). The routine `power_balance` in `aorsa2dMain.F` prints, before the scaling to `prfin`:

```
Power balance before scaling to prfin. Emitted:   2.10928E-02 W
in % of it:     E*.J     wdot (resonant)
electrons     5.9737    28.9245
ion          24.7086   242.8702
 ...
sum          94.2187   896.3182
artificial    5.7813
E*.J + artificial  99.999999
```

(WHAM-mirror, `nphi = 1`, `nzfun = 1`.) The last line has to be 100. The column `wdot` is the power of the resonant particles in the same field. It contains the gradient terms since January 2027 (section 3.8). How far it is from E\*·J shows how far B, C, E and F can be trusted.

### 4.6 The option and its restrictions

| `symmetric_op` | Plasma term | Curl and artificial terms |
|---|---|---|
| 0 (default) | σ at the observation point | As before |
| 1 | Average of both points (level A) | Forms that conserve power |
| 2 | Level B for Maxwellian ions, level A for the others (section 4.2) | Forms that conserve power |
| 3 | Reserved for level C, the run stops | |

With 1 and 2: `nzfun = 1` (the default) adds the gradient terms of section 3.4, `nzfun = 0` leaves them out. Brambilla's broadening is off in both cases.

The run stops if `symmetric_op` is combined with: `use_new_wdot = .true.` or `isigma = 0`. Other options that it did not have (`nzfun` 2 and 3, `odd_order`, `z2_electron = 2`, slowing-down ions) are no longer in the code.

Cost (notes): the matrix fill takes about twice as long, and 3 to 4 times as long again with the gradient terms, which also slow the currents. The solution does not change. 529-JET-ql with 96x96 modes on 12 threads: fill 1.7 s (`symmetric_op = 0`), 3.6 s (1), solution 27 s. WHAM-mirror with 32x64 modes on one thread and gradient terms: 45 s for the fill, 45 s for the currents, 8 s for the solution. With level B, JET-minority with 64x64 modes on 16 cores takes 26 s instead of 8 s, with 96x96 about 4 minutes instead of 1.

`checkx`, `checky` and `checkz` in the output still test the old equations and do not vanish with this option.

### 4.7 Results

All numbers are in % of the emitted power. The rows marked "checked" were run again for this note (c3793f3, one process).

**529-JET-ql, 32x32 modes, `nphi = -14`** (checked):

| `symmetric_op` | `nzfun` | E\*·J: e | D | He3 | Sum | Artificial | Sum + artificial | `wdot`, sum |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 3.3 | 21.2 | 71.2 | 96.4 | in E\*·J | 96.4 | 97.5 |
| plasma term only | 0 | 3.4 | 25.8 | 66.2 | 95.9 | in E\*·J | 95.9 | 94.6 |
| 1 | 0 | 2.9 | 27.8 | 67.0 | 97.8 | 2.2 | 100.000000 | 99.5 |
| 1 | 1 | 3.0 | 25.7 | 69.1 | 97.7 | 2.3 | 100.000000 | 96.6 |

**WHAM-mirror, 16x32 modes, `nphi = 1`** (checked; D is the sum of the six deuterium species):

| `symmetric_op` | `nzfun` | E\*·J: e | D | Sum | Artificial | Sum + artificial | `wdot`, sum |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 8.2 | 150.7 | 158.9 | in E\*·J | 158.9 | 414 |
| 0 | 0 | 82.6 | 19.1 | 101.7 | in E\*·J | 101.7 | 1543 |
| plasma term only | 1 | 1.1 | 163.4 | 164.5 | in E\*·J | 164.5 | 357 |
| 1 | 0 | 11.6 | 82.0 | 93.6 | 6.4 | 100.000000 | 325 |
| 1 | 1 | 6.0 | 88.2 | 94.2 | 5.8 | 99.999999 | 896 |

(The rows with `symmetric_op = 0` are from the lines "total power absorbed" and "real power emitted" of the standard output, which use the weights of `total`.)

What these tables show:

- **The symmetric operator balances the power to 8 digits.** Nothing else does.
- **In the mirror the old operator is not usable.** Its E\*·J is 1.6 times the emitted power, and the share of the electrons is 5 % of the absorbed power with broadening and 81 % without. With the symmetric operator the electrons have 6 or 12 % of the emitted power.
- **In the tokamak the old operator is off by a few percent in total, but the split changes:** D goes from 21 to 26 or 28 %.
- **In the tokamak `wdot` agrees with E\*·J,** with `nzfun = 0` (99.5 against 97.8) and with `nzfun = 1` (96.6 against 97.7). The rows with `symmetric_op = 1` were run again in January 2027, after the corrections of the audit and with the gradient terms in `wdot`; before that, the last value was 115.4. Other grids: table in `symmetric_operator.md`, "Measurements".
- **In the mirror `wdot` does not agree with E\*·J,** not even without gradient terms (325 against 94). Changing only `lmax` shows where it comes from: with `lmax = 3` the ions have 81.0 in `wdot` and 87.7 in E\*·J, with 4 they have 848 and 90. The fourth harmonic is resonant at the midplane. The reason is the difference between level A and level B (the Bessel functions of one mode or of both), which grows with the harmonic.

**Level B** (`symmetric_op = 2`, January 2027), E\*·J / `wdot`. All runs balance to 100.00000 %:

| Case | D, level A | D, level B |
|---|---:|---:|
| `examples/JET-minority`, 64x64 modes, D at the second harmonic | 5.4 / 11.2 | 8.5 / 8.5 |
| The same with `nphi = -14` | -20.8 / 97.1 | 20.3 / 20.1 |
| WHAM-mirror, 16x32 modes, `lmax = 6` | 88.2 / 867.4 | 89.8 / 89.0 |
| The same with `nphi = -1` | -299 / 13203 | 88.9 / 88.7 |
| 529-JET-ql, 32x32 modes | 25.7 / 25.6 | 25.7 / 25.6 |

So level B closes the gap. In JET-minority the power of D is 8.5, 8.3 and 8.9 % at 64, 80 and 96 modes, between the two values of level A. The fields of A and B differ by 7 to 12 %. All numbers: `symmetric_operator.md`, "Level B against level A".

**Independent solver** (`test/physics/solver.py`, January 2027). It takes the equilibrium and the antenna current of a run and solves the same problem without using any formula of the code: the hot tensor of Stix for level A, level B as a full matrix instead of the iteration, the curl as a product of matrices. Without gradient terms (`nzfun = 0`, `z2_electron = 0`), E\*·J in % of the emitted power:

| Case | | e | Ion 1 | Ion 2 | Artificial | Difference of the field |
|---|---|---:|---:|---:|---:|---:|
| JET-minority, 24x24 modes, level A | AORSA | 8.5980 | 4.4279 | 84.4789 | 2.4953 | |
| | Solver | 8.5980 | 4.4279 | 84.4788 | 2.4953 | 3.9e-5 |
| The same, level B | AORSA | 8.0894 | 8.8404 | 80.7467 | 2.3236 | |
| | Solver | 8.0894 | 8.8404 | 80.7467 | 2.3236 | 3.1e-5 |
| WHAM-mirror-sym, `nphi = 1`, level B | AORSA | 36.2876 | 24.5432 | 16.3622 | 22.8069 | |
| | Solver | 36.2867 | 24.5438 | 16.3626 | 22.8069 | 4.5e-5 |

This checks levels A and B, the conservative curl, the artificial terms, the scaling and the iteration. It does not check the gradient terms (`test/gradient_z_check.f90` and `orbit1d.py` do), the equilibrium, or the electron table.

From the notes, not run again:

- 529-JET-ql at 32, 48, 64 and 96 modes: with the symmetric operator and `nzfun = 0` D has 27.8, 48.5 and 31.2 % at 32, 48 and 64 modes. With the old operator (before the change of the antenna) 17.9, 26.5, 14.9, 14.5 %. **No operator is converged.** The old one gives D the least power on every grid.
- Level B and level A agree within 3 to 7 % in the fields at 32x32 and differ by 44 to 49 % at 64x64, where more short waves appear.
- In WHAM-mirror with `nphi = -1`, level B gives a negative power for D: see 4.8.

### 4.8 Limits

- **The damping is not always positive.** The average ½[D(k₁) + D(k₂)] of two damping rates can be negative for a field with a wide spectrum of k_par. This is in levels A and B, in `wdot` and in the quasilinear operator. It does not violate the balance, but such a field is amplified. The smallest eigenvalue of the damping matrix in WHAM-mirror is -0.2 (e) and -0.3 to -0.35 (D) of the largest. The papers know the problem: Brambilla 1994 (section 3, on Im Z̃), Frank 2022 (conclusions), Jaeger 2006 (after Eq. 17, with bins in k_par as a remedy). The gradient terms help: in the 1D test the smallest eigenvalue goes from -0.017 to -0.004 of the largest. A geometric mean is never negative but is not more accurate, and is not recommended.
- **WHAM-mirror is a cavity.** A frequency scan at fixed antenna current (32x64 modes, `nphi = 1`, `symmetric_op = 1`, `nzfun = 1`) shows a standing wave in the central cell with a resonance at 26.42 MHz and Q of about 280. At 26.45 MHz the energy in the central cell is 1000 times that at 24 MHz. The case runs at 26 MHz, on the side of this peak: 2 to 3.5 % more density puts it on the peak. The artificial terms take half of the power at the peak, so Q is partly numerical. At 16x32 modes the peaks are at other frequencies. So differences between grids or operators in this case can come from a shift of the resonance. Standing modes are not unusual in runs of this code: Green 2011 and Lau 2018 found them between the plasma and the wall of tokamaks.

## 5. The axis of a mirror

**The physics.** For n_φ = 0 the field does not depend on φ. A vector field of this kind is smooth at R = 0 only if its radial and azimuthal components vanish there; they grow as R. On the axis **B** points along Z, so these are the two components perpendicular to **B**. The parallel component is free.

**What happened.** The old operator gives this by itself. With the symmetric operator the field came out largest at the first radial point. A likely reason (an interpretation made for this note, not tested): the curl-curl term of Jaeger 2001, Eq. 6, has terms with 1/R, which act as a strong condition in the equations of the first point. The symmetric forms weight every equation with the volume R, which is smallest there, so the condition is enforced only weakly.

**What the code does (6d67016).** At the grid points of the first radial column, the two equations perpendicular to **B** are replaced by E_α = 0 and E_β = 0. The equation along **b** stays (`axis_condition` and `on_axis` in `wave_solver.f90`). This is done only if

- `symmetric_op` is 1,
- k_φ = 0, that is `nphi = 0`,
- the grid begins at the axis: the first R is smaller than Δx.

The run prints "nphi = 0: no field perpendicular to B at 32 points next to the axis". The balance of emitted and absorbed power stays exact, because a field of zero absorbs nothing.

**Effect** in WHAM-mirror with `nphi = 0`, `symmetric_op = 1`, `nzfun = 1` (notes; the row "16x32, with" is the regression case, and its share of the electrons was checked):

| Modes | Condition | Largest abs(E₊), V/m, not scaled | At radial point | Electrons, % of emitted |
|---|---|---:|---:|---:|
| 16x32 | without | 4.8e4 | 1 | 67.3 |
| | with | 2.1e4 | 7 | 8.3 |
| 32x64 | without | 5.6e4 | 1 | 9.8 |
| | with | 3.2e4 | 2 | 11.4 |

**Limits.**

- The condition is set at R = Δx/2, where the true field is small but not zero. It is accurate to first order in Δx.
- **Other toroidal modes have conditions too, and none is in the code.** At R = 0, E_b vanishes for every `nphi` except 0, and the two circular components vanish for every `nphi` except +1 or -1, where one of the two stays finite. With `nphi = 1` the largest abs(E₊) in WHAM-mirror is also at the first point, which is allowed for one of the two components only.
- `symmetric_op = 0` is unchanged.
- Related open questions of `CLAUDE.md`: k_φ = n_φ/R has a lower limit of R = 1 mm in one place and not in others, and the conductivity treats k_φ as a plane wave, which is not valid within a gyroradius of the axis (1.7 cm for 5 keV D at 0.85 T).

## 6. The antenna

### 6.1 What the antenna is in this code

A given current density on the grid, **J**_ant on the right-hand side of the wave equation (Jaeger 2001, section IV: "a localized current sheet"). It is not a boundary condition. The boundary condition is E = 0 outside the flux surface `psilim` (`nboundary = 1`) or at the edge of the grid.

The current of strap k is a product of

- a profile across the flux surfaces: exp(-(ψ - ψ_ant)²/`dpsiant0`²). ψ_ant is ψ at the grid point of the cell that contains (`rant`, `yant(1)`), or the input `psiant` (default 0.95) if `rant = 0`. With `curved_ant = .false.` the profile is exp(-(R - `rant`)²/`dpsiant0`²);
- a profile along Z: cos(k₀ `antlc` abs(Z - `yant(k)`)) within ±`antlen`/2 (`i_antenna = 1`), or a Gaussian (`i_antenna = 0`);
- a direction: along the flux surface in the poloidal plane and along φ, mixed by `antang`;
- amplitude and phase `ampant(k)` and `phaseant(k)`.

### 6.2 Change 1 (d944210): the real frequency

The right-hand side was -i **J**_ant/(ε₀ω(1 + iν)), with ν = `xnuome`. It has to be -i **J**_ant/(ε₀ω): collisions act on the particles only, and the antenna is an external current at the real frequency.

Why it mattered: all fields were multiplied by 1/(1 + iν), but the emitted power was calculated with the true antenna current. So emitted and absorbed power differed by ν times the reactive power of the antenna, which is usually several times the real power. In WHAM-mirror the reactive power is 5.7 times the real one, so `xnuome = 0.01` would give an error of 6 % in the balance.

Effect: only cases with `xnuome` > 0. The fields change by the constant factor 1 + iν before the scaling to `prfin`. In DIIID-helicon (`xnuome = 0.01`) the phase of the fields changed by 0.01 rad and the unscaled powers by 1e-4.

### 6.3 Change 2 (1aee202): the average over the cells

**The problem.** The profile was evaluated at the grid points. If the layer is thinner than a cell, its current depends on how close a grid point happens to be to its centre. So the current was different on every grid, and straps at different heights had different relative amplitudes. In a mirror with such a layer the power split moved by up to 10 points from grid to grid. So part of what looked like missing convergence of the plasma response was the antenna.

**The change.** `antenna_shape` in `aorsa2dMain.F` gives each grid point the average of the profile over its cell:

- 20 x 20 points in each cell, with ψ interpolated linearly between the grid points;
- only the part inside the boundary counts (ψ ≤ `psilim`);
- if the centre of a cell is outside the boundary, where E = 0 and a current would have no effect, its part goes to the neighbour with the smallest ψ.

(The amplitude also has a factor 1/Δx. It is the same for all straps and drops out when the fields are scaled to `prfin`.)

**Effect.** The current of a strap on grids of 32 to 64 modes is constant within 7 % in 529-JET-ql (31 % before) and within 5 % in WHAM-mirror (43 % before). All gold files changed. Power split (e, D, He3) in %: 529-JET 5.5, 15.2, 77.9 → 5.6, 17.0, 76.0; 529-JET-ql 3.6, 18.3, 77.7 → 3.4, 22.0, 73.9; WHAM-mirror less than 1 point.

**What is left.**

- The position. With `curved_ant` and `rant` > 0 the layer is at the flux surface of the grid point next to `rant`, not at `rant`. It moves by up to half a cell from one grid to the next (1 to 2 cm in 529-JET). This causes the remaining 5 to 7 %. It is in the list of known bugs in `CLAUDE.md`.
- The average gives the right total current. It does not resolve a structure that is smaller than a cell. Green 2011 states this limit of the method: with a uniform grid the fine features of the antenna cannot be resolved.
- `i_antenna` 2 to 4 are unchanged (random currents).

## 7. Bug fixes, and errors that are documented but not fixed

### 7.1 Fixed in the eight commits of this branch

| Commit | Fix |
|---|---|
| d944210 | Antenna term divided by the complex frequency (section 6.2) |

The average of the antenna current (section 6.3) removes a dependence on the grid. For the matrix and the currents, `symmetric_op` with `nzfun = 1` corrects errors 1, 4 and 5 of the audit. Nothing else was fixed in these commits.

### 7.2 Fixed in the days before (on `turbo`), relevant here

| Commit | Fix | Effect |
|---|---|---|
| 24b630f | k_φ was n_φ/(1 mm) at every radius in a mirror | Since 4adaa20 |
| 24b630f | `orbit.f` lost its step control between calls | Field-line average `dldbavg` wrong in mirrors; it scales B, C, E, F |
| 24b630f | 1 + ζZ(ζ) lost all digits for very large ζ | Modes with k_par = 0, such as k_x = k_y = 0 in a mirror |
| 410f82c | Field-line trace stopped at the first small maximum of B | `dldbavg` too small by a factor of 4 to 7 with ripples in the central cell |
| 9eb62d3 | Tokamak formula for the gradient of B in mirrors | Section 3.3 |
| 8df5880 | B_R was held constant below R = 2 cm | A kink in the rotation matrix at the axis |
| 65be5c9 | `.eqv.` and `.and.` in the wrong order in the choice of the electron Z function | With `z2_electron = 0`, σ_zz of the electrons for k_par = 0 was 1e-10 instead of 4.3e3 |
| 1801f97 | Quasilinear coefficients weighted with R but normalized without | B, C, E, F too large by R in meters (3 for JET) |
| 8a81af2 | Two lines of the force terms were commented out | Half of the force in `fpsi0`, `ftheta0` |
| 12aec8f | `use_new_wdot` applied the Maxwellian factor to CQL3D species | Their `wdot` was wrong |
| f0f83d6 | `ndisti2 = 1` read the distribution of species 1 | |
| 8c9ddd3, f313b21 | Crashes with more than one toroidal mode | |
| 45eeeb4, e2ab2d0 | Undefined values with `odd_order = 1` and `upshift = -2`; `nzeta_wdoti = 1` stopped | |

This is a selection. `git log master..turbo` has all of them.

### 7.3 Errors of the audit and known bugs: state

Errors 2 to 8 of the audit and all smaller errors were corrected in January 2027, each in its own commit with the gold files that it changes (commits 06153d5 to 7cb4e3d). The commits are in `../changes.md`, section 6.

**Errors of the audit:**

| | Error | Effect | State |
|---|---|---|---|
| 1 | One-point conductivity | Corrected only with `symmetric_op` | `symmetric_op = 1` |
| 2 | Factor √ψ missing in the mapping of B, C, E, F to the midplane (Jaeger 2006, Eq. 23; ψ = B/B₀) | Quasilinear power too small: D 22 % in 529-JET-ql; WHAM e 47 %, D 29 % | corrected |
| 3 | The sign of F = R B_φ is dropped | For F > 0 the toroidal field is reversed. Of the test cases only DIIID-helicon | corrected |
| 4 | Broadening with abs(Ω′) and abs(l) | Section 3.2. D in 529-JET-ql: 17 % more power in the same field | corrected |
| 5 | Gradient of B centred at Z = 0 instead of the magnetic axis | Error of the gradient 79 % for ρ < 0.1 | corrected |
| 6 | Sum over toroidal modes scaled to `prfin`/R₀ | DIIID-whistler: 0.60 MW for `prfin` = 1 MW | corrected |
| 7 | Radial integral loses half of the first and last bin | Integrated quasilinear power 2 to 10 % too small | corrected |
| 8 | Weights of the flux surface averages shifted by half a cell | Integrated profiles 1 to 2 % too small in JET, 11 to 24 % in WHAM | corrected |

Plus about fifteen smaller errors, which are all corrected as well. One matters for mirrors: `total` counted the first radial column by half, and in a mirror this column is inside the plasma (WHAM-mirror absorbed 106 kW for `prfin` = 100 kW). Corrected.

**All corrections together**, with `symmetric_op = 0`, before (ad8b1a6) and after (7cb4e3d). E\*·J and `wdot` in % of the sum of E\*·J, quasilinear power over `wdot` for ρ < 1:

| Case | | E\*·J: e, D, He3 | `wdot`: e, D, He3 | Quasilinear power / `wdot` |
|---|---|---:|---:|---:|
| 529-JET | before | 5.6, 17.3, 77.1 | | |
| | after | 5.5, 17.1, 77.4 | | |
| 529-JET-ql | before | 3.4, 22.2, 74.4 | 2.8, 21.6, 73.6 | 0.71, 0.87, 1.20 |
| | after | 3.4, 21.5, 75.1 | 2.8, 20.9, 74.3 | 0.84, 1.18, 1.23 |
| | after, with negative B and F | | | 0.82, 0.97, 1.00 |
| WHAM-mirror (e, D) | before | 9.3, 90.7 (105 kW) | 163.6, 120.5 | 0.51, 1.01 |
| | after | 10.7, 89.3 (100 kW) | 153.7, 114.6 | 1.07, 1.09 |
| | after, with negative B and F | | | 0.83, 0.93 |

The power split changes little, because the corrections of errors 4 and 5 act against each other in these cases. What changes most are the quasilinear coefficients, the integrated profiles and the flows. The rows "with negative B and F" are the code as it is now: it no longer sets them to zero, because CQL3D accepts negative values (8e1590f). In WHAM-mirror `wdot` still does not fit to E\*·J. That is error 1, and only the symmetric operator corrects it.

**Known bugs in `CLAUDE.md`** that matter for mirrors and for this work:

- `ql_operator.f90` sets the ratio of midplane B to local B to 1 where B is below its midplane value. In a mirror with ripples this can be half of the volume, and B, C, E, F are wrong there.
- After an ion species with a CQL3D distribution the matrix, but not the currents, uses its broadened k_par for the next ion species (`operator_at` in `wave_solver.f90`). With the symmetric operator there is no broadening, so this has no effect there since 21d5c5f (section 8.3).
- The position of the antenna (section 6.3).
- `delta0` acts once per species. Irrelevant with the symmetric operator, where it should be 0 (section 10, item 8).

## 8. What was checked for this note

All on 2027-01-01 with the build of c3793f3 (gfortran 11.4, `-O3 -march=native`).

### 8.1 Build and tests

| Check | Result |
|---|---|
| `make -j8` | Builds |
| `ctest -j6`: all seven cases on their own process grids | 7 of 7 pass |
| `GRID=1x1 OMP_NUM_THREADS=10 test/runtests.sh` | 7 of 7 pass |
| `test/gradient_z_check.f90` | Errors 1.6e-4 to 4.3e-4 (section 3.6) |
| WHAM-mirror-sym, `nphi = 0`: condition at the axis | Applied at 32 points. E\*·J + artificial = 100.000000 %, electrons 8.3 % |

### 8.2 Power balances

The tables of section 4.7, and:

| Case | Setting | E\*·J + artificial |
|---|---|---:|
| 529-JET-ql | symmetric, `nzfun = 0`, `upshift = 0` | 100.000000 |

`upshift` other than 1 was listed as not tested with the option. For `upshift = 0` the balance holds.

### 8.3 Two new defects with CQL3D species

Case 529-JET-cql3d (deuterium from a CQL3D file) on one process, with the symmetric operator, and with `nzfun = 0` unless the row says otherwise:

| Build | Setting | E\*·J: D | Sum | Artificial | Sum + artificial |
|---|---|---:|---:|---:|---:|
| c3793f3 | Defaults (`nkperp = 201`, `upshift = 1`) | 28.4 | 98.4 | 2.3 | **100.69** |
| c3793f3 | The same with `nzfun = 1` | 26.2 | 98.9 | 2.4 | **101.29** |
| c3793f3 | `upshift = 0` | 25.0 | 97.7 | 2.3 | 100.000000 |
| c3793f3 | `nkperp = 0` | 195.0 | 284.0 | 12.3 | **296.29** |
| Scratch copy with the correction below | Defaults | 28.2 | 97.8 | 2.2 | 100.000000 |
| Scratch copy with the correction below | `nzfun = 1` | 25.9 | 97.6 | 2.4 | 100.000000 |

**Defect 1: a species on the old routines is left out of the matrix.** A CQL3D species with `nkperp = 0`, an even `nupar` or an uneven u_par mesh uses the old conductivity routines (`old_sigma`). The main program calculates its conductivity and passes it to `wave_fill`, but `symmetric_fill` does not use it. The species is missing in the matrix and present in the currents. There was no message. **Since January 2027 the run stops**, and the old routines are gone: every run needs `nkperp` > 0 and an odd `nupar` for such a species.

**Defect 2 is gone for the symmetric operator.** Since 21d5c5f (error 4 of the audit) the broadening has no lower limit any more, so without broadening k_par is not changed. The balance of 529-JET-cql3d is 100.000000 with `nzfun` 0 and 1 (checked in January 2027, one process). What follows is the state before.

**Defect 2: the power balance is not exact with the defaults.** The cause is the known bug with `dist_kz`: in the matrix the ion species after the CQL3D species (here He3) use its changed k_par, in the currents they do not. So matrix and currents do not belong to the same operator. This was confirmed in a scratch copy of the source: if `operator_at` in `wave_solver.f90` gives `dist_kz` a copy of the modes, as `wave_currents` already does, the balance is 100.000000 with both values of `nzfun` (last two rows). The correction is not in the repository. If it is made only for `symmetric_op` 1 and 2, no gold file changes. If it is made for all runs, the gold files of 529-JET-cql3d change, because the old behaviour is reproduced on purpose.

The notes had CQL3D distributions with the symmetric operator as "not tested". Neither case is covered by a regression test.

### 8.4 Not checked again

The 1D tests against exact orbits, the comparison with the separate Python program, level B and C, the frequency scan of WHAM-mirror, the runs with more than 32x32 (JET) or 16x32 (WHAM) modes, the table of section 5 without the condition, and the timings. These are from the notes.

## 9. How to run

**A wave run in a mirror:**

```
 symmetric_op = 1,
 nzfun = 1,
 use_new_wdot = .false.,
 nprow = 1,
 npcol = 1,
```

with `OMP_NUM_THREADS` set to the number of cores, and `mpirun --bind-to none -n 1`.

- Take the power of the species from the block "Power balance" in the standard output, or from `python3 python/aorsa_post.py summary`. The line "E\*.J + artificial" has to be 100.0000. `wdot` and the quasilinear power have the gradient terms too, but in a mirror with high harmonics they differ from E\*·J (section 3.8).
- `delta0` and `damping` have another meaning with the symmetric operator (section 4.4). Leave `delta0` at 0 (section 10, item 8). If it is not, the line "artificial" is the power that it absorbs.
- When you change the grid, keep the cutoff at the same k_perp: `xkperp_cutoff` is relative to the largest k_perp of the grid, so it has to go down as the grid gets finer.

**For the coupling to CQL3D:** `nzfun = 1` can be used for Maxwellian ions since January 2027. First check in the block "Power balance" that `wdot` is close to E\*·J for each ion species. If it is not, the coefficients deposit another power than the wave loses. Species that read a CQL3D distribution have no gradient terms; `nzfun = 0` treats all species alike. Keep `nkperp` > 0 and `nupar` odd (section 8.3).

**With any new mirror case:**

1. Vary `nmodesx` and `nmodesy`, and look at abs(E₊) beyond the last resonance and at the axis.
2. Vary the frequency by a few percent at fixed antenna current. A weakly damped central cell is a cavity, and its powers then depend on details.
3. Do not take a difference between two grids or two operators as an error of either before you have done 2.

**Regression case:** `test/WHAM-mirror-sym/test.sh` (one process, 6 s): `symmetric_op = 1` with `nzfun = 1`, for `nphi` = 0 and 1.

## 10. Next steps

In this order. Each item says why, where, and how to know that it is done.

### First: small, and needed before anything else

**1. Push, and decide about the merge.**
- c3793f3 is only on this machine. `origin/symmetric-operator` is 6 commits behind.
- Merging into `turbo` is safe for the operator, which is off by default. But the two antenna commits change the results of every case. That is the decision to make.

**2. Close the two defects of section 8.3: done** in January 2027. The run stops if `symmetric_op` is not 0 and a species needs the old routines. The power balance with a CQL3D species is exact since 21d5c5f.

### Second: needed before the results can be used

**3. Gradient terms in `wdot` and in the quasilinear coefficients: done** in January 2027, see section 3.8. In 529-JET-ql at 32x32 E\*·J and `wdot` agree within 1 point for each species, and the quasilinear power over `wdot` is 0.97 and 0.96 for the ions. What came out of it: in WHAM-mirror E\*·J and `wdot` differ by a factor of 10 as soon as the fourth harmonic is included, with and without gradient terms. **Level B** (item 15) removes this difference.

**4. A mirror case and a tokamak case that can show convergence.**
- The tokamak case exists since January 2027: `examples/JET-minority`, hydrogen minority heating. From 64x64 to 96x96 modes each species changes by less than 1 point. The mirror case is still missing.
- Why: without them nothing can be said about accuracy, and the option cannot become the default. 529-JET-ql is not converged at 96x96. WHAM-mirror is a cavity.
- What: cases with strong damping in one pass, so that no standing wave forms. For the mirror, a case where most of the power is absorbed before the wave returns from the resonance; or the average over several frequencies.
- Done when the power of each species changes by less than about 2 points between two grids that differ by a factor of 1.5.

**5. Comparison with another code or a measurement.**
- Power balance and convergence show that the equations are solved. They do not show that the equations are right.
- For the tokamak: TORIC has the same correction since December 2026. For the resonance integral: the 1D orbit program (item 10).

### Third: needed before it can be the default

**6. Several processes: done** in January 2027.
- A grid point gives one row and one column of the matrix, which belong to different processes. One `mpi_alltoallv` over all processes sends both, in batches: `symmetric_fill` in `src/wave_solver.f90`. (Two exchanges, along `comm_col` and `comm_row`, would need the owner of the diagonal block to compute each point, and on 2x2 processes half of them have none.) The conservative terms, the condition at the axis, the scaling, the right-hand side, the currents and the iteration of level B are distributed too.
- 2x2, 1x4 and 4x1 processes give the same fields as one to 1e-8, for `symmetric_op` 1 and 2. 4 processes with 4 threads are about as fast as one with 16.
- One process holds the whole matrix: 16 bytes times (3 × points in the plasma)², 38 GB for 128x128. Several nodes should work now, but nobody has tried.

**7. Regression cases: done** in January 2027. Two small cases cover what was missing:
- `test/JET-minority-sym`: a tokamak, `symmetric_op = 2` with gradient terms, `upshift = -1`, on 2x2 processes.
- `test/529-JET-cql3d-sym`: `symmetric_op = 1` with `nzfun = 0`, collisions (`xnuome` and `xnuomi`), a CQL3D species.
- Both balance to 100.000000 %. They give the same output on 1x1, 2x2 and 2x3 processes and with `MALLOC_PERTURB_=10`.
- Found on the way: `wdot` and the quasilinear coefficients ignored `upshift` with the gradient terms (and with `use_new_wdot = .true.`). Corrected. At 24x24 modes with `upshift = 0`, D had 9.1 % in E\*·J and 6.3 % in `wdot`, now 9.1 and 9.0 %.
- With collisions E\*·J is larger than `wdot`, because `wdot` has the resonant particles only. With `xnuomi` = 1e-3, ion 3 of 529-JET has 5 % in E\*·J (also with the old operator) and nothing in `wdot`.

**8. Artificial terms: done** in January 2027. **Use `delta0 = 0` with `symmetric_op` 1 or 2.** This is the default of the input. A value in `aorsa2d.in` is still used, also one that was meant for the old operator, so remove it there. Measured were three choices of `delta0` with the symmetric operator, gradient terms and the same `damping`: constant (4e-5 in the JET cases, 1.14e-5 in WHAM-mirror; absorbs as k²), scaled with (64/N)² so that the absorption at the largest k stays the same, and zero. Power of `delta0` and E\*·J of D in % of the emitted power:

| Case | Modes | Absorbed by `delta0`: constant | scaled | D: constant | scaled | zero |
|---|---|---:|---:|---:|---:|---:|
| 529-JET-ql, level A | 32x32 | 2.3 | 8.3 | 25.7 | 23.5 | 26.5 |
| | 64x64 | 5.2 | the same | 15.6 | the same | 17.9 |
| | 96x96 | 8.0 | 4.1 | 14.3 | 15.7 | 17.2 |
| JET-minority, level B | 32x32 | 2.3 | 8.6 | 10.8 | 9.9 | 11.1 |
| | 48x48 | 2.2 | 3.8 | 9.6 | 9.4 | 9.9 |
| | 64x64 | 2.1 | the same | 8.5 | the same | 8.8 |
| | 96x96 | 2.2 | 1.0 | 8.9 | 9.0 | 9.1 |
| WHAM-mirror, level B | 24x48 | 4.3 | 2.0 | 92.2 | 94.5 | 96.4 |
| | 32x64 | 4.9 | 1.4 | 91.1 | 94.6 | 95.9 |

- **`delta0` does not reduce noise in any of these cases.** The share of the field energy at more than half of the largest k is the same with and without it (for example E_α in 529-JET-ql at 96x96: 12 and 16 %, E_b in WHAM-mirror at 24x48: 82 and 82 %).
- **Without it the emitted power changes by less than 2 %** in the cases of the table, also in a scan of WHAM-mirror with level B from 25 to 27 MHz (16x32 modes), and the powers still balance to 100.00000 %. At 26 and 27 MHz it is up to 3 % with level A, and up to 7 % without gradient terms (`nzfun = 0`). In this scan the ions damp the cavity. The estimate above that half of the power at the peak goes to the artificial terms was for level A at 32x64 modes.
- It only takes power from the species, in proportion to its value, and more on finer grids.
- So the questions of its scaling with the grid and with the number of species do not matter for this operator.
- `damping` stays. Nothing was tested without it.
- `examples/JET-minority` has `delta0 = 0`. The three regression cases with the symmetric operator keep their value, so that this term stays tested. Tables in sections 3 to 7 are from runs with the values above; for JET-minority `delta0 = 0` gives each species about 2 % more of its own power.

**9. Speed of the gradient terms. Done.** Species with the same cyclotron frequency, thermal velocity and collisions share a table: `gradient_tables` in `src/wave_solver.f90`, with the index `as` of `gradz_t` in `src/gradient_z.f90`. In WHAM-mirror-sym the fill and the currents are 5 times faster, with identical results. Keeping the tables for the currents was estimated and is not worth it: 3 to 6 GB for 12000 points and two distinct species.

**10. Evidence in the repository: done** in January 2027. `test/physics/orbit1d.py` (full orbits with the mirror force, section 3.6) and `test/physics/solver.py` (independent solver, section 4.7). Both were written again, because the old scripts could not be found. They need numpy and scipy, take 20 to 60 seconds, and are not part of `ctest`.

### Fourth: physics that is missing for mirrors

**11. The axis for other toroidal modes** (section 5), and a condition at R = 0 instead of Δx/2. Together with the two open questions on k_φ near the axis in `CLAUDE.md`.

**12. Gradient terms that are missing** (section 3.7): dk_par/dl of the ions, the mirror force of the electrons, species with a CQL3D distribution, a resonance at the minimum of B, and ions that turn near the resonance.

**13. Density along the field lines.** The density is a function of the flux surface only. In a mirror it drops towards the throats, for example as √(1 - B/B_max) with an empty loss cone. A test in a scratch copy changed the power split by less than 1 point with the symmetric operator and made the noise of the old operator worse. There is no input for it yet.

**14. Noise in E_par at high radial resolution.** In a mirror the largest E_par grew by a factor of 14 between 32 and 96 radial modes, with a quarter of its energy near the limit of the axial grid. The power split is not affected yet. The cause is not known. Berry 2016 (section II) describes noise of this kind for modes with k_par near zero; whether it is the same effect was not examined.

**15. Level B: done** in January 2027 (`symmetric_op = 2`, sections 4.2 and 4.7). Missing: species with a CQL3D distribution and electrons, which still have level A. **Level C** (section 4.2) is less urgent since the gradient terms have the right signs.

**16. Particles that stay in phase over many bounces.** Outside of this model. Only as a limit to keep in mind.

### Fifth: the list of the audit

Errors 2 to 8 and the smaller errors are corrected (section 7.3). Error 1 is corrected with `symmetric_op` 1 or 2 only.

### Decisions that are yours

- The symmetric operator as the default, and when.
- The model near the axis (item 11): a modelling choice.

## 11. References

In `doc/papers`:

| Paper | Used here for |
|---|---|
| **Jaeger 2001.** E. F. Jaeger, L. A. Berry, E. D'Azevedo, D. B. Batchelor, M. D. Carter, "All-orders spectral calculation of radio-frequency heating in two-dimensional toroidal plasmas", Phys. Plasmas 8, 1573 (`Jaeger2001.pdf`) | Wave equation (Eq. 1), Fourier basis (3, 7), the one-point conductivity (4), collocation (5), curl-curl term with 1/R (6), local frame (9 to 12), σ (15, 16), k_par and k_perp (17 to 19), antenna as a current sheet and metal walls (section IV), the remark on broadening after Eq. 16 |
| **Jaeger 2006.** E. F. Jaeger, R. W. Harvey, L. A. Berry, J. R. Myra et al., "Global-wave solutions with self-consistent velocity distributions in ion cyclotron heated plasmas", Nucl. Fusion 46, S397 (`Jaeger_2006_Nucl._Fusion_46_S397.pdf`) | E₊ and E₋ (Eq. 8), the residue (9), `wdot` and its kernel with two Bessel functions (10 to 17), the remark on negative power and bins in k_par (after 17), quasilinear coefficients (22), bounce average (23) |
| **Brambilla 1994.** M. Brambilla, "A note on the toroidal plasma dispersion function", Phys. Lett. A 188, 376 (`Brambilla_1994_phys_lett_a.pdf`) | Orbit integral (Eq. 2, 7), the integral with γ (9, 10), the effective k_par (11 to 13), the limits: constant velocity, tangent resonance, Im Z̃ not of one sign (section 3) |
| **Berry 2016.** L. A. Berry, E. F. Jaeger, C. K. Phillips, C. H. Lau, N. Bertelli, D. L. Green, "A generalized plasma dispersion function for electron damping in tokamak plasmas", Phys. Plasmas 23, 102504 (`Berry_PoP_2016.pdf`) | Phase along the field line with dk_par/dl (Eq. 6 to 9), Z⁽⁰⁾, Z⁽¹⁾, Z⁽²⁾ (10), the electron table (A6 to A10), `wdot` with non-resonant terms (B1 to B11), noise for k_par near zero (section II) |
| **Frank 2022.** S. J. Frank, J. C. Wright, P. T. Bonoli, "A quasi-local inhomogeneous dielectric tensor for arbitrary distribution functions", arXiv:2210.10214v1 (`frank_2022_inhomogeneous_dielectric.pdf`) | Expansion of the phase (Eq. 3), the coefficients with the gradient of Ω and the mirror force (4), the resonance function (5). Signs and a factor of Eq. 4: see section 3.1 |
| **Green 2011.** D. L. Green, L. A. Berry, G. Chen, P. M. Ryan, J. M. Canik, E. F. Jaeger, "Predicting high harmonic ion cyclotron heating efficiency in tokamak plasmas", Phys. Rev. Lett. 107, 145001 (`PhysRevLett.107.145001.pdf`) | No equations. The uniform grid cannot resolve the antenna; standing modes between plasma and wall |
| **Lau 2018.** C. Lau, E. F. Jaeger, N. Bertelli, L. A. Berry et al., "AORSA full wave calculations of helicon waves in DIII-D and ITER", Nucl. Fusion 58, 066004 (`Lau_2018_Nucl._Fusion_58_066004.pdf`) | `wdot` with dissipative and non-dissipative terms, collisions ν/ω = 0.01 as a stand-in for losses at the edge, 3 to 4 grid points per wavelength, a standing mode behind the antenna. It has no equations on the operator |
| **Wright 2014.** J. C. Wright, A. Bader, L. A. Berry, P. T. Bonoli et al., "Time dependent evolution of RF-generated non-thermal particle distributions in fusion plasmas", Plasma Phys. Control. Fusion 56, 045007 (`Wright_2014_Plasma_Phys._Control._Fusion_56_045007.pdf`) | The one-point form of the current (Eq. 1c, 1d). Nothing on broadening, power balance or symmetry |

Cited by these papers, not in the folder: D. Smithe et al., Phys. Rev. Lett. 60, 801 (1988), the origin of the broadening; D. N. Smithe, Plasma Phys. Control. Fusion 31, 1105 (1989) and R. J. Dumont et al., Phys. Plasmas 12, 042508 (2005), the power from the particle view; P. U. Lamalle, Phys. Lett. A 175, 45 (1993) and J. Lee et al., Plasma Phys. Control. Fusion 60, 025007 (2017), positive forms.

Other notes: `doc/symmetric_operator/symmetric_operator.md` (derivations, all measurements, open points), `doc/changes.md` (all changes), `doc/papers/README.md` (code against papers), `CLAUDE.md` (known bugs, open questions), and `doc/Frank_2022_corrections.md` in the TORIC repository.

## Appendix A: files

| File | What is new |
|---|---|
| `src/gradient_z.f90` | New. Tables of the resonance integrals (section 3.5) |
| `src/wave_solver.f90` | `symmetric_fill`, `gradient_tables`, `axis_condition`, `on_axis`, `add_conservative`, `wave_artificial`, `source_modes`; `level_b_solve`, `difference` and `level_difference` (level B); both halves in `wave_currents`; `dlnb` in `wave_point` |
| `src/level_b.f90` | New. Level B for one species at one guiding centre (section 4.2) |
| `src/ql_gradient.f90`, `src/ql_kernel.f90`, `src/ql_operator.f90` | Gradient terms in `wdot` and in B, C, E, F (section 3.8) |
| `src/sigma_kernel.f90` | `options_t%half` (which half), `geometry_t%dlnb`; `species_sums` calls `gradz`; sign of dk_par/dl for the electron table |
| `src/aorsa2dMain.F` | Input checks for `symmetric_op`; `power_balance`; `antenna_shape`; real frequency in the antenna term; exact **b**·∇B/B passed to `wave_point` |
| `src/aorsa2din_mod.f90`, `doc/aorsa2d_namelist_descriptions.md` | Input `symmetric_op`; new meaning of `nzfun` with it |
| `test/WHAM-mirror-sym/` | New regression case |
| `test/gradient_z_check.f90` | New check of the tables (not part of `ctest`) |
| `test/physics/ql_gradient.py` | New check of the resonance along the orbit (not part of `ctest`) |
| `test/physics/orbit1d.py`, `test/physics/solver.py` | New: full orbits in one dimension, independent solver (not part of `ctest`) |
| `doc/symmetric_operator/symmetric_operator.md` | New |

## Appendix B: inputs that matter here

| Input | Default | Meaning |
|---|---|---|
| `symmetric_op` | 0 | 0: old operator. 1: symmetric operator with level A (section 4.6), the former 2. 2: with level B. 3: reserved |
| `nzfun` | 1 | Without `symmetric_op`: 0 no broadening, 1 Brambilla's effective k_par. With it: 0 no gradient terms, 1 gradient terms with their signs |
| `z2_electron` | 0 | 1: electron table with dk_par/dl (Berry 2016). 0: plain Z function, as in the WHAM cases |
| `use_new_wdot` | `.false.` | `.true.` adds the non-resonant terms to `wdot`. Not allowed with `symmetric_op` |
| `upshift` | 1 | 1: k_par of each mode. 0: k_par from k_φ only. Works with `symmetric_op` |
| `delta0`, `damping`, `xkperp_cutoff` | 0, 0, 0.75 | Artificial terms (sections 2.5 and 4.4) |
| `nprow`, `npcol` | | Process grid. Both 1 with `symmetric_op` |
| `nphi_array` | | Toroidal modes. The condition at the axis acts for 0 only |
| `nboundary`, `psilim` | 1, 0.99 | E = 0 outside the flux surface `psilim` |
| `rant`, `yant`, `dpsiant0`, `antlen`, `antlc`, `i_antenna`, `curved_ant`, `antang` | | Antenna (section 6.1) |
| `xnuome`, `xnuomi` | | Collision frequencies over ω. In the conductivity they are used only with `iprofile = 5` |
| `nkperp`, `nupar` | 201, 129 | CQL3D species: keep `nkperp` > 0 and `nupar` odd with `symmetric_op` (section 8.3) |
