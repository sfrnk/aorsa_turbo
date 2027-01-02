# Symmetric form of the wave operator

AORSA evaluates the conductivity only at the point where the current flows. Its reactive part then absorbs or generates power. This note derives a form in which it does not, for all terms of the wave equation, and describes the option `symmetric_op`, which has the two cheapest forms (levels A and B below). TORIC had the same error (`doc/Symmetric_operator.md` there, corrected in December 2026).

**Status**

- `symmetric_op = 0` (default) is the old operator, with unchanged results. `symmetric_op = 1` and `2` are the symmetric operator.
- With 1 and 2, emitted and absorbed power agree to 8 digits. With 2, E\*·J and `wdot` also agree for each Maxwellian ion species, which matters [where ions absorb at the second or a higher harmonic](#level-b-against-level-a).
- That is necessary, but it does not make a solution right. In 529-JET-ql the new operator changes the split between D and He3 a lot, and the result is not converged at 96x96 modes. In WHAM-mirror only the symmetric operator with `nzfun = 1` gives positive E\*·J for all species on both grids tested, but this case is a [cavity](#wham-mirror-is-a-cavity) and no test of convergence.

| `symmetric_op` | Plasma term | Curl and artificial terms |
|---|---|---|
| 0 | At the observation point | As before |
| 1 | Average of both points (level A) | Conservative form |
| 2 | Product of the Bessel functions of both modes ([level B](#level-b-product-of-bessel-functions)) for Maxwellian ions. Electrons and species with a CQL3D distribution: level A | Conservative form |
| 3 | Reserved for [level C](#level-c-mean-k_par), the run stops | |

**Until January 2027 level A was option 2.** Option 1 was the average with the old curl and artificial terms. It was removed, because its power balance is not exact (164 % in WHAM-mirror). In the tables below it is called "plasma term only".

With `symmetric_op` 1 or 2, `nzfun = 1` (the default) adds the gradients of B along the field lines, with opposite signs in the two halves of the average (see [Gradient terms](#gradient-terms-along-b)). `nzfun = 0` leaves them out. There is no broadening in either case.

## The rule

Time dependence exp(-iωt), field components in the local frame (α, β, b). All forms of the plasma current can be written as one bilinear form, with **k**₁ for the test function and **k**₂ for the field:

```math
P=\frac12\,\mathrm{Re}\int dV\sum_{k_1,k_2}E^*_{k_1}\cdot W(\mathbf r;\mathbf k_1,\mathbf k_2)\cdot E_{k_2}\,e^{i(\mathbf k_2-\mathbf k_1)\cdot\mathbf r}
```

P is the power absorbed by the species. W has a resistive part (from Im Z, the resonant particles) and a reactive part (from Re Z). The reactive part absorbs nothing, for any field, if

```math
W_{react}(\mathbf r;\mathbf k_1,\mathbf k_2)=-\big[W_{react}(\mathbf r;\mathbf k_2,\mathbf k_1)\big]^H
```

The resistive part has to be equal to its conjugate transpose, and should not be negative for a Maxwellian. This is a separate condition, see [Damping](#damping-is-not-always-positive).

In a homogeneous plasma only **k**₁ = **k**₂ contributes, and W = σ(**k**), Eq. 15-16 of Jaeger 2001. These equations are correct in the code. They do not say where to evaluate σ in an inhomogeneous plasma.

## The error

AORSA uses W = σ(**r**, **k**₂). With σ_react = iη, where η is Hermitian, the condition above needs η(**k**₁) = η(**k**₂), which is wrong. The false power is, to first order in the gradients,

```math
\Delta P=-\frac14\int dV\;E^H\cdot\Big[\frac1R\,\frac{\partial}{\partial\mathbf r}\cdot\Big(R\,\frac{\partial\eta}{\partial\mathbf k}\Big)\Big]\cdot E\qquad(\partial/\partial\mathbf r\text{ at constant }k_x,\,k_y,\,n)
```

- It contains k_par and k_perp. TORIC, which expands in k_perp, has the k_par part only.
- It is large where Re Z changes quickly: at the cyclotron resonances.
- **The output does not show it.** The matrix and E\*·J contain the same error, so they agree with the emitted power. With `use_new_wdot = .true.`, `wdot` contains it as well. Only the resonant `wdot` and the quasilinear power do not.

For the field of 529-JET-ql (4 MW, without broadening), the power of the reactive part alone is:

| | σ at the observation point | σ at the source point | Average |
|---|---:|---:|---:|
| D | -42.5 kW | +42.5 kW | 6e-13 kW |
| He3 | -82.1 kW | +82.1 kW | 4e-12 kW |

## Plasma term

### Level A: average of both points

```math
W_A=\tfrac12\big[\sigma(\mathbf r,\mathbf k_2)+\sigma(\mathbf r,\mathbf k_1)\big]
```

Both terms are the same tensor (not transposed), so the damping keeps its form. This is TORIC's ½[M(W) + M(W\*)ᴴ]. On the grid, with N modes:

```math
S(p,q)=\tfrac12\Big[s(\mathbf r_p;\mathbf r_p-\mathbf r_q)+\frac{R_q}{R_p}\,s(\mathbf r_q;\mathbf r_p-\mathbf r_q)\Big],\qquad s(\mathbf r;\mathbf d)=\frac1N\sum_k\sigma(\mathbf r,\mathbf k)\,e^{i\mathbf k\cdot\mathbf d}
```

The current at **r**_p is the sum of S(p,q)·E(q) over q. σ must be in the local frame here: the first index belongs to the frame at p and the second to the frame at q. The factor R_q/R_p is the ratio of the volumes. Averaging the matrix in the lab frame, or without this factor, is wrong.

### Level B: product of Bessel functions

Level A has k_perp of one mode in both Bessel functions. The particle has J_l(k₁) where it gives energy to the wave and J_l(k₂) where it takes it (Jaeger 2006, Eq. 10-12), and **r** is its guiding centre. With u = v_perp/α, α² = 2T/m and the angle φ of **k**_perp:

```math
\mathbf g_l(\mathbf k,u)=\begin{pmatrix}u\,(J^+\cos\varphi-iJ^-\sin\varphi)\\u\,(J^+\sin\varphi+iJ^-\cos\varphi)\\J_l\end{pmatrix}e^{il\varphi},\qquad J^\pm=\tfrac12(J_{l-1}\pm J_{l+1}),\quad J_l=J_l(k_\perp u\,\alpha/\Omega)
```

Let A = g_α E_α + g_β E_β and B = g_b E_b for each mode. Then

```math
E^*_{k_1}\cdot W_B\cdot E_{k_2}=-\frac{2i\varepsilon_0\omega_p^2}{\alpha}\sum_l\int_0^\infty\!du^2\,e^{-u^2}\;\begin{pmatrix}A_1\\B_1\end{pmatrix}^{\!H}\tfrac12\big[\mathcal Z_l(k_{\parallel1})+\mathcal Z_l(k_{\parallel2})\big]\begin{pmatrix}A_2\\B_2\end{pmatrix}
```

```math
\mathcal Z_l(k_\parallel)=\frac1{k_\parallel}\begin{pmatrix}Z&1+\zeta Z\\1+\zeta Z&\zeta(1+\zeta Z)\end{pmatrix},\qquad\zeta=\frac{\omega-l\Omega}{k_\parallel\alpha},\qquad\mathrm{Im}\,Z=\mathrm{sgn}(k_\parallel)\sqrt\pi\,e^{-\zeta^2}
```

- For **k**₁ = **k**₂ the integral over u gives exp(-λ) I_l(λ) and this is Eq. 15-16 of Jaeger 2001.
- The resistive part is the kernel of `wdot` and of the quasilinear operator (Jaeger 2006, Berry 2016). So **E\*·J = `wdot` for each species**, not only in total.
- Near 1 + ζZ for large ζ use the asymptotic series. Otherwise cancellation spoils modes with k_par = 0.

### Level C: mean k_par

For a linear change of Ω along B, a particle that moves from s′ to s in the time t collects the phase lΩt with Ω at the midpoint (s+s′)/2. In the bilinear form this is the homogeneous response with the mean of both k_par:

```math
W_C:\quad\tfrac12\big[\mathcal Z_l(k_{\parallel1})+\mathcal Z_l(k_{\parallel2})\big]\;\to\;\mathcal Z_l\big(\tfrac12(k_{\parallel1}+k_{\parallel2})\big)
```

This is exact for a linear gradient. Levels A and B agree with it up to (Δk_par)²/8 ∂²Z/∂k_par², the old operator only to zeroth order. The mean does not separate into a function of **k**₁ times one of **k**₂, which makes level C expensive.

## Gradient terms along B

The same exact response can be written with σ at one end of the path. This is where the broadening of ions (Brambilla 1994, Smithe) and dk_par/dl in the electron table (Berry 2016) come from:

```math
\frac{Z}{k_\parallel\alpha}\;\to\;i\int_0^\infty\!dt\;\exp\Big[i(\omega-l\Omega)t-\frac{\alpha^2}4\Big(k_\parallel t\mp\frac{l\,\Omega'}2\,t^2\Big)^{\!2}\Big],\qquad\Omega'=\mathbf b\cdot\nabla\Omega
```

**The upper sign (-) belongs to the observation point, the lower (+) to the source point.** So in the average there are two correct choices:

1. No gradient terms (`nzfun = 0`). The average already contains the first-order effect.
2. Gradient terms with opposite signs in the two halves (`nzfun = 1`). Then both halves are exact. The split into damping and reactive power is no longer that of Im Z and Re Z.

With the same sign in both halves the first-order error comes back. Test in 1D against the exact kernel, for random wave packets, with γ = lΩ′/(2αk_par²) and a spectrum of half width Δk. Mean error of the complex power in %:

| γ | Δk/k_par | One point | Average | Average, same signs | Average, opposite signs |
|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.3 | 1.67 | 0.16 | 2.03 | 0.00 |
| 0.1 | 0.3 | 2.58 | 0.12 | 2.62 | 0.00 |
| 0.3 | 0.3 | 0.55 | 0.04 | 0.44 | 0.00 |

The formula for ΔP agrees with these data within about 4 % of ΔP.

**Limit of choice 1:** where k_par goes to zero, γ becomes large and the average is no longer a good approximation. The resonance of such modes is thinner than the grid spacing. In 529-JET-ql, E\*·J of He3 at single points then depends on the fifth digit of B. Choice 2 avoids this.

### Mirror force

The change of v_par along the orbit, dv_par/dt = -(v_perp²/2) ∇_∥B/B, gives a term of the same order. With W = **b**·∇B/B, harmonic l and its gradient L′ = lΩ′, the phase at the observation point is

```math
(\omega-l\Omega)\,t-k_\parallel v_\parallel t+\frac{L'}2v_\parallel t^2+\frac{v_\perp^2}4W\Big(-k_\parallel t^2+\frac{L'}3t^3\Big)
```

and at the source point W and L′ change sign. The integral over v_perp with the weight v_perp^(2|l|) of small gyroradii gives the factor

```math
\Big[1-\frac{i\alpha^2}4W\Big(-k_\parallel t^2+\frac{L'}3t^3\Big)\Big]^{-(|l|+1)}
```

It hardly changes the resonance itself. It weakens the **echo**: particles that crossed the resonance are in phase again at t = 2k_par/L′, and then give a current with the wave number -k_par. For k_par/κ > 5 to 7, with κ² = |L′|/(2α), they have flown farther than B is linear, and the echo is left out.

Test in 1D along the axis of a mirror, against full orbits with the mirror force (thermal ions, l = 1, W = 0.16 κ at the resonance, 128 points at a distance of 0.5/κ). Error of the power of random wave packets near the resonance in %, and smallest over largest eigenvalue of the damping (-0.012 for the orbits on this grid):

| | Absorbed, k_par < 1.3 κ | Absorbed, < 3.2 κ | Reactive, < 3.2 κ | Eigenvalue |
|---|---:|---:|---:|---:|
| Average, no gradients (`nzfun = 0`) | 25.9 | 23.0 | 24.7 | -0.017 |
| Average, broadening of Brambilla in both halves | 10.8 | 23.3 | 29.8 | -0.003 |
| Average, opposite signs | 2.2 | 10.9 | 17.3 | -0.014 |
| The same with the mirror force (`nzfun = 1`) | 1.7 | 6.6 | 10.2 | -0.004 |

`test/physics/orbit1d.py` repeats this test with another profile of B and finds the same order: 32.9, 35.7, 18.2 and 8.9 % for < 3.2 κ (`summary_mirror_symmetric_operator.md`, section 3.6). The program of the table above was never in git.

The second derivative of B did not help. Level C with σ at the midpoint of both points is about as good as opposite signs without the mirror force, but needs σ at four times as many points.

**Implementation.** `gradient_z.f90` tabulates the integral over t for each point, species and harmonic as a function of k_par, including the collisions. The error is about 3e-4 (`test/gradient_z_check.f90`). One table serves both halves, because the source point has the values at -k_par (with the opposite sign for odd powers of v_par). Electrons: with `z2_electron = 1` the table with dk_par/dl, which also changes sign. The same term of the ions is not included, and species with a CQL3D distribution have no gradient terms.

For the tables above, the broadening in the code used |Ω′| and |l|, so its direction was right in only half of the plane. This is corrected since January 2027 (`audit.md`, error 4).

## Curl term

The coefficients of E - ∇×∇×E/k₀² in `wave_point` are right, but the product rule does not hold for collocation with smoothed derivatives of the rotation matrix, so the discrete curl term absorbs or generates power. Conservative form, with **K** the spectral curl of the lab components on the whole grid and V = R the volume:

```math
\mathbf E-\frac1{k_0^2}\,V^{-1}K^HVK\,\mathbf E
```

Its power is Im(E^H V E - |V^½ K E|²/k₀²) = 0. In the lab frame (x, y, φ), with E the lab components, G_x and G_y the matrices of ∂/∂x and ∂/∂y between grid points, and p = (i, j), q = (i′, j′), the elements of C = V⁻¹KᴴVK are:

```math
\begin{aligned}
C_{xx}&=\delta_{ii'}(G_y^HG_y)_{jj'}+k_\varphi^2\,\delta_{pq}&
C_{xy}&=-(G_y)^*_{j'j}\,(G_x)_{ii'}\\
C_{yy}&=\delta_{jj'}\frac1{R_i}(G_x^HRG_x)_{ii'}+k_\varphi^2\,\delta_{pq}&
C_{yx}&=-\frac{R_{i'}}{R_i}(G_y)_{jj'}\,(G_x)^*_{i'i}\\
C_{\varphi\varphi}&=\delta_{ii'}(G_y^HG_y)_{jj'}+\delta_{jj'}R_{i'}(G_x^HR^{-1}G_x)_{ii'}&&\\
C_{x\varphi}&=i\,k_\varphi(i)\,\frac{R_{i'}}{R_i}\,\delta_{jj'}(G_x)_{ii'}&
C_{\varphi x}&=-i\,k_\varphi(i')\,\delta_{jj'}(G_x)^*_{i'i}\\
C_{y\varphi}&=i\,k_\varphi\,\delta_{ii'}(G_y)_{jj'}&
C_{\varphi y}&=-i\,k_\varphi\,\delta_{ii'}(G_y)^*_{j'j}
\end{aligned}
```

There is no factor R_i′/R_i in C_φx. All elements are products of 1D matrices, so this is cheaper than the old form and needs no derivatives of the rotation matrix.

## Artificial terms

`delta0` and `damping` were part of σ. `damping` multiplies all of σ_zz of the electrons, including its reactive part, by up to 1 + `damping` = 501 at high k_perp. An average of two rates can generate power: the matrix (0, a/2; a/2, a) has a negative eigenvalue. Instead, with a coefficient c(**r**) ≥ 0 and a function h(**k**) ≥ 0:

```math
T(p,q)=\sqrt{\frac{R_q}{R_p}}\,\sqrt{c_p\,c_q}\;\frac1N\sum_kh(\mathbf k)\,e^{i\mathbf k\cdot(\mathbf r_p-\mathbf r_q)}\qquad\Rightarrow\qquad P=\frac N2\sum_kh(\mathbf k)\,\Big|\big(\sqrt{cV}E\big)_k\Big|^2\ge0
```

| Term | h | c | Acts on |
|---|---|---|---|
| `delta0` | `delta0` k²/k₀², with k_φ² | ε₀ω times the number of species | α, β, b; absorbs |
| `damping` | `damping` κ/(1+κ), κ = (k/k_cutoff)¹⁶ | i ε₀ω_pe²/ω | b; reactive, absorbs nothing |

These are not the same terms as before: `delta0` now has k² instead of k_perp², and `damping` is the inertia of cold electrons instead of a multiple of σ_zz. Both are choices, not derived from anything.

**Use `delta0 = 0`** (the default) with the symmetric operator. It does not reduce noise, and only takes power from the species (point 5 of [Open points](#open-points)). The JET-minority tables in this file are from runs with `delta0 = 4e-5`, which takes 2 % of the power.

## Axis of a mirror

For `nphi = 0` the field perpendicular to B has to vanish at R = 0. The operator at one point gives this by itself. With the symmetric operator the field came out largest at the first radial point instead. So for `nphi = 0` the two perpendicular equations at the first radial point (R = Δx/2) are replaced by E_α = 0 and E_β = 0; the equation along **b** stays (`axis_condition`). This is done only if the grid begins at the axis. The balance of emitted and absorbed power stays exact, because a field of zero absorbs nothing there.

WHAM-mirror with `nphi = 0`, `symmetric_op = 1`, `nzfun = 1`:

| Modes | Condition | Largest \|E₊\| (V/m, not scaled) | At radial point | Electrons, % of the emitted power | Emitted = absorbed, % |
|---|---|---:|---:|---:|---:|
| 16x32 | no | 4.8e4 | 1 | 67.3 | 100.00000 |
| | yes | 2.1e4 | 7 | 8.3 | 100.00000 |
| 32x64 | no | 5.6e4 | 1 | 9.8 | 100.00000 |
| | yes | 3.2e4 | 2 | 11.4 | 100.00000 |

The false field at the axis is clear in both grids. The share of the electrons is not a measure of the error, because this case is a [cavity](#wham-mirror-is-a-cavity), and `nphi = 0` was not run at other frequencies.

Other toroidal modes have conditions, too, which are not in the code: at R = 0, E_b vanishes for every `nphi` except 0, and the two circular components for every `nphi` except +1 or -1. With `nphi = 1` the largest \|E₊\| in WHAM-mirror is also at the first point, which is allowed for one of the two components only.

## Power balance and consistency

For any solution, up to rounding:

```math
-\frac12\mathrm{Re}\int dV\,E^*\cdot J_{ant}=\sum_s\frac12\mathrm{Re}\int dV\,E^*\cdot J_s+P_{\delta_0}
```

- **Current:** J_s must come from the same operator. The second half is, for each mode, a sum over the source points, then a transform back: J(**r**_p) = 1/(2R_p) Σ_k exp(i**k**·**r**_p) 1/N Σ_q R_q σ(**r**_q,**k**)·E_q exp(-i**k**·**r**_q).
- **`wdot` and the quasilinear coefficients** without gradient terms (`nzfun = 0`) need no change. Re[...] of their one-sided form is the average of both k_par. They use the Z function without broadening. With `nzfun = 1` they have the gradient terms as well, see [below](#wdot-and-the-quasilinear-coefficients-with-gradients).
- **`use_new_wdot`** contains the one-point reactive terms and is not allowed together with `symmetric_op`.
- **Non-Maxwellian f:** level A holds without change, with the principal value as reactive and the residue as resistive part. f must be the one of the point where σ is evaluated. Not tested.

## wdot and the quasilinear coefficients with gradients

In the code since January 2027, for Maxwellian ions with `symmetric_op` 1 or 2 and `nzfun = 1`.

**Both halves join.** The conductivity of the current point needs the time integral over the past of the particle, that of the source point the one over its future, because φ_src(t) = -φ_obs(-t). In `wdot` and in the quasilinear operator only the Hermitian part of W = ½[σ_obs(**k**₂) + σ_src(**k**₁)] is left. For one mode it is

```math
\frac12\left[G_{obs}+\overline{G_{src}}\right]=\frac12\int_{-\infty}^{\infty}e^{i\varphi(t)}\,dt ,\qquad
\varphi(t)=(\omega-l\Omega-k_\parallel v_\parallel)\,t+\dots
```

Without gradients this is π δ(ω - lΩ - k_par v_par), which the code had. So the sums over the modes stay as they are and only the resonance function changes.

**The phase.** With τ = α κ t, b = k_par/κ, x = v_par/α, p = v_perp/α, κ² = |lΩ b·∇B/B|/(2α), s = sign(lΩ b·∇B), c = (b·∇B/B)/(4κ), d = (ω - lΩ)/(ακ):

```math
\varphi=d\,\tau+s\,x\,\tau^2+\tfrac23 s\,c\,p^2\tau^3-b\,\sigma(\tau),\qquad \sigma=x\,\tau+c\,p^2\tau^2
```

-σ/κ is the way of the particle along the field line, with the mirror force. Times beyond |τ| = 5 to 7 are left out as in `gradient_z.f90`, so that matrix, `wdot` and B, C, E, F describe the same particles.

**`wdot`** uses the tables of `gradient_z.f90`: ½[z_obs - conj(z_src)] instead of i Im z.

**B, C, E, F** need the resonance for every velocity. The sum over the modes of E_k exp(-i b σ) is the field that the particle sees at σ. It does not depend on the velocity, so it is calculated once on a mesh in σ (modes collected on a mesh in b with cubic B-splines, then an FFT). Then, for each u_par and u_perp, the integral over τ is a sum with interpolation in σ. Its times and weights come from tables that are calculated once for the run: the step follows the largest rate of the phase, and there is one table for each pair of rates at τ = 0 and τ = 7, in steps of 15 %. A table of the integral itself would depend on three parameters (d - b x, s x - b c p², s c p²) and would be read for each mode and each velocity, which costs more than the sum over the times.

- Modes with |b| > 7 are too fast for the gradient to matter (error below 1.3 %). They keep the sharp resonance, and so do all modes of l = 0.
- The resonance function oscillates in u_par. All values are averages over the linear elements of the u_par mesh. So the sum over the mesh with a Maxwellian gives the same as the tables.
- The coefficients C and E have a factor 1/u_par and F has 1/u_par². These are applied with the midplane u_par after the sum. Particles with |u_par| below half a cell go half to each direction.
- B and F are not positive everywhere, as [above](#damping-is-not-always-positive). They are not set to zero.

**Checks**

| Check | Result |
|---|---|
| `test/physics/ql_gradient.py`: sum over the velocity mesh against the two one-sided integrals | 0.2 %. The sharp resonance is wrong by 27 to 260 % for \|b\| ≤ 5 and by 3.5 % at 8 |
| E\*·J and `wdot` of the ions in 529-JET-ql, 32x32, 48x48, 64x64 | Within 0.9, 2.2 and 0.5 points, see [the table](#measurements) |
| Quasilinear power over `wdot`, 529-JET-ql 32x32, D and He3 | 0.97 and 0.96 with the u_par mesh of the case (65 points). 0.95 on the finer grids |
| The same in WHAM-mirror, 16x32 and 32x64 modes, summed over the flux bins (without the region outside) | 1.04 and 1.00 |
| b·∇B → 0 against the code without gradients | Sums of B, C, E, F within a few percent in 529-JET-ql, up to 12 % (B) in WHAM-mirror |
| Half the steps in time and in σ | Quasilinear power changes by 2e-3 or less |
| 1 or more threads | 6e-13 |
| `symmetric_op = 0` | All output files identical (529-JET-ql, 529-JET-cql3d, WHAM-mirror, DIIID-whistler) |

**In a mirror E\*·J and `wdot` of level A still differ.** WHAM-mirror with 16x32 modes, in % of the emitted power, E\*·J / `wdot`:

| `lmax` | `nzfun` | e | D |
|---:|---:|---:|---:|
| 3 | 0 | 10.5 / 183.3 | 72.3 / 68.1 |
| 3 | 1 | 4.1 / 85.5 | 87.7 / 81.0 |
| 4 | 0 | 11.2 / 24.0 | 82.5 / 304.5 |
| 4 | 1 | 4.7 / 27.8 | 89.9 / 847.7 |
| 6 | 0 | 11.6 / 24.8 | 82.0 / 300.5 |
| 6 | 1 | 6.0 / 28.9 | 88.2 / 867.4 |

With three harmonics the ions agree within 7 points. With the fourth, which is resonant at the midplane, they do not, and they do not without gradients either. So this is not caused by the gradient terms but by level A: E\*·J has J_l(k₁)² or J_l(k₂)² where `wdot` has J_l(k₁)J_l(k₂), and the difference grows with l and with the range of k_perp. Most of the excess is at rho > 1, next to the antenna. Level B [brings them together](#level-b-against-level-a). The electrons, which have no gradient terms in `wdot`, differ in every row.

**The same happens at the second harmonic in a tokamak.** In `examples/JET-minority` (5 % H in D, `nphi = -27`) D absorbs at its second harmonic. E\*·J gives it 5 to 6 % on all grids from 48x48 to 96x96 modes, `wdot` 11 to 14 %, with and without gradient terms and with the old operator. H (fundamental) and the electrons agree within 1 point. At `nphi = -14` short waves that the grid does not resolve appear at the high-field side of the resonance, and D gets -21 % in E\*·J and 97 % in `wdot` (64x64).

So with level A in a mirror, and for the second harmonic in a tokamak, **the power from the quasilinear coefficients is not the power that the wave loses**. Use level B for B, C, E and F there, and compare the two columns of the power balance.

## Level B against level A

January 2027, in the code as `symmetric_op = 2`, with the gradient terms. E\*·J / `wdot` in % of the emitted power.

`examples/JET-minority` (5 % H in D, `nphi = -27`, D at its second harmonic), and the same with `nphi = -14`:

| Modes | D, level A | D, level B | H, level A | H, level B | e, level B | Iterations |
|---|---:|---:|---:|---:|---:|---:|
| 32x32 | 5.3 / 13.2 | 10.8 / 10.7 | 84.9 / 84.5 | 79.6 / 79.5 | 7.4 / 6.9 | 11 |
| 48x48 | 5.2 / 12.0 | 9.6 / 9.6 | 86.2 / 85.9 | 81.8 / 81.7 | 6.4 / 6.0 | 16 |
| 64x64 | 5.4 / 11.2 | 8.5 / 8.5 | 86.1 / 85.5 | 83.0 / 82.9 | 6.4 / 6.0 | 19 |
| 80x80 | 5.7 / 11.7 | 8.3 / 8.2 | 85.7 / 85.1 | 83.2 / 83.1 | 6.5 / 6.2 | 22 |
| 96x96 | 5.6 / 14.1 | 8.9 / 8.8 | 85.5 | 82.5 / 82.4 | 6.4 / 6.0 | 27 |
| 48x48, `nphi = -14` | -0.5 / 48.1 | 16.1 / 16.0 | 92.4 / 90.5 | 77.7 / 77.6 | 2.8 / 2.3 | 21 |
| 64x64, `nphi = -14` | -20.8 / 97.1 | 20.3 / 20.1 | 109.2 / 106.0 | 72.9 / 72.8 | 3.0 / 2.4 | 35 |
| 80x80, `nphi = -14` | | 14.8 / 14.7 | | 78.7 / 78.6 | 3.0 / 2.4 | 39 |

WHAM-mirror, D is the sum of the six deuterium species:

| Modes, `nphi` | `lmax` | `nzfun` | D, level A | D, level B | e, level A | e, level B | Artificial, level B | Iterations |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 16x32, 1 | 3 | 1 | 87.7 / 81.0 | 66.8 / 66.5 | 4.1 / 85.5 | 20.5 / 27.2 | 12.7 | 22 |
| | 4 | 1 | 89.9 / 847.7 | 89.5 / 88.6 | 4.7 / 27.8 | 7.0 / 7.7 | 3.6 | 36 |
| | 6 | 1 | 88.2 / 867.4 | 89.8 / 89.0 | 6.0 / 28.9 | 6.6 / 7.4 | 3.5 | 36 |
| | 6 | 0 | 82.0 / 300.5 | 75.6 / 74.7 | 11.6 / 24.8 | 17.3 / 19.4 | 7.1 | 43 |
| 32x64, 1 | 6 | 1 | 86.4 / 594.1 | 91.1 / 90.6 | 5.0 / 16.3 | 3.9 / 4.2 | 4.9 | 38 |
| 16x32, -1 | 6 | 1 | -299 / 13203 | 88.9 / 88.7 | 248 / 459 | 6.0 / 6.2 | 5.1 | 29 |

- **Level B closes the gap,** in the tokamak and in the mirror, with and without gradient terms. So the reason of the gap was the Bessel functions. What is left is at most 1 % of the power of D: `wdot` uses interpolated Bessel functions and a velocity mesh.
- **The true power of D is between the two columns of level A** in JET-minority. Level A gives it 5 to 6 %, level B 8 to 9 % from 64x64 on. The fields of A and B differ by 7 to 12 % there.
- **Level A fails at `nphi = -14`** in JET (negative power of D) **and at `nphi = -1` in WHAM-mirror** (D -299 %, electrons 248 %), level B does not. So the short waves next to the hydrogen resonance, which were blamed on the grid, came mostly from the operator. With level B the power of D at `nphi = -14` still changes from grid to grid (16, 20 and 15 %).
- Without gradient terms the test program had -39 % for D at `nphi = -1` also with level B ([below](#measurements)). So both are needed there, level B and the gradients.
- In 529-JET-ql (`nphi = -14`) both levels agree within 1 point: D 25.7 and 25.7 % at 32x32, 33.8 and 34.7 % at 48x48.
- The power from B, C, E and F over `wdot` is the same as with level A: 0.95 (D) and 0.96 (H) in JET-minority, 0.94 in WHAM-mirror (0.96 with `nuper = 65`, `nupar = 129`).
- WHAM-mirror still is a [cavity](#wham-mirror-is-a-cavity). Its power split says nothing about a converged solution.

**Cost.** One species of WHAM-mirror needs 8 s on one thread: 50 % for the integral over τ, 27 % for the field along the orbit, 9 % for the tables. WHAM-mirror with its six deuterium species takes 6.3 s on 8 threads, 5.8 of them here; 529-JET-ql 1.2 s with 0.6 s here. Without gradient terms this part takes 0.1 to 0.2 s.

## Damping is not always positive

The average ½[D(k₁) + D(k₂)] of the damping, which is in levels A and B, in `wdot` and in the quasilinear operator, can be negative for a field with a wide spectrum of k_par. This does not violate the power balance, but such a field is amplified. The smallest eigenvalue of the damping matrix (level B) in WHAM-mirror is -0.2 (e) and -0.3 to -0.35 (D) of the largest.

A geometric mean √(D(k₁)D(k₂)) is never negative, but it is not more accurate. Resonant damping of the saved fields in kW:

| | Average (= `wdot`) | Geometric | Geometric, k_par of equal sign only | Level C |
|---|---:|---:|---:|---:|
| 529-JET-ql, D | 1045 | 1029 | 1029 | 1042 |
| 529-JET-ql, He3 | 3338 | 3406 | 3427 | 3392 |
| WHAM-mirror, e | 179 | 213 | 203 | 234 |
| WHAM-mirror, D | 101 | 181 | 391 | 104 |

So the geometric mean is not recommended. In a tokamak the average is good enough. In a mirror the spectrum of k_par is wide. There the gradient terms help: in the 1D test [above](#mirror-force) the smallest eigenvalue goes from -0.017 to -0.004 of the largest.

## Measurements

All numbers are in % of the emitted power. In a consistent and resolved solution, E\*·J plus the artificial terms is 100, and E\*·J agrees with the resonant damping of the same field. With `symmetric_op = 0` and in the rows "plasma term only", E\*·J contains the artificial terms.

**529-JET-ql, `nphi = -14`:**

| Modes | `symmetric_op` | E\*·J: e | D | He3 | Sum | Artificial | Resonant damping, sum |
|---|---|---:|---:|---:|---:|---:|---:|
| 32x32 | 0 | 3.6 | 17.9 | 76.4 | 98.3 | | 102.1 |
| | plasma term only | 3.7 | 21.0 | 71.9 | 97.0 | | 94.8 |
| | 1 | 3.3 | 22.8 | 72.0 | 98.1 | 1.9 | 97.3 |
| | Level B | 3.1 | 22.7 | 72.4 | 98.1 | 1.9 | 98.1 |
| 48x48 | 0 | 4.7 | 26.5 | 56.1 | 88.8 | | 84.4 |
| | plasma term only | 5.1 | 33.3 | 49.8 | 89.5 | | 80.0 |
| | 1 | 4.3 | 48.8 | 38.5 | 91.6 | 8.4 | 85.6 |
| 64x64 | 0 | 5.4 | 14.9 | 76.3 | 97.8 | | 97.5 |
| | plasma term only | 6.5 | 24.4 | 64.4 | 97.0 | | 86.4 |
| | 1 | 5.7 | 32.8 | 52.9 | 91.5 | 8.5 | 84.4 |
| | Level B | 6.0 | 36.6 | 48.4 | 91.0 | 9.1 | 91.0 |
| 96x96 | 0 | 9.3 | 14.5 | 68.0 | 94.5 | | 85.0 |
| | plasma term only | 11.1 | 22.5 | 59.1 | 96.0 | | 92.2 |
| | 1 | 6.7 | 22.7 | 54.8 | 84.3 | 15.7 | 97.2 |

- The old operator gives D the least power on every grid. With `nphi = +14` it is the same: 16.5 → 19.9 % at 32x32, 14.9 → 39.2 % at 64x64.
- **No operator is converged.** The power of D changes by a factor of 2 from one grid to the next. So the table shows how sensitive the result is, not how large the error is in a resolved run.
- The artificial terms are not the reason. Without them (`delta0 = damping = 0`), D has 14.4, 24.5 and 37.6 % at 64x64 modes with the old operator, the plasma term only, and the symmetric operator.
- Level A and level B agree within 3 % (`nphi = -14`) and 7 % (+14) in the fields at 32x32, but differ by 49 % and 44 % at 64x64, where more short waves appear. There the Bessel functions of level B matter.

**WHAM-mirror, sums only:**

| Modes, `nphi` | `symmetric_op` = 0: E\*·J / damping | 1: E\*·J / damping | Level B: e | D | Artificial |
|---|---:|---:|---:|---:|---:|
| 16x32, 1 | 169 / 491 | 94 / 329 | 17.5 | 75.6 | 7.0 |
| 16x32, -1 | 80 / 188 | 82 / 646 | 103.7 | -39.0 | 35.3 |
| 32x64, 1 | 175 / 2687 | 35 / 123 | 17.6 | 64.9 | 17.5 |
| 32x64, -1 | 184 / 2108 | 28 / 186 | 154.9 | -172.7 | 117.8 |

- The old result is not usable: E\*·J is up to 1.8 times the emitted power, and the resonant damping up to 27 times.
- The symmetric operator balances the power, but E\*·J and damping still disagree.
- Level B makes them equal and then shows the next problem: for `nphi = -1` the average damping amplifies the field.

**With the gradient terms**, `symmetric_op = 1`, antenna current averaged over the cells (so the values without gradients differ from those above). E\*·J / `wdot` in % of the emitted power, where `wdot` has the gradient terms too (January 2027; all rows from the same build):

| Case, modes | `nzfun` | e | D | He3 | Sum | Artificial |
|---|---|---:|---:|---:|---:|---:|
| 529-JET-ql, 32x32 | 0 | 2.9 / 2.8 | 27.8 / 27.9 | 67.0 / 68.8 | 97.8 / 99.5 | 2.2 |
| | 1 | 3.0 / 2.8 | 25.7 / 25.6 | 69.1 / 68.2 | 97.7 / 96.6 | 2.3 |
| 529-JET-ql, 48x48 | 0 | 3.9 / 3.5 | 48.5 / 48.5 | 40.3 / 36.1 | 92.7 / 88.1 | 7.3 |
| | 1 | 3.9 / 3.5 | 33.8 / 33.7 | 55.3 / 53.1 | 93.0 / 90.3 | 7.0 |
| 529-JET-ql, 64x64 | 0 | 5.3 / 5.1 | 31.2 / 31.1 | 55.1 / 52.6 | 91.6 / 88.8 | 8.4 |
| | 1 | 4.6 / 4.6 | 15.6 / 15.6 | 74.6 / 74.1 | 94.8 / 94.3 | 5.2 |
| WHAM-mirror, 16x32 | 0 | 11.6 / 24.8 | 82.0 / 300.5 | | 93.6 / 325.3 | 6.4 |
| | 1 | 6.0 / 28.9 | 88.2 / 867.4 | | 94.2 / 896.3 | 5.8 |
| WHAM-mirror, 32x64 | 0 | 41.5 / 44.4 | -7.0 / 82.9 | | 34.5 / 127.3 | 65.5 |
| | 1 | 4.7 / 14.1 | 86.4 / 594.1 | | 91.1 / 608.2 | 8.9 |

- In WHAM-mirror E\*·J of all species is now positive on both grids, and nearly all power goes to the plasma.
- 529-JET-ql is still not converged. The power of D changes by a factor of 2 with either choice.
- In 529-JET-ql `wdot` now fits to E\*·J with `nzfun = 1` as well as without gradients. Before it had the gradient terms, D was 24.8, 57.8 and 29.2 % in `wdot` on the three grids.
- In WHAM-mirror it does not fit, with or without gradients. It is the fourth harmonic, see [above](#wdot-and-the-quasilinear-coefficients-with-gradients).

### WHAM-mirror is a cavity

Frequency scan of WHAM-mirror with 32x64 modes, `nphi = 1`, `symmetric_op = 1`, `nzfun = 1`, and the same antenna current:

| MHz | \|E\|² for \|z\| < 0.45 m, relative to 24 MHz | Emitted power (W) | Artificial, % of it |
|---:|---:|---:|---:|
| 24.0 | 1 | 0.050 | 5 |
| 26.0 (the test case) | 20 | 0.059 | 9 |
| 26.40 | 740 | 0.168 | 32 |
| 26.45 | 1000 | 0.097 | 52 |
| 27.0 | 6 | 0.047 | 5 |

- The field in the central cell is a standing wave with a resonance at 26.42 MHz and Q of about 280. The local Q from the hot dispersion relation is 600 or more at the midplane. The artificial terms take half of the power at the peak, so Q is partly numerical.
- At 26 MHz the case is on the side of this peak. With 2 to 3.5 % more density \|E\|² in the central cell is 13 times larger.
- Away from the peak 60 to 70 % of the power is absorbed next to the antenna, at the second harmonic.
- With 16x32 modes the peaks are at other frequencies.

So the WHAM-mirror values in this document show large errors (power balance, negative absorption), but not small ones, and not convergence. Differences between grids or operators can come from a shift of the resonance. **Vary the frequency by a few percent before comparing solutions in a mirror.**

## Implementation

| Where | What |
|---|---|
| `level_b.f90` | Level B at one guiding centre: the sum over **k**₂ for each harmonic and velocity, then the result for all **k**₁. Gauss-Laguerre quadrature in u², 5 to 40 nodes, error below 1e-9 |
| `level_b_solve`, `difference`, `level_difference` in `wave_solver.f90` | The solution for level B, see below |
| `gradient_z.f90`, `gradient_tables` in `wave_solver.f90` | Gradient terms of the ions |
| `ql_gradient.f90`, `both_halves` in `ql_kernel.f90`, `add_point_gradient` in `ql_operator.f90` | The same terms in `wdot` and in B, C, E, F |
| `symmetric_fill` in `wave_solver.f90` | Level A. Nine FFTs of σ for each point give a row (at **d**) and a column (at -**d**). Points come in batches of 64. Each thread adds to its own equations, so the matrix does not depend on the number of threads |
| `axis_condition`, `on_axis` | E_perp = 0 next to the axis of a mirror for `nphi = 0` |
| `add_conservative` | Curl and artificial terms |
| `wave_currents`, `source_modes` | Current with both halves |
| `wave_artificial` | Power of `delta0` |
| `power_balance` in `aorsa2dMain.F` | Prints emitted power, E\*·J and `wdot` of each species, before the scaling to `prfin` |

The fill takes about twice as long, with the gradient terms 3 to 4 times as long again for each distinct ion species, and then also the currents. The solution does not change. 529-JET-ql with 96x96 modes and 12 threads: fill 1.7 s (`symmetric_op = 0`), 3.6 s (1), solution 27 s.

The solver is the same: with damping the matrix is not Hermitian. `checkx`, `checky` and `checkz` still use the old equations, so they do not vanish with this option.

**Several processes** (since January 2027, `symmetric_fill`). A point gives a row and a column of the matrix, which belong to different processes. Each process computes an equal share of the points, whatever part of the matrix it has. In batches of up to 64 points per process, one `mpi_alltoallv` over all processes sends the piece of the row to the process column with these equations, and the pieces of the column to the process row with these unknowns. One process uses the same code without the exchange. `add_conservative` and `axis_condition` fill only local blocks, and `rowscale` needs a sum along `comm_col`. In `wave_currents` and in the iterations for level B each process does its share of the points, and the sums over modes are added up over the processes. All processes have all vectors of the iteration.

**Level B.** As a full matrix it costs about as much as one LU for every harmonic and every u, 10 to 100 in total. So it is solved by iteration. The matrix is that of level A. With D = A_B - A_A, GMRES solves (1 + A_A⁻¹D)x = A_A⁻¹b until the residual is below 1e-8, in 7 to 45 iterations. D**x** needs no matrix: for each guiding centre, sums over the modes give the current of the Maxwellian ions with level B minus that with level A. The time of one iteration is proportional to points × modes × harmonics × ion species. Ion species that differ only in density are done together. Examples on 16 cores: JET-minority at 64x64 modes 21 s for 19 iterations, next to 5 s for everything else. On finer grids it scales with the fourth power of the number of modes in one direction, the solution of level A with the sixth. With k_perp α/Ω up to 18 (WHAM-mirror at 32x64 modes) 38 velocities are needed, and 74 s on 8 cores. The gradient tables of all points are kept during the iterations, 0.1 to 0.5 MB for each point and distinct ion species.

## Checks

| Check | Result |
|---|---|
| Fortran: emitted = absorbed power, `symmetric_op = 1` | 100.00000 % in 529-JET-ql (32 to 96 modes) and WHAM-mirror (16x32 and 32x64) |
| Fortran against an independent Python program, E_α and E_β | 0.06 % (old operator), 0.8 % (symmetric operator, `nzfun = 0`). The latter is due to the 5 digits of B that Python reads |
| The same with `test/physics/solver.py`, which reads the full-precision dump: levels A and B, JET-minority and WHAM-mirror-sym | 3e-5 to 5e-5 (`nzfun = 0`) |
| Level B: C program against the full matrix | 8e-7 or better |
| Level B in the test program, for **k**₁ = **k**₂ against σ | 7 digits |
| Level B in the code, for **k**₁ = **k**₂ against σ, with and without gradient terms, `lmax` 1 and 3 | 1e-14 |
| Level B in the code: emitted = absorbed power | 100.00000 % in all runs of [this table](#level-b-against-level-a) |
| Number of threads, 1 or 3 | Identical fields |
| `symmetric_op` 1 and 2 on 2x2, 1x4 and 4x1 processes against one (JET-minority 32x32, WHAM-mirror 16x32 on 2x2 only), in full precision | Fields and powers 1e-8 or better, B and F 3e-8 (single precision in `ql_gradient.f90`) |
| The same with two toroidal modes, `nphi` = 0 and 1 (WHAM-mirror-sym on 2x2, 1x3, 3x1, 2x3, and 2x1 with 3 threads) | Same digits in `out38`, except one value of `spx` (5e-9) |
| `symmetric_op = 0` against the code before | All output files identical, except for the new input in `namelist_input`; all test cases pass on 1 and 4 processes |

The regression case `WHAM-mirror-sym` covers `symmetric_op = 1` with `nzfun = 1`, for `nphi` = 0 (condition on the axis) and 1. The other two are in point 9 below.

## Open points

In this order:

1. **Level B: done** in January 2027 (`symmetric_op = 2`). It was the reason why E\*·J and `wdot` did not agree at the second and higher harmonics, see [above](#level-b-against-level-a). Missing: species with a CQL3D distribution and electrons, which still have level A.
2. **Several processes: done** in January 2027, see Implementation. Not tried on several nodes yet.
3. **A mirror case that can show convergence.** WHAM-mirror does not, because it is a cavity. Needed is one with stronger damping, or averages over several frequencies. For the tokamak there is `examples/JET-minority` since January 2027: the power of each species changes by less than 1 point between 64x64 and 96x96 modes. 529-JET-ql does not converge, the power of D changes by a factor of 2 from grid to grid.
4. **E_∥ noise at high radial resolution.** In a mirror the largest E_∥ grew by a factor of 14 between 32 and 96 radial modes, and a quarter of its energy is then near the limit of the axial grid. The power split is not affected yet. The cause is not known.
5. **Artificial terms: done** in January 2027: `delta0 = 0` with this operator. It does not reduce noise, and without it the emitted power changes by less than 2 % in 529-JET-ql, JET-minority and WHAM-mirror (with gradient terms; up to 3 % with level A in the mirror). Table in `summary_mirror_symmetric_operator.md`, section 10, item 8. `damping` was not tested again. `xkperp_cutoff` is relative to the largest k_perp, so its step moves with the grid.
6. **Gradient terms that are missing:** dk_par/dl of the ions; species with a CQL3D distribution. For fast ions that turn near the resonance v_par goes to zero and the expansion to second order fails, so they need the exact orbit.
7. **Axis for other toroidal modes:** the conditions for `nphi` not 0, see [above](#axis-of-a-mirror).
8. **Speed of the gradient terms.** Species with the same cyclotron frequency, thermal velocity and collisions share one table since January 2027, which makes the fill and the currents of WHAM-mirror-sym 5 times faster (from 11 s to 2.2 s each, one thread). `gradient_tables` is still called for every point in the matrix fill and again for the currents. Keeping the tables in between is not worth it: a table has 0.2 to 0.5 MB per point and distinct ion species (`lmax` = 6), so 3 to 6 GB for 12000 points, next to 20 GB for the matrix. And their time grows only with the number of points, that of the solution with its cube.
9. **Regression cases: done** in January 2027. `JET-minority-sym` (tokamak, `symmetric_op = 2`, `upshift = -1`, 2x2 processes) and `529-JET-cql3d-sym` (`nzfun = 0`, collisions, CQL3D species). Not covered: a CQL3D species next to ions with level B, which balances to 100.000000 % in 529-JET-cql3d.
10. **Level C for mirrors** (level B is point 1). Level C is less urgent since the gradient terms have the right signs.
11. **Comparison with another code or a measurement.** Power balance and convergence do not show that a result is right.
