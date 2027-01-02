#!/usr/bin/env python3
"""Numerical checks of the equations in doc/symmetric_operator/symmetric_operator_derivation.tex. Needs numpy and scipy, takes some seconds.

usage: derivation_check.py [--figures]      --figures prints the data of the figures (pgfplots coordinates) instead

Every check compares a formula of the document with a calculation that does not use it. It does not call the code:
for that see solver.py (levels A and B), ../gradient_z_check.f90 (tables) and orbit1d.py (full orbits).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import ive, jv, roots_laguerre, wofz, gamma

rng = np.random.default_rng(3)
results = []


def check(name, error, limit):
    results.append(error < limit)
    print('%-4s %-88s %8.1e  (limit %.0e)' % ('ok' if error < limit else 'FAIL', name, error, limit))


def Z(z):
    return 1j*np.sqrt(np.pi)*wofz(z)


# ---- resonance integrals in units of alpha = 1, kap = 1: tau = alpha kap t, b = k/kap, d = (omega - L)/(alpha kap)

def one_sided(b, d, s=1, c=0., l=1, half=1, top=40., n=200001, cut=False):
    """T_0, T_1, T_2: int_0^inf dtau <x^n exp(i phase)>, by the closed formula. half = 1 observation, -1 source"""
    t = np.linspace(0, top, n); w = np.full(n, t[1]); w[0] = w[-1] = t[1]/2
    sh = half*s
    y = b*t - sh*t*t
    psi = half*c*(-b*t*t + 2/3*sh*t**3)
    f = np.exp(1j*d*t - y*y/4)/(1 - 1j*psi)**(abs(l) + 1)*w
    if cut:
        q = np.clip((7 - t)/2, 0, 1); f = f*q*q*(3 - 2*q)
    return np.array([f.sum(), (-0.5j*y*f).sum(), ((0.5 - y*y/4)*f).sum()])


if '--figures' in sys.argv:
    d = np.linspace(-6, 6, 97)
    out = lambda name, x, y: print(name + '\n' + ' '.join('(%.3f,%.4f)' % p for p in zip(x, y)))
    for b in (0.3, 1.0, 3.0):
        hom = Z(d/b)/(1j*b)                                   # int_0^inf exp(i d t - (b t)^2/4) dt
        out('b=%.1f homogeneous absorbed' % b, d, hom.real)
        for half, name in ((1, 'observation'), (-1, 'source')):
            out('b=%.1f %s absorbed' % (b, name), d, [one_sided(b, v, half=half, n=40001)[0].real for v in d])
        both = [0.5*(one_sided(b, v, n=40001)[0] + np.conj(one_sided(b, v, half=-1, n=40001)[0])) for v in d]
        out('b=%.1f both halves, real part' % b, d, np.real(both))
        out('b=%.1f both halves, imaginary part' % b, d, np.imag(both))
    sys.exit()

# ---- 1. helical orbit and the amplitudes a_l
om, kperp, phi, vp = 1.7, 2.3, 0.7, 1.1
E = rng.normal(size=3) + 1j*rng.normal(size=3); vz = 0.4
th = np.linspace(0, 2*np.pi, 4001)[:-1]                       # v_perp (cos, sin), rho = v_perp/Omega (-sin, cos)
z = kperp*vp/om
full = np.exp(1j*kperp*vp/om*(-np.cos(phi)*np.sin(th) + np.sin(phi)*np.cos(th))) \
    * (vp*(E[0]*np.cos(th) + E[1]*np.sin(th)) + vz*E[2])
err = 0
for l in range(-5, 6):
    a = vp*(0.5*(E[0] + 1j*E[1])*jv(l-1, z)*np.exp(1j*(l-1)*phi) + 0.5*(E[0] - 1j*E[1])*jv(l+1, z)*np.exp(1j*(l+1)*phi)) \
        + vz*E[2]*jv(l, z)*np.exp(1j*l*phi)
    err = max(err, abs((full*np.exp(1j*l*th)).mean() - a))
check('amplitude a_l of harmonic l against the average over the gyrophase', err, 1e-12)

# ---- 2. homogeneous limits: G_n = z_n/k
err = 0
for b in (0.7, -1.3):
    for d in (-1.1, 0.4):
        t = np.linspace(0, 40/abs(b), 400001); h = t[1]
        y = b*t; f = np.exp(1j*d*t - y*y/4)*h; f[0] /= 2
        T = np.array([f.sum(), (-0.5j*y*f).sum(), ((0.5 - y*y/4)*f).sum()])
        zt = d/abs(b); w = 1 + zt*Z(zt)
        err = max(err, abs(1j*T - np.array([Z(zt)/abs(b), w/b, d/b*w/b])).max())
check('G_0, G_1, G_2 without gradients against Z, 1 + zeta Z, zeta (1 + zeta Z)', err, 1e-7)

# ---- 3. Weber integrals and the tensor: g_l^* g_l summed over u against the form with s_0 ... s_5
u2, wu = roots_laguerre(60); u = np.sqrt(u2)
err = err2 = 0
for l in (-3, -1, 0, 1, 2, 4):
    kr, ph = 1.6, 0.9                                          # k_perp rho and its angle
    lam = kr*kr/2
    L = ive(l, lam); dL = 0.5*(ive(l-1, lam) + ive(l+1, lam)) - L     # Lambda_l, its derivative
    J, Jp, Jm = jv(l, kr*u), 0.5*(jv(l-1, kr*u) + jv(l+1, kr*u)), 0.5*(jv(l-1, kr*u) - jv(l+1, kr*u))
    num = [wu@J**2, wu@(u*Jp)**2, wu@(u*u*Jp*Jm), wu@(u*Jm)**2, wu@(u*Jp*J), wu@(u*Jm*J)]
    ana = [L, l*l*L/(2*lam), l*dL/2, l*l*L/(2*lam) - lam*dL, l*L/kr, kr*dL/2]
    err = max(err, np.abs(np.subtract(num, ana)).max())
    g = np.array([u*(Jp*np.cos(ph) - 1j*Jm*np.sin(ph)), u*(Jp*np.sin(ph) + 1j*Jm*np.cos(ph)), J + 0j])
    M = np.einsum('iu,ju,u->ij', g.conj(), g, wu)
    ka, kb = kr*np.cos(ph), kr*np.sin(ph)                      # times rho
    t0, t1, t2, t4, t5 = -dL, l*l*L/lam, -l*dL, l*L/lam, -dL
    S = 0.5*np.array([[t1 + t0*kb**2, -1j*t2 - t0*ka*kb, t4*ka - 1j*t5*kb],
                      [1j*t2 - t0*ka*kb, t1 + t0*ka**2, t4*kb + 1j*t5*ka],
                      [t4*ka + 1j*t5*kb, t4*kb - 1j*t5*ka, 2*L]])
    err2 = max(err2, abs(M - S).max())
check('integrals of Bessel functions over u against Lambda_l = exp(-lam) I_l(lam)', err, 1e-12)
check('tensor of level B at k1 = k2 against s_0 ... s_5 of sigma_kernel.f90', err2, 1e-12)

# ---- 4. phases: a guiding centre in B = B0 (1 + W s) by integration, against the expansions of both halves
W0, lOm0, w0, k0 = 1.0, 9.0, 10.0, 4.0
errs = []
for eps in (0.02, 0.01):
    W = W0*eps
    worst = 0
    for v, vperp in ((1.1, 0.8), (-0.6, 1.3)):
        for half in (1, -1):                                   # observation: to the past; source: to the future
            sg = -half                                         # direction of time
            rhs = lambda t, q: [sg*q[1], sg*(-0.5*vperp**2*W), (w0 - lOm0*(1 + W*q[0]))]
            T = 1.5
            q = solve_ivp(rhs, (0, T), [0, v, 0], rtol=1e-12, atol=1e-13).y[:, -1]
            exact = q[2] + half*k0*q[0]                        # obs: + k2 s(-t), source: - k1 s(t)
            L1 = lOm0*W
            form = (w0 - lOm0)*T - k0*v*T + half*0.5*L1*v*T**2 + half*vperp**2/4*W*(-k0*T**2 + half*L1*T**3/3)
            worst = max(worst, abs(exact - form))
    errs.append(worst)
check('phase of both halves against the orbit in a linear B', max(errs), 1e-9)

# ---- 5. velocity integrals by hand against quadrature over x and u
b, d, c, s = 1.7, 0.6, 0.08, 1
x = np.linspace(-7, 7, 1401); gx = np.exp(-x*x)/np.sqrt(np.pi)*(x[1] - x[0])
t = np.linspace(0, 14, 5601); err = 0
for l in (1, 2, -2):
    for half in (1, -1):
        m = abs(l); wl = wu*u2**m/gamma(m + 1)
        keep = wl > 1e-16
        perp = np.exp(1j*np.outer(half*c*(-b*t**2 + half*s*2/3*t**3), u2[keep]))@wl[keep]
        par = np.exp(1j*(d*t[:, None] - b*t[:, None]*x + half*s*x*t[:, None]**2))
        f = np.stack([(par*gx*x**n).sum(1)*perp for n in range(3)]); f[:, 0] /= 2; f[:, -1] /= 2
        err = max(err, abs(f.sum(1)*t[1] - one_sided(b, d, s, c, l, half, 14., 5601)).max())
check('integrals over v_par and v_perp (factor of the mirror force) against quadrature', err, 1e-8)

# ---- 6. symmetry of the halves, and both halves = half the integral over all times
err = err2 = 0
for b in (-2.2, 0.4, 3.1):
    for d in (-1.5, 0.3, 2.0):
        for s in (1, -1):
            src = one_sided(b, d, s, 0.07, 2, -1)
            obs = one_sided(-b, d, s, 0.07, 2, 1)
            err = max(err, abs(src - obs*[1, -1, 1]).max())
            t = np.linspace(-40, 40, 400001); y = b*t - s*t*t
            f = np.exp(1j*d*t - y*y/4)/(1 - 1j*0.07*(-b*t*t + 2/3*s*t**3))**3*(t[1] - t[0])
            both = 0.5*(one_sided(b, d, s, 0.07, 2, 1)[0] + np.conj(src[0]))
            err2 = max(err2, abs(both - 0.5*f.sum()))
check('G_n(source, k) = (-1)^n G_n(observation, -k)', err, 1e-10)
check('(T_obs + conj T_src)/2 against half the integral over all times', err2, 1e-6)

d_ = np.linspace(-60, 60, 2401); err = 0                       # with the window of the code the integral converges
for b in (0.3, 3.0):
    both = [0.5*(one_sided(b, v, 1, 0.05, 1, 1, 7., 7001, True)[0]
                 + np.conj(one_sided(b, v, 1, 0.05, 1, -1, 7., 7001, True)[0])) for v in d_]
    err = max(err, abs(np.sum(both)*(d_[1] - d_[0])/np.pi - 1))
check('integral of the resonance function over omega - L is pi, with gradients too', err, 1e-6)

# ---- 7. linear gradient without mirror force: both halves are the same operator, and it is the Weyl form.
#         kernel K(s, s') = int_0^inf dt/(sqrt(pi) t) exp(-(s - s')^2/t^2 + i (w - L (s + s')/2) t), alpha = 1, L' = 2 kap^2 = 2
N, Len = 96, 24.
s_ = (np.arange(N) - N//2)*Len/N; k_ = 2*np.pi/Len*(np.arange(N) - N//2)
t = np.arange(0, 7, 0.004) + 0.002; h = 0.004                 # beyond t = 7, exp(-2i s t) is not resolved on this grid


def weyl(sm, k):
    """int_0^inf dt exp(-i 2 sm t - (k t)^2/4): local response with the gradient L' = 2 at the point sm"""
    return np.exp(-2j*np.multiply.outer(sm, t) - 0.25*np.multiply.outer(k*k, t*t))@np.full(len(t), h)


def packet(c0, k1, width):
    return lambda q: np.exp(-(q - c0)**2/(2*width**2) + 1j*k1*q)


E1, E2 = packet(0.4, 1.2, 1.6), packet(-0.3, 2.0, 1.4)
F = lambda e: np.exp(-1j*np.outer(k_, s_))@e(s_)/N             # modes
e1, e2 = F(E1), F(E2); ds = Len/N
K1, K2 = np.meshgrid(k_, k_, indexing='ij')


def form(f):
    """int ds sum_k1 k2 conj(e1) f(s; k1, k2) e2 exp(i (k2 - k1) s)"""
    tot = 0
    big1, big2 = abs(e1) > 1e-7, abs(e2) > 1e-7
    for sp in s_:
        tot += ds*np.einsum('i,ij,j->', (e1.conj()*np.exp(-1j*k_*sp))[big1], f(sp)[np.ix_(big1, big2)],
                            (e2*np.exp(1j*k_*sp))[big2])
    return tot


def obs(sp, half):
    y = np.multiply.outer(k_, t) - half*t*t
    return np.exp(-2j*sp*t - 0.25*y*y)@np.full(len(t), h)


P_obs = form(lambda sp: np.tile(obs(sp, 1), (N, 1)))
P_src = form(lambda sp: np.tile(obs(sp, -1)[:, None], (1, N)))
mid = {}
for sp in s_:
    ks, inv = np.unique(np.round((K1 + K2)/2, 9), return_inverse=True)
    mid[sp] = weyl(sp, ks)[inv].reshape(N, N)
P_mid = form(lambda sp: mid[sp])
P_one = form(lambda sp: np.tile(weyl(sp, k_), (N, 1)))
P_avg = form(lambda sp: 0.5*(np.tile(weyl(sp, k_), (N, 1)) + np.tile(weyl(sp, k_)[:, None], (1, N))))
P_same = form(lambda sp: 0.5*(np.tile(obs(sp, 1), (N, 1)) + np.tile(obs(sp, 1)[:, None], (1, N))))
check('linear gradient: observation and source form with gradients are the same operator', abs(P_obs/P_src - 1), 1e-7)
check('    and equal to the local response at the mean of both k_par (level C)', abs(P_obs/P_mid - 1), 1e-7)
print('     the same packets, relative error: one point %.1e, average without gradients %.1e, same signs %.1e'
      % (abs(P_one/P_mid - 1), abs(P_avg/P_mid - 1), abs(P_same/P_mid - 1)))

# ---- 8. false power of the one-point form, slab: P = 1/2 Re int E^* i eta(s, -i d/ds) E
N, Len = 256, 40.
s_ = (np.arange(N) - N//2)*Len/N; k_ = 2*np.pi/Len*(np.arange(N) - N//2); ds = Len/N
width = 8.0
eta = lambda s, k: np.tanh(s/width)*(k**2 + 0.3*k**3)
E = np.exp(-s_**2/18 + 1.1j*s_)*(1 + 0.3*np.sin(0.4*s_))
ek = np.exp(-1j*np.outer(k_, s_))@E/N
one = 0.5*np.real(ds*sum(E[i].conj()*(1j*eta(s_[i], k_)*ek*np.exp(1j*k_*s_[i])).sum() for i in range(N)))
mix = 1/width/np.cosh(s_/width)**2                             # d eta/ds dk = mix (2k + 0.9 k^2)
dE = lambda m: np.exp(1j*np.outer(s_, k_))@(k_**m*ek)
first = -0.25*ds*np.sum(mix*np.real(2*E.conj()*dE(1) + 0.9*0.5*(E.conj()*dE(2) + dE(2).conj()*E)))
check('false power of the reactive part: formula with d2 eta/ds dk (first order)', abs(one/first - 1), 3e-2)

# ---- 9. the matrix S(p, q) and the conservative curl on a grid
nx, ny = 6, 5; N = nx*ny
R1 = 1.3 + 0.37*np.arange(nx); x1 = 0.37*np.arange(nx); y1 = 0.41*np.arange(ny)
n_, m_ = np.arange(-nx//2 + 1, nx//2 + 1), np.arange(-(ny//2), ny//2 + 1)
kx1, ky1 = 2*np.pi/(nx*0.37)*n_, 2*np.pi/(ny*0.41)*m_
R = np.repeat(R1, ny); X, Y = np.repeat(x1, ny), np.tile(y1, nx); KX, KY = np.repeat(kx1, ny), np.tile(ky1, nx)
PH = np.exp(1j*(np.outer(X, KX) + np.outer(Y, KY)))
H = rng.normal(size=(N, N, 3, 3)) + 1j*rng.normal(size=(N, N, 3, 3)); H = H + H.conj().swapaxes(2, 3)   # eta(p, k)
s_of = np.einsum('pkab,pk,qk->pqab', 1j*H, PH, PH.conj())/N    # s(r_p; r_p - r_q)
s_src = np.einsum('qkab,pk,qk->pqab', 1j*H, PH, PH.conj())/N   # s(r_q; r_p - r_q)
S = 0.5*(s_of + (R[None]/R[:, None])[..., None, None]*s_src)
A = (R[:, None, None, None]*S).swapaxes(1, 2).reshape(3*N, 3*N)
one = (R[:, None, None, None]*s_of).swapaxes(1, 2).reshape(3*N, 3*N)
check('level A on a grid: V S of the reactive part is anti-Hermitian', abs(A + A.conj().T).max()/abs(A).max(), 1e-13)
print('     the same for the one-point form: %.1f' % (abs(one + one.conj().T).max()/abs(one).max()))

kphi = -4/R; G1 = np.exp(1j*np.outer(x1, kx1))@np.diag(1j*kx1)@np.exp(-1j*np.outer(kx1, x1))/nx
G2 = np.exp(1j*np.outer(y1, ky1))@np.diag(1j*ky1)@np.exp(-1j*np.outer(ky1, y1))/ny
Gx, Gy = np.kron(G1, np.eye(ny)), np.kron(np.eye(nx), G2); ik = np.diag(1j*kphi); o = np.zeros((N, N))
K = np.block([[o, -ik, Gy], [ik, o, -Gx*R[None]/R[:, None]], [-Gy, Gx, o]]); V = np.tile(R, 3)
C = (K.conj().T*V)@K/V[:, None]
d = np.eye
xx = np.kron(d(nx), G2.conj().T@G2) + np.diag(kphi**2)
yy = np.kron((G1.conj().T*R1)@G1/R1[:, None], d(ny)) + np.diag(kphi**2)
pp = np.kron(d(nx), G2.conj().T@G2) + np.kron((G1.conj().T/R1)@G1*R1[None], d(ny))
f = R1[None]/R1[:, None]
xy = -np.kron(G1, G2.conj().T)                                 # (i i'), (j j')
yx = -np.kron(f*G1.conj().T, G2)
xp = 1j*kphi[:, None]*np.kron(f*G1, d(ny)); px = -1j*kphi[None]*np.kron(G1.conj().T, d(ny))
yp = 1j*kphi[:, None]*Gy; py = -1j*kphi[:, None]*Gy.conj().T
mine = np.block([[xx, xy, xp], [yx, yy, yp], [px, py, pp]])
check('elements of V^-1 K^H V K against the product of the matrices', abs(C - mine).max()/abs(C).max(), 1e-13)
e = rng.normal(size=3*N) + 1j*rng.normal(size=3*N)
check('    power of this term for a random field', abs((e.conj()@(V*(C@e))).imag)/abs(e.conj()@(V*(C@e))), 1e-13)

# ---- 10. numbers and the thin-layer example
top = quad(lambda q: np.exp(-q**4/4), 0, 10)[0]
check('G_0(k = 0) at the resonance: i Gamma(1/4)/(2 sqrt 2)/kap', abs(top - gamma(0.25)/(2*np.sqrt(2))), 1e-10)
print('     = %.4f i/kap, as a Maxwellian with |k_par| = %.3f kap. Brambilla\'s formula: %.3f (y0 = 1), %.3f (y0 = 1.5)'
      % (top, np.sqrt(np.pi)/top, 1, np.sqrt(1.5)))
q = 1.3; s1 = np.linspace(-8, 8, 4001); D = np.exp(-s1**2/2/0.2**2); hh = s1[1] - s1[0]
E = np.exp(q*s1)
a = hh*np.sum(D*np.real(-E*q*q*E)); bb = hh*np.sum(D*abs(q*E)**2)
check('second harmonic, evanescent field: level A gives -1 times level B', abs(a/bb + 1), 1e-12)

print('%d of %d checks passed' % (sum(results), len(results)))
sys.exit(0 if all(results) else 1)
