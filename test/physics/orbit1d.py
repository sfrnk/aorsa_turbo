#!/usr/bin/env python3
"""Cyclotron damping along the axis of a mirror: the local operators of AORSA against full orbits with the mirror force
(doc/symmetric_operator.md, "Gradient terms along B"). Needs numpy and scipy. Takes about 15 seconds on 4 cores.

usage: orbit1d.py [--w W] [--theta DEG] [--time T] [--packets N] [--check]
  --w       b.grad(B)/B at the resonance in units of kap, 0.16 by default
  --theta   place of the resonance in the cell in degrees: 0 midplane, 180 throat, 60 by default
  --time    time that an orbit is followed, 14 by default
  --packets number of random wave packets, 400 by default
  --check   also with finer steps of the orbits (four times as long)

Units: thermal speed alpha = 1 and kap = sqrt(|Omega'|/(2 alpha)) = 1 at the resonance. Ions, l = 1, small gyroradius, so
the only field is E+. ln B = -a cos(2 pi s/64) on a periodic line of 128 points at a distance of 0.5. The current is

  j(s) = int dt  int du u exp(-u)  int dx exp(-x**2)/sqrt(pi)  sqrt(B(s')/B(s)) exp(i int (omega - Omega) dt) E(s')

with u = v_perp**2 and x = v_par at s, and s' the place of the particle at the time t before. The real part of
sum V E* j (V = 1/B, the cross section of a flux tube) is the absorbed power, the imaginary part the reactive power. The local
operators replace the orbit by its expansion at s (point of the current) or at s' (point of the field):

  observation point, no gradients     symmetric_op = 0, nzfun = 0
  average, no gradients               symmetric_op = 1, nzfun = 0
  average, always broader             k_par made larger as in Brambilla 1994 (nzfun = 1 before January 2027), both halves
  average, same signs                 gradient of Omega, with the signs of the observation point in both halves
  average, opposite signs             gradient of Omega, with the right signs
  with mirror force                   symmetric_op = 1, nzfun = 1: the formula of src/gradient_z.f90
"""
import argparse
from multiprocessing import get_context
import numpy as np
from scipy.special import roots_genlaguerre, wofz

p = argparse.ArgumentParser()
p.add_argument('--w', type=float, default=0.16)
p.add_argument('--theta', type=float, default=60)
p.add_argument('--time', type=float, default=14)
p.add_argument('--packets', type=int, default=400)
p.add_argument('--check', action='store_true')
opt = p.parse_args()

N, L = 128, 64.
s = (np.arange(N) - N//2)*L/N
k = 2*np.pi/L*(np.arange(N) - N//2)
q0 = 2*np.pi/L
s0 = np.radians(opt.theta)/q0
a = opt.w/(q0*np.sin(q0*s0))
om = 2/opt.w                                                  # Omega' = 2 alpha kap**2 = Omega W


def lnb(x):
    return -a*(np.cos(q0*x) - np.cos(q0*s0))


def dlnb(x):
    return a*q0*np.sin(q0*x)


def window(t):
    """1 below 5, 0 above 7, as in gradient_z.f90"""
    x = np.clip((7 - t)/2, 0, 1)
    return x*x*(3 - 2*x)


def orbits(half, dt, nx, nu):
    """j(s_p) for E = exp(i k s) at the points half, by full orbits"""
    u, wu = roots_genlaguerre(nu, 1)
    u, wu = u[wu > 1e-9], wu[wu > 1e-9]
    x = np.linspace(-3.7, 3.7, nx); wx = np.exp(-x*x)/np.sqrt(np.pi)*(x[1] - x[0])
    P, U, X = [v.ravel() for v in np.meshgrid(half, u, x, indexing='ij')]
    w = (wu[:, None]*wx[None]).ravel(); w = np.tile(w, len(half))
    row = np.searchsorted(half, P)
    lb = lnb(s[P]); pos = s[P].copy(); v = X.copy(); ph = np.zeros(len(P))
    nf = 8*N; h = L/nf                                       # cubic B-splines on a finer mesh, then an FFT
    out = np.zeros((len(half), nf), complex)
    nt = int(round(opt.time/dt))
    for it in range(nt + 1):
        b = np.exp(lnb(pos))
        end = np.clip((opt.time - it*dt)/2, 0, 1); end = end*end*(3 - 2*end)
        f = w*np.sqrt(b*np.exp(-lb))*np.exp(1j*ph)*(dt/2 if it == 0 else dt)*end
        g = (pos + L/2)/h; i = np.floor(g).astype(int); g = g - i
        for j, c in enumerate(((1 - g)**3/6, (3*g**3 - 6*g**2 + 4)/6, (-3*g**3 + 3*g**2 + 3*g + 1)/6, g**3/6)):
            at = row*nf + (i + j - 1) % nf
            out += (np.bincount(at, c*f.real, out.size) + 1j*np.bincount(at, c*f.imag, out.size)).reshape(out.shape)
        acc = -0.5*U*b*np.exp(-lb)*dlnb(pos)
        v = v + 0.5*dt*acc; pos = pos + 0.5*dt*v
        ph = ph + dt*om*(1 - np.exp(lnb(pos)))
        pos = pos + 0.5*dt*v
        v = v - 0.25*dt*U*np.exp(lnb(pos) - lb)*dlnb(pos)
    fk = nf*np.fft.ifft(out, axis=1)[:, (np.arange(N) - N//2) % nf]*np.exp(-1j*k*L/2)
    return fk/np.sinc(k*h/2/np.pi)**4


def local(gradient, force):
    """int dt exp(i phase) at every point and k, with the signs of the observation point"""
    t = np.arange(0, 14.0001, 0.02); w = np.full(len(t), 0.02); w[0] /= 2
    w = w*window(t)
    o = om*np.exp(lnb(s)); W = dlnb(s); lp = o*W*gradient
    out = np.zeros((N, N), complex)
    for i in range(N):
        y = k[:, None]*t - lp[i]*t*t/2
        m = W[i]*force*(-k[:, None]*t**2/4 + lp[i]*t**3/12)
        out[i] = (np.exp(1j*(om - o[i])*t - y*y/4)/(1 - 1j*m)**2)@w
    return out


def maxwell(kk):
    """without gradients, int dt exp(i (omega - Omega) t - (k t)**2/4) = -i Z(zeta)/|k|"""
    d = (om - om*np.exp(lnb(s)))[:, None]
    kk = np.maximum(abs(kk), 1e-3)
    return np.sqrt(np.pi)*wofz(d/kk)/kk


V = np.exp(-lnb(s))
F = np.exp(-1j*k[:, None]*s[None])/N                         # E(s) to E(k)


def form(obs, src=None):
    """matrix of sum V E* j for j(s_p) = sum_k m(p, k) E_k exp(i k s_p) at the point of the current, and the average
    with the same at the point of the field"""
    f = np.exp(1j*k[None]*s[:, None])
    a = V[:, None]*((obs*f)@F)
    if src is None: return a
    b = np.exp(1j*s[:, None]*k[None])@(src*np.exp(-1j*k[None]*s[:, None])).T/N*V[None]
    return (a + b)/2


def exact(dt=0.025, nx=321, nu=24):
    half = np.arange(N//2, N)
    with get_context("fork").Pool(4) as pool:                # not forkserver, which runs this file again
        fk = np.vstack(pool.starmap(orbits, [(h, dt, nx, nu) for h in np.array_split(half, 8)]))
    m = np.zeros((N, N), complex)                             # no current at the throat s = -L/2
    m[half] = fk
    m[1:N//2, 1:] = fk[1:][::-1, :][:, 1:][:, ::-1]           # mirror image: s -> -s, k -> -k
    m[1:N//2, 0] = fk[1:][::-1, 0]
    return V[:, None]*(m@F)


none = maxwell(np.tile(k, (N, 1)))
lp = om*np.exp(lnb(s))*dlnb(s)
kk = np.maximum(abs(k), 1e-3)[None]
broad = maxwell(kk*(0.5 + 0.5*np.sqrt(1 + 4*1.5*abs(lp[:, None])/2/kk**2)))
grad = local(1, 0)
full = local(1, 1)
flip = np.r_[0, np.arange(N - 1, 0, -1)]                      # k -> -k, which is the other sign of both gradients
rows = [('observation point, no gradients', form(none)), ('average, no gradients', form(none, none)),
        ('average, always broader', form(broad, broad)), ('average, same signs', form(grad, grad)),
        ('average, opposite signs', form(grad, grad[:, flip])), ('with mirror force', form(full, full[:, flip]))]


def packets(top, n, seed=1):
    """random spectrum with |k| < top, times a Gaussian envelope of random width near the resonance"""
    rng = np.random.default_rng(seed)
    use = abs(k) < top
    e = np.zeros((n, N), complex)
    for i in range(n):
        c = rng.normal(size=use.sum()) + 1j*rng.normal(size=use.sum())
        at, width = s0 + rng.uniform(-3, 3), rng.uniform(2, 4)
        e[i] = np.exp(1j*s[:, None]*k[use])@c*np.exp(-(s - at)**2/(2*width**2))
    return e/np.sqrt((abs(e)**2@V)[:, None])


def power(m, e):
    return np.einsum('ip,pq,iq->i', e.conj(), m, e, optimize=True)


def eigen(m):
    d = 1/np.sqrt(V)
    h = np.linalg.eigvalsh(d[:, None]*(m + m.conj().T)/2*d[None])
    return h[0]/h[-1]


ref = exact()
print('W = %.2f at the resonance, s = %.1f, mirror ratio %.0f. Errors of the power in %% (root mean square)' % (
    opt.w, s0, np.exp(2*a)))
print('%-34s %21s   %21s   %s' % ('', '|k| < 1.3 kap', '|k| < 3.2 kap', 'eigenvalue'))
print('%-34s %10s %10s   %10s %10s   %s' % ('', 'absorbed', 'reactive', 'absorbed', 'reactive', 'min/max'))
if opt.check: rows.insert(0, ('orbits with finer steps', exact(0.0125, 451, 32)))
sets = [packets(1.3, opt.packets), packets(3.2, opt.packets)]
pr = [power(ref, e) for e in sets]
err = {}
for name, m in rows:
    out = []
    for e, r in zip(sets, pr):
        d = power(m, e) - r
        out += [100*np.sqrt((d.real**2).sum()/(r.real**2).sum()), 100*np.sqrt((d.imag**2).sum()/(r.imag**2).sum())]
    err[name] = out
    print('%-34s %10.1f %10.1f   %10.1f %10.1f   %.3f' % (name, *out, eigen(m)))
print('%-34s %47s %.3f' % ('orbits', '', eigen(ref)))
good = err['with mirror force'][2] < err['average, opposite signs'][2] < err['average, no gradients'][2]
raise SystemExit(0 if good else 1)
