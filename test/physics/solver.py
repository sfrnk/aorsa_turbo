#!/usr/bin/env python3
"""An independent solver for the symmetric operator, to compare with a run of AORSA (doc/symmetric_operator.md).
Needs numpy and scipy, about 2 GB of memory and half a minute for 24x24 modes.

usage: AORSA_DUMP=dump mpirun -n 1 xaorsa2d
       solver.py RUN_DIRECTORY

The run needs nboundary = 1, nzfun = 0, z2_electron = 0, upshift = 1, no collisions and Maxwellian species.

It takes the equilibrium, the profiles and the antenna current from the dump, and shares no formula with the code:

  plasma    level A: the hot tensor of Stix (1992), Eq. 10.57, with exp(-lambda) I_n(lambda)
            level B: the product of the Bessel functions of both modes, summed over v_perp, as a full matrix (the code
            solves with the matrix of level A and iterates)
  curl      -K^H V K, with the matrix K of the curl between grid points (the code uses elements worked out by hand)
  delta0, damping   in k space

For the operators "one point" (Stix at the point of the current, as symmetric_op = 0 but with the conservative
curl), A and B it prints the power of each species in % of the emitted power, and for the operator of the run the
difference from the field and the power of the code.
"""
import os, re, sys
import numpy as np
from scipy.fft import fft2
from scipy.io import netcdf_file
from scipy.linalg import lu_factor, lu_solve
from scipy.special import ive, jv, roots_laguerre, wofz
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from compare_dump import read

run = sys.argv[1]
Q, EPS0, MU0, ME, MH = 1.6e-19, 8.85e-12, 1.26e-6, 9.11e-31, 1.67e-27     # the constants of the code
text = '\n'.join(l.split('!')[0] for l in open(run + '/aorsa2d.in'))


def given(name, default=None):
    m = re.findall(r'(?im)^\s*%s\s*=\s*([^\s,]+)' % name, text)
    if not m and default is None: sys.exit('no %s in aorsa2d.in' % name)
    return float(m[-1].lower().replace('d', 'e')) if m else default


# ---- grid, profiles and antenna current
d = read(run + '/dump')
nx, ny = int(given('nmodesx')), int(given('nmodesy')); N = nx*ny
arr = lambda name: np.frombuffer(d[name]).reshape(ny, nx).T.ravel()       # index i*ny + j
carr = lambda name: np.frombuffer(d[name], complex).reshape(ny, nx).T.ravel()
R1, y1 = np.frombuffer(d['capr']), np.frombuffer(d['yprime'])
dx, dy = R1[1] - R1[0], y1[1] - y1[0]
assert len(d['psi']) == N
R = np.repeat(R1, ny)
om = 2*np.pi*given('freqcy')
k0 = om*np.sqrt(EPS0*MU0)
nphi = float(re.findall(r'(?im)^\s*nphi_array\s*=\s*([-\d]+)', text)[-1])
kphi = nphi/R
U = np.array([[arr('u' + a + b) for b in 'xyz'] for a in 'xyz'])          # (local, lab, point)
E_code = np.array([carr('ealpha'), carr('ebeta'), carr('eb')])
for name, default, need in (('nboundary', 1, 1), ('nzfun', 1, 0), ('z2_electron', 0, 0), ('upshift', 1, 1)):
    if given(name, default) != need: sys.exit('needs %s = %d' % (name, need))
free = np.flatnonzero(arr('psi') <= given('psilim', 0.99))                # E = 0 elsewhere
lmax, lmaxe = int(given('lmax', 5)), int(given('lmaxe', given('lmax', 5)))
B = arr('bmod')
species = [('electrons', -Q, ME, arr('omgpe2'), arr('xkte'), lmaxe)]
for i in range(1, 7):
    wp2 = arr('omgp%d2' % i)
    if wp2.max() > 0:
        m = given('amu%d' % i, 2. if i == 1 else 1.)*MH
        species.append(('ion %d' % i, arr('omgci%d' % i)[0]/B[0]*m, m, wp2, arr('xkti%s' % ('' if i == 1 else i)), lmax))

nn, mm = np.arange(-nx//2 + 1, nx//2 + 1), np.arange(-ny//2 + 1, ny//2 + 1)
kx, ky = np.repeat(2*np.pi/(nx*dx)*nn, ny), np.tile(2*np.pi/(ny*dy)*mm, nx)
x, y = np.repeat(np.arange(nx)*dx, ny), np.tile(np.arange(ny)*dy, nx)
PH = np.exp(1j*(x[:, None]*kx + y[:, None]*ky))                           # (point, mode)
FF = PH[free].conj()/N                                                    # free point to mode
nf = len(free)
order = np.argsort((np.repeat(nn, ny) % nx)*ny + np.tile(mm, nx) % ny)    # modes in the order of an FFT


def to_points(g):
    """sum over the modes of g(..., mode) FF(mode, free point)"""
    g = g[..., order].reshape(*g.shape[:-1], nx, ny)
    return fft2(g, workers=4).reshape(*g.shape[:-2], N)[..., free]/N


def frame(p):
    """k_perp, its angle, and k_par of all modes in the local frame of point p"""
    k = U[:, 0, p, None]*kx + U[:, 1, p, None]*ky + U[:, 2, p, None]*kphi[p]
    k[2][k[2] == 0] = 1e-8
    return np.maximum(np.hypot(k[0], k[1]), 1e-8), np.arctan2(k[1], k[0]), k[2]


def plasma_z(zeta):
    """Z and 1 + zeta Z, without cancellation at large zeta"""
    z = 1j*np.sqrt(np.pi)*wofz(zeta)
    f = 1 + zeta*z
    far = abs(zeta) > 30
    i2 = 1/zeta[far]**2
    f[far] = -i2/2*(1 + 1.5*i2*(1 + 2.5*i2*(1 + 3.5*i2)))
    return z, f


def stix(p, sp):
    """omega/omega_p**2 times the susceptibility for all modes, (3, 3, mode) in the local frame, Stix Eq. 10.57"""
    _, q, m, wp2, kt, lm = sp
    w = np.sqrt(2*kt[p]/m); omc = q*B[p]/m
    kp, phi, kz = frame(p)
    lam = (kp*w/omc)**2/2
    Y = np.zeros((3, 3, N), complex)
    tab = [ive(n, lam) for n in range(lm + 2)]
    for n in range(-lm, lm + 1):
        i0 = tab[abs(n)]; di = (tab[abs(n - 1)] + tab[abs(n + 1)])/2
        z, f = plasma_z((om - n*omc)/(abs(kz)*w))
        A, Bn = z/(abs(kz)*w), f/kz
        Y[0, 0] += n*n*i0/lam*A
        Y[0, 1] += -1j*n*(i0 - di)*A
        Y[1, 1] += (n*n/lam*i0 + 2*lam*(i0 - di))*A
        Y[0, 2] += kp/omc*n*i0/lam*Bn
        Y[1, 2] += 1j*kp/omc*(i0 - di)*Bn
        Y[2, 2] += 2*(om - n*omc)/(kz*w*w)*i0*Bn
    Y[1, 0], Y[2, 0], Y[2, 1] = -Y[0, 1], Y[0, 2], -Y[1, 2]
    c, s, o, e = np.cos(phi), np.sin(phi), 0*phi, 0*phi + 1
    T = np.array([[c, -s, o], [s, c, o], [o, o, e]])                      # from the frame along k_perp to alpha, beta
    return np.einsum('aik,ijk,bjk->abk', T, Y, T)


def local_matrix(sp):
    """V chi between free points with chi at the point of the current"""
    M = np.zeros((3*nf, 3*nf), complex)
    for a, p in enumerate(free):
        if sp[3][p] == 0: continue
        M[3*a:3*a+3] = np.einsum('abk,kq->aqb', stix(p, sp)*PH[p], FF.T).reshape(3, -1)*(R[p]*sp[3][p]/om)
    return M


def at_source(M):
    """the same chi at the point of the field: element (p a, q b) is V_q chi_ab(q; r_p - r_q)"""
    out = np.zeros((3*nf, 3*nf), complex)
    for a, p in enumerate(free):                                          # here p is the point of the field
        out[:, 3*a:3*a+3] = (PH[free]@(M[a]*PH[p].conj()/N).reshape(9, N).T).reshape(-1, 3)
    return out


def source_matrix(sp):
    return at_source([stix(p, sp)*(R[p]*sp[3][p]/om) if sp[3][p] else np.zeros((3, 3, N)) for p in free])


def level_b(sp):
    """V chi of level B, with the guiding centres at the same points"""
    _, q, m, wp2, kt, lm = sp
    M = np.zeros((3*nf, 3*nf), complex); left, right = [], []

    def flush():
        if left: M[:] += np.vstack(left).conj().T@np.vstack(right)
        left.clear(); right.clear()
    for p in free[wp2[free] > 0]:
        w = np.sqrt(2*kt[p]/m); omc = q*B[p]/m
        kp, phi, kz = frame(p)
        xm = abs(kp*w/omc).max()
        t, wt = roots_laguerre(int(12 + 1.7*xm + 0.3*xm**2))              # u**2
        t, wt = t[wt > 1e-15], wt[wt > 1e-15]; u = np.sqrt(t)[:, None]
        tab = [jv(n, kp*w/omc*u) for n in range(lm + 2)]
        bes = lambda n: tab[n] if n >= 0 else (-1)**n*tab[-n]
        for l in range(-lm, lm + 1):
            jm, j0, jp = bes(l - 1), bes(l), bes(l + 1)
            e = np.exp(1j*l*phi)*PH[p]; c, s = np.cos(phi), np.sin(phi)
            plus, minus = (jm + jp)/2, (jm - jp)/2
            ga = np.stack([u*(plus*c - 1j*minus*s), u*(plus*s + 1j*minus*c), 0*u*c], -1)*e[:, None]
            gb = np.stack([0*j0, 0*j0, j0], -1)*e[:, None]                # (u, mode, component)
            z, f = plasma_z((om - l*omc)/(abs(kz)*w))
            z0, z1, z2 = z/abs(kz), f/kz, (om - l*omc)/(kz*w)*f/kz
            row = lambda g: to_points(np.moveaxis(g, 2, 1)).swapaxes(1, 2).reshape(len(t), -1)
            v = np.sqrt(wt*R[p]*wp2[p]/(om*w))[:, None]
            A, Bz = v*row(ga), v*row(gb)
            zc = lambda g, z: v*row(g*z[:, None])
            # half with Z of the field, half with Z of the test function
            left += [A, Bz, zc(ga, z0.conj()) + zc(gb, z1.conj()), zc(ga, z1.conj()) + zc(gb, z2.conj())]
            right += [zc(ga, z0) + zc(gb, z1), zc(ga, z1) + zc(gb, z2), A, Bz]
        if len(left) > 400: flush()
    flush()
    return M


def curl():
    """K^H V K/k0**2 in the local frames, with K the curl of the lab components x = R, y = Z, phi on the grid"""
    G = [np.einsum('pk,k,kq->pq', PH, 1j*k, PH.conj().T/N, optimize=True) for k in (kx, ky)]
    ik = np.diag(1j*kphi)
    o = np.zeros((N, N))
    K = np.block([[o, -ik, G[1]], [ik, o, -G[0]*R[None]/R[:, None]], [-G[1], G[0], o]])
    V = np.tile(R, 3)
    C = (K.conj().T*V)@K/k0**2                                            # lab (component, point)
    T = np.zeros((3*N, 3*nf))
    for a, p in enumerate(free):
        for lab in range(3): T[lab*N + p, 3*a:3*a+3] = U[:, lab, p]
    return T.T@C@T


def in_k(h, c):
    """sqrt(V c) h(k) sqrt(V c) for one component"""
    s = np.sqrt(R[free]*c[free])
    return s[:, None]*((PH[free]*h)@FF.T)*s


V = np.repeat(R[free], 3)
ident = np.diag(V).astype(complex)
vac = ident - curl()
with netcdf_file(run + '/aorsa2d.nc', mmap=False) as nc: kcut = float(np.ravel(nc.variables['xk_cutoff'].data)[0])
dl = given('delta0', 0.)*len(species)/k0**2
art = np.zeros_like(vac)
k2 = in_k(kx**2 + ky**2, np.ones(N)) + np.diag(R[free]*kphi[free]**2)
for c in range(3): art[c::3, c::3] += 1j*dl*k2
step = ((kx**2 + ky**2)/kcut**2)**8
art[2::3, 2::3] -= in_k(given('damping', 0.)*step/(1 + step), species[0][3]/om**2)

level = int(given('symmetric_op'))
jant = np.array([carr('xjx'), carr('xjy'), carr('xjz')])
rhs = -1j/(om*EPS0)*np.einsum('abp,bp->ap', U, jant)[:, free].T.ravel()*V
code = E_code[:, free].T.ravel()
one = [local_matrix(s) for s in species]
avg = [(a + source_matrix(s))/2 for a, s in zip(one, species)]
both = [avg[0]] + [level_b(s) for s in species[1:]]
print('%-10s %s %11s %9s   relative to the emitted power, in %%' % (
    'operator', ' '.join('%10s' % s[0] for s in species), 'artificial', 'sum'))
fields = {}
for name, chi in (('one point', one), ('level A', avg), ('level B', both)):
    E = lu_solve(lu_factor(vac + art + sum(chi)), rhs)
    # power = omega eps0/2 Im(E* . V chi E)
    emitted = (E.conj()@rhs).imag
    pw = [100*(E.conj()@(c@E)).imag/emitted for c in chi + [art]]
    print('%-10s %s %11.4f %9.4f' % (name, ' '.join('%10.4f' % v for v in pw[:-1]), pw[-1], sum(pw)))
    fields[name] = E
    if name == ('one point', 'level A', 'level B')[level]: mine = pw
diff = lambda a, b: np.sqrt((abs(a - b)**2@V)/(abs(b)**2@V))
E = fields[('one point', 'level A', 'level B')[level]]
vol = R
pc = [100*(vol@arr(n)) for n in ['redotje'] + ['redotj' + s[0][4:] for s in species[1:]]]
em = -0.5*(vol@np.real(sum(np.einsum('abp,ap->bp', U, E_code).conj()*jant)))
print('%-10s %s' % ('AORSA', ' '.join('%10.4f' % (v/em) for v in pc)))
print('difference of the field from AORSA (symmetric_op = %d): %.1e' % (level, diff(E, code)))
print('difference of the field between level A and B: %.1e, one point and A: %.1e' % (
    diff(fields['level A'], fields['level B']), diff(fields['one point'], fields['level A'])))
