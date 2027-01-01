#!/usr/bin/env python3
"""Check of the resonance along the orbit that wdot and the quasilinear coefficients use where B changes along the
field line (src/ql_gradient.f90, doc/symmetric_operator.md). Needs numpy. Takes a few seconds.

usage: ql_gradient.py [c]        c = W/(4 kap), strength of the mirror force, 0.04 by default

Units: tau = alpha kap t, b = k/kap, d = (omega - l Omega)/(alpha kap), x = v_par/alpha, p = v_perp/alpha, with
kap**2 = |L'|/(2 alpha) and l = 1. For each b, relative differences (root mean square over d = -15 ... 15) of

  mesh   the integral over all times for each velocity of a mesh in u_par and u_perp, summed with a Maxwellian
  sharp  the sharp resonance pi delta(omega - l Omega - k v_par), and its imaginary part only

from (G_J - conjg(G_E))/2, the two one-sided integrals of gradient_z.f90 at the point of the current and of the field.
"""
import sys
import numpy as np

c = float(sys.argv[1]) if len(sys.argv) > 1 else 0.04
T = np.linspace(0, 14, 28001); dT = T[1] - T[0]
B = np.array([-12, -8, -6, -5, -3, -1, -.3, .3, 1, 3, 5, 6, 8, 12.])
D = np.linspace(-15, 15, 31)


def window(t):
    """1 below 5, 0 above 7"""
    s = np.clip((7 - t)/2, 0, 1)
    return s*s*(3 - 2*s)


def one_sided(b, d, half):
    """i times the integral from 0 to infinity, averaged over a Maxwellian by hand. half: 1 current, -1 field"""
    y = b*T - half*T*T
    m = c*(-half*b*T**2 + 2/3*T**3)
    f = np.exp(1j*d*T - y*y/4)/(1 - 1j*m)**2*window(T)
    f[0] /= 2
    return 1j*f.sum()*dT


def on_mesh(nupar, nuper, sub):
    xj = np.linspace(-3, 3, nupar); dx = xj[1] - xj[0]
    xf = np.linspace(-3, 3, (nupar - 1)*sub + 1)             # finer mesh, averaged over the linear elements
    p = np.linspace(0, 3, nuper); wp = np.full(nuper, p[1]); wp[[0, -1]] /= 2
    t = np.arange(-7, 7.0001, 0.05); w = window(abs(t))*0.05/2
    g = np.exp(-xj**2)/np.sqrt(np.pi)*dx; g[[0, -1]] /= 2
    g = (np.maximum(0, 1 - abs(xf[:, None] - xj[None])/dx)/sub)@g
    out = np.zeros((len(B), len(D)), complex)
    for i, b in enumerate(B):
        perp = (2*p**3*np.exp(-p*p)*wp)@np.exp(1j*p[:, None]**2*c*(-b*t**2 + 2/3*t**3))
        par = g@np.exp(1j*xf[:, None]*(t*t - b*t))
        out[i] = 1j*np.exp(1j*D[:, None]*t[None])@(w*perp*par)
    return out


exact = np.array([[(one_sided(b, d, 1) - np.conj(one_sided(b, d, -1)))/2 for d in D] for b in B])
mesh = on_mesh(65, 33, 2)
sharp = 1j*np.sqrt(np.pi)*np.exp(-(D[None]/B[:, None])**2)/abs(B[:, None])
size = np.sqrt((abs(exact)**2).sum(1))
print('     b      mesh     sharp  sharp, Im')
for i, b in enumerate(B):
    e = [np.sqrt((abs(z)**2).sum())/size[i] for z in (mesh[i] - exact[i], sharp[i] - exact[i], (sharp[i] - exact[i]).imag)]
    print('%6.1f' % b, *('%9.4f' % v for v in e))
sys.exit(0 if np.sqrt((abs(mesh - exact)**2).sum(1)/size**2).max() < 0.005 else 1)
