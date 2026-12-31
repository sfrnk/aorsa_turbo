#!/usr/bin/env python3
"""Write cql3d_maxwellian.nc, a small synthetic CQL3D output file.

It holds an isotropic Maxwellian for species 1 (deuterium) with the ion
temperature profile of aorsa2d.in, so the run can be checked against
529-JET-ql, where the same species is an analytic Maxwellian.

Only the variables that src/CQL3D_SETUP/read_cql3d.f90 reads are written. The
file is tracked in git, so this script (numpy and scipy) is needed only to
change it; the test itself does not run it.
"""
import os
import re

import numpy as np
from scipy.io import netcdf_file

here = os.path.dirname(os.path.abspath(__file__))

NRHO, NU, NTHETA = 11, 101, 61
VNORM = 1.9e8           # cm/s; about 3 thermal speeds on axis
E = 1.6e-19             # J/eV and kg, as in the AORSA source
XM = 2.0 * 1.67e-27


def ti_profile():
    """rho grid and species 1 temperature (keV) from the &STATE namelist."""
    text = open(os.path.join(here, 'aorsa2d.in')).read()

    def block(name):
        body = re.search(rf'\b{name}\s*=(.*?)(?=\n\s*S_\w+\s*=|\n\s*/)', text, re.S).group(1)
        values = []
        for tok in body.replace(',', ' ').split():
            if '*' in tok:
                n, v = tok.split('*')
                values += [float(v or 0)] * int(n)
            else:
                values.append(float(tok))
        return values

    n = int(re.search(r'S_NRHO_T\s*=\s*(\d+)', text).group(1))
    t = np.array(block('S_T_S'))
    stride = 181        # radial size of S_T_S; species 0 (electrons) comes first
    return np.array(block('S_RHO_T_GRID')[:n]), t[stride:stride + n]


rho_in, ti_in = ti_profile()
rho = np.linspace(0.0, 1.0, NRHO)
ti = np.interp(rho, rho_in, ti_in)

u = np.linspace(0.0, 1.0, NU)
theta = np.linspace(0.0, np.pi, NTHETA)
vth = np.sqrt(2.0 * ti * 1.0e3 * E / XM) * 100.0        # cm/s
u0 = VNORM / vth
f = (u0**3 / np.pi**1.5)[:, None] * np.exp(-(u0[:, None] * u[None, :])**2)

with netcdf_file(os.path.join(here, 'cql3d_maxwellian.nc'), 'w') as nc:
    nc.title = 'synthetic Maxwellian for the AORSA test 529-JET-cql3d (make_cql3d.py)'
    for name, size in (('xdim', NU), ('ydim', NTHETA), ('rdim', NRHO), ('tdim', 1),
                       ('species_dim', 1), ('gen_species_dim', 1)):
        nc.createDimension(name, size)

    def put(name, typ, dims, data):
        nc.createVariable(name, typ, dims).data[...] = data

    put('vnorm', 'd', (), VNORM)
    put('x', 'd', ('xdim',), u)
    put('y', 'd', ('rdim', 'ydim'), np.tile(theta, (NRHO, 1)))
    put('iy_', 'i', ('rdim',), np.full(NRHO, NTHETA))
    put('rya', 'd', ('rdim',), rho)
    put('f', 'f', ('gen_species_dim', 'rdim', 'xdim', 'ydim'),
        np.broadcast_to(f[None, :, :, None], (1, NRHO, NU, NTHETA)))
    # mean perpendicular and parallel energies (keV)
    put('wperp', 'd', ('tdim', 'gen_species_dim', 'rdim'), ti[None, None, :])
    put('wpar', 'd', ('tdim', 'gen_species_dim', 'rdim'), 0.5 * ti[None, None, :])
