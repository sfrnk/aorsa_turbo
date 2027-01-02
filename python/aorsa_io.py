"""Reads the results of AORSA2D: aorsa2d.nc, and the quasilinear coefficients for CQL3D.

    from aorsa_io import Run
    run = Run('path/of/the/run')       # the directory, or the file
    m = run.mode(0)                    # first toroidal mode. run.total(phi=0.): sum of all modes
    m['bmod']                          # any variable of the file (doc/outputs.md): an array (R, Z)
    m['ealpha']                        # complex: ealpha_re and ealpha_im of the file
    m['wdot'][:, :, 2]                 # (R, Z, species). run.species: numbers, run.names: names
    m['eplus'], m['btau']              # calculated here, see DERIVED
    run.coefficients(2)                # B, C, E, F of ion species 2

The indices of arrays are in the order of the Fortran code, and that of the modes is gone. Averages
over flux surfaces have the last index n for the space between rhon[n] and rhon[n+1]; run.rho_half
has its middle, and m.average('wdotavg') leaves out the last value, which is outside. Units are SI, and
eV for temperatures. Needs numpy and scipy.
"""
import os
import sys
from functools import cached_property

import numpy as np
from scipy.io import netcdf_file

MU0, EPS0, AMU = 1.26e-6, 8.85e-12, 1.67e-27            # as in the code
PROTON = 1.6e-19

# How the variables of the modes are added. Fields: with the weight and phase of the mode, as they are
# at one toroidal angle. Powers, forces and their averages: averaged over the angle
FIELDS = set('''ealphak ebetak ebk ealpha ebeta eb ex ey ez bxwave bywave bzwave ntilda_e
                xjpx xjpy xjpz xjpxe xjpye xjpze'''.split())
POWERS = set('''redotj wdot fz0 fpsi0 ftheta0 redotjavg wdotavg wdot_ql fz0avg xjprlavg redotjavg_fine
                wdotavg_fine xjprlavg_fine p_redotj p_wdot p_wdot_ql p_antenna p_redotj_edge p_wdot_edge
                p_artificial i_driven xjhat xkhat gpsi_avg kpsi_avg omgexb uzeta utheta'''.split())
ANTENNA = {'xjx', 'xjy', 'xjz'}

IONS = {(1, 1): 'H', (1, 2): 'D', (1, 3): 'T', (2, 3): 'He3', (2, 4): 'He4', (3, 6): 'Li6', (3, 7): 'Li7',
        (4, 9): 'Be', (5, 11): 'B', (6, 12): 'C', (7, 14): 'N', (8, 16): 'O', (10, 20): 'Ne', (18, 40): 'Ar'}


class Run:
    """One run: the file aorsa2d.nc and the coefficients next to it"""

    def __init__(self, path='.'):
        name = os.path.join(path, 'aorsa2d.nc') if os.path.isdir(path) else path
        if not os.path.exists(name):
            sys.exit(f'{os.path.basename(sys.argv[0])}: no file {name}')
        self.file, self.path = name, os.path.dirname(name) or '.'
        try:
            self._nc = netcdf_file(name, 'r', mmap=False)
        except TypeError:
            sys.exit(f'{name} is not a netCDF file')
        self._vars = self._nc.variables
        if 'rhon' not in self._vars or 'nphi' not in self._vars:
            sys.exit(f'{name} is not an output file of AORSA2D, or the run stopped early')
        self._cache = {}
        self.nmode = self._nc.dimensions['mode']
        self.nphi = [int(n) for n in np.atleast_1d(self['nphi'])]
        self.species = [int(s) for s in self['species']]
        self.names = self._names()
        self.eqtype = self.attribute('eqtype')
        self.mirror = self.eqtype == 'mirror'

    def __contains__(self, name):
        return name in self._vars or name + '_re' in self._vars

    def __getitem__(self, name):
        """The whole variable. The last index is that of the mode, if it has one"""
        if name not in self._cache:
            if name in self._vars:
                a = self._vars[name]
                if a.typecode() == 'c':
                    a = [b''.join(s).decode(errors='replace').rstrip() for s in a[:]]
                else:
                    a = np.array(a[...]).T.astype(int if a.typecode() in 'ih' else float)
            elif name + '_re' in self._vars:
                re = np.array(self._vars[name + '_re'][...], float).T
                a = np.empty(re.shape, complex)                  # keeps -0., which decides the branch of a root
                a.real, a.imag = re, np.array(self._vars[name + '_im'][...]).T
            else:
                raise KeyError(f'{self.file} has no {name}')
            self._cache[name] = a[()] if isinstance(a, np.ndarray) and a.ndim == 0 else a
        return self._cache[name]

    def variable(self, name):
        """The variable of the file itself, for its dimensions and attributes"""
        return self._vars[name if name in self._vars else name + '_re']

    def by_mode(self, name):
        return 'mode' in self.variable(name).dimensions

    def text(self, name, attribute):
        """long_name or units of a variable"""
        s = getattr(self.variable(name), attribute, b'').decode()
        return s.replace('real part: ', '')

    def attribute(self, name):
        return getattr(self._nc, name, b'').decode()

    def variables(self):
        """Names of all variables, complex ones once"""
        return [n[:-3] if n.endswith('_re') else n for n in self._vars if not n.endswith('_im')]

    def _names(self):
        """Names of the species, with their number if two have the same"""
        names = []
        for s, q, m in zip(self.species, self['charge'], self['mass']):
            z, a = round(q/PROTON), round(m/AMU)
            names.append('e' if s == 0 else IONS.get((z, a), f'A={a},Z={z}'))
        return [n if names.count(n) == 1 else f'{n} ({s})' for n, s in zip(names, self.species)]

    def inputs(self):
        """All inputs of the run with their values as text: {name: 'values'}"""
        out, name = {}, None
        for line in self['namelist'][1:]:
            if '=' in line.split("'")[0].split('"')[0]:
                name, line = line.split('=', 1)
                name = name.strip().lower()
                out[name] = ''
            if name:
                out[name] += line.strip()
        return {k: v.strip(' ,').strip() for k, v in out.items()}

    # --- grids ---

    @property
    def R(self):
        return self['R']

    @property
    def Z(self):
        return self['Z']

    @cached_property
    def rho_half(self):
        r = self['rhon']
        return (r[1:] + r[:-1])/2

    @property
    def jmid(self):
        """Index in Z of the midplane, from 0"""
        return int(self['jmid']) - 1

    def index(self, species):
        """Index in arrays of the species with this number (0 electrons) or name. None if not there"""
        if species in self.names:
            return self.names.index(species)
        return self.species.index(species) if species in self.species else None

    # --- results ---

    def mode(self, k=0):
        """Results of toroidal mode k, from 0"""
        if not -self.nmode <= k < self.nmode:
            sys.exit(f'{self.file} has the modes 0 to {self.nmode - 1}')
        return Result(self, k % self.nmode)

    def total(self, phi=0.):
        """Sum over the toroidal modes, the fields at the toroidal angle phi"""
        return Result(self, None, phi)

    def results(self):
        """The sum over the modes, or the only mode"""
        return self.total() if self.nmode > 1 else self.mode(0)

    @cached_property
    def weights(self):
        """Factors of the fields of each mode in the sum, without the phase"""
        if 'mode_weight' not in self:
            return np.ones(self.nmode)
        return np.atleast_1d(self['mode_weight'])*np.sqrt(float(self['sum_scale']))

    def coefficients(self, species):
        """Quasilinear coefficients of an ion species, sum over the modes. None if there is no file"""
        name = os.path.join(self.path, f'out_cql3d.coef{species}')
        return Coefficients(name) if os.path.exists(name) else None


class Result:
    """Results of one toroidal mode, or of the sum (k = None)"""

    def __init__(self, run, k, phi=0.):
        self.run, self.k, self.phi = run, k, phi
        self._cache = {}
        self.title = f'n = {run.nphi[k]}' if k is not None else f'sum of {run.nmode} toroidal modes'

    def __contains__(self, name):
        return name in DERIVED or name in self.run

    def __getitem__(self, name):
        if name not in self._cache:
            self._cache[name] = DERIVED[name](self) if name in DERIVED else self._read(name)
        return self._cache[name]

    def _read(self, name):
        run = self.run
        a = run[name]
        if not run.by_mode(name):
            if self.k is None and name in ANTENNA:
                a = a*np.sum(run.weights*np.exp(1j*np.array(run.nphi)*self.phi))
            return a
        a = np.asarray(a)
        if self.k is not None:
            return a[..., self.k]
        if name in FIELDS:
            return a @ (run.weights*np.exp(1j*np.array(run.nphi)*self.phi))
        if name in POWERS:
            return a @ np.abs(run.weights)**2
        return a[..., 0]

    def average(self, name):
        """Average over flux surfaces at run.rho_half: (rho) or (rho, species)"""
        return self[name][:-1]

    def integral(self, name, by='dvol'):
        """Integral of an average over the volume, up to run['rhon']. by='darea': over the area"""
        f, dv = self[name], self.run[by]
        part = (f.T*dv).T[:-1]
        return np.concatenate([np.zeros_like(part[:1]), np.cumsum(part, 0)])

    def volume_integral(self, f, where=None):
        """Integral of an array (R, Z) over the whole torus"""
        run = self.run
        dv = 2*np.pi*run.R*(run.R[1] - run.R[0])*(run.Z[1] - run.Z[0])
        return float(np.sum((f if where is None else np.where(where, f, 0.)).T*dv))

    def midplane(self, name):
        """Values along R at the height of the magnetic axis"""
        return self[name][:, self.run.jmid]

    def resonance(self, species, harmonic=1):
        """Frequency over the cyclotron frequency and the harmonic: 1 at the resonance"""
        run, i = self.run, self.run.index(species)
        with np.errstate(divide='ignore'):
            return run['omgrf']*run['mass'][i]/(abs(run['charge'][i])*run['bmod']*harmonic)

    def on_surfaces(self, f):
        """An array (R, Z) on the grid (rhon, thetam), 0 outside of the grid"""
        run = self.run
        return bilinear(f, (run['R_flux'] - run.R[0])/(run.R[1] - run.R[0]),
                        (run['Z_flux'] - run.Z[0])/(run.Z[1] - run.Z[0]))

    def from_surfaces(self, f):
        """An array (rhon, thetam) on the grid (R, Z), 0 beyond the last surface"""
        r, t = self.run['rhon'], self.run['thetam']
        return bilinear(f, self['rho']/(r[1] - r[0]), self['theta']/(t[1] - t[0]))

    def at_rho(self, avg, limit=None):
        """A function of rhon at the points (R, Z), 0 outside of the plasma"""
        r, rho = self.run['rhon'], self['rho']
        edge = np.sqrt(self.run['psilim']) if limit is None else limit
        return np.where((rho <= edge) & (rho < r[-1] + r[1]), np.interp(rho, r, avg), 0.)

    def lab(self, a, b, c):
        """R, Z and phi components of a vector with the components alpha, beta and along B"""
        x, y, z = (self[n] for n in ('bxn', 'byn', 'bzn'))
        s = np.sqrt(1 - x**2)
        return (s*a + x*c, -x*y/s*a + z/s*b + y*c, -x*z/s*a - y/s*b + z*c)


def bilinear(f, x, y):
    """f at the points x, y, which are indices from 0. Below 0 it is symmetric, beyond the end 0"""
    x, y = np.abs(x), np.abs(y)
    nx, ny = f.shape
    ok = (x < nx - 1 + 1e-6) & (y < ny - 1 + 1e-6)
    i, j = (np.clip(a.astype(int), 0, n - 2) for a, n in ((x, nx), (y, ny)))
    u, v = x - i, y - j
    g = (f[i, j]*(1 - u)*(1 - v) + f[i+1, j]*u*(1 - v) + f[i, j+1]*(1 - u)*v + f[i+1, j+1]*u*v)
    return np.where(ok, g, 0.)


def poynting(m):
    """Poynting vector along R, Z and phi (W/m2)"""
    e, b = [np.conj(m[n]) for n in ('ex', 'ey', 'ez')], [m[n] for n in ('bxwave', 'bywave', 'bzwave')]
    return [(e[k]*b[l] - e[l]*b[k]).real/(2*MU0) for k, l in ((2, 1), (0, 2), (1, 0))]


# Calculated from the variables of the file: name: function of the Result
DERIVED = {
    'eplus': lambda m: np.sqrt(.5)*(m['ealpha'] + 1j*m['ebeta']),         # left-handed: ions at l = 1
    'eminus': lambda m: np.sqrt(.5)*(m['ealpha'] - 1j*m['ebeta']),
    'btau': lambda m: np.hypot(m['bxn'], m['byn']),                       # poloidal B over B
    'bzeta': lambda m: m['bzn'],
    'bx': lambda m: m['bxn']*m['bmod'],
    'by': lambda m: m['byn']*m['bmod'],
    'bz': lambda m: m['bzn']*m['bmod'],
    'bratio': lambda m: np.minimum(m['bmod_mid']/m['bmod'], 1.),
    'pressure': lambda m: m['density'][..., 1]*m['temperature'][..., 1]*PROTON,
    'redotj_sum': lambda m: m['redotj'].sum(-1),
    'wdot_sum': lambda m: m['wdot'].sum(-1),
    'divq': lambda m: m['redotj_sum'] - m['wdot_sum'],                    # flux of kinetic energy
    'xjp_lab': lambda m: m.lab(m['xjpx'], m['xjpy'], m['xjpz']),          # (R, Z, phi)
    'xjpe_lab': lambda m: m.lab(m['xjpxe'], m['xjpye'], m['xjpze']),
    'edotj': lambda m: .5*(np.conj(m['ealpha'])*m['xjpx'] + np.conj(m['ebeta'])*m['xjpy']
                           + np.conj(m['eb'])*m['xjpz']).real,            # at one toroidal angle
    'poynting': poynting,
    'xkperp_cold': lambda m: np.sqrt(m['xkperp_cold2']),
    'ipsi': lambda m: m['bpol_R'] if m.run.mirror else m.run.R[:, None]*m['bz'],
    'bpol_R': lambda m: m.run.R[:, None]*m['btau']*m['bmod'],
}


class Coefficients:
    """Quasilinear coefficients B, C, E and F in the format CQLRDC01 of CQL3D_turbo (cgs units, divided
    by the density): arrays (u_perp, u_par, rho). vc is the velocity for u = 1 in cm/s"""

    def __init__(self, name):
        with open(name, 'rb') as f:
            if f.read(8) != b'CQLRDC01':
                sys.exit(f'{name} does not have the format CQLRDC01')
            n_perp, n_par, n_rho, _ = np.fromfile(f, '<i4', 4)
            self.vc, self.upar_min, self.upar_max = np.fromfile(f, '<f8', 3)
            self.rho, self.uperp, self.upar = (np.fromfile(f, '<f8', n) for n in (n_rho, n_perp, n_par))
            a = np.fromfile(f, '<f8', 4*n_perp*n_par*n_rho).reshape((n_perp, n_par, n_rho, 4), order='F')
        self.B, self.C, self.E, self.F = (a[..., k] for k in range(4))

    def at(self, name, rho):
        """B, C, E or F at rho: array (u_par, u_perp). The values of the code are averages between two
        surfaces, the last one is outside of the plasma"""
        a, r = getattr(self, name), (self.rho[1:] + self.rho[:-1])/2
        k = int(np.clip(np.searchsorted(r, rho) - 1, 0, len(r) - 2))
        w = np.clip((rho - r[k])/(r[k+1] - r[k]), 0., 1.)
        return ((1 - w)*a[..., k] + w*a[..., k+1]).T
