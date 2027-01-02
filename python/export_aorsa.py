#!/usr/bin/env python3
"""Files for other programs, made from the results of AORSA2D in aorsa2d.nc.

  export_aorsa.py vtk   [RUN] [-o DIR]     for ParaView and VisIt
  export_aorsa.py mcgo  [RUN] [-o DIR]     bharvey_3d: fields of each toroidal mode, for MCGO
  export_aorsa.py naoto [RUN] [-o DIR]     naoto_2d: fields and electron density, synthetic diagnostic

RUN is the directory of the run (default: this one) or the file. The files go to DIR (default: the
directory of the run). Until 2027 the code wrote them itself. Needed: numpy, scipy.

vtk (legacy format, binary):
  Efield_2D.vtk     fields, absorbed power, profiles and resonances in the poloidal plane
  Bfield_2D.vtk     B, as components and as a vector
  Poynting_2D.vtk   Poynting vector, antenna current
  Eb_spectrum.vtk   Fourier modes of E
  capd.vtk          determinant of the dispersion relation
  E_sum_3D.vtk      with several toroidal modes: their sum on a grid of R, Z and phi
  Bql_avg_2D.vtk, Cql_avg_2D.vtk, E_kicks_2D.vtk, f_cql_3D.vtk    with a distribution of CQL3D
With several toroidal modes the files in the poloidal plane are for their sum at the angle --angle, or
for one of them with --mode.

mcgo: with several modes also bharvey2_3d, their factors in the sum.
naoto: with several modes also naoto, the sum on a grid of R, Z and phi.
"""
import argparse
import os

import numpy as np

from aorsa_io import PROTON, Run

NPHI = 200                                                  # toroidal angles in the files with the sum


class Vtk:
    """Legacy VTK file, binary: 4-byte reals, big endian"""

    def __init__(self, name, title, *axes):
        self.f, self.shape = open(name, 'wb'), tuple(len(a) for a in axes)
        self.name = name
        self.text('# vtk DataFile Version 3.0', title, 'BINARY', 'DATASET RECTILINEAR_GRID',
                  'DIMENSIONS ' + ' '.join(str(n) for n in (*self.shape, 1)[:3]))
        for axis, a in zip('XYZ', [*axes, np.zeros(1)][:3]):
            self.text(f'{axis}_COORDINATES {len(a)} float')
            self.reals(a)
        self.text(f'POINT_DATA {np.prod(self.shape)}')

    def text(self, *lines):
        self.f.write(('\n'.join(lines) + '\n').encode())

    def reals(self, a):
        self.f.write(np.asarray(a).astype('>f4').tobytes(order='F') + b'\n')

    def scalar(self, name, a):
        assert np.shape(a) == self.shape, name
        self.text(f'SCALARS {name} float 1', 'LOOKUP_TABLE default')
        self.reals(a)

    def vector(self, name, *parts):
        self.text(f'VECTORS {name} float')
        self.reals(np.stack([np.broadcast_to(p, self.shape) for p in parts]))

    def close(self):
        self.f.close()
        print(self.name)


def vtk(run, m, where):
    def new(name, title, *axes):
        return Vtk(os.path.join(where, name), title, *axes)
    R, Z = run.R, run.Z
    f = new('Efield_2D.vtk', 'AORSA2D, ' + m.title, R, Z)
    f.scalar('Real_E_alpha', m['ealpha'].real)
    f.scalar('Imag_E_alpha', m['ealpha'].imag)
    f.scalar('Real_E_beta', m['ebeta'].real)
    f.scalar('Imag_E_beta', m['ebeta'].imag)
    for name, label in (('acold', 'Acold'), ('bcold', 'Bcold'), ('ccold', 'Ccold')):
        f.scalar(label, m[name].real)
    f.scalar('Real_eb', m['eb'].real)
    f.scalar('Imag_eb', m['eb'].imag)
    for name, what in (('redotj', 'redotj'), ('wdot', 'wdot')):
        f.scalar('redotj' if name == 'redotj' else 'wdot_tot', m[what + '_sum'])
        for i, s in enumerate(run.species):
            f.scalar(f"{name}{'e' if s == 0 else str(s) if name == 'redotj' else f'i{s}'}", m[what][..., i])
    f.scalar('rho', m['rho'])
    f.scalar('fz0', m['fz0'].sum(-1))
    f.scalar('mod_eb', abs(m['eb']))
    f.scalar('mod_e', np.sqrt(sum(abs(m[n])**2 for n in ('ealpha', 'ebeta', 'eb'))))
    for n in ('eplus', 'eminus'):
        f.scalar('mod_' + n, abs(m[n]))
        f.scalar('re_' + n, m[n].real)
        f.scalar('im_' + n, m[n].imag)
    for n in ('omgexb', 'uzeta', 'fpsi0', 'ftheta0'):
        f.scalar(n, np.nan_to_num(m[n]))
    f.scalar('ntilda_e_real', m['ntilda_e'].real/1e19)
    f.scalar('divq', m['divq'])
    for s in run.species[1:3]:
        f.scalar(f'reomg{s}', m.resonance(s))
    for n in ('fast', 'slow'):
        f.scalar(f'Re_kperp2_{n}', m['xkperp2_' + n].real)
        f.scalar(f'Im_kperp2_{n}', m['xkperp2_' + n].imag)
    f.scalar('xkprl_a', m['xkprl_ono'])
    f.scalar('Re_P_a', m['p_ono'].real)
    f.scalar('xn', m['density'][..., 0]/1e19)
    f.scalar('xkte', m['temperature'][..., 0])
    f.close()

    f = new('Bfield_2D.vtk', 'Equilibrium magnetic field', R, Z)
    for n in ('x', 'y', 'z'):
        f.scalar('B' + n, m['b' + n])
    f.vector('B_vector', m['bx'], m['by'], 0.)
    f.close()
    f = new('Poynting_2D.vtk', 'Poynting vector', R, Z)
    for n, s in zip(('Spx', 'Spy', 'Spz'), m['poynting']):
        f.scalar(n, s)
    for n in ('x', 'y', 'z'):
        f.scalar('abs_jant' + n, abs(m['xj' + n]))
    f.close()
    f = new('Eb_spectrum.vtk', 'Fourier modes of E', run['kx'], run['ky'])
    for label, n in (('Eb_spectrum', 'ebk'), ('Ex_spectrum', 'ealphak'), ('Ey_spectrum', 'ebetak')):
        f.scalar(label, abs(m[n]))
    f.close()
    f = new('capd.vtk', 'Dispersion relation', R, run['kx'])
    f.scalar('capd', m['capd']*1e-15)
    f.scalar('xkb', m['xkb'])
    f.close()
    if run.nmode > 1:
        phi, modes = torus(run)

        def all_angles(n):
            return np.stack([q[n] for q in modes], -1)
        f = new('E_sum_3D.vtk', 'Sum of the toroidal modes', R, Z, phi)
        e = [all_angles(n) for n in ('ealpha', 'ebeta', 'eb')]
        f.scalar('redotj', all_angles('edotj'))
        f.scalar('mod_E_sum', np.sqrt(sum(abs(a)**2 for a in e)))
        f.scalar('ealpha_sum_mod', abs(e[0]))
        f.scalar('ealpha_sum_real', e[0].real)
        f.scalar('ealpha_sum_imag', e[0].imag)
        f.scalar('rho_sum', np.repeat(m['rho'][..., None], NPHI, -1))
        f.scalar('ntilda_real', all_angles('ntilda_e').real/1e20)
        f.scalar('xjmod_sum', np.sqrt(sum(abs(all_angles(n))**2 for n in ('xjx', 'xjy', 'xjz'))))
        # components along R, phi and Z, as always in this file
        f.vector('B_3d_vector', *(np.repeat(m[n][..., None], NPHI, -1) for n in ('bx', 'bz', 'by')))
        s = np.stack([np.stack(q['poynting']) for q in modes], -1)
        f.vector('Sp_3d_vector', s[0], s[2], s[1])
        f.close()
    velocity_space(run, new)


def velocity_space(run, new):
    """Distribution and coefficients of the last species with a distribution of CQL3D"""
    done = [s for s in run.species if f'cql{s}_f' in run]
    if not done:
        return
    s = done[-1]
    rho, grid = run[f'cql{s}_rho'], (run['upara'], run['uperp'])
    f = new('f_cql_3D.vtk', 'Distribution function of CQL3D', *grid, rho)
    f.scalar('f_cql_cart', run[f'cql{s}_fcart'].transpose(1, 0, 2))
    f.close()
    c = run.coefficients(s)
    if c is None:
        return
    surfaces = [rho[min(k*max(1, len(rho)//6), len(rho) - 1)] for k in range(6)]
    for name, file, label, unit in (('B', 'Bql_avg_2D.vtk', 'bqlavg', 1e36), ('C', 'Cql_avg_2D.vtk', 'cqlavg', 1e26)):
        f = new(file, 'Quasilinear coefficient ' + name, *grid)
        for k, r in enumerate(surfaces):
            f.scalar(f'{label}_psi{k+1}', c.at(name, r)/unit)
        f.close()
    i = run.index(s)
    k = min(int(np.sqrt(2e3*PROTON/run['mass'][i])*100/c.vc/(c.uperp[1] - c.uperp[0])) + 1, len(c.uperp) - 1)
    f = new('E_kicks_2D.vtk', 'Energy kicks (eV) for 1 keV', c.upar, c.rho)
    f.scalar('E_kick_2d', run['mass'][i]/PROTON*np.sqrt(2.*np.maximum(c.B[k], 0.)/(abs(c.upar[:, None] + .001)*c.vc))*1e-4)
    f.close()


def torus(run):
    """Toroidal angles, and the sum of the modes at each"""
    phi = np.arange(NPHI)*2*np.pi/NPHI
    return phi, [run.total(p) for p in phi]


class Text:
    """Text file with the formats (1p, 6e12.4) and (10i10)"""

    def __init__(self, name):
        self.f, self.name = open(name, 'w'), name

    def reals(self, *values):
        for a in values:
            a = np.asarray(a).ravel(order='F')
            if np.iscomplexobj(a):
                a = np.column_stack([a.real, a.imag]).ravel()
            text = ['%12.4E' % x for x in a]
            self.f.writelines(''.join(text[k:k+6]) + '\n' for k in range(0, len(text), 6))

    def integers(self, *values):
        self.f.writelines(''.join('%10d' % n for n in values[k:k+10]) + '\n' for k in range(0, len(values), 10))

    def close(self):
        self.f.close()
        print(self.name)


def mcgo(run, m, where):
    f = Text(os.path.join(where, 'bharvey_3d'))
    f.integers(len(run.R), len(run.Z))
    f.reals(run.R, run.Z, run['psilim'], run['rho'])
    f.integers(run.nmode)
    f.integers(*run.nphi)
    for k in range(run.nmode):
        q = run.mode(k)
        f.reals(*(q[n] for n in ('eplus', 'eminus', 'eb', 'ex', 'ey', 'ez', 'bxwave', 'bywave', 'bzwave', 'xjpx', 'xjpy', 'xjpz')))
    f.close()
    if run.nmode > 1:
        xi0, xlt = 57.385758, float(run.inputs()['xlt'])     # antenna current of each mode, width of a strap
        f = Text(os.path.join(where, 'bharvey2_3d'))
        f.reals([xi0, xlt])
        for k, (n, w) in enumerate(zip(run['antenna_n'], run['antenna_weight'])):
            f.f.write(f'{k + 1:10d}{n:10d}' + ''.join('%12.4E' % x for x in ((w*xlt/xi0).real, (w*xlt/xi0).imag, abs(w)**2)) + '\n')
        f.close()


def naoto(run, m, where):
    f = Text(os.path.join(where, 'naoto_2d'))
    f.integers(len(run.R), len(run.Z), run.nphi[-1] if m.k is None else run.nphi[m.k])
    f.reals(run.R, run.Z)
    q = run.mode(-1) if m.k is None else m                   # with several modes: the last one
    f.reals(*(q[n] for n in ('ealpha', 'ebeta', 'eb', 'xjpxe', 'xjpye', 'xjpze')), *q['xjpe_lab'], q['ntilda_e'])
    f.close()
    if run.nmode > 1:
        phi, modes = torus(run)
        f = Text(os.path.join(where, 'naoto'))
        f.integers(len(run.R), len(run.Z), NPHI)
        f.reals(run.R, run.Z, phi)
        for n in ('ealpha', 'ebeta', 'eb', 'ntilda_e'):
            f.reals(np.stack([a[n] for a in modes], -1))
        f.close()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = {'vtk': vtk, 'mcgo': mcgo, 'naoto': naoto}
    p.add_argument('command', choices=commands)
    p.add_argument('run', nargs='?', default='.', help='directory of the run, or its file aorsa2d.nc')
    p.add_argument('-o', '--output', metavar='DIR', help='directory for the files (default: that of the run)')
    p.add_argument('--mode', type=int, help='only this toroidal mode, from 0 (default: the sum)')
    p.add_argument('--angle', type=float, default=0., help='toroidal angle for the fields of the sum, in degrees')
    args = p.parse_args(argv)
    run = Run(args.run)
    m = run.total(np.radians(args.angle)) if run.nmode > 1 and args.mode is None else run.mode(args.mode or 0)
    where = args.output or run.path
    os.makedirs(where, exist_ok=True)
    commands[args.command](run, m, where)


if __name__ == '__main__':
    main()
