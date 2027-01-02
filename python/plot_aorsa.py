#!/usr/bin/env python3
"""Plots of an AORSA2D run, from its file aorsa2d.nc, in one PDF.

  plot_aorsa.py [RUN] [-o aorsa2d.pdf] [--pages wave,absorption] [--mode 0] [--angle 90]
  plot_aorsa.py [RUN] --summary [-o summary.png]          only the first page, PDF or PNG
  plot_aorsa.py [RUN] --movie eb.gif [--field eb]         a field in the course of one period

RUN is the directory of the run (default: this one) or the file. With several toroidal modes the
plots are for their sum, the fields at the toroidal angle --angle. --mode K: only mode K, from 0.
Needed: numpy, scipy, matplotlib.

Pages (--pages), always in this order:
  summary      fields, absorbed power by species
  power        E*.J, wdot and the power from the quasilinear coefficients, for each species
  equilibrium  flux surfaces, q, B, field line, profiles of density and temperature, k_phi
  averages     flux surface averages: density, temperature, volume, power, current, force
  flow         flows driven by the wave
  midplane     power, B, q and force in the midplane
  cold         cold plasma: k_perp, cutoffs, resonances; antenna current
  wave         fields E in the poloidal plane and in the midplane, electron current
  absorption   power density by species, dispersion relation
  spectrum     Fourier modes of E, to judge the number of modes
  modulus      |E|, E+ and E-, Poynting vector
  fine         averages on a finer grid in theta and rho, a check of those above
  velocity     with a distribution of CQL3D: f, coefficients B, C, E and F, energy kicks
  wave_b       B and density of the wave, forces, pressure
  surfaces     E+, E- and k_perp as a function of rho and theta
  dispersion   k_perp of the slow and the fast wave
  modes        with several toroidal modes: their weights and powers, fields against phi
  derivatives  derivatives of B (only if named: --pages derivatives)

Panels are left out if all values are zero. To add a page: write a generator that yields Page
objects and enter it in PAGES. Pages are built as plain data first and drawn by draw_page, so the
numbers can be checked without looking at pictures. aorsa_post.py shows the same curves in the terminal.
"""
import argparse
import os
import sys
import warnings

import numpy as np

from aorsa_io import EPS0, PROTON, Run

# Colors, as in the plots of CQL3D_turbo: curves in this fixed order, species by their number (0
# electrons); one hue for magnitudes; two, with gray at zero, for signed values
CURVES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
RAMP = ['#ffffff', '#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e', '#082348']
SIGNED = ['#0f4a96', '#257de0', '#9dc8f7', '#ececea', '#f6a9a5', '#ec4647', '#a32a2b']
TEXT, TEXT2, GRID, ANTENNA = '#191919', '#666666', '#e4e4e2', '#008a17'
SOLID, DASHED, DOTTED = '-', (0, (4, 2)), (0, (1, 1.5))


class Panel:
    """One plot, as data. curves: (x, y, label, options), with the options of matplotlib and color as an
    index of CURVES. field: (x, y, z) with z(x, y). lines: contour lines (x, y, z, levels, options).
    bars: (name, color, [(label, value), ...])"""

    def __init__(self, title='', xlabel='', ylabel='', **kw):
        self.title, self.xlabel, self.ylabel = title, xlabel, ylabel
        self.curves, self.lines, self.bars, self.field = [], [], [], None
        self.xlim = self.ylim = self.top = None
        self.log = False          # logarithmic vertical axis, or colors
        self.decades = 8
        self.zero = True          # the vertical axis, or the colors, start at 0
        self.aspect = None        # length of 1 in y over that of 1 in x. None: free
        self.unit = ''            # of a field
        self.signed = None        # colors for both signs. None: if the field has them
        self.__dict__.update(kw)

    def add(self, x, y, label='', color=None, **kw):
        y = np.asarray(y, float)
        if np.isfinite(y).any() and np.any(y != 0.):
            self.curves.append((np.asarray(x, float), y, label, dict(kw, color=len(self.curves) if color is None else color)))
        return self

    @property
    def empty(self):
        no_field = self.field is None or not np.any(np.nan_to_num(self.field[2]))
        return no_field and not self.curves and not self.bars and not any(
            np.nanmin(z) < v < np.nanmax(z) for _, _, z, levels, kw in self.lines if kw.get('main') for v in levels)


class Page:
    """Panels, or only text (a list of lines)"""

    def __init__(self, kind, title, panels=(), columns=2, text=None):
        self.kind, self.title, self.columns, self.text = kind, title, columns, text
        self.panels = [p for p in panels if p is not None and not p.empty]


class View:
    """What the pages are made of: the run, the result (one mode or the sum), and the options"""

    def __init__(self, run, args):
        self.run, self.args = run, args
        self.m = run.total(np.radians(args.angle)) if run.nmode > 1 and args.mode is None else run.mode(args.mode or 0)
        self.R, self.Z, self.rho = run.R, run.Z, run['rho']
        self.nh = len(run.rho_half)
        # a long and thin plasma is drawn wider
        shape = (self.Z[-1] - self.Z[0])/(self.R[-1] - self.R[0])
        self.stretch = 1. if shape < 3. else float(round(shape/1.6))
        self.resonances = self._resonances()

    def color(self, i):
        """Color of the species with index i"""
        return self.run.species[i]

    def _resonances(self):
        """Cyclotron resonances in the plasma, harmonics 1 to 3: (label, Omega l/omega)"""
        found = {}
        for i, s in enumerate(self.run.species):
            if s == 0:
                continue
            for l in (1, 2, 3):
                f = self.m.resonance(s, l)
                inside = f[self.rho < 1.]
                if inside.size and inside.min() < 1. < inside.max():
                    key = round(l*self.run['charge'][i]/self.run['mass'][i]/1e7, 1)
                    found.setdefault(key, ([], f))[0].append(self.run.names[i].split(' ')[0] + (f' {l}' if l > 1 else ''))
        return [(', '.join(dict.fromkeys(names)), f) for names, f in found.values()]

    # --- kinds of panels ---

    def map(self, title, f, unit='', resonances=False, antenna=False, **kw):
        """A quantity in the poloidal plane, with the edge of the plasma"""
        p = Panel(title, 'R (m)' + (f', stretched by {self.stretch:.0f}' if self.stretch > 1. else ''), 'Z (m)',
                  aspect=1./self.stretch, unit=unit, **kw)
        if f is not None:
            p.field = (self.R, self.Z, np.asarray(f, float))
        p.lines.append((self.R, self.Z, self.rho, [1.], dict(color=TEXT, width=.8)))
        if resonances:
            for label, g in self.resonances:
                p.lines.append((self.R, self.Z, g, [1.], dict(color=TEXT, width=.8, style='--', label=label)))
        j = np.sqrt(sum(abs(self.run[n])**2 for n in ('xjx', 'xjy', 'xjz')))
        if antenna and j.max() > 0.:
            p.lines.append((self.R, self.Z, j, [.3*j.max()], dict(color=ANTENNA, width=1.)))
        return p

    def wave(self, title, f, unit='V/m'):
        return self.map(title, f, unit, resonances=True, antenna=True)

    def levels(self, title, f, levels, label=None, color=TEXT):
        """Contour lines at some values"""
        p = self.map(title, None)
        p.lines.append((self.R, self.Z, f, levels, dict(color=color, width=.9, main=True, label=label)))
        return p

    def line(self, title, ylabel, y, x=None, xlabel='rho', **kw):
        """One curve against rho. Averages are at the middle between the flux surfaces"""
        x = (self.run.rho_half if len(y) == self.nh else self.run['rhon']) if x is None else x
        return Panel(title, xlabel, ylabel, **kw).add(x, y)

    def cut(self, title, ylabel, f, j=None, **kw):
        """Values along R in the midplane: real and imaginary part, or one curve"""
        f = f[:, self.run.jmid if j is None else j]
        p = Panel(title, 'R (m)', ylabel, xlim=self.args.zoom, **kw)
        if not np.iscomplexobj(f):
            return p.add(self.R, f)
        return p.add(self.R, f.real, 'real', 0).add(self.R, f.imag, 'imaginary', 1)

    def by_species(self, title, ylabel, y, x=None, xlabel='rho', only=None, **kw):
        """One curve for each species: y(x, species)"""
        x = (self.run.rho_half if len(y) == self.nh else self.run['rhon']) if x is None else x
        p = Panel(title, xlabel, ylabel, **kw)
        for i, name in enumerate(self.run.names):
            if only is None or i in only:
                p.add(x, y[:, i], name, self.color(i))
        return p


def part(z, name):
    return [(f'Re {name}', z.real), (f'Im {name}', z.imag)]


# --- pages ---

def summary_page(v):
    """Fields and powers on one page. draw_summary has the layout"""
    m, run = v.m, v.run
    maps = [v.wave('Fast wave, Re E-', m['eminus'].real), v.wave('Left-handed field, |E+|', abs(m['eplus'])),
            v.wave('Power density, E*.J', m['redotj_sum'], 'W/m3')]
    profile = Panel('Power density on the flux surfaces', 'rho', 'W/m3')
    bars = Panel('Absorbed power', 'W', '')
    same = {}                                   # ions of the same kind are added here
    for i, name in enumerate(run.names):
        same.setdefault(name.split(' ')[0], []).append(i)
    for name, k in same.items():
        for what, label, style in (('redotjavg', 'E*.J', SOLID), ('wdotavg', 'wdot', DASHED)):
            profile.add(run.rho_half, m.average(what)[:, k].sum(-1), f'{name}, {label}', v.color(k[0]), linestyle=style)
        bars.bars.append((name, v.color(k[0]), [(label, m[what][k].sum()) for what, label in
                                                (('p_redotj', 'E*.J'), ('p_wdot', 'wdot')) if np.any(m[what])]))
    yield Page('summary', headline(v), [*maps, profile, bars])


def headline(v):
    run, m = v.run, v.m
    grid = f"{len(run['kx'])} x {len(run['ky'])} modes"
    return f"{m.title}, {run['freq']/1e6:.4g} MHz, B0 = {abs(run['b0']):.3g} T, {m['p_redotj'].sum():.3g} W, {grid}"


def power_pages(v):
    """Comparison of E*.J, wdot and the quasilinear coefficients"""
    m, run = v.m, v.run
    kinds = [('redotjavg', 'E*.J', SOLID), ('wdotavg', 'wdot', DASHED), ('wdot_ql', 'B and C', DOTTED)]
    average, integral = [], []
    for i, name in enumerate(run.names):
        a = Panel(f'{name}: power density', 'rho', 'W/m3')
        b = Panel(f'{name}: power inside rho', 'rho', 'W')
        for what, label, style in kinds:
            a.add(run.rho_half, m.average(what)[:, i], label, v.color(i), linestyle=style)
            b.add(run['rhon'], m.integral(what)[:, i], label, v.color(i), linestyle=style)
        average += [a]
        integral += [b]
    yield Page('power', 'Absorbed power by species: E*.J, wdot and quasilinear coefficients B and C', text=power_table(v))
    yield Page('power', 'Power density on the flux surfaces', average, 3)
    yield Page('power', 'Power inside the flux surface', integral, 3)
    yield Page('power', 'Differences between the methods', [
        v.by_species('wdot - E*.J', 'W/m3', m.average('wdotavg') - m.average('redotjavg')) if np.any(m['wdot']) else None,
        v.by_species('wdot - E*.J, inside rho', 'W', m.integral('wdotavg') - m.integral('redotjavg'))
        if np.any(m['wdot']) else None,
        v.by_species('B and C - wdot', 'W/m3', m.average('wdot_ql') - m.average('wdotavg')) if np.any(m['wdot_ql']) else None,
        v.by_species('B and C - wdot, inside rho', 'W', m.integral('wdot_ql') - m.integral('wdotavg'))
        if np.any(m['wdot_ql']) else None])
    maps, total = [], abs(m['p_redotj']).sum() or 1.
    for i, name in enumerate(run.names):
        if np.any(m['wdot'][..., i]) and max(abs(m['p_redotj'][i]), abs(m['p_wdot'][i])) > .01*total:
            a, b = m['redotj'][..., i], m['wdot'][..., i]
            top = percentile(np.concatenate([a[v.rho < 1.], b[v.rho < 1.]]))
            maps += [v.map(f'{name}: E*.J', a, 'W/m3', True, top=top, signed=True),
                     v.map(f'{name}: wdot', b, 'W/m3', True, top=top, signed=True),
                     v.map(f'{name}: E*.J - wdot', a - b, 'W/m3', True, top=top, signed=True)]
    for k in range(0, len(maps), 6):
        yield Page('power', 'E*.J and wdot in the poloidal plane, with the same colors', maps[k:k+6], 3)


def power_table(v):
    """Absorbed power by species, as lines of text"""
    run, m = v.run, v.m
    total = m['p_redotj'].sum() or 1.
    lines = [headline(v), '', f"{'':12}{'E*.J':>13}{'':7}{'wdot':>13}{'':7}{'B and C':>13}",
             f"{'':12}{'W':>13}{'%':>7}{'W':>13}{'%':>7}{'W':>13}{'%':>7}"]

    def row(name, values):
        return f'{name:12}' + ''.join(f'{x:13.4e}{100*x/total:7.2f}' for x in values)
    kinds = ('p_redotj', 'p_wdot', 'p_wdot_ql')
    lines += [row(name, [m[k][i] for k in kinds]) for i, name in enumerate(run.names)]
    lines += [row('sum', [m[k].sum() for k in kinds]), '']
    artificial, antenna = m['p_artificial'], m['p_antenna']
    lines += [row('at rho > 1', [m['p_redotj_edge'], m['p_wdot_edge']]), row('artificial', [artificial]),
              row('antenna', [np.real(antenna)]), '']
    if np.real(antenna):
        lines += [f'(E*.J + artificial)/antenna = {(m["p_redotj"].sum() + artificial)/np.real(antenna):.5f}']
    if np.any(m['i_driven']):
        lines += [f'driven current {m["i_driven"]:.4g} A']
    return lines


def equilibrium_pages(v):
    m, run = v.m, v.run
    half, R, mid = run.rho_half, v.R, run.jmid
    inside = v.rho < 1.
    surfaces = [v.levels('rho, as used for the profiles', run['rho'], np.arange(.1, 1.01, .1), color=CURVES[0]),
                v.levels('rho from the toroidal flux', run['rho_tor'], np.arange(.1, 1.01, .1), color=CURVES[0]),
                v.levels('Normalized poloidal flux', run['rho_pol']**2, np.arange(.1, 1.01, .1), color=CURVES[0])]
    if not run.mirror:
        surfaces += [v.levels('Safety factor', np.where(inside, run['qsafety'], np.nan), [1., 1.5, 2., 2.5, 3., 4., 5.],
                              label='number', color=CURVES[0]),
                     v.levels('Poloidal angle, in steps of 30 degrees', np.where(run['theta'] < 6.2, run['theta'], np.nan),
                              np.arange(0, 12)*np.pi/6, color=CURVES[0])]
    surfaces[0].curves.append((run['R_line'], run['Z_line'], 'field line', dict(color=7, linewidth=.8)))
    yield Page('equilibrium', 'Flux surfaces' + (', red: the field line that was followed last' if len(run['R_line']) else ''),
               surfaces, 5)
    yield Page('equilibrium', 'Magnetic field', [
        v.map('|B|', m['bmod'], 'T', zero=False), v.map('1/|B|', 1./m['bmod'], '1/T', zero=False),
        v.map('|B| at the midplane, same surface', m['bmod_mid'], 'T', zero=False),
        v.map('|B| at the midplane over |B|', m['bratio'], zero=False), v.map('B poloidal/B', m['btau']),
        v.map('B toroidal/B', m['bzeta'], zero=False),
        v.map('Gradient of B along B', np.where(inside, m['gradprlb'], 0.), 'T/m'),
        v.map('R x B_poloidal' if v.run.mirror else 'R x B_toroidal', m['ipsi'], 'T m', zero=False),
        v.map('Integral of B_mid/B dl', m['dldb'], 'm', zero=False)], 3)
    b = Panel('B in the midplane', 'R (m)', 'T', xlim=v.args.zoom)
    for k, (name, label) in enumerate((('bx', 'B_R'), ('by', 'B_Z'), ('bz', 'B_phi'), ('bmod', '|B|'))):
        b.add(R, m.midplane(name), label, k)
    q = m.midplane('qsafety')
    with np.errstate(divide='ignore', invalid='ignore'):
        iota = np.where(abs(q) > 1e-6, 1./q, np.nan)
    hot = inside[:, mid]
    safety = Panel('Safety factor in the midplane', 'R (m)', '', ylim=(0., 1.1*max(1., np.max(q[hot], initial=1.))))
    safety.add(R, q, 'q', 0).add(R, iota, '1/q', 1, linestyle=DASHED).add(R, m.midplane('btau'), 'B_pol/B', 2, linestyle=DOTTED)
    yield Page('equilibrium', 'Magnetic field in the midplane and on the flux surfaces', [
        b, safety if np.any(q) else None,
        v.line('|B| at the midplane', 'T', m.average('bmod_midavg'), zero=False),
        v.line('R x B_poloidal at the midplane', 'T m', m.average('capr_bpol_mid')),
        v.line('I(psi)' if not run.mirror else 'R x B_poloidal', 'T m', run['ipsi_avg'], zero=False),
        v.line('Gradient of B along B', 'T/m', m.average('gradprlb_avg')),
        v.line('Integral of B_mid/B dl', 'm', m.average('dldbavg'))])
    yield from profile_page(v)


def profile_page(v):
    """Density and temperature in the midplane, and at the edge"""
    m, run, R = v.m, v.run, v.R
    n, t = m['density'][:, run.jmid], m['temperature'][:, run.jmid]
    edge = R[v.rho[:, run.jmid] < 1.]
    edge = (edge[-1] - .15*(edge[-1] - edge[0]), min(R[-1], edge[-1] + .15*(edge[-1] - edge[0]))) if len(edge) > 1 else None
    edge = v.args.zoom or edge
    j = abs(run['xjy'][:, run.jmid]).real
    near = (R >= edge[0]) & (R <= edge[1]) if edge else R > 0.
    yield Page('equilibrium', 'Profiles in the midplane', [
        v.by_species('Density', 'm-3', n, R, 'R (m)'), v.by_species('Temperature', 'eV', t, R, 'R (m)'),
        v.by_species('Density at the edge', 'm-3', n, R, 'R (m)', xlim=edge, ylim=(0., 1.05*max(n[near].max(), 1.))),
        v.by_species('Temperature at the edge', 'eV', t, R, 'R (m)', xlim=edge, ylim=(0., 1.05*max(t[near].max(), 1e-3))),
        Panel('Antenna current', 'R (m)', '|J_Z| (A/m2)', xlim=edge).add(R, j),
        Panel('k_phi = n/R', 'R (m)', '1/m', xlim=v.args.zoom).add(R, m['kphi'])])


def average_pages(v):
    m, run = v.m, v.run
    volume = np.append(0., np.cumsum(run['dvol'][:-1]))
    yield Page('averages', 'Flux surface averages: plasma', [
        v.by_species('Density', 'm-3', m.average('density_avg')), v.by_species('Temperature', 'eV', m.average('temperature_avg')),
        v.line('Volume between the surfaces', 'm3', m.average('dvol')), v.line('Volume inside', 'm3', volume),
        v.line('Collisionality nu*', '', m.average('nu_star_avg')),
        v.line('Poloidal viscosity', 'kg/m3/s', m.average('muhat_avg'))])
    yield Page('averages', 'Flux surface averages: wave', [
        v.by_species('E*.J', 'W/m3', m.average('redotjavg')), v.by_species('E*.J, inside rho', 'W', m.integral('redotjavg')),
        v.by_species('wdot', 'W/m3', m.average('wdotavg')), v.by_species('wdot, inside rho', 'W', m.integral('wdotavg')),
        v.by_species('Toroidal force', 'N/m3', m.average('fz0avg')),
        v.line('Toroidal force of all species, inside rho', 'N', m.integral('fz0avg').sum(-1)),
        v.line('Driven current density', 'A/m2', m.average('xjprlavg')),
        v.line('Driven current inside rho', 'A', m.integral('xjprlavg', by='darea'))])


def flow_pages(v):
    m, run = v.m, v.run
    limit = np.where(v.rho < 1., 1., 0.)
    speed = {n: m.at_rho(np.nan_to_num(m[n])) for n in ('gpsi_avg', 'kpsi_avg')}
    maps = [('Toroidal angular speed', speed['gpsi_avg'], '1/s'), ('Poloidal speed/B_pol', speed['kpsi_avg'], 'm/s/T'),
            ('Toroidal velocity', m['uzeta'], 'm/s'), ('Poloidal velocity', m['utheta'], 'm/s'),
            ('Shearing rate of ExB', m['omgexb'], '1/s'), ('Collisionality nu*', m['nu_star'], '')]
    maps = [(t, np.nan_to_num(f)*limit, u) for t, f, u in maps]
    yield Page('flow', 'Flows driven by the wave', [v.map(t, f, u) for t, f, u in maps], 3)
    yield Page('flow', 'Flows driven by the wave: midplane and flux surfaces', [
        *(v.cut(t, u, f) for t, f, u in maps[:5]),
        v.line('Toroidal momentum', 'kg/m2/s', m.average('xjhat')),
        *([] if run.mirror else [v.line('Poloidal momentum', 'kg/m2/s', m.average('xkhat')),
                                 v.line('Poloidal speed/B_pol', 'm/s/T', m.average('kpsi_avg')),
                                 v.line('Toroidal angular speed', '1/s', m.average('gpsi_avg'))])], 3)


def midplane_pages(v):
    m, j, R = v.m, v.run.jmid, v.R
    kw = dict(x=R, xlabel='R (m)', xlim=v.args.zoom)
    yield Page('midplane', 'Midplane', [
        v.by_species('E*.J', 'W/m3', m['redotj'][:, j], **kw), v.by_species('wdot', 'W/m3', m['wdot'][:, j], **kw),
        v.by_species('Toroidal force', 'N/m3', m['fz0'][:, j], **kw), v.cut('rho**2', '', m['rho']**2)])


def cold_pages(v):
    m, run = v.m, v.run
    k2, kp = m['xkperp_cold2'], m['xkperp_cold']
    yield Page('cold', 'Cold plasma: k_perp of the fast wave', [
        v.map(t, f, u, antenna=True) for (t, f), u in zip(part(kp, 'k_perp') + part(k2, 'k_perp**2'), ('1/m', '1/m', '1/m2', '1/m2'))], 4)
    at_z = Panel(f'k_perp**2 at R = {v.R[0]:.3g} m', 'Z (m)', '1/m2').add(v.Z, k2[0].real, 'real', 0).add(v.Z, k2[0].imag, 'imaginary', 1)
    yield Page('cold', 'Cold plasma: k_perp of the fast wave in the midplane',
               [v.cut('k_perp', '1/m', kp), v.cut('k_perp**2', '1/m2', k2), at_z if run.mirror else None])
    ions = [(i, s) for i, s in enumerate(run.species) if s > 0]
    panels = [v.levels('S = n_par**2, slow wave resonance', m['acold'].real, [0.], color=CURVES[7]),
              v.levels('L = n_par**2, cutoff', m['bcold'].real, [0.], color=CURVES[0]),
              v.levels('R = n_par**2, cutoff', m['ccold'].real, [0.], color=CURVES[0]),
              v.levels('S = 0, lower hybrid and ion hybrid resonance', stix_s(v), [0.], color=CURVES[7])]
    done = set()
    for i, s in ions:
        ratio = round(run['charge'][i]/run['mass'][i]/1e7, 1)
        if ratio not in done:
            panels.append(v.levels(f"Cyclotron harmonics of {run.names[i].split(' ')[0]}", m.resonance(s), list(range(1, 16)),
                                   label='number', color=CURVES[v.color(i)]))
        done.add(ratio)
    yield Page('cold', 'Cutoffs and resonances', panels, 4)
    yield Page('cold', 'Antenna current', [v.map(f'{p} J_{c}', f, 'A/m2') for n, c in (('xjx', 'R'), ('xjy', 'Z'), ('xjz', 'phi'))
                                           for p, f in (('Re', m[n].real), ('Im', m[n].imag))], 3)


def stix_s(v):
    """S of the cold plasma with all species"""
    m, run = v.m, v.run
    w2, s = run['omgrf']**2, 1.
    for i in range(len(run.species)):
        q, mass = run['charge'][i], run['mass'][i]
        s = s - m['density'][..., i]*q**2/(EPS0*mass)/(w2 - (q*m['bmod']/mass)**2)
    return s


def wave_pages(v):
    m = v.m
    names = [('ealpha', 'E_alpha'), ('ebeta', 'E_beta'), ('eb', 'E parallel')]
    yield Page('wave', 'Electric field (alpha: mostly along R, beta: across B and alpha)',
               [v.wave(t, f) for n, label in names for t, f in part(m[n], label)], 2 if v.stretch == 1. else 4)
    yield Page('wave', 'Electric field in the midplane', [v.cut(label, 'V/m', m[n]) for n, label in
                                                         names[:2] + [('eplus', 'E+ (left-handed)'), ('eminus', 'E-')] + names[2:]])
    yield Page('wave', 'Electron current', [v.wave(f'Re J_{c}', m[n].real, 'A/m2') for n, c in
                                           (('xjpxe', 'alpha'), ('xjpye', 'beta'), ('xjpze', 'parallel'))], 3)


def absorption_pages(v):
    m, run = v.m, v.run
    for what, label in (('redotj', 'E*.J'), ('wdot', 'wdot')):
        panels = [v.map(name, m[what][..., i], 'W/m3', True) for i, name in enumerate(run.names)]
        yield Page('absorption', f'Power density, {label}', panels + [v.map('all species', m[what + '_sum'], 'W/m3', True)], 3)
    if np.any(m['wdot']):
        yield Page('absorption', 'Flux of kinetic energy', [v.map('Divergence: E*.J - wdot', m['divq'], 'W/m3', True)], 1)
    panels = []
    for n, t in (('capd', 'Dispersion relation: determinant'), ('xkb', 'k parallel')):
        p = Panel(t, 'R (m)', 'k_R (1/m)', field=(v.R, run['kx'], m[n]))
        if n == 'capd':
            p.lines.append((v.R, run['kx'], m[n], [0.], dict(color=TEXT, width=.9)))
        panels.append(p)
    yield Page('absorption', f"Dispersion relation at Z = {float(run.inputs().get('ydisp', 0.)):.3g} m (line: determinant 0)", panels)


def spectrum_pages(v):
    m, run = v.m, v.run
    kx, ky = run['kx'], run['ky']
    names = [('ealphak', 'E_alpha'), ('ebetak', 'E_beta'), ('ebk', 'E parallel')]
    size = {n: abs(m[n]) for n, _ in names}
    yield Page('spectrum', 'Fourier modes of E', [
        Panel(f'|{label}|' + (', logarithmic' if log else ''), 'k_R (1/m)', 'k_Z (1/m)', field=(kx, ky, size[n]), unit='V/m', log=log, decades=5)
        for log in (False, True) for n, label in names], 3)
    cuts = [Panel('k_Z = 0', 'k_R (1/m)', 'V/m', log=True), Panel('k_R = 0', 'k_Z (1/m)', 'V/m', log=True)]
    i0, j0 = np.argmin(abs(kx)), np.argmin(abs(ky))
    shells = Panel('Largest mode at this distance from the center', 'fraction of the largest k', 'V/m', log=True)
    shell = np.maximum(abs(kx)[:, None]/abs(kx).max(), abs(ky)[None, :]/abs(ky).max())
    n = min(len(kx), len(ky))//2
    number = np.ceil(shell*n - 1e-9).astype(int)
    for c, (name, label) in enumerate(names):
        cuts[0].add(kx, size[name][:, j0], label, c)
        cuts[1].add(ky, size[name][i0], label, c)
        top = [size[name][number == k].max() if (number == k).any() else np.nan for k in range(n + 1)]
        shells.add(np.arange(n + 1)/n, top, label, c)
    yield Page('spectrum', 'Fourier modes of E: with enough modes they decay by some decades', [*cuts, shells], 3)


def modulus_pages(v):
    m = v.m
    yield Page('modulus', 'Modulus of E', [v.wave(f'|{t}|', abs(m[n])) for n, t in (
        ('ealpha', 'E_alpha'), ('ebeta', 'E_beta'), ('eb', 'E parallel'), ('eplus', 'E+'), ('eminus', 'E-'))], 3)
    yield Page('modulus', 'Left- and right-handed field', [v.wave(t, m[n].real) for n, t in (
        ('eplus', 'Re E+, left-handed'), ('eminus', 'Re E-'))], 2)
    yield Page('modulus', 'Poynting vector', [v.wave(f'S_{c}', f, 'W/m2') for c, f in zip(('R', 'Z', 'phi'), m['poynting'])], 3)


def fine_pages(v):
    m, run = v.m, v.run
    volume = np.append(0., np.cumsum(run['dvol_fine'][:-1]))
    p = []
    for n, t in (('redotjavg_fine', 'E*.J'), ('wdotavg_fine', 'wdot')):
        p += [v.by_species(t, 'W/m3', m.average(n)), v.by_species(f'{t}, inside rho', 'W', m.integral(n, by='dvol_fine')),
              v.by_species(f'{t} x volume between the surfaces', 'W', (m[n].T*run['dvol_fine']).T[:-1])]
    both = Panel('E*.J, electrons and ions', 'rho', 'W/m3')
    f = m.average('redotjavg_fine')
    both.add(run.rho_half, f[:, 0], 'electrons', 0).add(run.rho_half, f[:, 1:].sum(-1), 'ions', 1)
    yield Page('fine', 'Averages on a finer grid', [
        *p, both, v.line('Driven current density', 'A/m2', m.average('xjprlavg_fine')),
        v.line('Driven current inside rho', 'A', m.integral('xjprlavg_fine', by='darea_fine')),
        v.line('Volume between the surfaces', 'm3', m.average('dvol_fine')), v.line('Volume inside', 'm3', volume)], 3)


def velocity_pages(v):
    run = v.run
    for i, s in enumerate(run.species):
        if f'cql{s}_f' not in run:
            continue
        name, rho = run.names[i], run[f'cql{s}_rho']
        u, nth = run[f'cql{s}_u'], run[f'cql{s}_ntheta']
        theta, f, cart = run[f'cql{s}_theta'], run[f'cql{s}_f'], run[f'cql{s}_fcart']
        wanted = v.args.surfaces or rho[np.linspace(0, len(rho) - 1, 6).astype(int)]
        surfaces = sorted({int(np.argmin(abs(rho - r))) for r in wanted})
        yield Page('velocity', f'{name}: distribution of CQL3D', [
            Panel('Mean energy', 'rho', 'keV').add(rho, run[f'cql{s}_wperp'], 'perpendicular', 0).add(rho, run[f'cql{s}_wpar'], 'parallel', 1)], 1)
        panels = []
        for k in surfaces:
            p = Panel(f'rho = {rho[k]:.3f}', 'u/vc', 'f', log=True, decades=14)
            for c, j in enumerate(np.unique(np.round(np.linspace(0, nth[k] - 1, 7)).astype(int))):
                p.add(u, f[j, :, k], f'{np.degrees(theta[j, k]):.0f} deg', c)
            panels.append(p)
        yield Page('velocity', f'{name}: distribution along the velocity at some pitch angles', panels, 3)
        grid = run['upara'], run['uperp']
        plane = dict(xlabel='u_par/vc', ylabel='u_perp/vc', aspect=1.)
        yield Page('velocity', f'{name}: distribution on the grid of AORSA', [
            Panel(f'rho = {rho[k]:.3f}', field=(*grid, cart[..., k].T), log=True, decades=12, **plane) for k in surfaces], 3)
        co = run.coefficients(s)
        if co is None:
            continue
        for c, unit in (('B', 'cm4/s4 x cm/s'), ('C', ''), ('E', ''), ('F', '')):
            yield Page('velocity', f'{name}: quasilinear coefficient {c} for CQL3D (cgs units)', [
                Panel(f'rho = {rho[k]:.3f}', field=(*grid, co.at(c, rho[k])), **plane) for k in surfaces], 3)

        def kick(b, par):
            """Change of the energy in one pass through the resonance, in eV"""
            return run['mass'][i]/PROTON*np.sqrt(2.*np.maximum(b, 0.)/(abs(par + .001)*co.vc))*1e-4
        yield Page('velocity', f'{name}: energy kick in one pass (eV)', [
            Panel(f'rho = {rho[k]:.3f}', field=(*grid, kick(co.at('B', rho[k]), co.upar[:, None])), unit='eV', **plane) for k in surfaces], 3)
        du = co.uperp[1] - co.uperp[0]
        k = min(int(np.sqrt(2e3*PROTON/run['mass'][i])*100/co.vc/du) + 1, len(co.uperp) - 1)
        energy = .5*run['mass'][i]*(co.uperp[k]*co.vc/100)**2/PROTON
        yield Page('velocity', f'{name}: energy kick for perpendicular energies near 1 keV', [
            Panel(f'E_perp = {energy/1e3:.2f} keV', 'u_par/vc', 'rho', unit='eV', field=(
                co.upar, (co.rho[1:] + co.rho[:-1])/2, kick(co.B[k, :, :-1], co.upar[:, None])))], 1)


def wave_b_pages(v):
    m, inside = v.m, v.rho < 1.
    yield Page('wave_b', 'Magnetic field and electron density of the wave', [
        v.wave('Re B_R', m['bxwave'].real, 'T'), v.wave('Re B_Z', m['bywave'].real, 'T'), v.wave('Re B_phi', m['bzwave'].real, 'T'),
        v.wave('Re electron density', np.where(inside, m['ntilda_e'].real, 0.), 'm-3')], 4)
    third = len(v.Z)//3 - 2
    yield Page('wave_b', 'Magnetic field and electron density of the wave along R', [
        v.cut('B_R in the midplane', 'T', m['bxwave']), v.cut('B_phi in the midplane', 'T', m['bzwave']),
        v.cut('Electron density in the midplane', 'm-3', m['ntilda_e']),
        v.cut(f'Electron density at Z = {v.Z[third]:.3g} m', 'm-3', m['ntilda_e'], third)])
    two = v.run.names[v.run.index(2)] if v.run.index(2) is not None else 'ion 2'
    yield Page('wave_b', 'Forces and pressure', [
        v.map(f'Force on {two} across the surfaces', np.where(inside, np.nan_to_num(m['fpsi0']), 0.), 'N/m3'),
        v.map(f'Force on {two} along theta', np.where(inside, np.nan_to_num(m['ftheta0']), 0.), 'N/m3'),
        v.map(f'Pressure of {v.run.names[1]}', m['pressure'], 'Pa')], 3)


def surface_pages(v):
    m, run = v.m, v.run
    fields = [(t, m.on_surfaces(f.real) + 1j*m.on_surfaces(f.imag), u) for t, f, u in
              (('E+', m['eplus'], 'V/m'), ('E-', m['eminus'], 'V/m'), ('k_perp, cold', m['xkperp_cold'], '1/m'))]
    yield Page('surfaces', 'On the grid of rho and theta', [
        *(Panel(f'Re {t}', 'rho', 'theta', field=(run['rhon'], run['thetam'], f.real), unit=u) for t, f, u in fields),
        *(v.map(f'Re {t}, back on the grid of R and Z', m.from_surfaces(f.real), u) for t, f, u in fields)], 3)
    if not run.mirror:
        yield Page('surfaces', 'At theta = 0', [v.line('|B|', 'T', m.on_surfaces(m['bmod'])[:, 0], zero=False)], 1)


def dispersion_pages(v):
    m = v.m
    if 'xkperp2_slow' not in m or not (np.any(m['xkperp2_slow']) or np.any(m['xkperp2_fast'])):
        return
    slow, fast = m['xkperp2_slow'], m['xkperp2_fast']
    yield Page('dispersion', 'Electrostatic dispersion relation: k_perp**2 and its parameters', [
        v.map(t, f, u) for t, f, u in (('Re k**2, slow wave', slow.real, '1/m2'), ('Im k**2, slow wave', slow.imag, '1/m2'),
                                       ('Re k**2, fast wave', fast.real, '1/m2'), ('Im k**2, fast wave', fast.imag, '1/m2'),
                                       ('Re k, slow wave', np.sqrt(slow).real, '1/m'), ('k parallel', m['xkprl_ono'], '1/m'),
                                       ('Re P', m['p_ono'].real, ''), ('Im P', m['p_ono'].imag, ''))], 4)
    j = int(np.argmin(abs(v.Z - v.args.height))) if v.args.height is not None else v.run.jmid
    z = f'at Z = {v.Z[j]:.3g} m'

    def two(title, ylabel, a, b, **kw):
        return Panel(title, 'R (m)', ylabel, xlim=v.args.zoom, **kw).add(v.R, a, 'slow wave', 1).add(v.R, b, 'fast wave', 0)
    a, b = np.sqrt(slow[:, j]).real, np.sqrt(fast[:, j]).real
    limit = 2.*b.max() if b.max() > 0. else None
    yield Page('dispersion', f'Electrostatic dispersion relation {z}', [
        two('Re k_perp**2', '1/m2', slow[:, j].real, fast[:, j].real), two('Re k_perp**2, fast wave', '1/m2', 0.*a, fast[:, j].real),
        two('Re k_perp', '1/m', a, b), two('Re k_perp, scale of the fast wave', '1/m', a, b, ylim=(0., limit) if limit else None)])


def mode_pages(v):
    """Sum over the toroidal modes"""
    run, m = v.run, v.m
    if run.nmode == 1:
        return
    n = np.array(run.nphi, float)
    weight = abs(run.weights)**2
    order = np.argsort(n)

    def points(title, unit, y):
        return Panel(title, 'toroidal mode number', unit, xlim=(n.min() - 1, n.max() + 1)).add(
            n[order], np.asarray(y)[order], marker='o', markersize=4, linestyle='none')
    spectrum = Panel('Antenna spectrum: factor of the power', 'toroidal mode number', '')
    spectrum.add(run['antenna_n'], abs(run['antenna_weight'])**2, 'all modes', 0)
    spectrum.add(n[order], abs(np.atleast_1d(run['mode_weight']))[order]**2, 'modes of this run', 1, marker='o', markersize=4, linestyle='none')
    yield Page('modes', 'Toroidal modes: factors and contributions to the sum', [
        spectrum,
        points('Absorbed power', 'W', weight*run['p_redotj'].sum(0)), points('Driven current', 'A', weight*run['i_driven'])])
    yield Page('modes', 'Toroidal modes: power density on the flux surfaces, by mode number', [
        _mode_profile(v, i, order, weight) for i in range(len(run.species))])
    quarter = [run.total(k*np.pi/2) for k in range(4)]
    for name, label in (('ealpha', 'E_alpha'), ('eb', 'E parallel')):
        yield Page('modes', f'Sum of the modes: Re {label} at four toroidal angles',
                   [v.wave(f'{90*k} degrees', q[name].real) for k, q in enumerate(quarter)], 4)
    phi = np.linspace(-np.pi, np.pi, 201)
    angles = [run.total(p) for p in phi]
    ea = np.array([a['ealpha'][:, run.jmid] for a in angles]).T
    edotj = np.array([a['edotj'][:, run.jmid] for a in angles]).T
    flat = [('Re E_alpha', ea.real, 'V/m'), ('Im E_alpha', ea.imag, 'V/m'), ('E.J', edotj, 'W/m3')]
    yield Page('modes', 'Sum of the modes: midplane, the antenna is at phi = 0', [
        Panel(t, 'R (m)', 'phi (radians)', field=(v.R, phi, f), unit=u) for t, f, u in flat], 3)
    # seen from above
    x = np.linspace(-v.R[-1], v.R[-1], 301)
    r, p = np.hypot(x[:, None], x[None, :]), np.arctan2(x[None, :], x[:, None])
    i, k = (r - v.R[0])/(v.R[1] - v.R[0]), (p + np.pi)/(phi[1] - phi[0])
    i0, k0 = np.clip(i.astype(int), 0, len(v.R) - 2), np.clip(k.astype(int), 0, len(phi) - 2)
    a, b = i - i0, k - k0
    top = []
    for t, f, u in flat:
        g = f[i0, k0]*(1 - a)*(1 - b) + f[i0+1, k0]*a*(1 - b) + f[i0, k0+1]*(1 - a)*b + f[i0+1, k0+1]*a*b
        top.append(Panel(t, 'x (m)', 'y (m)', aspect=1., unit=u, field=(x, x, np.where((i >= 0) & (i <= len(v.R) - 1), g, 0.))))
    yield Page('modes', 'Sum of the modes: midplane seen from above', top, 3)
    middle = len(v.R)//2 - 1
    yield Page('modes', 'Sum of the modes: around the torus', [
        Panel(f'|E_alpha| at R = {v.R[middle]:.3g} m', 'phi (radians)', 'V/m').add(phi, abs(ea[middle]))], 1)


def _mode_profile(v, i, order, weight):
    p = Panel(v.run.names[i], 'rho', 'W/m3')
    top = sorted(order, key=lambda k: -abs(weight[k]*v.run['p_redotj'][i, k]))[:7]        # the strongest ones
    for c, k in enumerate(k for k in order if k in top):
        p.add(v.run.rho_half, weight[k]*v.run['redotjavg'][:-1, i, k], f'n = {v.run.nphi[k]}', c)
    return p


def derivative_pages(v):
    """Derivatives of B, which the code uses for the derivatives of the rotation matrix"""
    m, d = v.m, (v.R, v.Z)
    first, second = [], []
    for n, t in (('bxn', 'B_R/B'), ('byn', 'B_Z/B'), ('bzn', 'B_phi/B'), ('bmod', '|B|')):
        x, y = np.gradient(m[n], *d)
        first += [v.map(f'd/dR of {t}', x), v.map(f'd/dZ of {t}', y)]
        (xx, xy), yy = np.gradient(x, *d), np.gradient(y, d[1], axis=1)
        second += [v.map(f'd2/dR2 of {t}', xx), v.map(f'd2/dRdZ of {t}', xy), v.map(f'd2/dZ2 of {t}', yy)]
    yield Page('derivatives', 'First derivatives of B, by finite differences', first, 4)
    yield Page('derivatives', 'Second derivatives of B, by finite differences', second, 6)
    uyy = m['bzn']/np.sqrt(1. - m['bxn']**2)
    yield Page('derivatives', 'Second derivatives of the rotation matrix, by finite differences', [
        v.map('d2/dR2 of u_yy', np.gradient(np.gradient(uyy, d[0], axis=0), d[0], axis=0)),
        v.map('d2/dZ2 of u_zz', np.gradient(np.gradient(m['bzn'], d[1], axis=1), d[1], axis=1))])


PAGES = {'summary': summary_page, 'power': power_pages, 'equilibrium': equilibrium_pages, 'averages': average_pages,
         'flow': flow_pages, 'midplane': midplane_pages, 'cold': cold_pages, 'wave': wave_pages,
         'absorption': absorption_pages, 'spectrum': spectrum_pages, 'modulus': modulus_pages, 'fine': fine_pages,
         'velocity': velocity_pages, 'wave_b': wave_b_pages, 'surfaces': surface_pages, 'dispersion': dispersion_pages,
         'modes': mode_pages, 'derivatives': derivative_pages}


def pages(view, names=None):
    """All pages, or those of some kinds, without empty ones"""
    for kind, make in PAGES.items():
        if kind in names if names else kind != 'derivatives':
            yield from (p for p in make(view) if p.panels or p.text)


# --- drawing ---

def percentile(f):
    """Upper end of the color scale: single points next to the antenna would hide the rest"""
    f = abs(f[np.isfinite(f)])
    f = f[f > 0.]
    return float(np.percentile(f, 99.5)) if f.size else 1.


def color_of(c):
    return CURVES[c % len(CURVES)] if isinstance(c, (int, np.integer)) else c


def scaled(top, unit):
    """Factor and unit for short numbers: 6970 V/m is 6.97 kV/m"""
    if not 0. < top < np.inf:
        return 1., unit
    n = int(np.floor(np.log10(top)/3 + 1e-9))
    if unit in ('V/m', 'W/m3', 'W/m2', 'W', 'A', 'A/m2', 'T', 'eV', 'N/m3', 'Pa', 'm/s') and -3 <= n <= 4 and n:
        return 10.**(-3*n), {-3: 'n', -2: 'u', -1: 'm', 1: 'k', 2: 'M', 3: 'G', 4: 'T'}[n] + unit
    if -2 <= np.floor(np.log10(top)) <= 3:
        return 1., unit
    n = int(np.floor(np.log10(top)))
    return 10.**(-n), f'1e{n} {unit}'.strip()


def draw_field(ax, p, cmaps):
    x, y, z = p.field
    z = np.nan_to_num(np.asarray(z, float))
    ax.set_rasterization_zorder(1.)             # as an image in the PDF, outlines would be large
    top = p.top or percentile(z)
    biggest = abs(z).max()
    if biggest <= 1.3*top and not p.top:
        top = biggest
    factor, unit = scaled(biggest if p.log else top, p.unit)
    if p.log:
        levels = np.linspace(-p.decades, 0., 25)
        with np.errstate(divide='ignore'):
            z = np.log10(np.maximum(z/biggest, 10.**(-p.decades - 1)))
        c = ax.contourf(x, y, z.T, levels=levels, cmap=cmaps[0], extend='min', zorder=.5)
        ticks = [-p.decades, -p.decades/2, 0.]
        names = [f'{factor*biggest*10.**t:.2g}' for t in ticks]
    else:
        signed = z.min() < -.05*top if p.signed is None else p.signed
        low = 0.
        if not p.zero:                          # from the lowest to the highest value in the plasma
            inside = z[np.asarray(p.lines[0][2]) < 1.]
            low, top, signed = inside.min(), inside.max(), False
            if top - low < 1e-3*abs(top):
                low, top = low - 1e-3*abs(top), top + 1e-3*abs(top)
            factor, unit = scaled(max(abs(low), abs(top)), p.unit)
        levels = np.linspace(low, top, 22) if not signed else np.linspace(-top, top, 26)      # the middle is gray
        over, under = z.max() > top + 1e-4*abs(top), z.min() < levels[0] - 1e-4*abs(top)
        extend = {(1, 1): 'both', (1, 0): 'max', (0, 1): 'min', (0, 0): 'neither'}[int(over), int(under)]
        c = ax.contourf(x, y, z.T, levels=levels, cmap=cmaps[1 if signed else 0], extend=extend, zorder=.5)
        ticks = [-top, 0., top] if signed else [low, (low + top)/2, top]
        names = [f'{factor*t:.0f}' if abs(factor*t) >= 1e3 else f'{factor*t:.3g}' for t in ticks]
    bar = ax.figure.colorbar(c, cax=ax.inset_axes([1.03, 0., .035, 1.]), extendfrac=.03)
    bar.set_ticks(ticks, labels=names)
    bar.ax.tick_params(labelsize=6, colors=TEXT2, length=0)
    bar.outline.set_visible(False)
    if unit:
        bar.ax.set_title(unit, fontsize=6, color=TEXT2, loc='left', pad=7)


def draw_lines(ax, p):
    from matplotlib import patheffects
    halo = [patheffects.withStroke(linewidth=1.8, foreground='white')]
    for x, y, z, levels, kw in p.lines:
        z = np.asarray(z, float)
        levels = [s for s in levels if np.nanmin(z) < s < np.nanmax(z)]
        if not levels:
            continue
        c = ax.contour(x, y, z.T, levels=levels, colors=[kw['color']], linewidths=kw['width'], linestyles=kw.get('style', '-'), zorder=2)
        if kw.get('label') == 'number':
            ax.clabel(c, fmt='%g', fontsize=6)
        elif kw.get('label'):
            path = max(c.get_paths(), key=lambda q: len(q.vertices))
            if len(path.vertices):
                # near the lower end of the line, where the plasma is narrow
                low, high = path.vertices[:, 1].min(), path.vertices[:, 1].max()
                k = np.argmin(abs(path.vertices[:, 1] - (low + .06*(high - low))))
                ax.text(*path.vertices[k], kw['label'], fontsize=6, color=TEXT, ha='center', va='center', path_effects=halo, zorder=3)


def draw_bars(ax, p):
    """Horizontal bars by species: the first value filled, the second open"""
    top = max((abs(val) for _, _, values in p.bars for _, val in values), default=1.) or 1.
    low = min(0., *(val for _, _, values in p.bars for _, val in values))
    for i, (name, c, values) in enumerate(p.bars):
        for k, (label, val) in enumerate(values):
            y = -i + (.19 - .38*k if len(values) > 1 else 0.)
            ax.barh(y, val, .32, color=color_of(c) if k == 0 else 'white', edgecolor=color_of(c), linewidth=1.2)
            ax.text(max(val, 0.) + .02*top, y, f'{val:.3g}  {label}', va='center', fontsize=6.5, color=TEXT)
    ax.set_yticks([-i for i in range(len(p.bars))], [b[0] for b in p.bars])
    ax.set_xlim(1.1*low, 1.45*top)
    ax.set_ylim(-len(p.bars) + .45, .55)
    ax.axvline(0., color='#b5b5b2', linewidth=.6)


def limits(p):
    """Limits of the vertical axis: with 0, or some decades below the maximum"""
    y = np.concatenate([c[1][np.isfinite(c[1]) & (True if p.xlim is None else (c[0] >= p.xlim[0]) & (c[0] <= p.xlim[1]))]
                        for c in p.curves]) if p.curves else np.array([])
    if p.ylim or not y.size:
        return p.ylim
    if p.log:
        if y.max() <= 0.:
            return None
        return max(y.max()*10.**(-p.decades), y[y > 0.].min())/2., y.max()*2.
    lo, hi = y.min(), y.max()
    if p.zero:
        lo, hi = min(lo, 0.), max(hi, 0.)
    d, top = hi - lo, max(abs(lo), abs(hi))
    if d <= .02*top:                            # nearly constant: do not magnify
        lo, hi = .5*(lo + hi) - .01*top, .5*(lo + hi) + .01*top
        d = hi - lo
    return lo - (.05*d if lo < 0. or not p.zero else 0.), hi + .06*d


def draw_panel(ax, p, cmaps):
    if p.field:
        draw_field(ax, p, cmaps)
    draw_lines(ax, p)
    if p.bars:
        draw_bars(ax, p)
    for x, y, label, kw in p.curves:
        kw = dict(kw, color=color_of(kw['color']))
        kw.setdefault('linewidth', 1.5)
        if p.log:
            y = np.where(y > 0., y, np.nan)
        if np.isfinite(y).sum() == 1:
            kw['marker'] = 'o'
        ax.plot(x, y, label=label or None, **kw)
    plane = p.field or p.lines
    if p.aspect:
        ax.set_aspect(p.aspect)
    if p.curves and not plane:
        if p.log:
            ax.set_yscale('log')
        lim = limits(p)
        if lim and lim[1] > lim[0]:
            ax.set_ylim(*lim)
        x = np.concatenate([c[0] for c in p.curves])
        lo, hi = p.xlim or (np.nanmin(x), np.nanmax(x))
        if hi > lo:
            ax.set_xlim(lo, hi)
        if not p.log and lim and lim[0] < 0. < lim[1]:
            ax.axhline(0., color='#b5b5b2', linewidth=.6, zorder=.9)
    ax.set_title(p.title, fontsize=8, color=TEXT, loc='left')
    ax.set_xlabel(p.xlabel, fontsize=7, color=TEXT2)
    ax.set_ylabel(p.ylabel, fontsize=7, color=TEXT2)
    ax.tick_params(labelsize=6.5, colors=TEXT2, length=2.5, width=.6)
    ax.tick_params(which='minor', colors=TEXT2, length=1.5, width=.4)
    if p.bars:
        ax.tick_params(axis='y', length=0, labelsize=8, labelcolor=TEXT)
        ax.ticklabel_format(axis='x', style='sci', scilimits=(-2, 4))
    elif not plane:
        ax.ticklabel_format(axis='x' if p.log else 'both', style='sci', scilimits=(-2, 4))
    for axis in (ax.xaxis, ax.yaxis):
        axis.get_offset_text().set(fontsize=6.5, color=TEXT2)
    for side, line in ax.spines.items():
        line.set_visible(side in ('left', 'bottom'))
        line.set(color='#b5b5b2', linewidth=.6)
    if not plane:
        ax.grid(color=GRID, linewidth=.5, axis='x' if p.bars else 'both')
        ax.set_axisbelow(True)
        if len(ax.get_legend_handles_labels()[1]) > 1:
            ax.legend(fontsize=6, frameon=False, labelcolor=TEXT, handlelength=2.4, loc='best', ncols=1 + len(p.curves)//6)


def shape_of(p):
    """Height over width of a plot with a fixed aspect, otherwise None"""
    if not p.aspect:
        return None
    x, y = (p.field or p.lines[0])[:2]
    return (y[-1] - y[0])/(x[-1] - x[0])*p.aspect


def draw_page(page, plt, cmaps, footer=''):
    if page.text:
        fig = plt.figure(figsize=(9.5, .19*len(page.text) + 1.1))
        height = fig.get_figheight()
        fig.text(.03, 1 - .12/height, page.title, fontsize=9.5, color=TEXT, va='top')
        fig.text(.03, 1 - .45/height, '\n'.join(page.text), fontsize=9, family='monospace', color=TEXT, va='top', linespacing=1.3)
        fig.text(.03, .1/height, footer, fontsize=6, color=TEXT2)
        return fig
    if page.kind == 'summary':
        return draw_summary(page, plt, cmaps, footer)
    m = len(page.panels)
    wide = min(page.columns, m)
    rows = -(-m//wide)
    # sizes in inches: of a panel, and of the plot in it without labels
    shapes = [s for s in map(shape_of, page.panels) if s]
    if shapes:
        inner = 2.1 if wide < 5 else 1.7
        inner_h = float(np.clip(inner*max(shapes), 1.5, 4.))
        w = inner + 1.2
    else:
        inner, inner_h = (3.45, 2.) if wide > 1 else (5., 2.9)
        if any(p.field for p in page.panels):
            inner, inner_h = (2.7, 2.2) if wide > 1 else (4., 3.)
        elif wide > 2:
            inner = 2.9
        w = inner + 1.1
    h = inner_h + .82
    width, height = max(wide*w + .15, 4.8), rows*h + .55
    fig = plt.figure(figsize=(width, height))
    for k, p in enumerate(page.panels):
        ax = fig.add_axes([(.6 + w*(k % wide))/width, 1. - (.72 + h*(k//wide) + inner_h)/height, inner/width, inner_h/height])
        draw_panel(ax, p, cmaps)
    fig.text(.1/width, 1. - .12/height, page.title, fontsize=9.5, color=TEXT, va='top')
    fig.text(.1/width, .1/height, footer, fontsize=6, color=TEXT2)
    return fig


def draw_summary(page, plt, cmaps, footer=''):
    """Three maps above, the profile and the bars below"""
    maps = [p for p in page.panels if p.field]
    rest = [p for p in page.panels if not p.field]
    shape = max([shape_of(p) for p in maps], default=1.)
    map_h = float(np.clip(2.5*shape, 2., 4.6))
    width, height = 11.2, map_h + 4.3
    fig = plt.figure(figsize=(width, height))
    for k, p in enumerate(maps):
        ax = fig.add_axes([(.65 + 3.65*k)/width, 1. - (.85 + map_h)/height, 2.6/width, map_h/height])
        draw_panel(ax, p, cmaps)
    for p, x, w in zip(rest, (.65, 8.), (6.4, 2.9)):
        ax = fig.add_axes([x/width, .55/height, w/width, 2.1/height])
        draw_panel(ax, p, cmaps)
    fig.text(.1/width, 1. - .12/height, page.title, fontsize=11, color=TEXT, va='top')
    fig.text(.1/width, 1. - .36/height, 'Dashed lines: cyclotron resonances with their harmonic. Green: antenna', fontsize=7, color=TEXT2, va='top')
    fig.text(.1/width, .1/height, footer, fontsize=6, color=TEXT2)
    return fig


def movie(view, name, field, plt, cmaps, steps=30):
    """One period of Re(E exp(-i omega t)). All frames have the same colors"""
    from matplotlib.animation import FuncAnimation, PillowWriter
    f = view.m[field]
    top, shape = percentile(abs(f)), shape_of(view.wave(field, f.real))
    fig = plt.figure(figsize=(4.2, 2.8*shape + 1.1))
    w, h = fig.get_size_inches()

    def frame(k):
        fig.clear()
        p = view.wave(f'Re {field}, {k/steps:.2f} periods', (f*np.exp(-2j*np.pi*k/steps)).real)
        p.top, p.signed = top, True             # the same colors in all frames
        draw_panel(fig.add_axes([.6/w, .5/h, 2.8/w, 2.8*shape/h]), p, cmaps)
        return []
    FuncAnimation(fig, frame, frames=steps, blit=False).save(name, writer=PillowWriter(fps=12), dpi=110)
    plt.close(fig)


def load_matplotlib():
    import matplotlib
    matplotlib.use('Agg')
    warnings.filterwarnings('ignore', 'Unable to import Axes3D')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    cmaps = [LinearSegmentedColormap.from_list(n, c) for n, c in (('ramp', RAMP), ('signed', SIGNED))]
    return plt, cmaps


def numbers(text):
    return [float(x) for x in text.split(',')]


def options(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('run', nargs='?', default='.', help='directory of the run, or its file aorsa2d.nc')
    p.add_argument('-o', '--output', help='file for the plots (default: aorsa2d.pdf or summary.png in the directory of the run)')
    p.add_argument('--pages', help='only these pages, for instance wave,absorption')
    p.add_argument('--summary', action='store_true', help='only the summary')
    p.add_argument('--mode', type=int, help='only this toroidal mode, from 0 (default: the sum)')
    p.add_argument('--angle', type=float, default=0., help='toroidal angle for the fields of the sum, in degrees')
    p.add_argument('--zoom', type=numbers, metavar='R1,R2', help='range of R (m) for the plots in the midplane')
    p.add_argument('--height', type=float, metavar='Z', help='Z (m) for the cut of the dispersion relation (default: midplane)')
    p.add_argument('--surfaces', type=numbers, metavar='RHO,...', help='rho of the plots in velocity space (default: six)')
    p.add_argument('--movie', metavar='FILE', help='write a movie (GIF) instead')
    p.add_argument('--field', default='eb', choices=['eb', 'ealpha', 'ebeta', 'eplus', 'eminus', 'ex', 'ey', 'ez'], help='field of the movie')
    a = p.parse_args(argv)
    if a.zoom is not None and (len(a.zoom) != 2 or a.zoom[0] >= a.zoom[1]):
        p.error('--zoom needs two values, for instance 2.1,2.4')
    a.pages = a.pages.split(',') if a.pages else None
    for name in a.pages or []:
        if name not in PAGES:
            p.error(f"no page {name}. There are: {', '.join(PAGES)}")
    return a


def main(argv=None):
    args = options(argv)
    run = Run(args.run)
    view = View(run, args)
    plt, cmaps = load_matplotlib()
    if args.movie:
        movie(view, args.movie, args.field, plt, cmaps)
        print(args.movie)
        return
    name = os.path.join(*os.path.abspath(run.file).split(os.sep)[-2:])
    footer = f"{name}   AORSA2D {run.attribute('git_commit')[:12]}"
    if args.summary:
        out = args.output or os.path.join(run.path, 'summary.png')
        draw_page(next(pages(view, ['summary'])), plt, cmaps, footer).savefig(out, dpi=150)
        print(out)
        return
    from matplotlib.backends.backend_pdf import PdfPages
    out, count = args.output or os.path.join(run.path, 'aorsa2d.pdf'), 0
    todo = pages(view, args.pages)
    first = next(todo, None)
    if first is None:
        sys.exit('plot_aorsa.py: the run has no data for these pages')
    with PdfPages(out) as pdf:
        for page in (q for group in ([first], todo) for q in group):
            fig = draw_page(page, plt, cmaps, footer)
            pdf.savefig(fig, dpi=200)
            plt.close(fig)
            count += 1
    print(f'{out}: {count} pages')


if __name__ == '__main__':
    main()
