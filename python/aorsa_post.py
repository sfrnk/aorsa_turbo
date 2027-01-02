#!/usr/bin/env python3
"""Results of AORSA2D in the terminal, from aorsa2d.nc.

  aorsa_post.py summary  [RUN]          parameters, absorbed power by species, power balance
  aorsa_post.py power    [RUN]          E*.J, wdot and quasilinear power against rho, bars by species
  aorsa_post.py compare  RUN RUN ...    absorbed power of several runs, in % and against rho
  aorsa_post.py profiles [RUN]          density, temperature and q
  aorsa_post.py fields   [RUN]          E in the midplane
  aorsa_post.py map      [RUN] [--field eminus]       a quantity in the poloidal plane
  aorsa_post.py spectrum [RUN]          Fourier modes of E, to judge the number of modes
  aorsa_post.py equil    [RUN]          flux surfaces, B and q in the midplane
  aorsa_post.py modes    [RUN]          toroidal modes of the run
  aorsa_post.py page     [RUN] --pages NAME           curves of these pages of plot_aorsa.py
  aorsa_post.py timers   [RUN]          where the time went
  aorsa_post.py input    [RUN]          the input file of the run
  aorsa_post.py list     [RUN] [TEXT]   variables of the file, with TEXT in the name or description

RUN is the directory of the run (default: this one) or the file. With several toroidal modes: their
sum, or one of them with --mode. Needed: numpy, scipy, plotext 5.3 (not for the tables), contourpy.
"""
import argparse
import sys

import numpy as np

import plot_aorsa as pages
import termplot
from aorsa_io import Run
from termplot import Curve, beside

COLORS = [termplot.E_COLOR, *termplot.ION_COLORS]            # the same order as in plot_aorsa.py
STYLES = {pages.DASHED: 'dashed', '--': 'dashed', pages.DOTTED: 'dots', 'none': 'dots'}
RAMP = [255, 153, 117, 75, 33, 27, 25, 18, 17]
SIGNED = [18, 25, 33, 75, 153, 254, 224, 217, 203, 160, 88]


def draw(screen, panel, width, height):
    """A panel of plot_aorsa.py as lines of text. None if it has no curves"""
    curves = []
    if panel.lines and not panel.field:
        import contourpy
        for x, y, z, levels, kw in panel.lines:
            c = pages.CURVES.index(kw['color']) if kw['color'] in pages.CURVES else None
            generator = contourpy.contour_generator(x, y, np.asarray(z, float).T)
            for level in levels:
                curves += [Curve(p[:, 0], p[:, 1], '', None if c is None else COLORS[c], 'thin') for p in generator.lines(level) if len(p) > 1]
    top = max((np.nanmax(abs(y)) for _, y, _, _ in panel.curves), default=0.)
    factor, unit = (1., panel.ylabel) if panel.log or curves else pages.scaled(top, panel.ylabel)
    for x, y, label, kw in panel.curves:
        inside = np.full(len(x), True) if panel.xlim is None else (x >= panel.xlim[0]) & (x <= panel.xlim[1])
        curves.append(Curve(x[inside], factor*y[inside], label, COLORS[kw['color'] % len(COLORS)], STYLES.get(kw.get('linestyle'), 'line')))
    if not curves:
        return None
    title = panel.title + (f', {unit}' if unit else '')
    ylim = pages.limits(panel) if panel.curves and not panel.lines and not panel.log else None
    return screen.plot(curves, width, height, title=title, xlabel=panel.xlabel, log=panel.log,
                       ylim=None if ylim is None else [factor*v for v in ylim], equal=panel.aspect == 1.)


def show(screen, panels, columns=2, height=None):
    """Panels next to each other, as many as there is space for"""
    panels = [p for p in panels if p is not None and not p.empty]
    columns = max(1, min(columns, len(panels), screen.width//55))
    width, height = (screen.width - 2*(columns - 1))//columns, height or max(14, min(22, screen.height//2))
    plots = [p for p in (draw(screen, q, width, height) for q in panels) if p]
    for k in range(0, len(plots), columns):
        screen.show(beside(*plots[k:k+columns]))
        screen.show('')


def bars(screen, panel):
    """Bars by species, one line for each value"""
    top = max((abs(v) for _, _, values in panel.bars for _, v in values), default=0.) or 1.
    length = max(10, screen.width - 40)
    full, half = ('█', '░') if screen.unicode else ('#', '-')
    lines = [' ' + panel.title]
    for name, c, values in panel.bars:
        for k, (label, v) in enumerate(values):
            bar = (full if k == 0 else half)*int(round(length*abs(v)/top))
            lines.append(f' {name if k == 0 else "":8}{label:6}{v:11.4g} W  ' + screen.paint(('-' if v < 0. else '') + bar, COLORS[c % len(COLORS)]))
    screen.show(lines + [''])


def heat(screen, panel):
    """A field in the poloidal plane, two points for each character"""
    x, y, z = panel.field
    top = pages.percentile(z)
    signed = z.min() < -.05*top
    factor, unit = pages.scaled(top, panel.unit)
    rows = screen.height - 6
    cols = int(min(screen.width - 12, 2*rows/max(pages.shape_of(panel), .1)))
    i = np.round(np.linspace(0, len(x) - 1, cols)).astype(int)
    j = np.round(np.linspace(len(y) - 1, 0, 2*rows)).astype(int)
    f, inside = z[np.ix_(i, j)]/top, panel.lines[0][2][np.ix_(i, j)] < 1.
    lines = [f' {panel.title}, largest value of the colors: {factor*top:.3g} {unit}']
    for k in range(rows):
        text = f'{y[j[2*k]]:9.3g} ' if k % 5 == 0 else ' '*10
        for a in range(cols):
            if screen.color and screen.unicode:
                code = [(SIGNED[int(np.clip(round(5 + 5*v), 0, 10))] if signed else RAMP[int(np.clip(round(8*v), 0, 8))]) if ok else None
                        for v, ok in zip(f[a, 2*k:2*k+2], inside[a, 2*k:2*k+2])]
                if code == [None, None]:
                    text += ' '
                elif None in code:
                    c = next(c for c in code if c is not None)
                    text += f"\x1b[38;5;{c}m{'▀' if code[1] is None else '▄'}\x1b[0m"
                else:
                    text += f'\x1b[38;5;{code[0]};48;5;{code[1]}m▀\x1b[0m'
            else:
                v = f[a, 2*k:2*k+2].mean()
                text += ' ' if not inside[a, 2*k] else ('.:+*#' if v >= 0. else '.-~=%')[int(min(4.9*abs(v), 4))]
        lines.append(text)
    lines.append(' '*10 + f'{x[0]:<.3g}' + f'{x[-1]:.3g}'.rjust(cols - len(f'{x[0]:<.3g}')) + '  R (m)')
    if not screen.color:
        lines.append(' '*10 + 'from 0 to the largest value: .:+*#' + (', negative: .-~=%' if signed else ''))
    screen.show(lines)


# --- commands ---

def summary(screen, v, args):
    run, m = v.run, v.m
    lines = pages.power_table(v)
    lines += ['', f"{'species':12}{'n(0) 1/m3':>13}{'T(0) eV':>13}{'B res. (T)':>13}"]
    for i, name in enumerate(run.names):
        field = run['omgrf']*run['mass'][i]/abs(run['charge'][i])
        lines.append(f"{name:12}{m['density_avg'][0, i]:13.3e}{m['temperature_avg'][0, i]:13.4g}{field:13.4g}")
    unknowns = int(np.max(run['unknowns']))
    lines += ['', f"unknowns {unknowns}, condition number {1/np.min(run['rcond']) if np.min(run['rcond']) else 0.:.2e}, "
              f"{run['ranks']} ranks, {run['timer_total'][2].max():.1f} s, git commit {run.attribute('git_commit')}"]
    if run.nmode > 1:
        lines += ['toroidal modes: ' + ', '.join(f'{n}' for n in run.nphi)]
    screen.show([' ' + s for s in lines])


def power(screen, v, args):
    first = next(pages.summary_page(v))
    bars(screen, first.panels[-1])
    average, integral = list(pages.power_pages(v))[1:3]
    show(screen, [p for pair in zip(average.panels, integral.panels) for p in pair])


def compare(screen, v, args):
    views = [pages.View(Run(name), args) for name in args.runs]
    names = list(dict.fromkeys(n for w in views for n in w.run.names))
    width = max(len(w.run.path) for w in views) + 2
    lines = ['E*.J and wdot in % of the power from E*.J', '', f"{'':{width}}" + ''.join(f'{n:>17}' for n in names) + f"{'W':>12}{'balance':>10}"]
    for w in views:
        m, run = w.m, w.run
        total = m['p_redotj'].sum() or 1.
        text = f'{run.path:{width}}'
        for n in names:
            i = run.index(n)
            text += f"{'':17}" if i is None else f"{100*m['p_redotj'][i]/total:9.2f}{100*m['p_wdot'][i]/total:8.2f}"
        antenna = np.real(m['p_antenna'])
        lines.append(text + f"{total:12.4g}" + (f"{(total + m['p_artificial'])/antenna:10.4f}" if antenna else ''))
    screen.show(lines + [''])
    panels = []
    for n in names:
        for what, label in (('redotjavg', 'E*.J'), ('wdotavg', 'wdot')):
            p = pages.Panel(f'{n}, {label}', 'rho', 'W/m3')
            for c, w in enumerate(views):
                if n in w.run.names:
                    p.add(w.run.rho_half, w.m.average(what)[:, w.run.index(n)], w.run.path, c)
            panels.append(p)
    show(screen, panels)


def profiles(screen, v, args):
    safety = [p for page in pages.equilibrium_pages(v) for p in page.panels if p.title.startswith('Safety factor in')]
    show(screen, next(pages.profile_page(v)).panels[:4] + safety)


def fields(screen, v, args):
    show(screen, list(pages.wave_pages(v))[1].panels)


def field_map(screen, v, args):
    name = args.field or 'eminus'
    if name not in v.m:
        sys.exit(f'aorsa_post.py: no quantity {name}, see the command list')
    f = np.asarray(v.m[name])
    i = 0
    if f.ndim == 3:
        i = max(range(f.shape[2]), key=lambda k: abs(f[..., k]).max()) if args.species is None else v.run.index(args.species)
        if i is None:
            sys.exit('aorsa_post.py: the species are ' + ', '.join(v.run.names))
        f = f[..., i]
    if f.shape != (len(v.R), len(v.Z)):
        sys.exit(f'aorsa_post.py: {name} is not a quantity in the poloidal plane')
    unit = v.run.text(name, 'units') if name in v.run else ('V/m' if name in ('eplus', 'eminus') else '')
    title = ('Re ' if np.iscomplexobj(f) else '') + name + (f' of {v.run.names[i]}' if np.ndim(v.m[name]) == 3 else '')
    heat(screen, v.map(title, f.real, unit))


def spectrum(screen, v, args):
    show(screen, [p for page in list(pages.spectrum_pages(v))[1:] for p in page.panels])


def equil(screen, v, args):
    all_pages = list(pages.equilibrium_pages(v))
    show(screen, all_pages[0].panels[:1] + [p for p in all_pages[2].panels if p.title.endswith('in the midplane')], height=min(30, screen.height))


def modes(screen, v, args):
    run = v.run
    weight = abs(run.weights)**2
    lines = [f"{'n':>6}{'factor':>13}{'power (W)':>13}{'in the sum':>13}{'%':>8}{'current (A)':>13}"]
    p = run['p_redotj'].sum(0)
    for k, n in enumerate(run.nphi):
        lines.append(f"{n:6}{weight[k]:13.4e}{p[k]:13.4e}{weight[k]*p[k]:13.4e}{100*weight[k]*p[k]/((weight*p).sum() or 1.):8.2f}{weight[k]*run['i_driven'][k]:13.4e}")
    screen.show(lines + [''])
    page = next(pages.mode_pages(v), None)
    if page:
        show(screen, page.panels)


def page(screen, v, args):
    if not args.pages:
        sys.exit('aorsa_post.py: page needs --pages, for instance --pages averages,flow')
    for p in pages.pages(v, args.pages):
        screen.show([screen.paint(' ' + p.title, None, bold=True), *(' ' + s for s in p.text or [])])
        show(screen, [q for q in p.panels if q.curves])


def timers(screen, v, args):
    run = v.run
    lines = [f"{'':40}{'calls':>7}{'self (s)':>11}{'total (s)':>11}   (largest of the ranks)"]
    rows = zip(run['timer_name'], run['timer_calls'], run['timer_self'][2], run['timer_total'][2])
    for name, calls, own, total in sorted(rows, key=lambda r: -r[2]):
        if total >= .005:
            lines.append(f'{name:40}{calls:7}{own:11.3f}{total:11.3f}')
    lines += ['', *(f'{n:40}{a:14.4g}{b:14.4g}' for n, a, b in zip(run['counter_name'], *run['counter_value']))]
    screen.show(lines)


def show_input(screen, v, args):
    screen.show(v.run['input_file'])


def variables(screen, v, args):
    run, lines = v.run, []
    for name in run.variables():
        text = run.text(name, 'long_name')
        if not args.text or args.text.lower() in (name + ' ' + text).lower():
            size = ', '.join(run.variable(name).dimensions[::-1])
            unit = run.text(name, 'units')
            lines.append(f'{name:16} ({size})  {text}' + (f' ({unit})' if unit else ''))
    screen.show(lines or ['nothing with ' + args.text])


COMMANDS = {'summary': summary, 'power': power, 'compare': compare, 'profiles': profiles, 'fields': fields, 'map': field_map,
            'spectrum': spectrum, 'equil': equil, 'modes': modes, 'page': page, 'timers': timers, 'input': show_input,
            'list': variables}


class Table:
    """Output without plotext, for the commands that only write tables"""
    color = unicode = False

    def show(self, lines):
        print('\n'.join([lines] if isinstance(lines, str) else lines))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('command', choices=COMMANDS, metavar='command', help=', '.join(COMMANDS))
    p.add_argument('runs', nargs='*', default=[], metavar='RUN', help='directory of the run (default: this one)')
    p.add_argument('--mode', type=int, help='only this toroidal mode, from 0 (default: the sum)')
    p.add_argument('--angle', type=float, default=0., help='toroidal angle for the fields of the sum, in degrees')
    p.add_argument('--zoom', type=pages.numbers, metavar='R1,R2', help='range of R (m) in the midplane')
    p.add_argument('--field', help='quantity for map, for instance ealpha, eplus, redotj, wdot (default: eminus)')
    p.add_argument('--species', help='species for map, for instance D (default: that with the largest values)')
    p.add_argument('--pages', type=lambda s: s.split(','), help='pages of plot_aorsa.py for the command page')
    termplot.Screen.options(p)
    args = p.parse_args(argv)
    args.height = args.surfaces = args.text = None
    for name in args.pages or []:
        if name not in pages.PAGES:
            p.error(f"no page {name}. There are: {', '.join(pages.PAGES)}")
    if args.command == 'list' and args.runs:                 # the last one may be a text to search for
        import os
        if not os.path.exists(args.runs[-1]):
            args.text = args.runs.pop()
    args.runs = args.runs or ['.']
    if len(args.runs) > 1 and args.command != 'compare':
        p.error(f'{args.command} is for one run, compare for several')
    tables = ('summary', 'timers', 'input', 'list')
    screen = Table() if args.command in tables and not args.output else termplot.Screen.from_args(args)
    COMMANDS[args.command](screen, pages.View(Run(args.runs[0]), args), args)


if __name__ == '__main__':
    try:
        main()
    except BrokenPipeError:
        sys.stderr.close()
