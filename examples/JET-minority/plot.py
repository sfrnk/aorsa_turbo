#!/usr/bin/env python3
"""Pictures of a run: the wave field, where the power goes, and its profiles. Needs numpy and matplotlib.

  ./plot.py            run_base/summary.png
  ./plot.py H10        run_H10/summary.png
  ./plot.py H10 -s     show it in a window as well
"""
import math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.join(HERE, '..', '..', 'test')
sys.path.insert(0, TEST)
import compare
try:
    import matplotlib, numpy as np
except ImportError:
    sys.exit('plot.py needs numpy and matplotlib. This python has not got them: ' + sys.executable)
if '-s' not in sys.argv: matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK, MUTED, GRID = '#191919', '#666666', '#e4e4e4'
COLOR = {'e': '#257de0', 'D': '#f47230', 'H': '#00b894'}
SEQ = LinearSegmentedColormap.from_list('seq', ['#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1757ac', '#0e3d7e'])
DIV = LinearSegmentedColormap.from_list('div', ['#0e3d7e', '#338ced', '#efefef', '#ec4647', '#7e1414'])
plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.labelcolor': MUTED, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.edgecolor': GRID, 'axes.titlesize': 11, 'axes.titlelocation': 'left'})


def read(path):
    """All arrays of out38 by name, with the layout that the tests use. 2D arrays are indexed [Z, R]"""
    tok, pos, dims, q = compare.tokens(path), 0, {}, {}
    for name, *rest in compare.read_layout(TEST + '/out38.layout'):
        if name == 'int':
            dims.update(zip(rest, map(int, tok[pos:pos+len(rest)]))); pos += len(rest); continue
        size = math.prod(int(f) if f.isdigit() else dims[f] for f in rest[0].split('*'))
        if name not in q:
            a = np.array([compare.parse(t)[0] for t in tok[pos:pos+size]], dtype=float)
            if rest[0].startswith('2*'): a = a[::2] + 1j*a[1::2]
            q[name] = a.reshape(dims['nnodey'], dims['nnodex']) if rest[0].endswith('nnodex*nnodey') else a
        pos += size
    return q


def main():
    args = [a for a in sys.argv[1:] if a != '-s']
    if '-h' in args or '--help' in args: print(__doc__); return
    label = args[0] if args else 'base'
    d = os.path.join(HERE, 'run_' + label)
    if not os.path.exists(d + '/out38'): sys.exit('no output in %s, start ./run.py %s first' % (d, label))
    q = read(d + '/out38')
    R, Z, rho = q['capr'], q['y'], q['rho']
    inside = rho < 1
    layer = q['omgrf'][0]/(1.602177e-19*np.where(q['bmod'] > 0, q['bmod'], np.nan)/1.67262e-27)     # omega/Omega_H
    eplus, eminus = ((q['ealpha'] + s*1j*q['ebeta'])/2**0.5 for s in (1, -1))

    fig = plt.figure(figsize=(13, 10.4), facecolor='white')
    gs = fig.add_gridspec(2, 3, height_ratios=(1.45, 1), hspace=0.24, wspace=0.3, left=0.06, right=0.95, top=0.91, bottom=0.07)
    maps = [('Fast wave, Re E$_-$ (kV/m)', eminus.real/1e3, DIV), ('Left-handed field, |E$_+$| (kV/m)', abs(eplus)/1e3, SEQ),
            ('Power density of H, E*·J (MW/m³)', q['redotj2']/1e6, SEQ)]
    for k, (title, a, cmap) in enumerate(maps):
        ax = fig.add_subplot(gs[0, k])
        top = np.percentile(abs(a[inside]), 99.7)            # single points next to the antenna would hide the rest
        m = ax.pcolormesh(R, Z, a, cmap=cmap, vmin=-top if cmap is DIV else 0, vmax=top, shading='gouraud')
        ax.contour(R, Z, rho, [0.25, 0.5, 0.75], colors=MUTED, linewidths=0.5, alpha=0.5)
        ax.contour(R, Z, layer, [1], colors=INK, linewidths=1.2, linestyles='dashed')
        ax.contourf(R, Z, rho, [1, 1e9], colors='white'); ax.contour(R, Z, rho, [1], colors=MUTED, linewidths=1)
        ax.set_aspect('equal'); ax.set_title(title); ax.set_xlabel('R (m)')
        if k == 0: ax.set_ylabel('Z (m)')
        for s in ax.spines.values(): s.set_visible(False)
        bar = fig.colorbar(m, ax=ax, fraction=0.05, pad=0.02, extend='both' if cmap is DIV else 'max'); bar.outline.set_visible(False)

    n = len(q['dvol']) - 1
    r = (q['rhon'][:n] + q['rhon'][1:])/2
    ax1, ax2 = fig.add_subplot(gs[1, :2]), fig.add_subplot(gs[1, 2])
    names = []
    for s, a, b in (('e', 'redotjeavg', 'wdoteavg'), ('D', 'redotj1avg', 'wdoti1avg'), ('H', 'redotj2avg', 'wdoti2avg')):
        ax1.plot(r, q[a][:n]/1e6, color=COLOR[s], lw=2, label=s + ', E*·J')
        ax1.plot(r, q[b][:n]/1e6, color=COLOR[s], lw=1.5, ls=(0, (3, 2)), label=s + ', wdot')
        names.append((s, *(np.sum(q[c][:n]*q['dvol'][:n])/1e6 for c in (a, b))))
    ax1.set_title('Power density on the flux surfaces (MW/m³)'); ax1.set_xlabel('ρ (square root of the toroidal flux)')
    ax1.axhline(0, color=MUTED, lw=0.8); ax1.set_xlim(0, 1); ax1.legend(frameon=False, ncol=3, labelcolor=INK)
    y = np.arange(3)[::-1]
    for i, (s, a, b) in enumerate(names):
        ax2.barh(y[i] + 0.19, a, 0.32, color=COLOR[s]); ax2.barh(y[i] - 0.19, b, 0.32, color='white', edgecolor=COLOR[s], lw=1.5)
        for v, dy, t in ((a, 0.19, 'E*·J'), (b, -0.19, 'wdot')):
            ax2.text(max(v, 0) + 0.05, y[i] + dy, '%.2f  %s' % (v, t), va='center', fontsize=9, color=INK)
    ax2.set_yticks(y, [s for s, *_ in names]); ax2.set_title('Absorbed power (MW)'); ax2.axvline(0, color=MUTED, lw=0.8)
    ax2.set_xlim(min(0, *(v for _, a, b in names for v in (a, b)))*1.1, 1.3*max(v for _, a, b in names for v in (a, b)))
    for ax in (ax1, ax2):
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax1.grid(color=GRID, lw=0.7); ax1.set_axisbelow(True); ax2.grid(axis='x', color=GRID, lw=0.7); ax2.set_axisbelow(True)
    ax2.tick_params(axis='y', length=0, labelsize=11, labelcolor=INK)

    with open(d + '/changed') as f: changed = f.read()
    fig.suptitle('run_%s: %s' % (label, changed or 'as in aorsa2d.in'), x=0.06, ha='left', fontsize=13)
    fig.text(0.06, 0.945, 'Dashed line in the maps: cyclotron resonance of H, the same as the second harmonic of D', color=MUTED, fontsize=10)
    fig.savefig(d + '/summary.png', dpi=110); print('wrote', os.path.relpath(d + '/summary.png'))
    if '-s' in sys.argv: plt.show()


if __name__ == '__main__': main()
