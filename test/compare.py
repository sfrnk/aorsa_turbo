#!/usr/bin/env python3
"""Compare the results of a run with a gold file, variable by variable.

  compare.py run/aorsa2d.nc gold.nc                        results
  compare.py run/out_cql3d.coef1 gold-out_cql3d.coef1      quasilinear coefficients for CQL3D
  compare.py --make run/aorsa2d.nc gold.nc                 write a gold file (real*4, without timers)

A value passes if its error is less than
    3e-5 * |gold|  or  1e-5 * max|gold|
with the maximum over the array of one species and toroidal mode, and over the real and the imaginary
part. LOOSE has other factors for the maximum. Variables that are only in one of the files are errors.
Exit status: 0 the files agree, 1 they differ, 2 a file cannot be read. Needs numpy and scipy.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'python'))
try:
    import numpy as np
    from scipy.io import netcdf_file
except ImportError:
    sys.exit('compare.py needs numpy and scipy. This python has not got them: ' + sys.executable)
from aorsa_io import Coefficients

RTOL, NOISE = 3e-5, 1e-5

# Not compared: they differ from run to run, or with the number of ranks
SKIP = ('timer_', 'counter_', 'input_file', 'namelist', 'ranks')

# Factor for the maximum instead of NOISE. The fine averages sort points of a 500x500 grid into bins,
# and a few points next to the limit of a bin change sides with the compiler. wdot of He3 in 529-JET-ql
# is small and changes sign. wdot_ql depends on the velocity bin of each resonance, which for n = 0 in a
# mirror is often on the limit of a bin. E parallel comes from a large cancellation. rcond is an estimate
LOOSE = {'dvol_fine': 2e-2, 'darea_fine': 2e-2, 'redotjavg_fine': 2e-2, 'wdotavg_fine': 5e-2, 'xjprlavg_fine': 2e-2,
         'eb': 1e-4, 'xjpze': 1e-4, 'wdot_ql': 2e-4, 'p_wdot_ql': 2e-4,
         'rcond': 1e-2}


def read(path):
    """{name: (dimensions, array)} of a netCDF file or a file with coefficients"""
    try:
        with open(path, 'rb') as f:
            head = f.read(8)
    except OSError as e:
        print('compare:', e, file=sys.stderr)
        sys.exit(2)
    if head == b'CQLRDC01':
        c = Coefficients(path)
        out = {n: ((), np.atleast_1d(getattr(c, n))) for n in ('vc', 'upar_min', 'upar_max', 'rho', 'uperp', 'upar')}
        return out | {n: (('u_perp', 'u_par', 'rho'), getattr(c, n)) for n in 'BCEF'}
    if head[:3] != b'CDF':
        print(f'compare: {path} is not a netCDF file', file=sys.stderr)
        sys.exit(2)
    with netcdf_file(path, 'r', mmap=False) as nc:
        v = {n: (a.dimensions[::-1], np.array(a[...], copy=True).T) for n, a in nc.variables.items()
             if not n.startswith(SKIP)}
    return {n: (d, a if a.dtype.kind == 'S' else a.astype(float)) for n, (d, a) in v.items()}


def make(path, gold):
    with netcdf_file(path, 'r', mmap=False) as nc, netcdf_file(gold, 'w', version=2) as out:
        names = [n for n in nc.variables if not n.startswith(SKIP)]
        for n in names:
            for d in nc.variables[n].dimensions:
                if d not in out.dimensions:
                    out.createDimension(d, nc.dimensions[d])
        for n in names:
            a = nc.variables[n]
            kind = {'d': 'f'}.get(a.typecode(), a.typecode())
            out.createVariable(n, kind, a.dimensions)[...] = a[...]
            out.variables[n].long_name = a.long_name
    print(f'{gold}: {len(names)} variables, {os.path.getsize(gold)/1e6:.1f} MB')


def scales(new, gold):
    """{name: largest value of its array, by species and mode}, the same for both parts of a complex variable"""
    out = {}
    for n, (dims, a) in gold.items():
        keep = [i for i, d in enumerate(dims) if d in ('species', 'mode')]
        axes = tuple(i for i in range(a.ndim) if i not in keep)
        out[n] = np.max(np.abs(np.nan_to_num(a)), axis=axes, keepdims=True, initial=0.)
    for n in gold:
        other = n[:-3] + {'_re': '_im', '_im': '_re'}.get(n[-3:], '')
        if n[-3:] in ('_re', '_im') and other in gold:
            out[n] = np.maximum(out[n], np.max(np.abs(np.nan_to_num(gold[other][1])),
                                axis=tuple(i for i in range(gold[other][1].ndim) if out[n].shape[i] == 1), keepdims=True))
    return out


def compare(new, gold, show):
    """Number of variables that differ"""
    bad = [f'{n}: not in the gold file. Write a new one if this variable is new' for n in new if n not in gold]
    bad += [f'{n}: not in the output' for n in gold if n not in new]
    top = scales(new, gold)
    for n, (dims, g) in gold.items():
        if n not in new:
            continue
        a = new[n][1]
        if a.shape != g.shape:
            bad.append(f'{n}: shape {a.shape}, gold {g.shape}')
            continue
        base = n[:-3] if n.endswith(('_re', '_im')) else n
        with np.errstate(invalid='ignore'):
            error = np.where((a == g) | (np.isnan(a) & np.isnan(g)), 0., np.abs(a - g))
        error = np.where(np.isnan(error), np.inf, error)
        limit = np.maximum(RTOL*np.abs(g), LOOSE.get(base, NOISE)*top[n])
        wrong = error > limit
        if wrong.any():
            part = error/np.maximum(np.broadcast_to(top[n], g.shape), 1e-300)
            k = np.unravel_index(np.argmax(np.where(wrong, part, -1.)), g.shape)
            where = ', '.join(f'{d} {i}' for d, i in zip(dims, k)) if dims else str(k)
            bad.append(f'{n}: {wrong.sum()} of {g.size} values differ, worst at {where}: {a[k]:.6g}, gold {g[k]:.6g}'
                       f' ({part[k]:.2g} of max)')
    for line in bad[:show]:
        print('  ' + line)
    if len(bad) > show:
        print(f'  ... and {len(bad) - show} more (--show N)')
    return len(bad)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('new')
    p.add_argument('gold')
    p.add_argument('--make', action='store_true', help='write the gold file')
    p.add_argument('--show', type=int, default=15, help='number of variables to print (default 15)')
    a = p.parse_args()
    if a.make:
        return make(a.new, a.gold)
    return 1 if compare(read(a.new), read(a.gold), a.show) else 0


if __name__ == '__main__':
    sys.exit(main())
