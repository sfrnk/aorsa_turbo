#!/usr/bin/env python3
"""Compare two full-precision dumps (AORSA_DUMP, src/dump_mod.f90).

usage: compare_dump.py [--tol T] [-v] new old

Prints for each array max|new - old| / max|old|, largest first, and exits with 1 if one exceeds T (default 1e-8).
-v lists all arrays. Standard library only, but uses numpy if it is installed.
"""
import argparse, struct, sys
from array import array


def read(fn):
    out, data, i = {}, open(fn, 'rb').read(), 0
    while i < len(data):
        name, kind, n = struct.unpack_from('<32siq', data, i); i += 44
        m = n * kind
        v = array('d'); v.frombytes(data[i:i + 8*m]); i += 8*m
        out[name.decode().strip()] = v
    return out


def error(a, b):
    """max|a - b| and max|b|; NaN only matches NaN"""
    try:
        import numpy as np
        a, b = np.frombuffer(a), np.frombuffer(b)
        if a.size == 0: return 0., 0.
        d = np.abs(a - b); d[(a == b) | (np.isnan(a) & np.isnan(b))] = 0
        return (float('inf') if np.isnan(d).any() else float(d.max())), float(np.nanmax(np.abs(b)))
    except ImportError:
        d = [0. if x == y or (x != x and y != y) else abs(x - y) for x, y in zip(a, b)]
        return (float('inf') if any(x != x for x in d) else max(d, default=0.)), max((abs(y) for y in b if y == y), default=0.)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('new'); p.add_argument('old')
    p.add_argument('--tol', type=float, default=1e-8); p.add_argument('-v', action='store_true')
    opt = p.parse_args()
    new, old = read(opt.new), read(opt.old)
    bad = 0
    for name in sorted(set(new) ^ set(old)):
        print('%-16s only in %s' % (name, 'new' if name in new else 'old')); bad += 1
    rows = []
    for name in old:
        if name not in new: continue
        if len(new[name]) != len(old[name]):
            print('%-16s has %d values, was %d' % (name, len(new[name]), len(old[name]))); bad += 1; continue
        e, m = error(new[name], old[name])
        rows.append((e / m if m > 0 else (0. if e == 0 else float('inf')), name, m))
    rows.sort(reverse=True)
    bad += sum(r[0] > opt.tol for r in rows)
    for r, name, m in rows:
        if opt.v or r > opt.tol: print('%-16s %9.2e  of %9.2e' % (name, r, m))
    if rows: print('largest difference %.2e (%s), %d of %d arrays identical' % (rows[0][0], rows[0][1],
                   sum(r[0] == 0 for r in rows), len(rows)))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
