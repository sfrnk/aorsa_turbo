#!/usr/bin/env python3
"""Compare two text output files with a numeric tolerance.

usage: compare.py [--layout FILE] [--rtol R] [--atol A] [-q] new gold

Without --layout, numbers must satisfy
    |new - gold| <= atol + rtol*|gold|
and all other tokens must match exactly.

With --layout, the file is split into the named quantities listed in FILE
(see out38.layout) and a number is accepted if it is
    within one unit of the last printed digit, or
    within noise * max|gold array|  (values that are zero up to rounding).
Differences are reported per quantity.

Fortran D exponents and exponents without 'E' are accepted. NaN matches only
NaN. Exit status is 0 if the files agree, 1 if they differ, 2 on usage/IO
error. Standard library only, so it runs on the CI images without numpy.
"""
import argparse
import math
import re
import sys

NUMBER = re.compile(r'^([-+]?)(\d+\.?\d*|\.\d+)(?:[EeDd]?([-+]\d+)|[EeDd](\d+))?$')


def tokens(path):
    with open(path) as f:
        return f.read().split()


def parse(tok):
    """Return (value, size of one unit in the last printed digit), or None."""
    m = NUMBER.match(tok)
    if not m:
        try:
            return float(tok), 0.0      # NaN, Infinity
        except ValueError:
            return None
    sign, mant, e1, e2 = m.groups()
    exp = int(e1 or e2 or 0)
    ndec = len(mant.partition('.')[2])
    return float(f'{sign}{mant}e{exp}'), float(f'1e{exp - ndec}')


def error(tn, tg):
    """Return (|new - gold|, unit, |gold|); the error is inf if not comparable."""
    n, g = parse(tn), parse(tg)
    if n is None or g is None:
        return (0.0 if tn == tg else math.inf), 0.0, 0.0
    if not (math.isfinite(n[0]) and math.isfinite(g[0])):
        same = n[0] == g[0] or (math.isnan(n[0]) and math.isnan(g[0]))
        return (0.0 if same else math.inf), 0.0, 0.0
    return abs(n[0] - g[0]), max(n[1], g[1]), abs(g[0])


def compare_plain(new, gold, a):
    """Token by token; returns the number of mismatches."""
    nbad, worst = 0, 0.0
    for i, (tn, tg) in enumerate(zip(new, gold)):
        d, _, g = error(tn, tg)
        if d > a.atol + a.rtol * g:
            nbad += 1
            worst = max(worst, d / max(g, a.atol))
            if not a.quiet and nbad <= a.max_report:
                print(f'  token {i}: {tn} vs gold {tg}')
    if nbad and not a.quiet:
        print(f'  worst relative error {worst:.3g}')
    return nbad


def read_layout(path):
    with open(path) as f:
        for line in f:
            words = line.split('#')[0].split()
            if words:
                yield words


def compare_layout(new, gold, a):
    """Quantity by quantity; returns the number of mismatches."""
    dims, pos, nbad, nquant = {}, 0, 0, 0
    for name, *rest in read_layout(a.layout):
        if name == 'int':
            tn, tg = new[pos:pos + len(rest)], gold[pos:pos + len(rest)]
            if tn != tg:
                print(f'  {" ".join(rest)}: {" ".join(tn)} vs gold {" ".join(tg)}')
                print('  sizes differ, or a quantity before this point was added or'
                      f' removed; if so, update {a.layout} and the gold file')
                return nbad + 1
            try:
                dims.update(zip(rest, map(int, tg)))
            except ValueError:
                sys.exit(f'compare: {a.layout} does not fit {a.gold} at "{" ".join(rest)}"')
            pos += len(rest)
            continue

        size = math.prod(int(f) if f.isdigit() else dims[f] for f in rest[0].split('*'))
        tol = next((float(w[4:]) for w in rest[1:] if w.startswith('tol=')), None)
        errs = [error(tn, tg) for tn, tg in zip(new[pos:pos + size], gold[pos:pos + size])]
        scale = max((g for _, _, g in errs), default=0.0)
        floor = (a.noise if tol is None else tol) * scale
        bad = [(d, k) for k, (d, unit, _) in enumerate(errs)
               if d > max(1.001 * unit, floor)]
        if bad:
            nbad += len(bad)
            nquant += 1
            if not a.quiet and nquant <= a.max_report:
                d, k = max(bad)
                rel = d / scale if scale else math.inf
                print(f'  {name}: {len(bad)} of {size} differ, worst at element {k + 1}:'
                      f' {new[pos + k]} vs gold {gold[pos + k]} ({rel:.2g} of max)')
        pos += size
    if nquant > a.max_report and not a.quiet:
        print(f'  ... and {nquant - a.max_report} more quantities (--max-report N shows more)')
    if pos != len(gold):
        print(f'  {a.layout} describes {pos} values but gold has {len(gold)}; update the layout')
        return nbad + 1
    return nbad


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('new')
    p.add_argument('gold')
    p.add_argument('--layout', help='file naming the quantities in the output')
    p.add_argument('--rtol', type=float, default=1e-6, help='without --layout')
    p.add_argument('--atol', type=float, default=1e-12, help='without --layout')
    p.add_argument('--noise', type=float, default=1e-5,
                   help='with --layout: accepted error relative to the largest value')
    p.add_argument('-q', '--quiet', action='store_true')
    p.add_argument('--max-report', type=int, default=10,
                   help='number of individual mismatches or quantities to print')
    a = p.parse_args()

    try:
        new, gold = tokens(a.new), tokens(a.gold)
        nbad = compare_layout(new, gold, a) if a.layout else compare_plain(new, gold, a)
    except OSError as e:
        print(f'compare: {e}', file=sys.stderr)
        return 2

    ok = not nbad and len(new) == len(gold)
    if not ok or not a.quiet:
        msg = f'{"OK" if ok else "FAIL"} {a.new}: {len(new)} values, {nbad} differ'
        if len(new) != len(gold):
            msg += f', LENGTH MISMATCH (gold has {len(gold)})'
        print(msg)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
