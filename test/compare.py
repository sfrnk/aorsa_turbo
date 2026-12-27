#!/usr/bin/env python3
"""Compare two text output files token by token with a numeric tolerance.

usage: compare.py [--rtol R] [--atol A] [-q] new gold

Tokens that parse as floats are compared with
    |new - gold| <= atol + rtol*|gold|
all other tokens must match exactly. Fortran D exponents are accepted.
Exit status is 0 if the files agree, 1 if they differ, 2 on usage/IO error.
Standard library only, so it runs on the CI images without numpy.
"""
import argparse
import math
import re
import sys

# Fortran omits the 'E' when the exponent has three digits, e.g. 1.234-290
BARE_EXP = re.compile(r'^([-+]?(?:\d+\.\d*|\.\d+|\d+))([-+]\d{3})$')


def tokens(path):
    with open(path) as f:
        for line in f:
            yield from line.split()


def as_float(tok):
    m = BARE_EXP.match(tok)
    if m:
        tok = m.group(1) + 'E' + m.group(2)
    try:
        return float(tok.replace('D', 'E').replace('d', 'e'))
    except ValueError:
        return None


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('new')
    p.add_argument('gold')
    p.add_argument('--rtol', type=float, default=1e-6)
    p.add_argument('--atol', type=float, default=1e-12)
    p.add_argument('-q', '--quiet', action='store_true')
    p.add_argument('--max-report', type=int, default=5,
                   help='number of individual mismatches to print')
    a = p.parse_args()

    try:
        new, gold = list(tokens(a.new)), list(tokens(a.gold))
    except OSError as e:
        print(f'compare: {e}', file=sys.stderr)
        return 2

    nbad = 0
    worst = 0.0
    for i, (tn, tg) in enumerate(zip(new, gold)):
        fn, fg = as_float(tn), as_float(tg)
        if fn is None or fg is None:
            ok = tn == tg
            err = 0.0 if ok else math.inf
        elif math.isnan(fn) or math.isnan(fg):
            ok = math.isnan(fn) and math.isnan(fg)
            err = 0.0 if ok else math.inf
        else:
            d = abs(fn - fg)
            ok = d <= a.atol + a.rtol * abs(fg)
            err = d / max(abs(fg), a.atol)
        if not ok:
            nbad += 1
            worst = max(worst, err)
            if not a.quiet and nbad <= a.max_report:
                print(f'  token {i}: {tn} vs gold {tg}')

    nlen = len(new) != len(gold)
    status = 'OK' if not nbad and not nlen else 'FAIL'
    if not a.quiet or status == 'FAIL':
        msg = f'{status} {a.new}: {len(new)} tokens, {nbad} differ'
        if nbad:
            msg += f', worst rel err {worst:.3g}'
        if nlen:
            msg += f', LENGTH MISMATCH (gold has {len(gold)})'
        print(msg)
    return 0 if status == 'OK' else 1


if __name__ == '__main__':
    sys.exit(main())
