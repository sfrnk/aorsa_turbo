#!/usr/bin/env python3
"""Time the regression cases. Needs numpy and scipy, to read the timers in aorsa2d.nc.

  test/bench.py 529-JET-ql 529-JET                   one run of each with ./xaorsa2d
  test/bench.py 529-JET --ref ../old/xaorsa2d --repeat 3     alternate with a reference executable
  test/bench.py 529-JET --grid 1x1 --threads 10      1 rank with 10 threads
  test/bench.py 529-JET --set lmax=5                 change an input of aorsa2d.in
  test/bench.py --show ref new --top 10              compare stored results, with the largest timers
  test/bench.py 529-JET --ref ../old/xaorsa2d --same         are all output files identical? (for a refactoring)

Runs go one after the other, since parallel runs disturb each other. They use test/work/<label>/<case>/ and are
appended to test/work/<label>.json. Times are wall-clock seconds around mpirun, so they include the start and end of
MPI; the timers are those of src/prof_mod.f90. At most one thread per core: 10 on the laptop.
"""
import argparse, collections, filecmp, glob, json, os, re, shutil, statistics, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'python'))
import numpy as np
from aorsa_io import Run

WORK = os.path.join(HERE, 'work')


def set_input(text, name, value):
    """Set a namelist input, replacing all earlier settings of it"""
    text, n = re.subn(r'(?im)^(\s*%s\s*=\s*)[^,!\n/]*' % re.escape(name), lambda m: m[1] + value + ' ', text)
    if n: return text
    return re.sub(r'(?im)^(\s*&aorsa2din\b.*)$', lambda m: m[1] + '\n ' + name + ' = ' + value, text, count=1)


def prepare(case, d, grid, settings):
    src = os.path.join(HERE, case)
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    files = [f for f in glob.glob(src + '/*') if re.match(r'g[0-9_]|ZTABLE.TXT|Ztable$|grfont.dat', os.path.basename(f))]
    files += [os.path.join(src, f) for f in re.findall(r'-i (\S+)', open(src + '/test.sh').read())]
    for f in files: shutil.copy(f, d)
    text = open(src + '/aorsa2d.in').read()
    if grid: settings = dict(settings, nprow=grid[0], npcol=grid[1])
    for k, v in settings.items(): text = set_input(text, k, v)
    open(d + '/aorsa2d.in', 'w').write(text)
    pr, pc = (int(re.findall(r'(?im)^\s*%s\s*=\s*(\d+)' % k, text)[-1]) for k in ('nprow', 'npcol'))
    return pr * pc


def read_prof(d):
    """Timers and counters of the run in directory d: from aorsa2d.nc, or profstat.dat of older executables"""
    out, keys = {}, ('calls', 'self_min', 'self', 'self_max', 'total_min', 'total', 'total_max')
    if os.path.exists(d + '/aorsa2d.nc'):
        r = Run(d)
        if 'timer_name' not in r: return out
        for i, n in enumerate(r['timer_name']):
            out[n] = dict(zip(keys, map(float, [r['timer_calls'][i], *r['timer_self'][:, i], *r['timer_total'][:, i]])))
        for i, n in enumerate(r['counter_name']):
            out['#' + n] = dict(zip(('sum', 'max'), map(float, r['counter_value'][:, i])))
    elif os.path.exists(d + '/profstat.dat'):
        for line in open(d + '/profstat.dat'):
            f = line.rstrip('\n').split('|')
            if f[0] == 'T': out[f[1]] = dict(zip(keys, map(float, f[2:])))
            elif f[0] == 'C': out['#' + f[1]] = {'sum': float(f[2]), 'max': float(f[3])}
    return out


def run(case, exe, label, opt):
    d = os.path.join(WORK, label, case)
    n = prepare(case, d, opt.grid, opt.set)
    t = str(opt.threads)
    env = dict(os.environ, OMP_NUM_THREADS=t, OPENBLAS_NUM_THREADS=t, MKL_NUM_THREADS=t)
    env.setdefault('OMPI_MCA_pml', 'ob1')                    # as in run_case.sh
    if opt.dump: env['AORSA_DUMP'] = 'dump'
    os.sync()                                     # do not charge this run for writing out the previous one
    start = time.perf_counter()
    with open(d + '/logfile', 'w') as log:
        rc = subprocess.run(opt.mpirun.format(n=n, t=t).split() + [os.path.abspath(exe)], cwd=d, stdout=log,
                            stderr=subprocess.STDOUT, env=env).returncode
    wall = time.perf_counter() - start
    if rc:
        print('%-8s %s failed with status %d, see %s/logfile' % (label, case, rc, d), flush=True)
        if opt.same: return rc
        sys.exit(1)
    rec = dict(case=case, ranks=n, threads=opt.threads, set=opt.set, wall=wall, exe=os.path.abspath(exe),
               date=time.strftime('%F %T'), prof=read_prof(d))
    fn = os.path.join(WORK, label + '.json')
    data = json.load(open(fn)) if os.path.exists(fn) else []
    json.dump(data + [rec], open(fn, 'w'), indent=1)
    total = rec['prof'].get('total', {}).get('total_max')
    print('%-8s %-14s %2d x %-2d %9.3f s%s' % (label, case, n, opt.threads, wall,
          '   (%.3f s in the timers)' % total if total else ''), flush=True)
    return 0


def content(fn):
    """A file without what differs from run to run: the date of plots"""
    with open(fn, 'rb') as f: data = f.read()
    return re.sub(rb'%%CreationDate.*|/CreationDate.*', b'', data) if fn.endswith(('.ps', '.pdf')) else data


def different(x, y):
    """Names of the variables that are not the same in two netCDF files. Timers and the commit do not count"""
    a, b = Run(x), Run(y)
    names = {n for r in (a, b) for n in r.variables() if not n.startswith(('timer_', 'counter_'))}
    return sorted(n for n in names if n not in a or n not in b or not np.array_equal(a[n], b[n]))


def messages(fn):
    """Printed output without spacing, times and the git commit; sorted, because the lines of several ranks mix"""
    skip = re.compile(r'git|time for|flops|peak memory', re.I)
    with open(fn, errors='replace') as f: lines = re.split(r'\n *timer +calls', f.read())[0].split('\n')
    return sorted(' '.join(l.split()) for l in lines if l.strip() and not skip.search(l))


def same(case, label, ref, fail):
    """Compare all output files of two runs byte for byte. Printed output (logfile, out15) may differ in spacing"""
    a, b = (os.path.join(WORK, l, case) for l in (label, ref))
    if fail[0] or fail[1]:
        print('SAME?    %s: status %d, reference %d' % (case, *fail)); return fail[0] == fail[1]
    files = sorted(set(os.listdir(a)) | set(os.listdir(b)))
    bad = []
    for f in files:
        x, y = os.path.join(a, f), os.path.join(b, f)
        if f == 'profstat.dat': continue
        if not (os.path.exists(x) and os.path.exists(y)): bad.append(f + ' (only in one)')
        elif f.endswith('.nc'): bad += ['%s: %s' % (f, n) for n in different(x, y)]
        elif f in ('logfile', 'out15'):
            new, old = (collections.Counter(messages(z)) for z in (x, y))
            if new != old:
                print('  note: the text of %s differs (%d lines new, %d gone)' % (f, sum((new - old).values()), sum((old - new).values())))
                for sign, d in ('+', new - old), ('-', old - new): print(*('    %s %s' % (sign, l[:110]) for l in list(d)[:4]), sep='\n')
        elif not filecmp.cmp(x, y, shallow=False) and content(x) != content(y): bad.append(f)
    print('%s %s: %d files%s' % ('DIFFER  ' if bad else 'SAME    ', case, len(files), ', different: ' + ' '.join(bad) if bad else ''),
          flush=True)
    return not bad


def show(labels, top):
    data = [json.load(open(os.path.join(WORK, l + '.json'))) for l in labels]
    key = lambda r: (r['case'], r['ranks'], r['threads'], str(r['set']))
    for case in sorted({r['case'] for d in data for r in d}):
        first = None
        for l, d in zip(labels, data):
            for k in sorted({key(r) for r in d if r['case'] == case}):
                rr = [r for r in d if key(r) == k]
                m = statistics.median(r['wall'] for r in rr)
                first = first or m
                print('%-14s %-10s %2d x %-2d %9.3f s  n=%d (%.3f-%.3f)  speedup %.2f  %s' % (case, l, k[1], k[2], m, len(rr),
                      min(r['wall'] for r in rr), max(r['wall'] for r in rr), first / m, k[3] if k[3] != '{}' else ''))
                names = {n for r in rr for n in r['prof'] if n[0] != '#'}
                med = {n: statistics.median(r['prof'].get(n, {}).get('self', 0.) for r in rr) for n in names}
                for n in sorted(med, key=lambda n: -med[n])[:top]:
                    print('      %-36s %10.4f s  %5.1f %%' % (n if n != 'total' else 'untimed', med[n], 100 * med[n] / m))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('cases', nargs='*')
    p.add_argument('--exe', default=os.path.join(HERE, '..', 'xaorsa2d'))
    p.add_argument('--label', default='new', help='name of the results (default "new"; the reference is "ref")')
    p.add_argument('--ref', help='reference executable, run alternately with --exe')
    p.add_argument('--repeat', type=int, default=1)
    p.add_argument('--grid', type=lambda s: s.split('x'), help='process grid nprow x npcol (default: from aorsa2d.in)')
    p.add_argument('--threads', type=int, default=1, help='threads per rank (default 1)')
    p.add_argument('--set', action='append', default=[], metavar='NAME=VALUE', help='input of aorsa2d.in')
    p.add_argument('--dump', action='store_true', help='write the full-precision dump (compare_dump.py)')
    p.add_argument('--same', action='store_true', help='compare all output files with those of --ref, byte for byte. '
                   'Build both with OPTIMIZATION="-O1 -ffp-contract=off", so that they round in the same way')
    p.add_argument('--mpirun', default='mpirun --map-by slot:PE={t} --bind-to core -n {n}')
    p.add_argument('--show', nargs='+', metavar='LABEL'); p.add_argument('--top', type=int, default=0)
    opt = p.parse_args()
    if opt.show: return show(opt.show, opt.top)
    if not opt.cases: p.error('no case given')
    opt.set = dict(s.split('=', 1) for s in opt.set)
    if opt.same:
        if not opt.ref: p.error('--same needs --ref')
        opt.dump, ref = True, opt.label + '-ref'
        ok = [same(c, opt.label, ref, [run(c, opt.exe, opt.label, opt), run(c, opt.ref, ref, opt)]) for c in opt.cases]
        return 0 if all(ok) else 1
    for _ in range(opt.repeat):
        for case in opt.cases:
            if opt.ref: run(case, opt.ref, 'ref', opt)
            run(case, opt.exe, opt.label, opt)


if __name__ == '__main__':
    sys.exit(main())
