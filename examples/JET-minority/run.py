#!/usr/bin/env python3
"""Run this case with other inputs and print the absorbed power.

  ./run.py                                      the case as it is in aorsa2d.in, in run_base/
  ./run.py H10 xn2=4e18 xn2lim=0.8e18           change inputs, in run_H10/ (an older run of this name is replaced)
  ./run.py fine nmodesx=96 nmodesy=96 -t 8      with 8 threads (default: the number of cores)
  ./run.py --list                               all runs so far

XAORSA=/path/to/xaorsa2d runs another executable. Needs only the Python standard library.
"""
import os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'test'))
from bench import set_input

HEAD = '%-12s %15s %15s %15s %8s %9s   %s' % ('E*.J / wdot, %', 'e', 'D', 'H', 'artif.', 'balance', 'changed')


def cores():
    try:
        out = subprocess.run(['lscpu', '-p=core,socket'], capture_output=True, text=True, check=True).stdout
        return len({l for l in out.split('\n') if l and l[0] != '#'})
    except (OSError, subprocess.CalledProcessError):
        return os.cpu_count() or 1


def powers(text):
    """E*.J and wdot of e, D and H in % of the emitted power, artificial absorption, sum"""
    if 'Power balance' in text:                              # symmetric_op > 0
        t = text[text.index('Power balance'):][:1000]
        p = [(float(a), float(b)) for a, b in re.findall(r'(?:electrons|ion) +(\S+) +(\S+)', t)[:3]]
        return p, float(re.search(r'artificial +(\S+)', t)[1]), float(re.search(r'artificial +(\S+)\n* *\n', t[t.index('E*.J +'):])[1])
    absorbed, emitted = (float(re.search(n + r' += +(\S+) W/rad', text)[1]) for n in ('total power absorbed', 'real power emitted'))
    watts = [float(w) for w in re.findall(r'power absorbed by (?:electrons|majority ions|minority ions) += +(\S+) Watts', text)]
    total = float(re.search(r'total power absorbed += +(\S+) Watts', text)[1])*emitted/absorbed
    return [(100*a/total, 100*b/total) for a, b in zip(watts[:3], watts[3:6])], None, 100*absorbed/emitted


def row(label):
    """One line of the table"""
    d = os.path.join(HERE, 'run_' + label)
    with open(d + '/out15') as f: p, artificial, balance = powers(f.read())
    with open(d + '/changed') as f: changed = f.read()
    return '%-14s %15s %15s %15s %8s %9.3f   %s' % (label, *('%.1f / %.1f' % q for q in p),
        '' if artificial is None else '%.1f' % artificial, balance, changed)


def main():
    args = sys.argv[1:]
    if '-h' in args or '--help' in args: print(__doc__); return
    if '--list' in args:
        print(HEAD)
        for d in sorted(os.listdir(HERE)):
            if d.startswith('run_') and os.path.exists(os.path.join(HERE, d, 'changed')): print(row(d[4:]))
        return
    threads = str(cores())
    if '-t' in args: i = args.index('-t'); threads = args[i+1]; del args[i:i+2]
    settings = [a.split('=', 1) for a in args if '=' in a]
    label = ([a for a in args if '=' not in a] or ['base'])[0]
    if not re.fullmatch(r'[\w.+-]+', label): sys.exit('label: letters, digits and . + - _ only')
    exe = os.path.abspath(os.environ.get('XAORSA', os.path.join(ROOT, 'xaorsa2d')))
    if not os.path.exists(exe): sys.exit(exe + ' not found, run make first')

    d = os.path.join(HERE, 'run_' + label)
    shutil.rmtree(d, ignore_errors=True); os.mkdir(d)
    with open(HERE + '/aorsa2d.in') as f: text = f.read()
    for k, v in settings: text = set_input(text, k, v)
    with open(d + '/aorsa2d.in', 'w') as f: f.write(text)
    for f in os.listdir(HERE):
        if f.startswith('g_'): shutil.copy(os.path.join(HERE, f), d)
    env = dict(os.environ, OMP_NUM_THREADS=threads, OPENBLAS_NUM_THREADS=threads)
    env.setdefault('OMPI_MCA_pml', 'ob1')
    print('running in %s with %s threads ...' % (os.path.relpath(d), threads), flush=True)
    with open(d + '/logfile', 'w') as log:
        rc = subprocess.run(['mpirun', '--bind-to', 'none', '-n', '1', exe], cwd=d, env=env, stdout=log,
                            stderr=subprocess.STDOUT).returncode
    if rc:
        with open(d + '/logfile') as f: print(f.read()[-1500:])
        sys.exit('failed with status %d, see %s/logfile' % (rc, os.path.relpath(d)))
    with open(d + '/changed', 'w') as f: f.write(' '.join('='.join(s) for s in settings))
    print(HEAD); print(row(label))


if __name__ == '__main__': main()
