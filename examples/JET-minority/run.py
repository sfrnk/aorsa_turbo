#!/usr/bin/env python3
"""Run this case with other inputs and print the absorbed power.

  ./run.py                                      the case as it is in aorsa2d.in, in run_base/
  ./run.py H10 xn2=4e18 xn2lim=0.8e18           change inputs, in run_H10/ (an older run of this name is replaced)
  ./run.py fine nmodesx=96 nmodesy=96 -t 8      with 8 threads (default: the number of cores)
  ./run.py --list                               all runs so far

XAORSA=/path/to/xaorsa2d runs another executable. Plots: ../../python/plot_aorsa.py run_base --summary, or without
--summary for all pages. Needs numpy and scipy.
"""
import os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
sys.path[:0] = [os.path.join(ROOT, 'test'), os.path.join(ROOT, 'python')]
from aorsa_io import Run
from bench import set_input
from update_input import items

HEAD = '%-12s %15s %15s %15s %8s %9s   %s' % ('E*.J / wdot, %', 'e', 'D', 'H', 'artif.', 'balance', 'changed')


def cores():
    try:
        out = subprocess.run(['lscpu', '-p=core,socket'], capture_output=True, text=True, check=True).stdout
        return len({l for l in out.split('\n') if l and l[0] != '#'})
    except (OSError, subprocess.CalledProcessError):
        return os.cpu_count() or 1


def powers(d):
    """E*.J and wdot of e, D and H in % of the emitted power, artificial absorption, sum"""
    m = Run(d).mode(0)
    f = 100/m['p_antenna'].real
    return [(f*a, f*b) for a, b in zip(m['p_redotj'], m['p_wdot'])][:3], f*m['p_artificial'], f*(m['p_redotj'].sum() + m['p_artificial'])


def changed(d):
    """The inputs of the run in d that are not as in aorsa2d.in of this directory"""
    run, here = ({i.name + i.index: i for i in items(open(f + '/aorsa2d.in').read())} for f in (d, HERE))
    new = [k + '=' + ''.join(i.value.split()) for k, i in run.items() if k not in here or i.words() != here[k].words()]
    return ' '.join(new + [k + '=default' for k in here if k not in run])


def row(label):
    """One line of the table"""
    d = os.path.join(HERE, 'run_' + label)
    p, artificial, balance = powers(d)
    return '%-14s %15s %15s %15s %8s %9.3f   %s' % (label, *('%.1f / %.1f' % q for q in p),
        '%.1f' % artificial, balance, changed(d))


def main():
    args = sys.argv[1:]
    if '-h' in args or '--help' in args: print(__doc__); return
    if '--list' in args:
        print(HEAD)
        for d in sorted(os.listdir(HERE)):
            if not d.startswith('run_') or not os.path.exists(os.path.join(HERE, d, 'aorsa2d.in')): continue
            print(row(d[4:]) if os.path.exists(os.path.join(HERE, d, 'aorsa2d.nc')) else d[4:] + ': no aorsa2d.nc, run it again')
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
    print(HEAD); print(row(label))


if __name__ == '__main__': main()
