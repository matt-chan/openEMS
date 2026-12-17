# -*- coding: utf-8 -*-
"""
The operator setup of the loretta flex model (perf/physics/flex_sheet.py of the algorithm worktree,
staircase conducting sheet) with a build's library: the setup time from the log, the operator dump
and the probes of a short run, to compare two builds bit for bit.

    DYLD_LIBRARY_PATH=~/personal/openEMS/installs/oems-<name>/lib \\
      python setup_check.py --fine 0.5 --nrts 200 --dir <out> [--threads N] [--engine gpu]

Writes <out>/sim (operator_dump.vtr, the port probes, the log) and prints the setup lines of the log.
"""
import os, sys, runpy, argparse, re

PHYS = os.path.expanduser('~/personal/openEMS/src/openEMS-algo/perf/physics')

ap = argparse.ArgumentParser()
ap.add_argument('--fine', type=float, default=0.5)
ap.add_argument('--nrts', type=int, default=200)
ap.add_argument('--dir', required=True)
ap.add_argument('--threads', type=int, default=0)
ap.add_argument('--engine', default='gpu')
ap.add_argument('--sheet', action='store_true')
ap.add_argument('--dump', action='store_true', help='also the operator dump (debug_operator)')
ap.add_argument('--no-dump', dest='dump', action='store_false')
a = ap.parse_args()

out = os.path.abspath(a.dir)
os.makedirs(out, exist_ok=True)
sys.path.insert(0, PHYS)
import common  # noqa: E402

inner = common.run_logged


def run_fixed(fdtd, path, **kw):
    """ run_logged() into <out>/sim, kept, with the debug dump """
    kw['cleanup'] = True
    if a.dump:
        kw['debug_operator'] = True
    if a.threads:
        kw['numThreads'] = a.threads
    sim = os.path.join(out, 'sim')
    log, dt = inner(fdtd, sim, **kw)
    for line in log.splitlines():
        if re.search(r'[Cc]reat|[Tt]ime for|threads|timestep is|FDTD cells', line):
            print('LOG', line, flush=True)
    return log, dt


common.run_logged = run_fixed
os.environ['FLEX_NRTS'] = str(a.nrts)
sys.argv = [os.path.join(PHYS, 'flex_sheet.py'), '--fine', str(a.fine), '--engine', a.engine] + (['--sheet'] if a.sheet else []) + ['--out', os.path.join(out, 'res.json')]
sys.path.insert(0, PHYS)
try:
    runpy.run_path(sys.argv[0], run_name='__main__')
except SystemExit:
    pass
except Exception as e:   # flex_sheet.py post-processes its own temporary directory: not needed here
    print('post-processing skipped:', type(e).__name__, flush=True)
