# -*- coding: utf-8 -*-
""" helpers of the physics checks """
import os, re, sys, ctypes, ctypes.util


def run_logged(FDTD, path, **kw):
    """ FDTD.Run(path, **kw) with the console output of openEMS captured; returns (log, timestep in s) """
    sys.stdout.flush()
    log_file = path.rstrip('/') + '.log'
    saved = os.dup(1)
    with open(log_file, 'w') as log:
        os.dup2(log.fileno(), 1)
        try:
            FDTD.Run(path, **kw)
        finally:
            try:
                ctypes.CDLL(ctypes.util.find_library('c')).fflush(None)
            except (OSError, AttributeError, TypeError):
                pass
            os.dup2(saved, 1)
            os.close(saved)
    text = open(log_file).read()
    m = re.search(r'FDTD timestep is: ([0-9.eE+-]+) s', text)
    if not m:
        raise RuntimeError('no timestep in the openEMS output:\n' + text[-2000:])
    if 'Create FDTD engine' not in text:
        raise RuntimeError('openEMS did not run:\n' + text[-2000:])
    return text, float(m.group(1))


def energy_check(log):
    """ the field energy of an openEMS run from its progress lines: (peak, last, min after the peak, in dB below
    the peak), whether the end criterion stopped it, and growth: dB the energy rose from its minimum after the
    peak to the end (a stable lossy run decays; a late instability shows as growth) """
    e = [float(v) for v in re.findall(r'Energy: ~([0-9.eE+-]+)', log)]
    ended = 'end-criteria' in log and 'reached after' in log
    m = re.search(r'end-criteria of .* reached after \d+ timesteps \(([-0-9.]+)dB\)', log)
    if not e:   # a short run: no progress lines
        return dict(ended=ended, decay_db=-float(m.group(1)) if m else float('nan'), growth_db=0.0, unstable=False)
    import math
    k = max(range(len(e)), key=lambda i: e[i])
    tail = e[k:]
    lo = min(tail)
    db = lambda a, b: 10 * math.log10(a / b) if a > 0 and b > 0 else float('inf')
    growth = db(tail[-1], lo) if lo > 0 else 0.0
    decay = -float(m.group(1)) if m else db(e[k], tail[-1])
    return dict(ended=ended, decay_db=decay, growth_db=growth, unstable=bool(growth > 3.0))
