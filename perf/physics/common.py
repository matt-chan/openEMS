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
