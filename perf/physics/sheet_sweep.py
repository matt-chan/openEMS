# -*- coding: utf-8 -*-
"""
The invariance sweep of the conformal sheets: the same object turned and moved against the mesh. The
physics does not change, so neither may the answer, beyond the discretisation's smooth drift; a jump
where the sheet meets a node, line or plane of the mesh is a geometry bug. The gate for any change to
Operator_Ext_ConformalSheet.

  strip dipole 1.48 mm, h 0.4: turned 0..90 deg in 5 deg steps (against MoM)
  strip dipole at 0 and 20 deg, h 0.4: widths 1.30..1.70 (against itself: a fat wire's MoM reference
    is only good to ~0.5% here, its segments near the radius, so the resonance must be smooth in the width)
  sheet cylinder, h 1: the axis moved over a cell in fifths, x and y

Pass: every turned strip within 1% of MoM, no step between neighbours over 0.6%; the resonance against
width within 0.3% of a straight line; every cylinder within 0.8% (max over its five modes), the spread
under 0.4%.

    python sheet_sweep.py [--quick]
"""
import os, sys, re, subprocess, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


def run(args, env=None):
    e = dict(os.environ, **(env or {}))
    out = subprocess.run([PY] + args, cwd=HERE, env=e, capture_output=True, text=True).stdout
    return out


def strip(w, tilt, h, what='err'):
    out = run(['dipole.py', '--strip', str(w), '--sheet', '--tilt', str(tilt), '--h', str(h)])
    m = re.search(r'err ([+-][0-9.e+-]+)\)' if what == 'err' else r'f_res ([0-9.]+) MHz', out)
    return float(m.group(1)) if m else float('nan')


def cylinder(fx, fy, h):
    out = run(['sheet_cavity.py', '--h', str(h), '--wall', 'shell', '--engine', 'gpu'], {'SHEETCAV_OFF': f'{fx},{fy}', 'SHEETCAV_PAD': '11'})
    m = re.search(r'max \|err\| ([0-9.e+-]+)', out)
    return float(m.group(1)) if m else float('nan')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true', help='15 deg steps, fewer widths and offsets')
    a = ap.parse_args()
    ok = True
    tilts = range(0, 91, 15 if a.quick else 5)
    e = [strip(1.48, t, 0.4) for t in tilts]
    print('strip 1.48 mm, h 0.4, by tilt:', ' '.join(f'{t}:{x*100:+.2f}%' for t, x in zip(tilts, e)), flush=True)
    jumps = np.abs(np.diff(e))
    if np.nanmax(np.abs(e)) > 0.01 or (len(jumps) and np.nanmax(jumps) > 0.006) or np.isnan(e).any():
        ok = False
        print('  FAIL: tilt', flush=True)
    for tilt in (0, 20):
        ws = np.arange(1.30, 1.71, 0.10 if a.quick else 0.05)
        f = np.array([strip(round(w, 2), tilt, 0.4, 'f') for w in ws])
        r = f / np.polyval(np.polyfit(ws, f, 1), ws) - 1
        print(f'strip at {tilt} deg, h 0.4, by width (MHz, off a line):', ' '.join(f'{w:.2f}:{x:.2f},{y*100:+.2f}%' for w, x, y in zip(ws, f, r)), flush=True)
        if np.nanmax(np.abs(r)) > 0.003 or np.isnan(f).any():
            ok = False
            print('  FAIL: width', flush=True)
    fr = (0.0, 0.5) if a.quick else (0.0, 0.2, 0.4, 0.6, 0.8)
    c = [cylinder(fx, fy, 1) for fx in fr for fy in fr]
    print('cylinder h 1, axis offsets (fifths of a cell):', ' '.join(f'{x*100:.2f}%' for x in c), flush=True)
    if np.nanmax(c) > 0.008 or (np.nanmax(c) - np.nanmin(c)) > 0.004 or np.isnan(c).any():
        ok = False
        print('  FAIL: cylinder', flush=True)
    print('PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
