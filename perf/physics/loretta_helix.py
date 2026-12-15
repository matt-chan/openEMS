# -*- coding: utf-8 -*-
"""
The loretta spring helix (round 0.4 mm wire, board rev 0.6 head), staircase against conformal metal.

The model is helix_antenna.py's spring25 case with a round wire (the `_wire` option) from the
loretta research scripts (~/opt/loretta-sim5/hardware/sim/rf-helix, imported read-only; nothing is
written there). Those scripts note that staircasing changes the helix's electrical length, so a
helix is retuned per mesh; a method that converges shows its resonance and impedance settle with h.

Reported: the resonance (X crossing zero nearest 915 MHz), Z at 915 MHz, the run's timestep and
steps and the cell count, so cost at equal error can be compared across h and methods.

    python loretta_helix.py --h 0.5 [--conformal] [--turns 5.6] --out x.json
"""

import os, sys, json, argparse, tempfile, time
import numpy as np

SRC = os.path.expanduser('~/opt/loretta-sim5/hardware/sim/rf-helix')
sys.path.insert(0, SRC)
import helix_antenna as ha  # noqa: E402
from common import run_logged  # noqa: E402


def build(h, turns, conformal):
    r, yc, L = ha.HELICES['spring25']
    hx = ha.hel(r, yc, L, turns, wire_r=0.4)
    hx['helix']['z0'] = 9.7
    hx['helix']['round'] = True
    s = ha.device('helix', ext=hx['ext'], helix=hx['helix'], rev06=True, mesh_h=h)
    if conformal:
        s.metal.SetAttributeValue('Conformal', '1')
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=0.5, help='mesh step at the coil, mm')
    ap.add_argument('--turns', type=float, default=5.6)
    ap.add_argument('--conformal', action='store_true')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--endcrit', type=float, default=1e-4)
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.out:
        a.out = os.path.abspath(a.out)

    s = build(a.h, a.turns, a.conformal)
    s.fdtd.SetEndCriteria(a.endcrit)
    sim = tempfile.mkdtemp(prefix=f'helix_{a.h}_{"conf" if a.conformal else "stair"}_')
    t0 = time.time()
    log, dt = run_logged(s.fdtd, sim, cleanup=True, engine=a.engine, verbose=1)
    wall = time.time() - t0
    import re
    cells = int(float(re.search(r'--> ([0-9.e+]+) FDTD cells', log).group(1)))
    steps = int(re.findall(r'Time for (\d+) iterations', log)[-1])

    f = np.linspace(s.f0 - s.fc, s.f0 + s.fc, 2001)
    s.port.CalcPort(sim, f)
    z = s.port.uf_tot / s.port.if_tot
    k915 = int(np.argmin(np.abs(f - 0.915e9)))
    x = np.imag(z)
    cross = [i for i in range(len(f) - 1) if (x[i] <= 0 < x[i + 1]) or (x[i] >= 0 > x[i + 1])]
    f_res = None
    if cross:
        i = min(cross, key=lambda i: abs(f[i] - 0.915e9))
        f_res = float(f[i] - x[i] * (f[i + 1] - f[i]) / (x[i + 1] - x[i]))
    res = dict(test='loretta_helix', h=a.h, turns=a.turns, conformal=a.conformal, engine=a.engine, dt=dt,
               steps=steps, cells=cells, wall_s=wall, f_res=f_res, z915=[float(z[k915].real), float(z[k915].imag)],
               f=f[::10].tolist(), z_re=np.real(z[::10]).tolist(), z_im=np.imag(z[::10]).tolist())
    print(f"helix h={a.h} {'conformal' if a.conformal else 'staircase'}: f_res {f_res/1e6 if f_res else float('nan'):.2f} MHz, "
          f"Z915 {z[k915].real:.2f}{z[k915].imag:+.2f}j, {cells/1e6:.2f} Mcells, {steps} steps, dt {dt:.3e}, {wall:.0f} s")
    if a.out:
        with open(a.out, 'w') as fh:
            json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
