#!/usr/bin/env python3
"""Where the cells and timesteps of a loretta model go: the mesh of a case of helix_antenna_flex.py (read only,
nothing is run), and what a subgrid could save. A cell is 'near' if it lies within `pad` mm of the structure's
bounding box (the fine region a subgrid would keep); the rest only needs the far-field cell size.

    python mesh_budget.py o2t18_t06_r06_flex_j87_cf56 [--pad 2]
"""
import argparse, os, sys
import numpy as np

LORETTA = os.path.expanduser('~/opt/loretta-sim5/hardware/sim/rf-helix')
sys.path.insert(0, LORETTA)

C0 = 299792458.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--pad', type=float, default=2.0)
    ap.add_argument('--module', default='helix_antenna_flex')
    a = ap.parse_args()
    import importlib
    ha = importlib.import_module(a.module)
    lo_hi = {}
    orig = ha.Scene.finish if hasattr(ha, 'Scene') else None
    import ble_antenna
    fin = ble_antenna.Scene.finish

    def spy(self, lo, hi, *k, **kw):
        lo_hi['lo'], lo_hi['hi'] = list(lo), list(hi)
        return fin(self, lo, hi, *k, **kw)
    ble_antenna.Scene.finish = spy
    s = ha.case(a.case) if hasattr(ha, 'case') else ha.CASES[a.case]()
    L = [np.array(s.mesh.GetLines(ax)) for ax in 'xyz']
    d = [np.diff(l) for l in L]
    n = [len(x) for x in d]
    cells = n[0] * n[1] * n[2]
    lo, hi = lo_hi['lo'], lo_hi['hi']
    print(f"{a.case}: {n[0]} x {n[1]} x {n[2]} = {cells/1e6:.2f} M cells; structure box "
          f"{[round(v,1) for v in lo]} .. {[round(v,1) for v in hi]}")
    # CFL timestep of the graded mesh (uniform-material bound): min over cells of 1/(c sqrt(sum 1/d^2))
    dmin = [x.min() for x in d]
    dt = 1e-3 / (C0 * np.sqrt(sum(1 / x ** 2 for x in dmin)))
    print(f"min cell {[round(x,3) for x in dmin]} mm, CFL dt {dt:.3e} s")
    near = []
    for i in range(3):
        c = (L[i][:-1] + L[i][1:]) / 2
        near.append((c > lo[i] - a.pad) & (c < hi[i] + a.pad))
    nn = [int(x.sum()) for x in near]
    ncells = nn[0] * nn[1] * nn[2]
    print(f"near the structure (pad {a.pad} mm): {nn[0]} x {nn[1]} x {nn[2]} = {ncells/1e6:.2f} M cells "
          f"({100*ncells/cells:.0f}%); the other {100*(1-ncells/cells):.0f}% are far cells that only exist because "
          f"lines run through the whole domain")
    for i, ax in enumerate('xyz'):
        far = d[i][~near[i]]
        print(f"  {ax}: near {nn[i]} cells of {d[i][near[i]].min():.2f}-{d[i][near[i]].max():.2f} mm; far {len(far)} "
              f"cells of {far.min():.2f}-{far.max():.2f} mm")
    # a subgrid: the near box at its own mesh and dt; outside, a coarse uniform mesh of h_c with dt_c
    for hc in (1.0, 2.0, 3.0):
        span = [L[i][-1] - L[i][0] for i in range(3)]
        nb = [max(1, round((hi[i] - lo[i] + 2 * a.pad) / hc)) for i in range(3)]
        nt = [round(span[i] / hc) for i in range(3)]
        coarse = nt[0] * nt[1] * nt[2] - nb[0] * nb[1] * nb[2]
        dtc = hc * 1e-3 / (C0 * np.sqrt(3))
        ratio = max(1, int(dtc / dt))
        work_now = cells
        work_sg = ncells + coarse / ratio
        print(f"subgrid, coarse {hc} mm outside: {coarse/1e6:.2f} M coarse cells stepping {ratio}x less often; "
              f"cell updates per fine step {work_sg/1e6:.2f} M vs {work_now/1e6:.2f} M now: {work_now/work_sg:.1f}x")


if __name__ == '__main__':
    main()
