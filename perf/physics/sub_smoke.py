# -*- coding: utf-8 -*-
"""
A short wire dipole in free space, with or without a refined box around it (OPENEMS_SUBGRID): the
energy history and the port impedance, for a quick look at the coupling.

    python sub_smoke.py [--sub 3] [--hc 1.0] [--hl 10] [--steps 20000] [--dcfree] [--empty]
"""
import os, sys, argparse, tempfile, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sub', type=int, default=0)
    ap.add_argument('--hc', type=float, default=1.0, help='the coarse step, mm (the box at hc/sub)')
    ap.add_argument('--hl', type=float, default=10.0, help='the half length, mm')
    ap.add_argument('--steps', type=int, default=20000)
    ap.add_argument('--dcfree', action='store_true')
    ap.add_argument('--empty', action='store_true', help='no wire: the port alone')
    ap.add_argument('--engine', default='cpu')
    ap.add_argument('--bx', type=float, default=3.0, help='the box half width across the wire, mm')
    ap.add_argument('--bz', type=float, default=2.0, help='the box margin past the wire tips, mm')
    ap.add_argument('--abrupt', action='store_true', help='no box: fine lines in the box region, coarse ones (hc) outside, no grading')
    ap.add_argument('--coarsen', action='store_true', help='the --uniform mesh drawn, the box coarsened outside by --sub')
    ap.add_argument('--uniform', action='store_true', help='no box, the whole fine region at hc/sub')
    a = ap.parse_args()
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    from common import run_logged
    FDTD = openEMS(NrTS=a.steps, EndCriteria=1e-6)
    FDTD.SetGaussExcite(6e9, 4e9, dc_free=a.dcfree) if 'dc_free' in openEMS.SetGaussExcite.__doc__ or True else None
    FDTD.SetBoundaryCond(['PML_8'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    G = 1.0
    if not a.empty:
        m = CSX.AddMetal('wire')
        m.AddBox([0, 0, G / 2], [0, 0, a.hl], priority=10)
        m.AddBox([0, 0, -a.hl], [0, 0, -G / 2], priority=10)
    port = FDTD.AddLumpedPort(1, 50, [0, 0, -G / 2], [0, 0, G / 2], 'z', 1.0, priority=20)
    h = a.hc / a.sub if ((a.uniform or a.coarsen) and a.sub) else a.hc
    nb = [np.ceil(a.bx / h), np.ceil(a.bx / h), np.ceil((a.hl + a.bz) / h)]
    far = 30.0
    for i, ax in enumerate('xyz'):
        lines = list(np.arange(-nb[i], nb[i] + 1) * h) + [-far - (a.hl if ax == 'z' else 0), far + (a.hl if ax == 'z' else 0)]
        if ax == 'z':
            lines += [-G / 2, G / 2]
        mesh.AddLine(ax, lines)
    if a.abrupt:
        hf = a.hc / a.sub
        for i, ax in enumerate('xyz'):
            b = nb[i] * a.hc
            ext = far + (a.hl if ax == 'z' else 0)
            co = np.arange(np.ceil(b / a.hc), np.floor(ext / a.hc) + 1) * a.hc
            fi = np.arange(-round(b / hf), round(b / hf) + 1) * hf
            mesh.SetLines(ax, np.unique(np.round(np.concatenate([-co, fi, co] + ([[-G / 2, G / 2]] if ax == 'z' else [])), 9)))
    else:
        mesh.SmoothMeshLines('all', 3.0, 1.3)
    if a.sub and not a.uniform and not a.abrupt:
        box = []
        for i in range(3):
            box += [-nb[i] * h, nb[i] * h]
        os.environ['OPENEMS_SUBGRID'] = ','.join(f'{v:.6g}' for v in box + [a.sub] + ([1] if a.coarsen else []))
    else:
        os.environ.pop('OPENEMS_SUBGRID', None)
    sim = tempfile.mkdtemp(prefix='subsmoke_')
    log, dt = run_logged(FDTD, sim, cleanup=True, engine=a.engine, verbose=1)
    en = re.findall(r'Timestep:\s+(\d+).*Energy: ~([0-9.e+-]+) \(\s*-?\s*([0-9.]+)dB\)', log)
    print('energy (ts, dB):', ' '.join(f'{t}:{d}' for t, e, d in en[::max(1, len(en) // 12)]))
    cells = re.search(r'--> ([0-9.e+]+) FDTD cells', log)
    f = np.linspace(2e9, 10e9, 81)
    port.CalcPort(sim, f)
    z = port.uf_tot / port.if_tot
    x = np.imag(z)
    fr = None
    for i in range(len(f) - 1):
        if x[i] <= 0 < x[i + 1]:
            fr = f[i] - x[i] * (f[i + 1] - f[i]) / (x[i + 1] - x[i])
            break
    print(f"sub {a.sub} uniform {a.uniform} abrupt {a.abrupt} coarsen {a.coarsen} bx {a.bx}: f_res {fr / 1e6 if fr else float('nan'):.1f} MHz, Z(6 GHz) {z[40]:.2f}, "
          f"cells {cells.group(1) if cells else '?'}, dt {dt:.3e}")


if __name__ == '__main__':
    main()
