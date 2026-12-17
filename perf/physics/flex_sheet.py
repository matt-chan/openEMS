# -*- coding: utf-8 -*-
"""
The loretta wall flex (a helical copper strip on a cylinder), staircase facets against a curved
conformal sheet, and what each costs.

The model is a case of helix_antenna_flex.py from the loretta research scripts
(~/opt/loretta-sim5/hardware/sim/rf-helix, imported read-only; nothing is written there). Its
flex_band() draws the strip as conducting-sheet facets on the mesh lines: the circle becomes the
boundary of the cells whose centres lie inside it, and a 0.2 mm fine box around the coil keeps that
close to the circle. Here, with --sheet, the strip is a surface of triangles on the true circle
(Conformal=1: the split-cell sheet of Operator_Ext_ConformalSheet), and the fine box takes --fine
in place of 0.2 mm. The lead from the port keeps its boxes on the mesh lines; its last plate runs
to the true circle.

    python flex_sheet.py [--case o2t18_t06_r06_flex_j87_cf56] [--sheet] [--fine 0.5] --out x.json

Reported: the resonance (X crossing zero nearest 915 MHz), Z at 915 MHz, cells, steps, wall time.
"""

import os, sys, json, math, argparse, tempfile, time, re
import numpy as np

SRC = os.path.expanduser('~/opt/loretta-sim5/hardware/sim/rf-helix')
sys.path.insert(0, SRC)
import ble_antenna  # noqa: E402
import helix_antenna_flex as hf  # noqa: E402
from common import run_logged, energy_check  # noqa: E402

FINE = {'step': 0.2, 'box': {}}


def fine_step(orig):
    """ Scene.fine() with the flex's 0.2 mm fine box at FINE['step'] (its extent kept in FINE['box']) """
    def fine(self, axis, lo, hi, step):
        if abs(step - 0.2) < 1e-9:
            step = FINE['step']
            b = FINE['box'].get(axis)
            FINE['box'][axis] = (min(lo, hi, b[0]) if b else min(lo, hi), max(lo, hi, b[1]) if b else max(lo, hi))
        return orig(self, axis, lo, hi, step)
    return fine


def sheet_band(s, fw, z_top, z_plate):
    """ flex_band() of helix_antenna_flex.py, the strip as triangles on the true circle (the case with
    the feed off-centre, its lead along x at y 10.6) """
    assert fw.get('xf') and not fw.get('radial') and fw['end'] == 'head', 'only the j<NN> lead is drawn here'
    cu = s.csx.AddConductingSheet('cu_conf', conductivity=5.8e7, thickness=fw['t'] * 1e-6)
    cu.SetAttributeValue('Conformal', '1')
    X, Y, Z = (np.array(s.mesh.GetLines(a)) for a in 'xyz')
    R, L, n, w, zs = fw['r'], fw['length'], fw['turns'], fw['w'], fw['zs']
    y0, xf = fw.get('yc', 0.0), fw['xf']
    ph0 = math.atan2(-math.sqrt(R * R - (10.6 - y0) ** 2), 10.6 - y0) * -1.0
    wa = w * math.sqrt(1.0 + (L / (2 * math.pi * R * n)) ** 2)
    snap = lambda arr, v: float(arr[np.argmin(np.abs(arr - v))])
    if os.environ.get('FLEX_EXACT_LEAD'):   # the lead where the model puts it, not moved onto mesh lines
        snap = lambda arr, v: float(v)
    # the strip: angle d from the start, centre z zs + L d/(2 pi n), axial width wa
    nseg = max(8, int(math.ceil(2 * math.pi * R * n / 0.25)))
    band = cu.AddPolyhedron(priority=15)
    for i in range(nseg + 1):
        d = 2 * math.pi * n * i / nseg
        ph = d + math.pi / 2 + ph0
        zc = zs + L * d / (2 * math.pi * n)
        for dz in (-wa / 2, wa / 2):
            band.AddVertex(R * math.cos(ph), y0 + R * math.sin(ph), zc + dz)
    for i in range(nseg):
        a, b, c, e = 2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 3
        band.AddFace([a, c, e])
        band.AddFace([a, e, b])
    # the lead, on the mesh lines as flex_band() has it: down from the port at y 10.6, then along x
    # at z zs to the circle (past it by 0.3 mm, so the plate crosses the strip)
    x0, x1 = snap(X, xf - 0.5), snap(X, xf + 0.5)
    yl, zsn = snap(Y, 10.6), snap(Z, zs)
    xc = -math.sqrt(R * R - (10.6 - y0) ** 2)
    ya, yb = snap(Y, 10.1), snap(Y, 11.1)

    def quad(p):
        q = cu.AddPolyhedron(priority=15)
        for v in p:
            q.AddVertex(*v)
        q.AddFace([0, 1, 2])
        q.AddFace([0, 2, 3])
    zt = snap(Z, z_top + 1.0)
    quad([[x0, yl, zt], [x1, yl, zt], [x1, yl, zsn], [x0, yl, zsn]])
    quad([[xc - 0.3, ya, zsn], [x1, ya, zsn], [x1, yb, zsn], [xc - 0.3, yb, zsn]])
    print(f"sheet band: {2 * nseg} triangles on r {R} about (0, {y0}), {n} turns, lead plate to x {xc:.2f}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='o2t18_t06_r06_flex_j87_cf56')
    ap.add_argument('--sheet', action='store_true', help='the strip as a conformal sheet of triangles')
    ap.add_argument('--fine', type=float, default=0.2, help='the step of the flex fine box, mm (0.2 in the model)')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--endcrit', type=float, default=1e-4)
    ap.add_argument('--bandw', type=float, default=0.0, help="the band's width, mm (the model's otherwise)")
    ap.add_argument('--turns', type=float, default=0.0, help="the band's turns, the pitch kept (the model's otherwise)")
    ap.add_argument('--vacuum', default='', help='materials (by name, comma separated) made vacuum')
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.out:
        a.out = os.path.abspath(a.out)
    FINE['step'] = a.fine
    ble_antenna.Scene.fine = fine_step(ble_antenna.Scene.fine)
    hmin = a.fine
    for env in ('FLEX_BOXFINE', 'FLEX_PORTFINE'):
        if os.environ.get(env):
            hmin = min(hmin, float(os.environ[env].replace(';', ',').split(',')[0]))
    if hmin < 0.2:   # Scene.finish() merges lines closer than 0.2 mm: loretta_helix.py's version without that floor
        from loretta_helix import finish_fine
        ble_antenna.Scene._h = hmin
        ble_antenna.Scene.finish = finish_fine
    if os.environ.get('FLEX_BOXFINE'):   # step;x0,x1,y0,y1,z0,z1: a fine box of its own
        bstep, bb = os.environ['FLEX_BOXFINE'].split(';')
        bstep, bb = float(bstep), [float(v) for v in bb.split(',')]
        fin0 = ble_antenna.Scene.finish

        def finish_box(self, *args, **kw):
            for i, ax in enumerate('xyz'):
                self.fill[ax] += list(np.arange(bb[2 * i], bb[2 * i + 1] + 1e-9, bstep))
            return fin0(self, *args, **kw)
        ble_antenna.Scene.finish = finish_box
    if os.environ.get('FLEX_PORTFINE'):   # step,margin: a fine box of its own around the port
        pstep, pmar = (float(v) for v in os.environ['FLEX_PORTFINE'].split(','))
        fin = ble_antenna.Scene.finish

        def finish_port(self, *args, **kw):
            lo, hi = np.array(self.port.start, float), np.array(self.port.stop, float)
            for i, ax in enumerate('xyz'):
                self.fill[ax] += list(np.arange(min(lo[i], hi[i]) - pmar, max(lo[i], hi[i]) + pmar + 1e-9, pstep))
            return fin(self, *args, **kw)
        ble_antenna.Scene.finish = finish_port
    if a.sheet:
        hf.flex_band = sheet_band
    if a.bandw or a.turns:   # the band's width, mm, and its turns (the model's own otherwise)
        inner = hf.flex_band

        def band_w(s, fw, *args, **kw):
            fw = dict(fw, w=a.bandw) if a.bandw > 0 else dict(fw)
            if a.turns:
                fw['length'] *= a.turns / fw['turns']   # the same pitch, the band longer or shorter at its far end
                fw['turns'] = a.turns
            return inner(s, fw, *args, **kw)
        hf.flex_band = band_w
    s = hf.case(a.case)
    if os.environ.get('FLEX_CONFORMAL_METAL'):   # the model's metal (the cell, the board) conformal, not staircased
        for pr in s.csx.GetPropertiesByName('metal'):
            pr.SetAttributeValue('Conformal', '1')
    for name in filter(None, a.vacuum.split(',')):   # these materials made vacuum (what their staircase costs)
        props = s.csx.GetPropertiesByName(name)
        assert props, f'no material {name}'
        for pr in props:
            pr.SetMaterialProperty(epsilon=1.0, kappa=0.0)
    for name in filter(None, os.environ.get('FLEX_DROP', '').split(',')):   # the reduced model (palace_flex.py --drop): these left out
        props = s.csx.GetPropertiesByName(name)
        assert props, f'no property {name}'
        for pr in props:
            for q in pr.GetAllPrimitives():
                q.SetPriority(-1000)   # under everything: where nothing else is, air (the background) all the same
    if os.environ.get('FLEX_SNAP'):   # faces within this (mm) of each other made to meet, as palace_flex.py --snap does
        from palace_flex import snap_scene
        print(f"snap: {snap_scene(s.csx, float(os.environ['FLEX_SNAP']))} coordinates moved", flush=True)
    os.environ.pop('OPENEMS_SUBGRID', None)
    if os.environ.get('FLEX_SUB'):   # r[,margin]: the fine box a refined box, the mesh coarsened r times outside it (Operator_SubGrid)
        v = [float(t) for t in os.environ['FLEX_SUB'].split(',')]
        m = v[1] if len(v) > 1 else 0.0
        box = []
        for ax in 'xyz':
            lo, hi = FINE['box'][ax]
            box += [lo - m, hi + m]
        os.environ['OPENEMS_SUBGRID'] = ','.join(f'{t:.6g}' for t in box + [int(v[0]), 1])
        print('refined box', os.environ['OPENEMS_SUBGRID'], flush=True)
    s.fdtd.SetEndCriteria(a.endcrit)
    if os.environ.get('FLEX_NRTS'):   # a short run (debugging)
        s.fdtd.SetNumberOfTimeSteps(int(os.environ['FLEX_NRTS']))
    tag = f"{a.case}_{'sheet' if a.sheet else 'stair'}_{a.fine}{'_w' + str(a.bandw) if a.bandw else ''}{'_vac' if a.vacuum else ''}{'_sub' if os.environ.get('FLEX_SUB') else ''}{'_red' if os.environ.get('FLEX_DROP') else ''}{'_snap' if os.environ.get('FLEX_SNAP') else ''}"
    sim = tempfile.mkdtemp(prefix=f'flex_{tag}_')
    t0 = time.time()
    log, dt = run_logged(s.fdtd, sim, cleanup=True, engine=a.engine, verbose=1)
    wall = time.time() - t0
    if os.environ.get('FLEX_LOG'):   # the run's log lines matching this regex
        print('\n'.join(l for l in log.splitlines() if re.search(os.environ['FLEX_LOG'], l)), flush=True)
    cells = int(float(re.search(r'--> ([0-9.e+]+) FDTD cells', log).group(1)))
    steps = int(re.findall(r'Time for (\d+) iterations', log)[-1])
    stab = energy_check(log)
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
    g = (z - 50) / (z + 50)
    kmin = int(np.argmin(np.abs(g)))
    res = dict(test='flex_sheet', case=a.case, sub=os.environ.get('FLEX_SUB', ''), sheet=a.sheet, fine=a.fine, engine=a.engine, dt=dt, steps=steps,
               cells=cells, wall_s=wall, stability=stab, f_res=f_res, z915=[float(z[k915].real), float(z[k915].imag)],
               f_s11min=float(f[kmin]), s11min_db=float(20 * np.log10(abs(g[kmin]))),
               f=f[::10].tolist(), z_re=np.real(z[::10]).tolist(), z_im=np.imag(z[::10]).tolist())
    print(f"flex {'sheet' if a.sheet else 'staircase'} fine {a.fine}{' sub ' + os.environ['FLEX_SUB'] if os.environ.get('FLEX_SUB') else ''}: f_res {f_res/1e6 if f_res else float('nan'):.2f} MHz, "
          f"Z915 {z[k915].real:.2f}{z[k915].imag:+.2f}j, S11 min {res['s11min_db']:.1f} dB at {f[kmin]/1e6:.1f} MHz, "
          f"energy -{stab['decay_db']:.1f} dB{' UNSTABLE' if stab['unstable'] else ''}, {cells/1e6:.2f} Mcells, "
          f"{steps} steps, dt {dt:.3e}, {wall:.0f} s", flush=True)
    if a.out:
        with open(a.out, 'w') as fh:
            json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
