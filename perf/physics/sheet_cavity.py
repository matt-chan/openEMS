# -*- coding: utf-8 -*-
"""
A cylindrical cavity of copper conducting sheet: resonances against closed-form values.

The curved zero-thickness sheet of a loretta flex antenna (helix_antenna_flex.py, flex_band) or a bent
stencil contact, in a case with a known answer. A cylinder of radius R and height H, its axis along z
off the mesh lines; the side wall a copper ConductingSheet (18 um), the end caps sheets on z mesh
lines (so their position is exact and only the curved wall is in question). Open boundaries outside.

Staircase (--wall staircase, the default): the wall is made as flex_band makes it, x- and y-normal
facets on mesh lines between the cells whose centres are inside the circle and those outside.

Closed form (perfectly conducting wall; copper loss moves these by under 1e-4), k = x/R:

  TM_mnp: J_m(x) = 0,  p >= 0      TE_mnp: J_m'(x) = 0,  p >= 1
  f = c/(2 pi) sqrt((x/R)^2 + (p pi/H)^2)

    python sheet_cavity.py --h 0.5 --out result.json
"""

import os, json, argparse, tempfile, math
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

from sphere import matrix_pencil

R = 12.0          # mm, near the flex's 13.5 mm
H = 20.0          # mm
XC, YC = (float(v) for v in os.environ.get("SHEETCAV_OFF", "0.37,-0.21").split(","))   # axis offset from a mesh line, in h
UNIT = 1e-3
FMAX = 16e9


def jn(m, x):
    """ Bessel J_m(x) = 1/pi int_0^pi cos(m t - x sin t) dt (periodic: the trapezoid rule converges fast) """
    t = np.linspace(0, np.pi, 401)
    x = np.atleast_1d(x)
    v = np.cos(m * t[None, :] - x[:, None] * np.sin(t)[None, :])
    return (np.sum(v, axis=1) - 0.5 * (v[:, 0] + v[:, -1])) * (t[1] - t[0]) / np.pi


def roots(fun, xmax, step=2e-3):
    x = np.arange(0.3, xmax, step)
    v = fun(x)
    out = []
    for i in np.nonzero(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        a, b = x[i], x[i + 1]
        for _ in range(50):
            c = 0.5 * (a + b)
            if np.sign(fun(c)[0]) == np.sign(fun(a)[0]):
                a = c
            else:
                b = c
        out.append(0.5 * (a + b))
    return out


def modes(fmax):
    kmax = 2 * np.pi * fmax / C0 * R * UNIT
    out = []
    for m in range(0, 8):
        for i, x in enumerate(roots(lambda v, m=m: jn(m, v), kmax)):
            for p in range(0, 8):
                f = C0 / (2 * np.pi) * math.hypot(x / (R * UNIT), p * np.pi / (H * UNIT))
                if f < fmax:
                    out.append((f'TM{m}{i+1}{p}', f))
        dj = lambda v, m=m: (jn(m - 1, v) - jn(m + 1, v)) / 2 if m else -jn(1, v)
        for i, x in enumerate(roots(dj, kmax)):
            for p in range(1, 8):
                f = C0 / (2 * np.pi) * math.hypot(x / (R * UNIT), p * np.pi / (H * UNIT))
                if f < fmax:
                    out.append((f'TE{m}{i+1}{p}', f))
    return sorted(out, key=lambda m: m[1])


def staircase_wall(cu, X, Y, z0, z1, xc, yc):
    """ flex_band's construction: facets between cells whose centres are inside and outside the circle """
    xm = (X[:-1] + X[1:]) / 2
    ym = (Y[:-1] + Y[1:]) / 2
    ins = lambda i, j: (xm[i] - xc) ** 2 + (ym[j] - yc) ** 2 < R * R
    n = 0
    for i in range(len(xm) - 1):
        for j in range(len(ym) - 1):
            if ins(i, j) != ins(i + 1, j):
                cu.AddBox([X[i + 1], Y[j], z0], [X[i + 1], Y[j + 1], z1], priority=15); n += 1
            if ins(i, j) != ins(i, j + 1):
                cu.AddBox([X[i], Y[j + 1], z0], [X[i + 1], Y[j + 1], z1], priority=15); n += 1
    return n


def run(h, engine, steps, path, wall, conformal):
    FDTD = openEMS(NrTS=steps, EndCriteria=0)
    FDTD.SetGaussExcite(11e9, 10e9)
    FDTD.SetBoundaryCond([os.environ.get('SHEETCAV_BC', 'PML_8')] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)
    xc, yc = XC * h, YC * h
    pad = float(os.environ.get('SHEETCAV_PAD', 6))
    n = int(np.ceil((R + pad) / h))
    X = np.arange(-n, n + 1) * h
    nz = int(round(H / h))
    m = int(np.ceil(pad / h))
    Z = np.arange(-m, nz + m + 1) * h      # the caps at 0 and nz*h exactly
    mesh.AddLine('x', X)
    mesh.AddLine('y', X)
    mesh.AddLine('z', Z)
    mesh.SmoothMeshLines('all', 3 * h, 1.3)
    z0, z1 = 0.0, nz * h
    cu = CSX.AddConductingSheet('cu', conductivity=5.8e7, thickness=18e-6)
    if conformal or wall == 'shell':
        cu.SetAttributeValue('Conformal', '1')
    if wall == 'staircase':
        nf = staircase_wall(cu, np.array(mesh.GetLines('x')), np.array(mesh.GetLines('y')), z0, z1, xc, yc)
    else:   # the true circle as triangles, a conformal sheet (split cells), caps too
        na = 720
        a = np.linspace(0, 2 * np.pi, na, endpoint=False)
        wall = cu.AddPolyhedron(priority=15)
        for z in (z0, z1):
            for t in a:
                wall.AddVertex(xc + R * np.cos(t), yc + R * np.sin(t), z)
        for i in range(na):
            j = (i + 1) % na
            wall.AddFace([i, j, na + j])
            wall.AddFace([i, na + j, na + i])
        rc = R + 1.5 * h
        for z in (z0, z1):
            cp = cu.AddPolyhedron(priority=15)
            cp.AddVertex(xc, yc, z)
            for t in a:
                cp.AddVertex(xc + rc * np.cos(t), yc + rc * np.sin(t), z)
            for i in range(na):
                cp.AddFace([0, 1 + i, 1 + (i + 1) % na])
        nf = 0
    if wall == 'staircase':
        cap = R + 1.5 * h
        ang = np.linspace(0, 2 * np.pi, 97)[:-1]
        for z in (z0, z1):
            cu.AddPolygon([xc + cap * np.cos(ang), yc + cap * np.sin(ang)], 'z', z, priority=15)
    # source and probes inside, off every symmetry
    s = np.array([xc + 0.31 * R, yc - 0.23 * R, 0.37 * H])
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 1, 1]).AddBox(s, s + h)
    CSX.AddProbe('e', p_type=2).AddPoint([xc - 0.27 * R, yc + 0.41 * R, 0.71 * H])
    CSX.AddProbe('h', p_type=3).AddPoint([xc + 0.12 * R, yc + 0.29 * R, 0.22 * H])
    FDTD.Run(path, cleanup=True, **({'engine': engine} if engine != 'cpu' else {}), verbose=int(os.environ.get('SPHERE_VERBOSE', 0)))
    e = np.loadtxt(os.path.join(path, 'e'), comments='%')
    hh = np.loadtxt(os.path.join(path, 'h'), comments='%')
    return e[:, 0], e[:, 1:4], hh[:, 1:4], nf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=0.5, help='mesh step, mm')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--wall', default='staircase', choices=['staircase', 'shell'])
    ap.add_argument('--conformal', action='store_true')
    ap.add_argument('--periods', type=float, default=150)
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.out:
        a.out = os.path.abspath(a.out)
    ml = modes(FMAX)
    dt_est = a.h * UNIT / (C0 * np.sqrt(3))
    steps = int(a.periods / ml[0][1] / dt_est / 0.9)
    path = tempfile.mkdtemp(prefix=f'sheetcav_{a.h}_')
    t, e, hf, nf = run(a.h, a.engine, steps, path, a.wall, a.conformal)
    dt = t[1] - t[0]
    env = np.abs(e).sum(axis=1)
    q = len(env) // 10
    print('field envelope by tenth of the run:', ' '.join(f'{env[i*q:(i+1)*q].max():.2e}' for i in range(10)),
          f'finite: {bool(np.all(np.isfinite(e)))}, {len(t)} samples to {t[-1]*1e9:.1f} ns', flush=True)
    start = np.searchsorted(t, 0.4e-9)
    dec = max(1, int(1 / (4 * FMAX * dt)))
    fit, qs = [], []
    for x in (e[start::dec].sum(axis=1)[:4000], hf[start::dec].sum(axis=1)[:4000]):
        x = x - x.mean()
        x = x / np.max(np.abs(x))
        fz = matrix_pencil(x, dt * dec, order=4 * len(ml) + 10)
        z = np.exp(2j * np.pi * fz * dt * dec)
        V = np.vander(z, len(x), increasing=True).T
        amp = np.abs(np.linalg.lstsq(V, x, rcond=None)[0])
        keep = (amp > 1e-3 * amp.max()) & (fz.real > 1e9) & (np.abs(fz.imag) < 0.01 * np.abs(fz.real))
        fit += list(np.abs(fz.real[keep]))
        qs += list(np.abs(fz.real[keep]) / (2 * np.maximum(np.abs(fz.imag[keep]), 1e-30)))
    fit = np.array(fit)
    qs = np.array(qs)
    rows = []
    for name, f_ana in ml:
        i = np.argmin(np.abs(fit - f_ana))
        f_fit = fit[i]
        rows.append(dict(mode=name, f_analytic=f_ana, f_fdtd=float(f_fit), err=float((f_fit - f_ana) / f_ana), Q=float(qs[i])))
    # copper Q of TM010 (Pozar): x01*eta/(2*Rs*(1 + R/H)), Rs at the mode's frequency
    f0 = ml[0][1]
    Rs = np.sqrt(np.pi * f0 * 4e-7 * np.pi / 5.8e7)
    q010 = 2.40483 * 376.73 / (2 * Rs * (1 + R / H))
    res = dict(test='sheet_cavity', h=a.h, R=R, H=H, wall=a.wall, conformal=a.conformal, engine=a.engine,
               facets=nf, modes=rows, max_err=max(abs(r['err']) for r in rows),
               rms_err=float(np.sqrt(np.mean([r['err'] ** 2 for r in rows]))))
    print(f"sheet cavity h={a.h} {a.wall}{' conformal' if a.conformal else ''}: {len(rows)} modes, "
          f"max |err| {res['max_err']:.2e}, rms {res['rms_err']:.2e}")
    for r in rows:
        print(f"  {r['mode']:7s} {r['f_fdtd']/1e9:.4f} GHz  analytic {r['f_analytic']/1e9:.4f}  err {r['err']:+.2e}  Q {r['Q']:.0f}")
    print(f"  TM010 copper Q analytic {q010:.0f}, FDTD {rows[0]['Q']:.0f} ({rows[0]['Q']/q010 - 1:+.1%})")
    res['Q010'] = dict(analytic=float(q010), fdtd=rows[0]['Q'])
    if a.out:
        with open(a.out, 'w') as f:
            json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
