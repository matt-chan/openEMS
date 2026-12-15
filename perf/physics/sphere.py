# -*- coding: utf-8 -*-
"""
Spherical PEC cavity: resonance frequencies against closed-form values.

Curved metal is what the box cavity (perf/physics/cavity.py) cannot test: a sphere of radius R
cut out of a PEC block on a uniform mesh h that does not follow it, so a staircased wall shifts
the resonances. Closed form (k = x/R, f = c k / 2 pi):

  TE_nl:  j_n(x) = 0
  TM_nl:  d/dx [x j_n(x)] = 0

The error against them is the error of the method (staircase or conformal) on this mesh, the
number a convergence study plots against h. Run with --conformal to switch the conformal metal
on (needs a build that has it).

    python sphere.py --h 1.0 --engine gpu --out result.json
"""

import os, json, argparse, tempfile
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

R = 20.0          # mm
BOX = (34.0, 28.0, 22.0)   # mm, --shape box: a box cavity off the mesh lines (flat walls between lines)
SHAPE = 'sphere'
UNIT = 1e-3
FMAX = 13e9       # modes below this are evaluated


def sph_jn(n, x):
    """ spherical Bessel j_n(x), upward recurrence (fine for x > n here) """
    j0 = np.sin(x) / x
    if n == 0:
        return j0
    j1 = np.sin(x) / x ** 2 - np.cos(x) / x
    for k in range(1, n):
        j0, j1 = j1, (2 * k + 1) / x * j1 - j0
    return j1


def roots(fun, xmax, step=1e-3):
    x = np.arange(0.5, xmax, step)
    v = fun(x)
    out = []
    for i in np.nonzero(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        a, b = x[i], x[i + 1]
        for _ in range(60):
            m = 0.5 * (a + b)
            if np.sign(fun(np.array([m]))[0]) == np.sign(fun(np.array([a]))[0]):
                a = m
            else:
                b = m
        out.append(0.5 * (a + b))
    return out


def modes(fmax):
    if SHAPE == 'box':
        import itertools
        out = []
        for m, n, p in itertools.product(range(0, 6), repeat=3):
            if (m > 0) + (n > 0) + (p > 0) < 2:
                continue
            f = C0 / 2 * np.sqrt(sum((i / (L * UNIT)) ** 2 for i, L in zip((m, n, p), BOX)))
            if f < fmax:
                out.append((f'{m}{n}{p}', f))
        return sorted(out, key=lambda x: x[1])
    xmax = 2 * np.pi * fmax * R * UNIT / C0
    out = []
    for n in range(1, 8):
        for i, x in enumerate(roots(lambda x: sph_jn(n, x), xmax)):
            out.append((f'TE{n}{i+1}', x * C0 / (2 * np.pi * R * UNIT)))
        d = lambda x, n=n: sph_jn(n, x) + x * (sph_jn(n - 1, x) - (n + 1) / x * sph_jn(n, x))
        for i, x in enumerate(roots(d, xmax)):
            out.append((f'TM{n}{i+1}', x * C0 / (2 * np.pi * R * UNIT)))
    return sorted(out, key=lambda m: m[1])


def matrix_pencil(x, dt, order):
    N = len(x)
    L = N // 3
    Y = np.array([x[i:i + L + 1] for i in range(N - L)])
    U, s, Vh = np.linalg.svd(Y, full_matrices=False)
    M = min(order, len(s))
    V = Vh[:M].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(V[:-1]) @ V[1:])
    return np.log(z) / (2j * np.pi * dt)


def run(h, engine, steps, path, threads, conformal, offset, dt=0):
    FDTD = openEMS(NrTS=steps, EndCriteria=0, **({'TimeStep': dt} if dt else {}))
    FDTD.SetGaussExcite(7e9, 6e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)
    # mesh lines from -R-2h to R+2h, shifted by offset*h so the sphere hits the grid off-symmetry
    n = int(np.ceil((R + 2 * h) / h))
    for ax in 'xyz':
        mesh.AddLine(ax, (np.arange(-n, n + 1) + offset) * h)
    metal = CSX.AddMetal('wall')
    if conformal:
        metal.SetAttributeValue('Conformal', '1')
    metal.AddBox([-(n + 1) * h] * 3, [(n + 1) * h] * 3, priority=1)
    if SHAPE == 'box':
        CSX.AddMaterial('air', epsilon=1).AddBox(-np.array(BOX) / 2, np.array(BOX) / 2, priority=10)
    else:
        CSX.AddMaterial('air', epsilon=1).AddSphere([0, 0, 0], R, priority=10)
    # a short source and a probe at asymmetric points, all three components
    s = np.array([0.31, -0.23, 0.17]) * R
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 1, 1]).AddBox(s, s + h)
    CSX.AddProbe('e', p_type=2).AddPoint(np.array([-0.27, 0.41, -0.33]) * R)
    CSX.AddProbe('h', p_type=3).AddPoint(np.array([0.12, 0.29, 0.44]) * R)
    FDTD.Run(path, cleanup=True, engine=engine, verbose=int(os.environ.get('SPHERE_VERBOSE', 0)), numThreads=threads)
    e = np.loadtxt(os.path.join(path, 'e'), comments='%')
    hh = np.loadtxt(os.path.join(path, 'h'), comments='%')
    return e[:, 0], e[:, 1:4], hh[:, 1:4]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=1.0, help='mesh step, mm')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--threads', type=int, default=0)
    ap.add_argument('--offset', type=float, default=0.37, help='mesh shift, in h')
    ap.add_argument('--conformal', action='store_true')
    ap.add_argument('--periods', type=float, default=120, help='run length in periods of the lowest mode')
    ap.add_argument('--dtfactor', type=float, default=0, help='force the timestep to this times the CFL step of the mesh')
    ap.add_argument('--shape', default='sphere', choices=['sphere', 'box'])
    ap.add_argument('--out')
    a = ap.parse_args()
    global SHAPE
    SHAPE = a.shape
    if a.out:
        a.out = os.path.abspath(a.out)

    ml = modes(FMAX)
    dt_est = a.h * UNIT / (C0 * np.sqrt(3))
    steps = int(a.periods / ml[0][1] / dt_est / 0.9)
    path = tempfile.mkdtemp(prefix=f'{SHAPE}_{a.h}_')
    dt_force = a.dtfactor * dt_est if a.dtfactor else 0
    t, e, hf = run(a.h, a.engine, steps, path, a.threads, a.conformal, a.offset, dt_force)
    # stability: the ringing of the last tenth against the second tenth (a lossless cavity keeps it)
    k = len(t) // 10
    growth = float(np.sqrt(np.mean(e[-k:] ** 2) / np.mean(e[k:2 * k] ** 2)))
    print(f'late/early rms of E: {growth:.3g}' + ('  UNSTABLE' if not np.isfinite(growth) or growth > 2 else ''))
    dt = t[1] - t[0]

    start = np.searchsorted(t, 0.6e-9)
    dec = max(1, int(1 / (4 * FMAX * dt)))
    # fit E and H separately (both ring at the same frequencies); keep the poles that carry signal
    fit = []
    for x in (e[start::dec].sum(axis=1)[:3000], hf[start::dec].sum(axis=1)[:3000]):
        x = x - x.mean()
        x = x / np.max(np.abs(x))
        fz = matrix_pencil(x, dt * dec, order=6 * len(ml) + 10)
        z = np.exp(2j * np.pi * fz * dt * dec)
        V = np.vander(z, len(x), increasing=True).T
        amp = np.abs(np.linalg.lstsq(V, x, rcond=None)[0])
        keep = (amp > 1e-3 * amp.max()) & (fz.real > 1e9) & (np.abs(fz.imag) < 0.01 * np.abs(fz.real))
        fit += list(np.abs(fz.real[keep]))
    fit = np.array(fit)

    # the degenerate copies of one (n, l) are one resonance; split by the staircase, so take the nearest
    rows = []
    for name, f_ana in ml:
        f_fit = fit[np.argmin(np.abs(fit - f_ana))]
        rows.append(dict(mode=name, f_analytic=f_ana, f_fdtd=float(f_fit), err=float((f_fit - f_ana) / f_ana)))
    res = dict(test=SHAPE, h=a.h, R=R, offset=a.offset, conformal=a.conformal, engine=a.engine, dt_sample=dt,
               samples=len(t), cells=int((2 * R / a.h) ** 3), modes=rows,
               max_err=max(abs(r['err']) for r in rows), growth=growth, dt_forced=dt_force,
               rms_err=float(np.sqrt(np.mean([r['err'] ** 2 for r in rows]))))
    print(f"{SHAPE} h={a.h} {'conformal' if a.conformal else 'staircase'} {a.engine}: {len(rows)} modes, "
          f"max |err| {res['max_err']:.2e}, rms {res['rms_err']:.2e}")
    for r in rows:
        print(f"  {r['mode']:6s} {r['f_fdtd']/1e9:.5f} GHz  analytic {r['f_analytic']/1e9:.5f}  err {r['err']:+.2e}")
    if a.out:
        with open(a.out, 'w') as f:
            json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
