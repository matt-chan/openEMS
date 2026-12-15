# -*- coding: utf-8 -*-
"""
Rectangular PEC cavity: resonance frequencies against closed-form values.

A box a x b x d (PEC walls on the outermost mesh lines), uniform mesh h, excited by a short
broadband pulse at an asymmetric point and probed at another. The resonance frequencies are
fitted from the ringing (matrix pencil) and compared with

  analytic:  f = c/2 sqrt((m/a)^2 + (n/b)^2 + (p/d)^2)                    (the continuum)
  discrete:  sin^2(w dt/2)/(c dt)^2 = sum_i sin^2(k_i h/2)/h^2,  k_i = m_i pi / L_i
             the exact resonance of the Yee scheme on this mesh and timestep: what a correct
             FDTD update must produce, to the precision of the fit

The discrete error tests the implementation (a wrong coefficient or a broken update shifts
it), the analytic error the method (second order in h: halving h quarters it).

    python cavity.py --h 1.0 --engine gpu --out result.json
"""

import os, sys, json, argparse, tempfile, itertools
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0
from common import run_logged

A, B, D = 60.0, 40.0, 30.0    # mm
UNIT = 1e-3
FMAX = 7e9                    # modes below this are evaluated


def modes(fmax):
    """ (m, n, p, f) of the TE/TM modes below fmax (at least two non-zero indices) """
    out = []
    for m, n, p in itertools.product(range(0, 6), repeat=3):
        if (m > 0) + (n > 0) + (p > 0) < 2:
            continue
        f = C0 / 2 * np.sqrt((m / (A * UNIT)) ** 2 + (n / (B * UNIT)) ** 2 + (p / (D * UNIT)) ** 2)
        if f < fmax:
            out.append((m, n, p, f))
    return sorted(out, key=lambda x: x[3])


def discrete_f(m, n, p, h, dt):
    s = 0.0
    for idx, L in ((m, A), (n, B), (p, D)):
        k = idx * np.pi / (L * UNIT)
        s += np.sin(k * h * UNIT / 2) ** 2 / (h * UNIT) ** 2
    return 2 / dt * np.arcsin(C0 * dt * np.sqrt(s)) / (2 * np.pi)


def matrix_pencil(x, dt, order):
    """ complex frequencies of the damped sinusoids in x (matrix pencil method) """
    N = len(x)
    L = N // 3
    Y = np.array([x[i:i + L + 1] for i in range(N - L)])
    U, s, Vh = np.linalg.svd(Y, full_matrices=False)
    M = min(order, len(s))
    V = Vh[:M].conj().T
    V1, V2 = V[:-1], V[1:]
    z = np.linalg.eigvals(np.linalg.pinv(V1) @ V2)
    return np.log(z) / (2j * np.pi * dt)   # f + j*damping


def run(h, engine, steps, path, threads):
    FDTD = openEMS(NrTS=steps, EndCriteria=0)
    FDTD.SetGaussExcite(4e9, 4e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)
    for ax, L in (('x', A), ('y', B), ('z', D)):
        mesh.AddLine(ax, np.linspace(0, L, int(round(L / h)) + 1))
    # a short dipole-like source at an asymmetric point, all three components
    sx, sy, sz = 0.23 * A, 0.31 * B, 0.37 * D
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 1, 1]).AddBox([sx, sy, sz], [sx + h, sy + h, sz + h])
    px, py, pz = 0.71 * A, 0.62 * B, 0.58 * D
    CSX.AddProbe('e', p_type=2).AddPoint([px, py, pz])
    _, dt = run_logged(FDTD, path, cleanup=True, engine=engine, verbose=0, numThreads=threads)
    d = np.loadtxt(os.path.join(path, 'e'), comments='%')
    return d[:, 0], d[:, 1:4], dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=1.0, help='mesh step, mm')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--threads', type=int, default=0)
    ap.add_argument('--periods', type=float, default=80, help='run length in periods of the lowest mode')
    ap.add_argument('--out')
    a = ap.parse_args()

    ml = modes(FMAX)
    dt_est = a.h * UNIT / (C0 * np.sqrt(3))
    steps = int(a.periods / ml[0][3] / dt_est / 0.9)
    path = tempfile.mkdtemp(prefix=f'cavity_{a.h}_{a.engine}_')
    t, e, dt = run(a.h, a.engine, steps, path, a.threads)   # dt: the FDTD timestep, the probes sample every few
    ts = t[1] - t[0]

    # the ringing after the pulse (it ends at 2*9/(2 pi fc) ~ 0.7 ns): decimated to ~4x FMAX
    start = np.searchsorted(t, 1.5e-9)
    dec = max(1, int(1 / (4 * FMAX * ts)))
    sig = e[start::dec].sum(axis=1)
    sig = sig[:3000]
    fz = matrix_pencil(sig - sig.mean(), ts * dec, order=4 * len(ml) + 8)
    fit = np.abs(fz.real)

    rows = []
    for m, n, p, f_ana in ml:
        f_dis = discrete_f(m, n, p, a.h, dt)
        f_fit = fit[np.argmin(np.abs(fit - f_dis))]
        rows.append(dict(mode=f'{m}{n}{p}', f_analytic=f_ana, f_discrete=f_dis, f_fdtd=float(f_fit),
                         err_analytic=float((f_fit - f_ana) / f_ana), err_discrete=float((f_fit - f_dis) / f_dis)))
    # degenerate modes (same frequency) are one resonance; distinct frequencies only
    res = dict(test='cavity', h=a.h, engine=a.engine, dt=dt, steps=len(t), cells=int((A / a.h) * (B / a.h) * (D / a.h)),
               modes=rows,
               max_err_discrete=max(abs(r['err_discrete']) for r in rows),
               max_err_analytic=max(abs(r['err_analytic']) for r in rows))
    print(f"cavity h={a.h} {a.engine}: {len(rows)} modes, max |err| vs discrete {res['max_err_discrete']:.2e}, "
          f"vs analytic {res['max_err_analytic']:.2e}")
    for r in rows:
        print(f"  {r['mode']}  {r['f_fdtd']/1e9:.6f} GHz  analytic {r['err_analytic']:+.2e}  discrete {r['err_discrete']:+.2e}")
    if a.out:
        with open(a.out, 'w') as f:
            json.dump(res, f, indent=1)


if __name__ == '__main__':
    main()
