# -*- coding: utf-8 -*-
"""
Plane wave on a dielectric slab: reflection and transmission against the closed-form values.

A TEM channel along z (PEC walls normal to x, PMC normal to y: a plane wave, exactly), a slab
of eps_r = 4 and thickness 20 mm, a lossy slab variant (kappa) too. Each case runs twice, with
and without the slab; the reflected wave is the difference at a probe in front of the slab,
the transmitted one the ratio behind it. The far end lies so far away that its PML reflection
returns only after the evaluated time window, so the result has no absorber in it.

  Gamma = r (1 - P^2) / (1 - r^2 P^2),  T = (1 - r^2) P / (1 - r^2 P^2)
  r = (1 - n)/(1 + n), P = exp(-j k0 n d), n = sqrt(eps_r - j kappa/(w eps0))

Reported: max |R_fdtd - R_exact| and |T_fdtd - T_exact| over 1-6 GHz (complex, both of
magnitude ~1 scale), second order in h for a correct scheme.

    python slab.py --h 0.5 --engine gpu --out result.json
"""

import os, json, argparse, tempfile
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0, EPS0
from common import run_logged

UNIT = 1e-3
Z_SRC, Z_R, Z_SLAB, D_SLAB, Z_T, Z_END = 100.0, 500.0, 700.0, 20.0, 800.0, 2200.0
# the time windows: R until the slab's reflection, reflected again by the PML behind the source, returns to
# its probe; T until the far end's reflection returns to its probe
T_END_R = ((Z_SLAB - Z_SRC) + (Z_SLAB - Z_R) + 2 * Z_R) * 0.97
T_END_T = (Z_T - Z_SRC + 2 * (Z_END - Z_T)) * 0.97
F0, FC = 3.5e9, 3.5e9
FLO, FHI = 1e9, 6e9


def run(h, engine, slab, eps, kappa, path, threads):
    t_end = max(T_END_R, T_END_T) * UNIT / C0
    dt_est = h * UNIT / C0 * 0.95                  # a 1-D channel: the CFL step of the z lines
    FDTD = openEMS(NrTS=int(t_end / dt_est * 1.2), EndCriteria=0)
    FDTD.SetGaussExcite(F0, FC)
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PML_8', 'PML_8'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)
    mesh.AddLine('x', [0, 1, 2])
    mesh.AddLine('y', [0, 1, 2])
    mesh.AddLine('z', np.linspace(0, Z_END, int(round(Z_END / h)) + 1))
    CSX.AddExcitation('plane', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, Z_SRC], [2, 2, Z_SRC])
    if slab:
        m = CSX.AddMaterial('slab', epsilon=eps, kappa=kappa)
        m.AddBox([0, 0, Z_SLAB], [2, 2, Z_SLAB + D_SLAB])
    CSX.AddProbe('er', p_type=2).AddPoint([1, 1, Z_R])
    CSX.AddProbe('et', p_type=2).AddPoint([1, 1, Z_T])
    run_logged(FDTD, path, cleanup=True, engine=engine, verbose=0, numThreads=threads)
    out = {}
    for p in ('er', 'et'):
        d = np.loadtxt(os.path.join(path, p), comments='%')
        out[p] = (d[:, 0], d[:, 1])
    return out, t_end


def spectrum(t, x, t_end, f):
    w = t <= t_end
    return np.exp(-2j * np.pi * np.outer(f, t[w])) @ x[w] * (t[1] - t[0])


def exact(f, eps, kappa):
    w = 2 * np.pi * f
    n = np.sqrt(eps - 1j * kappa / (w * EPS0))
    r = (1 - n) / (1 + n)
    P = np.exp(-1j * w / C0 * n * D_SLAB * UNIT)
    G = r * (1 - P ** 2) / (1 - r ** 2 * P ** 2)
    T = (1 - r ** 2) * P / (1 - r ** 2 * P ** 2)
    return G, T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=0.5)
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--threads', type=int, default=0)
    ap.add_argument('--out')
    a = ap.parse_args()
    f = np.linspace(FLO, FHI, 101)
    res = dict(test='slab', h=a.h, engine=a.engine, cases=[])
    for name, eps, kappa in (('lossless', 4.0, 0.0), ('lossy', 4.0, 0.05)):
        runs = {}
        for slab in (False, True):
            path = tempfile.mkdtemp(prefix=f'slab_{name}_{a.h}_{a.engine}_{int(slab)}_')
            runs[slab], _ = run(a.h, a.engine, slab, eps, kappa, path, a.threads)
        tr, er0 = runs[False]['er']
        _, er1 = runs[True]['er']
        tt, et0 = runs[False]['et']
        _, et1 = runs[True]['et']
        tR, tT = T_END_R * UNIT / C0, T_END_T * UNIT / C0
        R = spectrum(tr, er1 - er0, tR, f) / spectrum(tr, er0, tR, f)
        T = spectrum(tt, et1, tT, f) / spectrum(tt, et0, tT, f)
        k0 = 2 * np.pi * f / C0
        # phase references: R measured at Z_R (back and forth to the slab face), T at Z_T against free space over the slab
        R = R * np.exp(2j * k0 * (Z_SLAB - Z_R) * UNIT)
        T = T * np.exp(-1j * k0 * D_SLAB * UNIT)
        G_ex, T_ex = exact(f, eps, kappa)
        eR, eT = np.max(np.abs(R - G_ex)), np.max(np.abs(T - T_ex))
        res['cases'].append(dict(name=name, eps=eps, kappa=kappa, err_R=float(eR), err_T=float(eT),
                                 max_abs_R=float(np.max(np.abs(G_ex)))))
        print(f"slab {name} h={a.h} {a.engine}: max |R - R_exact| {eR:.2e}, max |T - T_exact| {eT:.2e} (|R| up to {np.max(np.abs(G_ex)):.2f})")
    res['max_err'] = max(max(c['err_R'], c['err_T']) for c in res['cases'])
    if a.out:
        with open(a.out, 'w') as fo:
            json.dump(res, fo, indent=1)


if __name__ == '__main__':
    main()
