# -*- coding: utf-8 -*-
"""
Prototype of split-cell conformal thin sheets, in numpy, on the sheet cylinder of sheet_cavity.py.

A zero-thickness PEC sheet that crosses a cell splits the edges and faces it cuts in two. Each part
becomes its own unknown, so the field on one side never sees the other:

- a cut edge: two voltages, one per side, each the integral of E over its part (C/f for a part of
  free fraction f; a part under emin is left out, it is metal)
- a cut face: two currents, one per side, each loop made of the edge parts on its side (the sheet's
  piece of the loop adds nothing: tangential E is 0 there); L*a for a part of area fraction a, a
  floored at amin so the timestep stays usable
- an uncut face next to a cut edge takes the part on its own side

The whole grid is a circuit: currents I on faces, voltages V on edges, K the signed face-edge
incidence; dI/dt = -L^-1 K V, dV/dt = C^-1 K^T I. Leapfrog at dt = safety * 2/sqrt(lambda_max).
The domain is a PEC box, so the space outside the cylinder is a second cavity: its modes showing
up inside would be leakage through the sheet.

    python splitcell_proto.py --h 1 --mode split|staircase
"""

import os, sys, time, argparse, json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sheet_cavity import modes, R, H, XC, YC, FMAX   # noqa: E402
from sphere import matrix_pencil                      # noqa: E402

EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6
C0 = 299792458.0


class Grid:
    def __init__(self, h, pad=3.0):
        self.h = h
        n = int(np.ceil((R + pad) / h))
        self.x = np.arange(-n, n + 1) * h
        self.y = self.x.copy()
        nz = int(round(H / h))
        m = int(np.ceil(pad / h))
        self.z = np.arange(-m, nz + m + 1) * h
        self.z0, self.z1 = 0.0, nz * h
        self.N = (len(self.x), len(self.y), len(self.z))
        self.xc, self.yc = XC * h, YC * h
        # edge ids: per direction d, nodes with p[d] < N[d]-1
        self.eshape, self.eoff = [], [0]
        for d in range(3):
            s = list(self.N); s[d] -= 1
            self.eshape.append(tuple(s)); self.eoff.append(self.eoff[-1] + int(np.prod(s)))
        self.fshape, self.foff = [], [0]
        for n_ in range(3):
            s = list(self.N); s[(n_ + 1) % 3] -= 1; s[(n_ + 2) % 3] -= 1
            self.fshape.append(tuple(s)); self.foff.append(self.foff[-1] + int(np.prod(s)))
        self.nE, self.nF = self.eoff[3], self.foff[3]

    def eid(self, d, i, j, k):
        return self.eoff[d] + np.ravel_multi_index((i, j, k), self.eshape[d])

    def fid(self, n, i, j, k):
        return self.foff[n] + np.ravel_multi_index((i, j, k), self.fshape[n])

    def coords(self, i, j, k):
        return self.x[i], self.y[j], self.z[k]

    def phi(self, x, y):
        return np.hypot(x - self.xc, y - self.yc) - R

    def in_wall_z(self, z):   # strictly between the caps
        return (z > self.z0 + 1e-9) & (z < self.z1 - 1e-9)


def build(g, mode, emin=0.02, amin=0.2, cap_r=None):
    h = g.h
    N = g.N
    cap_r = cap_r or R + 1.5 * h
    rows, cols, vals = [], [], []
    # the standard loops: face n at p: +e(nP, p) +e(nPP, p+nP) -e(nP, p+nPP) -e(nPP, p)
    for n in range(3):
        nP, nPP = (n + 1) % 3, (n + 2) % 3
        idx = np.indices(g.fshape[n]).reshape(3, -1)
        f = g.foff[n] + np.arange(idx.shape[1])
        for d, sh, s in ((nP, None, 1), (nPP, nP, 1), (nP, nPP, -1), (nPP, None, -1)):
            q = idx.copy()
            if sh is not None:
                q[sh] += 1
            rows.append(f); cols.append(g.eid(d, *q)); vals.append(np.full(f.shape, s, float))
    rows = np.concatenate(rows); cols = np.concatenate(cols); vals = np.concatenate(vals)

    Cinv = np.full(g.nE, 1 / (EPS0 * h * 1e-3))
    Linv = np.full(g.nF, 1 / (MU0 * h * 1e-3))
    # PEC: the box boundary (tangential edges) and the caps (edges in the cap planes inside cap_r)
    for d in range(3):
        idx = np.indices(g.eshape[d]).reshape(3, -1)
        e = g.eoff[d] + np.arange(idx.shape[1])
        pec = np.zeros(e.shape, bool)
        for a in range(3):
            if a == d:
                continue
            pec |= (idx[a] == 0) | (idx[a] == N[a] - 1)
        if d < 2:
            mid = [g.x[idx[0]], g.y[idx[1]], g.z[idx[2]]]
            mid[d] = mid[d] + h / 2
            oncap = (np.isclose(mid[2], g.z0) | np.isclose(mid[2], g.z1)) & \
                    (np.hypot(mid[0] - g.xc, mid[1] - g.yc) < cap_r)
            pec |= oncap
        Cinv[e[pec]] = 0

    info = dict(cut_edges=0, cut_faces=0, clamped=0, pec_parts=0)
    if mode == 'staircase':
        # flex_band: facets between cells whose centres are inside and outside the circle; edges on them PEC
        xm = (g.x[:-1] + g.x[1:]) / 2; ym = (g.y[:-1] + g.y[1:]) / 2
        ins = (np.hypot(xm[:, None] - g.xc, ym[None, :] - g.yc) < R)
        kz = np.nonzero((g.z >= g.z0 - 1e-9) & (g.z <= g.z1 + 1e-9))[0]
        for i in range(len(xm) - 1):
            for j in range(len(ym)):
                if ins[i, j] != ins[i + 1, j]:     # facet x = x[i+1], y in [y_j, y_j+1]
                    for k in kz:
                        Cinv[g.eid(1, i + 1, j, k)] = 0
                        if k < kz[-1]:
                            Cinv[g.eid(2, i + 1, j, k)] = 0; Cinv[g.eid(2, i + 1, j + 1, k)] = 0
        for i in range(len(xm)):
            for j in range(len(ym) - 1):
                if ins[i, j] != ins[i, j + 1]:     # facet y = y[j+1], x in [x_i, x_i+1]
                    for k in kz:
                        Cinv[g.eid(0, i, j + 1, k)] = 0
                        if k < kz[-1]:
                            Cinv[g.eid(2, i, j + 1, k)] = 0; Cinv[g.eid(2, i + 1, j + 1, k)] = 0
        return rows, cols, vals, Cinv, Linv, info

    # ---- split cells ----
    side_of_point = lambda x, y: np.where(g.phi(x, y) < 0, 0, 1)    # 0 inside, 1 outside
    S = 32
    # cut edges: x and y edges at z strictly inside the wall whose ends differ in sign
    epart = {}      # edge id -> {side: unknown id or None}
    newE_C = []     # Cinv of the new (side 1) edge unknowns
    nE = g.nE
    for d in (0, 1):
        idx = np.indices(g.eshape[d]).reshape(3, -1)
        x0 = g.x[idx[0]]; y0 = g.y[idx[1]]; zz = g.z[idx[2]]
        x1 = x0 + (h if d == 0 else 0); y1 = y0 + (h if d == 1 else 0)
        cand = g.in_wall_z(zz) & (np.sign(g.phi(x0, y0)) != np.sign(g.phi(x1, y1))) & (Cinv[g.eoff[d] + np.arange(idx.shape[1])] > 0)
        for c in np.nonzero(cand)[0]:
            e = g.eoff[d] + c
            t = (np.arange(S * 4) + 0.5) / (S * 4)
            px = x0[c] + (x1[c] - x0[c]) * t; py = y0[c] + (y1[c] - y0[c]) * t
            sd = side_of_point(px, py)
            f1 = sd.mean(); f0 = 1 - f1
            parts = {}
            for s_, fr in ((0, f0), (1, f1)):
                if fr < emin:
                    parts[s_] = None; info['pec_parts'] += 1
                    continue
                if s_ == 0:
                    parts[0] = e; Cinv[e] = fr / (EPS0 * h * 1e-3)
                else:
                    parts[1] = nE; nE += 1; newE_C.append(fr / (EPS0 * h * 1e-3))
            if parts.get(0) is None:
                Cinv[e] = 0
            epart[e] = parts
            info['cut_edges'] += 1
    Cinv = np.concatenate([Cinv, np.array(newE_C)])

    def edge_side(e, d, i, j, k):
        x, y, z = g.coords(i, j, k)
        if d == 0: x += h / 2
        if d == 1: y += h / 2
        return int(side_of_point(x, y))

    # remap the entries of uncut faces that point at cut edges: the part on the face's side
    fside_cache = {}

    def face_side(f):
        if f in fside_cache:
            return fside_cache[f]
        n = int(np.searchsorted(g.foff, f, side='right') - 1)
        i, j, k = np.unravel_index(f - g.foff[n], g.fshape[n])
        x, y, z = g.coords(i, j, k)
        c = [x, y, z]
        c[(n + 1) % 3] += h / 2; c[(n + 2) % 3] += h / 2
        s_ = int(side_of_point(c[0], c[1]))
        fside_cache[f] = s_
        return s_

    # cut faces
    cut_faces = {}
    newF_L = []
    nF = g.nF
    for n in range(3):
        nP, nPP = (n + 1) % 3, (n + 2) % 3
        idx = np.indices(g.fshape[n]).reshape(3, -1)
        X0 = g.x[idx[0]]; Y0 = g.y[idx[1]]; Z0 = g.z[idx[2]]
        corners = []
        for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)):
            c = [X0.copy(), Y0.copy(), Z0.copy()]
            c[nP] = c[nP] + a * h; c[nPP] = c[nPP] + b * h
            corners.append(c)
        sg = np.array([np.sign(g.phi(c[0], c[1])) for c in corners])
        zlo = Z0; zhi = Z0 + (h if 2 in (nP, nPP) else 0)
        zok = (zlo >= g.z0 - 1e-9) & (zhi <= g.z1 + 1e-9) & g.in_wall_z(0.5 * (zlo + zhi)) if n == 2 else \
              (zlo >= g.z0 - 1e-9) & (zhi <= g.z1 + 1e-9)
        cand = zok & (sg.min(axis=0) != sg.max(axis=0))
        for c in np.nonzero(cand)[0]:
            f = g.foff[n] + c
            t = (np.arange(S) + 0.5) / S
            pts = [X0[c], Y0[c], Z0[c]]
            A, B = np.meshgrid(t * h, t * h, indexing='ij')
            p = [np.full(A.shape, pts[0]), np.full(A.shape, pts[1])]
            if nP < 2: p[nP] = p[nP] + A
            if nPP < 2: p[nPP] = p[nPP] + B
            sd = side_of_point(p[0], p[1])
            a1 = sd.mean(); a0 = 1 - a1
            ids = {}
            for s_, ar in ((0, a0), (1, a1)):
                if ar < 1e-6:
                    ids[s_] = None
                    continue
                if ar < amin:
                    info['clamped'] += 1; ar = amin
                if s_ == 0:
                    ids[0] = f; Linv[f] = 1 / (MU0 * h * 1e-3 * ar)
                else:
                    ids[1] = nF; nF += 1; newF_L.append(1 / (MU0 * h * 1e-3 * ar))
            if ids.get(0) is None:
                Linv[f] = 0
            cut_faces[f] = (n, idx[:, c], ids)
            info['cut_faces'] += 1
    Linv = np.concatenate([Linv, np.array(newF_L)])

    # rebuild: drop the rows of cut faces, remap uncut rows' cut-edge columns, add the cut faces' part rows
    keep = ~np.isin(rows, np.fromiter(cut_faces.keys(), int, len(cut_faces)))
    rows, cols, vals = rows[keep], cols[keep], vals[keep]
    cutE = np.fromiter(epart.keys(), int, len(epart))
    m = np.nonzero(np.isin(cols, cutE))[0]
    drop = []
    for t in m:
        s_ = face_side(int(rows[t]))
        pid = epart[int(cols[t])][s_]
        if pid is None:
            drop.append(t)
        else:
            cols[t] = pid
    if drop:
        k = np.ones(len(rows), bool); k[drop] = False
        rows, cols, vals = rows[k], cols[k], vals[k]
    R2, C2, V2 = [], [], []
    for f, (n, p, ids) in cut_faces.items():
        nP, nPP = (n + 1) % 3, (n + 2) % 3
        loop = []
        for d, sh, s in ((nP, None, 1), (nPP, nP, 1), (nP, nPP, -1), (nPP, None, -1)):
            q = p.copy()
            if sh is not None:
                q[sh] += 1
            loop.append((int(g.eid(d, *q)), d, q, s))
        for s_side, fid in ids.items():
            if fid is None:
                continue
            for e, d, q, s in loop:
                if e in epart:
                    pid = epart[e][s_side]
                    if pid is not None:
                        R2.append(fid); C2.append(pid); V2.append(s)
                elif edge_side(e, d, *q) == s_side:
                    R2.append(fid); C2.append(e); V2.append(s)
    rows = np.concatenate([rows, np.array(R2, int)]); cols = np.concatenate([cols, np.array(C2, int)])
    vals = np.concatenate([vals, np.array(V2, float)])
    return rows, cols, vals, Cinv, Linv, info


def lam_max(rows, cols, vals, Cinv, Linv, it=400):
    nE, nF = len(Cinv), len(Linv)
    rng = np.random.default_rng(1)
    v = rng.standard_normal(nE) * (Cinv > 0)
    lam = 0
    for _ in range(it):
        i = np.bincount(rows, vals * v[cols], minlength=nF) * Linv
        w = np.bincount(cols, vals * i[rows], minlength=nE) * Cinv
        lam = np.linalg.norm(w) / np.linalg.norm(v)
        v = w / np.linalg.norm(w)
    return lam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=1.0)
    ap.add_argument('--mode', default='split', choices=['split', 'staircase'])
    ap.add_argument('--periods', type=float, default=150)
    ap.add_argument('--safety', type=float, default=0.95)
    ap.add_argument('--amin', type=float, default=0.2)
    ap.add_argument('--out')
    a = ap.parse_args()
    g = Grid(a.h)
    t0 = time.time()
    rows, cols, vals, Cinv, Linv, info = build(g, a.mode, amin=a.amin)
    lam = lam_max(rows, cols, vals, Cinv, Linv)
    dt = a.safety * 2 / np.sqrt(lam)
    dt_mesh = a.h * 1e-3 / (C0 * np.sqrt(3))
    ml = modes(FMAX)
    steps = int(a.periods / ml[0][1] / dt)
    print(f"{a.mode} h={a.h}: {g.N} nodes, {len(Cinv)} V, {len(Linv)} I, {info}, dt {dt:.3e} = {dt/dt_mesh:.3f} mesh dt, "
          f"{steps} steps, setup {time.time()-t0:.1f} s", flush=True)
    rows_s = rows.copy()
    Lv, Cv = Linv, Cinv
    V = np.zeros(len(Cinv)); I = np.zeros(len(Linv))
    h = a.h
    # source: a z edge and an x edge inside; probes: three edges inside
    def node(x, y, z):
        return (int(round((x - g.x[0]) / h)), int(round((y - g.y[0]) / h)), int(round((z - g.z[0]) / h)))
    src = [g.eid(2, *node(g.xc + 0.31 * R, g.yc - 0.23 * R, 0.37 * H)), g.eid(0, *node(g.xc - 0.2 * R, g.yc + 0.1 * R, 0.6 * H)),
           g.eid(1, *node(g.xc + 0.1 * R, g.yc + 0.3 * R, 0.2 * H))]
    prb = [g.eid(2, *node(g.xc - 0.27 * R, g.yc + 0.41 * R, 0.71 * H)), g.eid(0, *node(g.xc + 0.4 * R, g.yc - 0.1 * R, 0.3 * H)),
           g.eid(1, *node(g.xc - 0.35 * R, g.yc - 0.35 * R, 0.5 * H))]
    f0, fw = 11e9, 10e9
    tau = 1 / (np.pi * fw) * 2
    rec = np.zeros(steps)
    energy = []
    t1 = time.time()
    for n in range(steps):
        t = n * dt
        I -= dt * Lv * np.bincount(rows_s, vals * V[cols], minlength=len(Lv))
        V += dt * Cv * np.bincount(cols, vals * I[rows_s], minlength=len(Cv))
        V[src] += dt * Cv[src] * np.exp(-((t - 4 * tau) / tau) ** 2) * np.cos(2 * np.pi * f0 * (t - 4 * tau)) * 1e-3
        rec[n] = V[prb].sum()
        if n % max(1, steps // 20) == 0:
            energy.append(float(np.sum(V[Cv > 0] ** 2 / Cv[Cv > 0])))
    wall = time.time() - t1
    k = len(rec) // 10
    growth = float(np.sqrt(np.mean(rec[-k:] ** 2) / np.mean(rec[k:2 * k] ** 2)))
    start = int(10 * tau / dt)
    dec = max(1, int(1 / (4 * FMAX * dt)))
    x = rec[start::dec][:4000]
    x = (x - x.mean()) / np.max(np.abs(x))
    fz = matrix_pencil(x, dt * dec, order=4 * len(ml) + 10)
    z = np.exp(2j * np.pi * fz * dt * dec)
    Vd = np.vander(z, len(x), increasing=True).T
    amp = np.abs(np.linalg.lstsq(Vd, x, rcond=None)[0])
    keep = (amp > 1e-3 * amp.max()) & (fz.real > 1e9) & (np.abs(fz.imag) < 0.01 * np.abs(fz.real))
    fit = np.sort(np.abs(fz.real[keep]))
    rowsr = []
    for name, fa in ml:
        ff = fit[np.argmin(np.abs(fit - fa))]
        rowsr.append(dict(mode=name, f_analytic=fa, f_fdtd=float(ff), err=float((ff - fa) / fa)))
    mx = max(abs(r['err']) for r in rowsr)
    print(f"{a.mode} h={a.h}: max |err| {mx:.2e}, late/early {growth:.3f}, {wall:.0f} s; all fitted poles (GHz): "
          f"{np.round(fit/1e9, 3).tolist()}")
    for r in rowsr:
        print(f"  {r['mode']:7s} {r['f_fdtd']/1e9:.4f}  analytic {r['f_analytic']/1e9:.4f}  err {r['err']:+.2e}")
    if a.out:
        json.dump(dict(h=a.h, mode=a.mode, info=info, dt_ratio=dt / dt_mesh, max_err=mx, growth=growth, modes=rowsr,
                       poles=fit.tolist()), open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
