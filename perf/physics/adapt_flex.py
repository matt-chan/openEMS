# -*- coding: utf-8 -*-
"""
Adaptive mesh refinement for the loretta wall flex (helix_antenna_flex.py case, read only), as a loop
around openEMS: run on a coarse mesh, find where the field is strongest at the resonance, put finer
mesh lines there, run again, until the resonance stops moving.

The error estimate of a cell: its share of the electric energy at the resonance times its size,
|E|^2 * V * h. The fields of an antenna are strongest where its error is largest (the open end of a
strip, its edges, a feed gap), and a cell's error grows with its size. Each pass takes the cells with
the top `--frac` of the total estimate, grows them by a cell, and puts a box of mesh lines at half the
local step over each cluster. A rectilinear mesh line runs through the whole domain, so each box
costs a slab of cells everywhere; subgridding would make that local.

    python adapt_flex.py [--sheet] [--fine 0.5] [--passes 4] [--tol 2e-3] [--frac 0.3] [--hmin 0.1]
"""
import os, sys, json, math, time, re, argparse, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flex_sheet as fs  # noqa: E402
from openEMS.utilities import HDF5Dump  # noqa: E402

Scene = fs.ble_antenna.Scene


def build(case, sheet, fine, boxes, region):
    """ the scene with the flex's fine box at `fine` and the extra boxes [(step, [x0, x1, y0, y1, z0, z1])] """
    fs.FINE['step'] = fine
    orig_fine, orig_finish = Scene.fine, Scene.finish
    from loretta_helix import finish_fine   # Scene.finish() merges lines closer than 0.2 mm
    Scene._h = min([fine] + [st for st, _ in boxes])

    def fine_fn(self, axis, lo, hi, step):
        if abs(step - 0.2) < 1e-9:   # the flex's own fine box: where the antenna is
            region[axis] = (lo, hi)
            step = fine
        return orig_fine(self, axis, lo, hi, step)

    def finish_fn(self, *args, **kw):
        for step, bb in boxes:
            for i, ax in enumerate('xyz'):
                self.fill[ax] += list(np.arange(bb[2 * i], bb[2 * i + 1] + 1e-9, step))
        return finish_fine(self, *args, **kw)
    Scene.fine, Scene.finish = fine_fn, finish_fn
    keep = fs.hf.flex_band
    if sheet:
        fs.hf.flex_band = fs.sheet_band
    try:
        s = fs.hf.case(case)
    finally:
        Scene.fine, Scene.finish = orig_fine, orig_finish
        fs.hf.flex_band = keep
    return s


def resonance(s, sim):
    f = np.linspace(s.f0 - s.fc, s.f0 + s.fc, 2001)
    s.port.CalcPort(sim, f)
    z = s.port.uf_tot / s.port.if_tot
    x = np.imag(z)
    cross = [i for i in range(len(f) - 1) if (x[i] <= 0 < x[i + 1]) or (x[i] >= 0 > x[i + 1])]
    if not cross:
        return None, z, f
    i = min(cross, key=lambda i: abs(f[i] - 0.915e9))
    return float(f[i] - x[i] * (f[i + 1] - f[i]) / (x[i + 1] - x[i])), z, f


def estimate(path, freq):
    """ per cell (at the dump's cell centres): |E|^2 V h, and the cell centres """
    d = HDF5Dump(path)
    E = d.GetFieldAtFrequency(freq)   # (3, nx, ny, nz) complex, at the cell centres (dump mode 2)
    m = d.GetMesh()
    d.Close()
    m = [np.asarray(l, float) / m['scaling'] for l in m['lines']]   # mm
    E = np.asarray(E)
    if E.shape[0] != 3:
        E = np.moveaxis(E, -1, 0)
    e2 = np.sum(np.abs(E) ** 2, axis=0)
    w = []
    for c in m:
        c = np.asarray(c, float)
        g = np.gradient(c) if len(c) > 1 else np.ones(1)
        w.append(g)
    V = w[0][:, None, None] * w[1][None, :, None] * w[2][None, None, :]
    h = np.maximum(np.maximum(w[0][:, None, None], w[1][None, :, None]), w[2][None, None, :])
    if e2.shape != V.shape:
        e2 = e2.reshape(V.shape)
    return e2 * V * h, [np.asarray(c, float) for c in m], w


def clusters(mask):
    """ the bounding boxes (index ranges) of the connected parts of a 3D mask """
    seen = np.zeros_like(mask, bool)
    out = []
    for start in zip(*np.nonzero(mask)):
        if seen[start]:
            continue
        stack, lo, hi = [start], list(start), list(start)
        seen[start] = True
        while stack:
            p = stack.pop()
            for a in range(3):
                lo[a] = min(lo[a], p[a])
                hi[a] = max(hi[a], p[a])
                for dd in (-1, 1):
                    q = list(p)
                    q[a] += dd
                    q = tuple(q)
                    if 0 <= q[a] < mask.shape[a] and mask[q] and not seen[q]:
                        seen[q] = True
                        stack.append(q)
        out.append((lo, hi))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='o2t18_t06_r06_flex_j87_cf56')
    ap.add_argument('--sheet', action='store_true')
    ap.add_argument('--fine', type=float, default=0.5, help='the starting step of the flex fine box, mm')
    ap.add_argument('--passes', type=int, default=4)
    ap.add_argument('--tol', type=float, default=2e-3, help='stop when the resonance moves less than this')
    ap.add_argument('--frac', type=float, default=0.3, help='refine the cells with this share of the estimate')
    ap.add_argument('--hmin', type=float, default=0.1, help='the smallest step a box may have, mm')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--keep', action='store_true', help='keep the run folders (for a look at the estimate)')
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.out:
        a.out = os.path.abspath(a.out)   # the runs chdir
    boxes, hist, fprev, f_guess = [], [], None, 0.98e9
    t_all = time.time()
    for k in range(a.passes + 1):
        region = {}
        s = build(a.case, a.sheet, a.fine, boxes, region)
        dump = s.csx.AddDump('Eadapt', dump_type=10, frequency=[f_guess], file_type=1, dump_mode=2)
        dump.AddBox([region['x'][0], region['y'][0], region['z'][0]], [region['x'][1], region['y'][1], region['z'][1]])
        s.fdtd.SetEndCriteria(1e-4)
        sim = tempfile.mkdtemp(prefix=f'adapt_{k}_')
        t0 = time.time()
        print(f"  run folder {sim}", flush=True)
        log, dt = fs.run_logged(s.fdtd, sim, cleanup=True, engine=a.engine, verbose=1)
        wall = time.time() - t0
        cells = int(float(re.search(r'--> ([0-9.e+]+) FDTD cells', log).group(1)))
        f_res, z, f = resonance(s, sim)
        hist.append(dict(k=k, cells=cells, wall_s=wall, f_res=f_res, boxes=[list(b) for b in boxes]))
        print(f"pass {k}: f_res {f_res / 1e6 if f_res else float('nan'):.2f} MHz, {cells / 1e6:.2f} Mcells, {wall:.0f} s, "
              f"{len(boxes)} boxes", flush=True)
        if f_res and fprev and abs(f_res - fprev) / fprev < a.tol:
            break
        if k == a.passes or not f_res:
            break
        fprev = f_res
        # where to refine: the dump at the guess, near enough to the resonance for where the field is
        eta, c, w = estimate(os.path.join(sim, 'Eadapt.h5'), f_guess)
        f_guess = f_res
        order = np.argsort(eta, axis=None)[::-1]
        cum = np.cumsum(eta.ravel()[order])
        n = int(np.searchsorted(cum, a.frac * cum[-1])) + 1
        mask = np.zeros(eta.shape, bool)
        mask.ravel()[order[:n]] = True
        grow = mask.copy()   # grown by a cell
        for ax in range(3):
            grow |= np.roll(mask, 1, ax) | np.roll(mask, -1, ax)
        new = []
        for lo, hi in clusters(grow):
            bb, step = [], 1e9
            for ax in range(3):
                x0 = c[ax][lo[ax]] - w[ax][lo[ax]] / 2
                x1 = c[ax][hi[ax]] + w[ax][hi[ax]] / 2
                bb += [x0, x1]
                step = min(step, float(np.min(w[ax][lo[ax]:hi[ax] + 1])))
            new.append((max(a.hmin, step / 2), bb))
        print(f"  {n} cells hold {a.frac:.0%} of the estimate; {len(new)} boxes: " +
              '; '.join(f"{st:.3g} mm over [{', '.join(f'{v:.1f}' for v in bb)}]" for st, bb in new[:6]), flush=True)
        boxes += new
    res = dict(test='adapt_flex', case=a.case, sheet=a.sheet, fine=a.fine, frac=a.frac, hmin=a.hmin, passes=hist,
               wall_total_s=time.time() - t_all)
    print(f"adapt: f_res {hist[-1]['f_res'] / 1e6:.2f} MHz after {len(hist)} runs, {hist[-1]['cells'] / 1e6:.2f} Mcells, "
          f"total {res['wall_total_s']:.0f} s", flush=True)
    if a.out:
        with open(a.out, 'w') as fh:
            json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
