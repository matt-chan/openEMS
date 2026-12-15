# -*- coding: utf-8 -*-
"""
Picture of the loretta wall flex as the two models see it: staircase facets on the 0.2 mm mesh (today's
flex_band()) against the curved sheet on the 0.5 mm mesh. Top: a view down the coil axis; bottom: the
band unrolled (arc length against z). Only builds the meshes, runs nothing.

    python flex_picture.py out.png
"""
import os, sys, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flex_sheet as fs  # noqa: E402

CASE = 'o2t18_t06_r06_flex_j87_cf56'
R, Y0, NT, W = 13.53, 3.72, 0.6, 2.0


def mesh(step):
    fs.FINE['step'] = step
    keep = fs.hf.flex_band
    fs.hf.flex_band = lambda *a, **k: None
    s = fs.hf.case(CASE)
    fs.hf.flex_band = keep
    h = fs.hf.HELICES['o2t18'] if hasattr(fs.hf, 'HELICES') else None
    return [np.array(s.mesh.GetLines(a)) for a in 'xyz'], h


def main(out):
    fs.ble_antenna.Scene.fine = fs.fine_step(fs.ble_antenna.Scene.fine)
    (X2, Y2, Z2), _ = mesh(0.2)
    (X5, Y5, Z5), _ = mesh(0.5)
    L = 18.0
    zs = 7.3 + 3.5
    ph0 = math.atan2(-math.sqrt(R * R - (10.6 - Y0) ** 2), 10.6 - Y0) * -1.0
    wa = W * math.sqrt(1.0 + (L / (2 * math.pi * R * NT)) ** 2)
    win = (-15.5, -4.0, 6.0, 18.5)   # x0, x1, y0, y1 of the top views

    fig, ax = plt.subplots(2, 2, figsize=(13, 12), gridspec_kw=dict(height_ratios=[1.15, 1]))
    th = np.linspace(0, 2 * np.pi, 2000)
    for k, (X, Y, title) in enumerate(((X2, Y2, 'Today: staircase facets on the 0.2 mm mesh'),
                                       (X5, Y5, 'Curved sheet on the 0.5 mm mesh'))):
        a = ax[0, k]
        for x in X[(X > win[0] - 1) & (X < win[1] + 1)]:
            a.plot([x, x], win[2:], color='0.85', lw=0.5, zorder=1)
        for y in Y[(Y > win[2] - 1) & (Y < win[3] + 1)]:
            a.plot(win[:2], [y, y], color='0.85', lw=0.5, zorder=1)
        if k == 0:
            xc = (X[:-1] + X[1:]) / 2; yc = (Y[:-1] + Y[1:]) / 2
            ins = lambda i, j: xc[i] ** 2 + (yc[j] - Y0) ** 2 < R * R
            for i in range(len(xc) - 1):
                for j in range(len(yc) - 1):
                    if ins(i, j) != ins(i + 1, j):
                        a.plot([X[i + 1]] * 2, [Y[j], Y[j + 1]], color='#d9480f', lw=2.2, zorder=3)
                    if ins(i, j) != ins(i, j + 1):
                        a.plot([X[i], X[i + 1]], [Y[j + 1]] * 2, color='#d9480f', lw=2.2, zorder=3)
            a.plot(R * np.cos(th), Y0 + R * np.sin(th), '--', color='0.35', lw=1, zorder=4, label='true flex circle, r 13.53 mm')
            a.plot([], [], color='#d9480f', lw=2.2, label='copper as drawn: cell faces on mesh lines')
        else:
            # cells the circle passes through, and the chord the sheet makes in each
            cx, cy = R * np.cos(th), Y0 + R * np.sin(th)
            ix = np.searchsorted(X, cx) - 1; iy = np.searchsorted(Y, cy) - 1
            for (i, j) in set(zip(ix, iy)):
                a.add_patch(plt.Rectangle((X[i], Y[j]), X[i + 1] - X[i], Y[j + 1] - Y[j], color='#d0ebff', zorder=2, lw=0))
            a.plot(cx, cy, color='#1864ab', lw=2.2, zorder=4, label='copper as drawn: the true circle (triangles)')
            a.add_patch(plt.Rectangle((0, 0), 0, 0, color='#d0ebff', label='cut cells: split in two, one unknown per side'))
        a.set_xlim(win[:2]); a.set_ylim(win[2:]); a.set_aspect('equal')
        a.set_title(title, fontsize=13)
        a.set_xlabel('x (mm)'); a.set_ylabel('y (mm)')
        a.legend(loc='lower right', fontsize=9, framealpha=0.95)

    # unrolled band: arc length s = R*d against z, over the first part of the band
    smax = 16.0
    for k, (X, Y, Z) in enumerate(((X2, Y2, Z2), (X5, Y5, Z5))):
        a = ax[1, k]
        zlo, zhi = zs - 2.5, zs + 2.5 + L * smax / (2 * math.pi * R * NT)
        for z in Z[(Z > zlo) & (Z < zhi)]:
            a.plot([0, smax], [z, z], color='0.85', lw=0.5, zorder=1)
        d = np.linspace(0, smax / R, 400)
        zc = zs + L * d / (2 * math.pi * NT)
        if k == 0:
            snap = lambda v: float(Z[np.argmin(np.abs(Z - v))])
            xc = (X[:-1] + X[1:]) / 2; yc = (Y[:-1] + Y[1:]) / 2
            ins = lambda i, j: xc[i] ** 2 + (yc[j] - Y0) ** 2 < R * R
            fac = []
            for i in range(len(xc) - 1):
                for j in range(len(yc) - 1):
                    if ins(i, j) != ins(i + 1, j):
                        fac.append((X[i + 1], yc[j], (X[i + 1], Y[j]), (X[i + 1], Y[j + 1])))
                    if ins(i, j) != ins(i, j + 1):
                        fac.append((xc[i], Y[j + 1], (X[i], Y[j + 1]), (X[i + 1], Y[j + 1])))
            ang = lambda x, y: (math.atan2(y - Y0, x) - math.pi / 2 - ph0) % (2 * math.pi)
            for xm, ym, e0, e1 in fac:
                dd = ang(xm, ym)
                if dd * R > smax:
                    continue
                c = zs + L * dd / (2 * math.pi * NT)
                z0, z1 = snap(c - wa / 2), snap(c + wa / 2)
                s0, s1 = sorted((ang(*e0) * R, ang(*e1) * R))
                if (z1 > z0) and (s1 - s0 < 1.0):
                    a.add_patch(plt.Rectangle((s0, z0), s1 - s0, z1 - z0, facecolor='#d9480f', edgecolor='#a63c0c', lw=0.3, zorder=3))
            a.set_title('Today, unrolled: each facet snapped to z mesh lines', fontsize=13)
        else:
            a.fill_between(d * R, zc - wa / 2, zc + wa / 2, color='#1864ab', alpha=0.85, lw=0, zorder=3)
            a.set_title('Curved sheet, unrolled: the true 2 mm strip', fontsize=13)
        a.plot(d * R, zc - wa / 2, '--', color='0.35', lw=0.8, zorder=4)
        a.plot(d * R, zc + wa / 2, '--', color='0.35', lw=0.8, zorder=4)
        a.set_xlim(0, smax); a.set_ylim(zlo, zhi)
        a.set_xlabel('distance along the circle from the lead (mm)'); a.set_ylabel('z (mm)')
    fig.suptitle('Loretta wall flex (o2t18): how each model sees the copper. Dashed: the real geometry', fontsize=14)
    fig.tight_layout()
    fig.savefig(out, dpi=130)


if __name__ == '__main__':
    main(sys.argv[1])
