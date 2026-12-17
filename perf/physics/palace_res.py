# -*- coding: utf-8 -*-
"""
The resonance of a Palace driven run: where Im(Z) of port 1 crosses zero, from postpro/port-S.csv.

    python3 palace_res.py <run or postpro folder> [...]
"""
import os, sys, csv, cmath, math


def res(d):
    p = os.path.join(d, 'port-S.csv')
    if not os.path.exists(p):
        p = os.path.join(d, 'postpro', 'port-S.csv')
    pts = []
    for row in list(csv.reader(open(p)))[1:]:
        f = float(row[0])
        s = 10 ** (float(row[1]) / 20) * cmath.exp(1j * math.radians(float(row[2])))
        pts.append((f, 50 * (1 + s) / (1 - s), float(row[1])))
    out = []
    for (f0, z0, _), (f1, z1, _) in zip(pts, pts[1:]):
        if (z0.imag < 0 <= z1.imag) or (z0.imag > 0 >= z1.imag):
            out.append((f0 + (f1 - f0) * (-z0.imag) / (z1.imag - z0.imag)) * 1e3)
    m = min(pts, key=lambda q: q[2])
    return out, m


if __name__ == '__main__':
    for d in sys.argv[1:]:
        fr, m = res(d)
        print(f"{d}: f_res {', '.join(f'{x:.2f}' for x in fr) or 'none'} MHz, S11 min {m[2]:.1f} dB at {m[0] * 1e3:.1f} MHz")
