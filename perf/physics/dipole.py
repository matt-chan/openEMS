# -*- coding: utf-8 -*-
"""
Round-wire dipole: input impedance against a method-of-moments reference.

A centre-fed dipole along z, total length 2*HL, wire radius A, fed by a lumped port across a gap
G at its centre, in free space. The reference solves Hallen's equation for the same wire and gap
(reduced kernel, segments longer than the radius, uniform gap field, piecewise-linear currents). The
resonance agrees within 0.2 % across n = 150/300 and with the exact tube kernel (946.4-946.9 MHz at 16-32
angle points; more angle points drift, an ill-conditioning of that variant), well below the FDTD errors:

  int I(z') K(z - z') dz' = C cos(kz) - j/(2 eta) int sin(k|z - z'|) E_gap(z') dz',  I(+-HL) = 0
  K = exp(-jkR)/(4 pi R),  R = sqrt((z - z')^2 + A^2)

Reported: the resonance (X = 0) and R there, and max |Z_fdtd - Z_mom| / |Z_mom| over the band.
The wire's axis sits on a mesh line, its surface between lines (A is no multiple of h), so a
staircase changes its radius and a conformal wall does not.

    python dipole.py --h 0.2 [--conformal] --out x.json
    python dipole.py --mom-only
"""

import os, json, argparse, tempfile, time
import numpy as np
from openEMS.physical_constants import C0, Z0

HL, A, G = 75.0, 0.37, 1.0     # mm: half length, wire radius, feed gap
UNIT = 1e-3
F = np.linspace(0.7e9, 1.3e9, 61)


def mom(f, n=300, nphi=0, nq=12):
    """ Z_in of the dipole at frequency f by Hallen's equation, n segments over the length

    nphi 0 (the reference): the reduced kernel (source current on the axis, observation on the surface),
    well posed while the segments are longer than about A: 946.7 MHz at n 300 against 951.8 at n 150 (A 0.37).
    nphi > 0: the exact kernel of a tube of radius A, the reduced one (distance R = sqrt(x^2 + rho^2)) averaged
    over the angle phi between source and observation points, rho = 2 A sin(phi/2), phi = pi t^2
    on Gauss points t (the logarithmic end at phi = 0). Per rho, the static part 1/(4 pi R) of the
    kernel integrates in closed form against the piecewise-linear currents, the rest by quadrature.
    """
    k = 2 * np.pi * f / C0
    hl, a, g = HL * UNIT, A * UNIT, G * UNIT
    z = np.linspace(-hl, hl, n + 1)          # nodes; unknowns: the n-1 interior node currents and C
    dz = z[1] - z[0]
    zm = 0.5 * (z[:-1] + z[1:])              # matching points: the segment centres
    gx, gw = np.polynomial.legendre.leggauss(nq)
    if nphi == 0:                             # the reduced kernel: the source on the axis, rho = A
        rhos, wphi = [a], [1.0]
    else:
        tx, tw = np.polynomial.legendre.leggauss(nphi)
        t = (tx + 1) / 2
        rhos = 2 * a * np.sin(np.pi * t ** 2 / 2)
        wphi = tw / 2 * 2 * t                 # d(phi)/pi = 2 t dt
    M = np.zeros((n, n), dtype=complex)
    for rho_w, rho in zip(wphi, rhos):
        rho = max(rho, 1e-12)
        for s in range(n):                    # segment s from z[s] to z[s+1]
            zq = z[s] + (gx + 1) / 2 * dz
            wq = gw * dz / 2
            R = np.sqrt((zm[:, None] - zq[None, :]) ** 2 + rho ** 2)
            Ks = (np.exp(-1j * k * R) - 1) / (4 * np.pi * R) * wq[None, :]
            up = (zq - z[s]) / dz             # rising half of the triangle of node s+1
            x0, x1 = z[s] - zm, z[s + 1] - zm
            I0 = np.arcsinh(x1 / rho) - np.arcsinh(x0 / rho)                    # int 1/R
            I1 = np.sqrt(x1 ** 2 + rho ** 2) - np.sqrt(x0 ** 2 + rho ** 2)      # int x/R
            st_up = ((zm - z[s]) * I0 + I1) / dz / (4 * np.pi)
            st_all = I0 / (4 * np.pi)
            if s >= 1:
                M[:, s - 1] += rho_w * (Ks @ (1 - up) + (st_all - st_up))
            if s + 1 <= n - 1:
                M[:, s] += rho_w * (Ks @ up + st_up)
    M[:, n - 1] = -np.cos(k * zm)            # the unknown C
    # right side: -j/(2 eta) int sin(k|z - z'|) V/g dz' over the gap, V = 1
    zg, wg = np.polynomial.legendre.leggauss(64)
    zg = zg * g / 2; wg = wg * g / 2
    rhs = -1j / (2 * Z0) * (np.sin(k * np.abs(zm[:, None] - zg[None, :])) / g) @ wg
    x = np.linalg.solve(M, rhs)
    I = np.concatenate([[0], x[:n - 1], [0]])
    return 1.0 / np.interp(0.0, z, I)


def mom_curve(n=300):
    return np.array([mom(f, n) for f in F])


def resonance(f, z):
    x = np.imag(z)
    for i in range(len(f) - 1):
        if x[i] <= 0 < x[i + 1]:
            t = -x[i] / (x[i + 1] - x[i])
            return float(f[i] + t * (f[i + 1] - f[i])), float(np.real(z[i] + t * (z[i + 1] - z[i])))
    return None, None


def run_fdtd(h, conformal, engine, endcrit, strip=0.0, sheet=False, tilt=0.0, tiltx=0.0, sub=0):
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    from common import run_logged, energy_check
    FDTD = openEMS(NrTS=1000000, EndCriteria=endcrit)
    FDTD.SetGaussExcite(1.0e9, 0.6e9)
    FDTD.SetBoundaryCond(['PML_8'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)
    metal = CSX.AddMetal('wire')
    if conformal:
        metal.SetAttributeValue('Conformal', '1')
    if strip and sheet:   # the strip as a conformal sheet of triangles (Operator_Ext_ConformalSheet)
        cs = CSX.AddConductingSheet('strip', conductivity=float(os.environ.get('DIPOLE_SIGMA', 5.8e7)), thickness=18e-6)
        cs.SetAttributeValue('Conformal', '1')
        for z0, z1 in ((G / 2, HL), (-HL, -G / 2)):
            q = cs.AddPolyhedron(priority=10)
            ct, st = np.cos(np.radians(tilt)), np.sin(np.radians(tilt))   # turned about z by tilt: off the mesh planes
            cx, sx = np.cos(np.radians(tiltx)), np.sin(np.radians(tiltx))   # then turned about x: no axis in its plane
            zf = G / 2 if z0 > 0 else -G / 2   # each arm turned about its feed point: one straight line through the gap
            for x, z in ((-strip / 2, z0), (strip / 2, z0), (strip / 2, z1), (-strip / 2, z1)):
                xx, yy = x * ct, x * st
                q.AddVertex(xx, yy * cx - (z - zf) * sx, zf + yy * sx + (z - zf) * cx)
            q.AddFace([0, 1, 2])
            q.AddFace([0, 2, 3])
    elif strip:   # a flat strip of width W in the plane y = 0 (a mesh line); equivalent to a wire of radius W/4
        for z0, z1 in ((G / 2, HL), (-HL, -G / 2)):
            metal.AddBox([-strip / 2, 0, z0], [strip / 2, 0, z1], priority=10)
    else:
        metal.AddCylinder([0, 0, G / 2], [0, 0, HL], A, priority=10)
        metal.AddCylinder([0, 0, -HL], [0, 0, -G / 2], A, priority=10)
    port = FDTD.AddLumpedPort(1, 50, [0, 0, -G / 2], [0, 0, G / 2], 'z', 1.0, priority=20)
    far = 150.0
    fine = A + 1.0 + (float(os.environ.get("DIPOLE_BOXM", 0)) if sub else 0)   # DIPOLE_BOXM: a wider refined box, mm
    if abs(1 / h - round(1 / h)) < 1e-4:
        h = 1.0 / round(1 / h)   # 0.1666667 is 1/6: no line 1e-7 mm from the gap's
    hm = h * sub if sub else h   # with a refined box: the coarse step, the box at h
    box = []
    for ax in 'xy':
        ext = fine + (HL * abs(np.sin(np.radians(tiltx))) if ax == 'y' else 0)
        n = np.ceil(ext / hm)
        lines = list(np.arange(-n, n + 1) * hm) + [-far, far]
        mesh.AddLine(ax, lines)
        box += [-n * hm, n * hm]
    n = np.ceil((HL + 1) / hm)
    zl = list(np.arange(-n, n + 1) * hm) + [-G / 2, G / 2, -HL - far, HL + far]
    mesh.AddLine('z', zl)
    box += [-n * hm, n * hm]
    if sub:
        os.environ['OPENEMS_SUBGRID'] = ','.join(f'{v:.6g}' for v in box + [sub])
    else:
        os.environ.pop('OPENEMS_SUBGRID', None)
    mesh.SmoothMeshLines('all', 8.0, 1.3)
    sim = tempfile.mkdtemp(prefix=f'dipole_{h}_{"conf" if conformal else "stair"}_')
    t0 = time.time()
    log, dt = run_logged(FDTD, sim, cleanup=True, engine=engine, verbose=1)
    wall = time.time() - t0
    import re
    cells = int(float(re.search(r'--> ([0-9.e+]+) FDTD cells', log).group(1)))
    steps = int(re.findall(r'Time for (\d+) iterations', log)[-1])
    port.CalcPort(sim, F)
    return port.uf_tot / port.if_tot, dict(dt=dt, cells=cells, steps=steps, wall_s=wall, stability=energy_check(log))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--h', type=float, default=0.2, help='mesh step at the wire, mm')
    ap.add_argument('--conformal', action='store_true')
    ap.add_argument('--engine', default='gpu')
    ap.add_argument('--endcrit', type=float, default=1e-5)
    ap.add_argument('--mom-only', action='store_true')
    ap.add_argument('--sheet', action='store_true', help='the strip as a conformal sheet')
    ap.add_argument('--tilt', type=float, default=0.0, help='the sheet strip turned about z by this angle (deg)')
    ap.add_argument('--tiltx', type=float, default=0.0, help='then turned about x by this angle (deg): no mesh axis in its plane')
    ap.add_argument('--sub', type=int, default=0, help='a box around the dipole refined this many times (odd): the mesh outside it at sub*h')
    ap.add_argument('--strip', type=float, default=0.0, help='a flat strip of this width (mm) in place of the wire')
    ap.add_argument('--out')
    a = ap.parse_args()
    if a.out:
        a.out = os.path.abspath(a.out)

    global A
    here = os.path.dirname(os.path.abspath(__file__))
    ref_file = os.path.join(here, 'runs', 'dipole_mom.npz')
    if a.strip:
        A = a.strip / 4
        ref_file = os.path.join(here, 'runs', f'dipole_mom_a{A:.4f}.npz')
    if os.path.exists(ref_file):
        zr = np.load(ref_file)['z']
    else:
        zr = mom_curve()
        os.makedirs(os.path.dirname(ref_file), exist_ok=True)
        np.savez(ref_file, f=F, z=zr)
    fr, rr = resonance(F, zr)
    if a.mom_only:
        z2 = mom_curve(600)
        print(f"MoM: resonance {fr/1e6:.2f} MHz, R {rr:.2f} ohm; n=600 vs 300: max |dZ|/|Z| {np.max(np.abs(z2 - zr) / np.abs(zr)):.2e}, "
              f"resonance {resonance(F, z2)[0]/1e6:.2f} MHz")
        return

    z, info = run_fdtd(a.h, a.conformal, a.engine, a.endcrit, a.strip, a.sheet, a.tilt, a.tiltx, a.sub)
    f1, r1 = resonance(F, z)
    err = float(np.max(np.abs(z - zr) / np.abs(zr)))
    res = dict(test='dipole', strip=a.strip, sheet=a.sheet, tilt=a.tilt, tiltx=a.tiltx, h=a.h, conformal=a.conformal, engine=a.engine, f_res=f1, r_res=r1, f_res_mom=fr, r_res_mom=rr,
               err_f_res=(f1 - fr) / fr if f1 else None, max_rel_err_z=err, **info,
               f=F.tolist(), z_re=np.real(z).tolist(), z_im=np.imag(z).tolist())
    print(f"dipole{' strip ' + str(a.strip) if a.strip else ''}{' sheet' if a.sheet else ''}{' tilt ' + str(a.tilt) if a.tilt else ''}{' tiltx ' + str(a.tiltx) if a.tiltx else ''}{' sub ' + str(a.sub) if a.sub else ''} h={a.h} {'conformal' if a.conformal else ('' if a.sheet else 'staircase')}: f_res {f1/1e6 if f1 else float('nan'):.2f} MHz "
          f"(MoM {fr/1e6:.2f}, err {res['err_f_res'] if f1 else float('nan'):+.2e}), R {r1 if r1 else float('nan'):.2f} (MoM {rr:.2f}), "
          f"max |dZ|/|Z| {err:.2e}; energy -{info['stability']['decay_db']:.1f} dB{' UNSTABLE' if info['stability']['unstable'] else ''}; {info['cells']/1e6:.2f} Mcells, {info['steps']} steps, dt {info['dt']:.3e}, {info['wall_s']:.0f} s")
    if a.out:
        with open(a.out, 'w') as fh:
            json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
