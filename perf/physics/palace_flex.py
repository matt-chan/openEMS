# -*- coding: utf-8 -*-
"""
The loretta flex (flex_sheet.py --sheet) as a finite-element model for AWS Palace: an independent
reference for the resonance the FDTD meshes converge to.

The CSXCAD scene is turned into an OpenCASCADE model in gmsh: boxes, cylinders, cylindrical shells
and linear polygons as volumes; zero-thickness boxes and the conducting sheets (the band, drawn here
as the true helical strip, and the lead plates) as surfaces; everything fragmented, each piece taking
the material of its highest-priority primitive (CSXCAD's rule). Metal volumes are removed: their
surfaces and the sheets are PEC. The lumped port and the bead are lumped ports on rectangles. Air out
to a sphere with a second-order absorbing boundary.

    PYTHONPATH=/opt/homebrew/opt/gmsh/lib python palace_flex.py --out runs/palace_flex [--h 0.3] [--hfar 12]

writes <out>/flex.msh and <out>/flex.json (the Palace configuration).
"""
import os, sys, json, math, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def scene():
    sys_argv = sys.argv
    sys.argv = ['x']
    import flex_sheet as fs
    sys.argv = sys_argv
    band = {}

    def spy(s, fw, *a, **k):
        band.update(fw)
        return fs.sheet_band(s, fw, *a, **k)
    fs.hf.flex_band = spy
    s = fs.hf.case('o2t18_t06_r06_flex_j87_cf56')
    return s, band


def _clusters(vals, tol):
    """ value -> its cluster's representative: values chained within tol, the most frequent (else the middle) one """
    vs = sorted(set(round(v, 6) for v in vals))
    rep, group = {}, []

    def close():
        if group:
            cnt = {g: sum(1 for v in vals if abs(v - g) < 1e-6) for g in group}
            r = max(group, key=lambda g: (cnt[g], -abs(g - group[len(group) // 2])))
            for g in group:
                rep[g] = r
    for v in vs:
        if group and v - group[-1] > tol:
            close()
            group = []
        group.append(v)
    close()
    return rep


def snap_scene(csx, tol, skip=('cu_conf', 'nf2ff_E', 'nf2ff_H', 'Hcan')):
    """ Faces that nearly meet, made to meet: per axis, the box faces, cylinder ends and polygon extrusion planes
    within tol of each other moved onto one value, and so the radii of the cylinders round one axis. A CSXCAD scene
    is drawn by overlapping primitives and letting priority decide, so a 0.05 mm offset costs FDTD nothing (it falls
    inside a cell) but leaves a sliver a finite-element mesh has to fill. Real gaps (wider than tol) are kept.
    Changes the primitives in place; returns the number of coordinates moved. """
    prims = []
    for p in csx.GetAllProperties():
        if p.GetName() in skip:
            continue
        prims += [(p.GetName(), q) for q in p.GetAllPrimitives()]
    axis = [[], [], []]
    radii = {}
    for name, q in prims:
        t = type(q).__name__
        if t in ('CSPrimBox', 'CSPrimCylinder', 'CSPrimCylindricalShell'):
            for v in (q.GetStart(), q.GetStop()):
                for k in range(3):
                    axis[k].append(float(v[k]))
        if t == 'CSPrimLinPoly':
            nd = q.GetNormDir()
            axis[nd] += [float(q.GetElevation()), float(q.GetElevation() + q.GetLength())]
        if t in ('CSPrimCylinder', 'CSPrimCylindricalShell'):
            st, sp = q.GetStart(), q.GetStop()
            key = tuple(round(float(st[k]), 3) for k in range(3) if abs(sp[k] - st[k]) < 1e-9)
            r = float(q.GetRadius())
            if t == 'CSPrimCylindricalShell':
                w = float(q.GetShellWidth())
                radii.setdefault(key, []).extend([r - w / 2, r + w / 2])
            else:
                radii.setdefault(key, []).append(r)
    rep = [_clusters(axis[k], tol) for k in range(3)]
    rrep = {key: _clusters(v, tol) for key, v in radii.items()}
    moved = 0

    def sn(k, v):
        nonlocal moved
        r = rep[k].get(round(float(v), 6), float(v))
        if abs(r - v) > 1e-9:
            moved += 1
            if os.environ.get('SNAP_VERBOSE'):
                print(f'  snap {"xyz"[k]} {v:.4f} -> {r:.4f}')
        return r

    def snr(key, v):
        nonlocal moved
        r = rrep[key].get(round(float(v), 6), float(v))
        if abs(r - v) > 1e-9:
            moved += 1
            if os.environ.get('SNAP_VERBOSE'):
                print(f'  snap r about {key} {v:.4f} -> {r:.4f}')
        return r
    for name, q in prims:
        t = type(q).__name__
        if t in ('CSPrimBox', 'CSPrimCylinder', 'CSPrimCylindricalShell'):
            st, sp = q.GetStart(), q.GetStop()
            key = tuple(round(float(st[k]), 3) for k in range(3) if abs(sp[k] - st[k]) < 1e-9)
            q.SetStart([sn(k, st[k]) for k in range(3)])
            q.SetStop([sn(k, sp[k]) for k in range(3)])
            if t == 'CSPrimCylinder':
                q.SetRadius(snr(key, q.GetRadius()))
            elif t == 'CSPrimCylindricalShell':
                r, w = float(q.GetRadius()), float(q.GetShellWidth())
                lo, hi = snr(key, r - w / 2), snr(key, r + w / 2)
                q.SetRadius((lo + hi) / 2)
                q.SetShellWidth(hi - lo)
        elif t == 'CSPrimLinPoly':
            nd = q.GetNormDir()
            # a polygon drawn round a cylinder's axis (a faceted circle): vertices near one of its radii onto it
            u, v = (nd + 1) % 3, (nd + 2) % 3
            c = q.GetCoords()
            cu, cv = np.array(c[0], dtype=float), np.array(c[1], dtype=float)
            for key, rr in rrep.items():
                if len(key) != 2:
                    continue
                # key holds the axis's fixed coordinates in x, y, z order without the axis itself
                fixed = [k for k in range(3) if k != nd]
                ctr = dict(zip(fixed, key))
                if u not in ctr or v not in ctr:
                    continue
                du, dv = cu - ctr[u], cv - ctr[v]
                r = np.hypot(du, dv)
                for k in range(len(r)):
                    near = [x for x in set(rr.values()) if abs(x - r[k]) < tol and abs(x - r[k]) > 1e-9]
                    if near and r[k] > 0:
                        x = min(near, key=lambda x: abs(x - r[k]))
                        cu[k], cv[k] = ctr[u] + du[k] * x / r[k], ctr[v] + dv[k] * x / r[k]
                        moved += 1
            q.SetCoords(cu, cv)
            e0, L = float(q.GetElevation()), float(q.GetLength())
            e1 = sn(nd, e0 + L)
            e0 = sn(nd, e0)
            q.SetElevation(e0)
            q.SetLength(e1 - e0)
    return moved


def proximity(gmsh, gmax, n=7):
    """ face -> the width (< gmax) of the thinnest gap it bounds: from points inside it, the distance to another
    face that lies straight along the normal and faces back (parallel to it there), so faces merely meeting at an
    edge or a corner don't count """
    ents = [f for (d, f) in gmsh.model.getEntities(2)]
    bb = {f: np.array(gmsh.model.getBoundingBox(2, f)) for f in ents}
    curves = {f: set(c for (d, c) in gmsh.model.getBoundary([(2, f)], oriented=False)) for f in ents}
    pts, nrm = {}, {}
    for f in ents:
        (u0, v0), (u1, v1) = gmsh.model.getParametrizationBounds(2, f)
        uu, vv = np.meshgrid(np.linspace(u0, u1, n + 2)[1:-1], np.linspace(v0, v1, n + 2)[1:-1])
        uv = np.column_stack([uu.ravel(), vv.ravel()]).ravel()
        xyz = np.array(gmsh.model.getValue(2, f, uv)).reshape(-1, 3)
        nn = np.array(gmsh.model.getNormal(f, uv)).reshape(-1, 3)
        ins = np.array([gmsh.model.isInside(2, f, list(uv[2 * k:2 * k + 2]), parametric=True) > 0
                        for k in range(len(xyz))], dtype=bool)
        pts[f], nrm[f] = xyz[ins], nn[ins]
    out = {}
    for f in ents:
        if not len(pts[f]):
            continue
        lo, hi = bb[f][:3] - gmax, bb[f][3:] + gmax
        for g in ents:
            if g == f or curves[f] & curves[g]:
                continue
            if np.any(bb[g][3:] < lo) or np.any(bb[g][:3] > hi):
                continue
            c, uvg = gmsh.model.getClosestPoint(2, g, pts[f].ravel())
            c = np.array(c).reshape(-1, 3)
            ng = np.array(gmsh.model.getNormal(g, uvg)).reshape(-1, 3)
            dv = c - pts[f]
            d = np.linalg.norm(dv, axis=1)
            ok = (d > 1e-6) & (d < gmax)
            ok &= np.abs(np.einsum('ij,ij->i', dv, nrm[f])) > 0.95 * d
            ok &= np.abs(np.einsum('ij,ij->i', ng, nrm[f])) > 0.95
            if ok.any():
                w = float(d[ok].min())
                out[f] = min(out.get(f, gmax), w)
                out[g] = min(out.get(g, gmax), w)
    return out


def matkey(info):
    return (round(info['eps'], 6), round(info['tand'], 8))


def clean(gmsh, occ, keep, owner, faces_of, tmin):
    """ The drawing's slivers out, its real gaps kept: CSXCAD scenes overlap primitives and let priority decide, so
    faces that nearly meet leave lenses and slabs far thinner than any FDTD cell, which the mesh would otherwise have
    to resolve. Volumes of one material are fused (their shared faces were only where primitives met), and a volume
    thinner than tmin (2 V / A) takes the material of the neighbour it shares the most face with. The sheets and
    lumped elements are kept aside and put back. Returns keep, owner, faces_of and the PEC (metal) faces anew. """
    mat = {v: matkey(owner[v]) for v in keep}
    info_of = {matkey(owner[v]): owner[v] for v in keep}
    area = {}
    for (d, f) in gmsh.model.getEntities(2):
        area[f] = occ.getMass(2, f)
    nthin = 0
    for _ in range(3):
        changed = False
        for v in keep:
            fs = [f for (d, f) in gmsh.model.getBoundary([v], oriented=False, combined=False)]
            A = sum(area.get(f, 0.0) for f in fs)
            V = occ.getMass(3, v[1])
            if A <= 0 or 2 * V / A >= tmin:
                continue
            share = {}
            for f in fs:
                for w in faces_of.get(f, []):
                    if w != v:
                        share[mat[w]] = share.get(mat[w], 0.0) + area.get(f, 0.0)
            if not share:
                continue
            best = max(share, key=share.get)
            if best != mat[v]:
                mat[v] = best
                nthin += 1
                changed = True
        if not changed:
            break
    # the surfaces to keep: copies, put back after the fuse
    surf = []
    for pc, info in owner.items():
        if pc[0] == 2 and info['kind'] in ('sheet', 'port', 'lumped'):
            surf.append((occ.copy([pc])[0], info))
    groups = {}
    for v in keep:
        groups.setdefault(mat[v], []).append(v)
    vols = []
    for key, vs in groups.items():
        if len(vs) > 1:
            out, _ = occ.fuse(vs[:1], vs[1:])
        else:
            out = vs
        vols += [(o, key) for o in out if o[0] == 3]
    # everything else (the old faces of the kept volumes, the sheets they held): gone
    occ.synchronize()
    live = set(o for (o, k) in vols) | set(s for (s, i) in surf)
    occ.remove([e for e in gmsh.model.getEntities(3) if e not in live], recursive=True)
    occ.synchronize()
    out, omap = occ.fragment([o for (o, k) in vols], [s for (s, i) in surf])
    occ.synchronize()
    new_owner = {}
    for (o, key), pieces in zip(vols, omap[:len(vols)]):
        for pc in pieces:
            new_owner[pc] = info_of[key]
    for (s, info), pieces in zip(surf, omap[len(vols):]):
        for pc in pieces:
            if pc[0] == 2:
                new_owner[pc] = info
    keep = [e for e in gmsh.model.getEntities(3)]
    for v in keep:
        assert v in new_owner, v
    faces_of = {}
    for v in keep:
        for (d, f) in gmsh.model.getBoundary([v], oriented=False, combined=False):
            faces_of.setdefault(f, []).append(v)
    loose = [(2, f) for (d, f) in gmsh.model.getEntities(2) if f not in faces_of]
    occ.remove(loose, recursive=True)
    occ.synchronize()
    alive = set(f for (d, f) in gmsh.model.getEntities(2))
    new_owner = {pc: i for pc, i in new_owner.items() if pc[0] == 3 or pc[1] in alive}
    # the domain's boundary: the sphere and the holes the metal left
    metal_faces = set(f for f, vs in faces_of.items() if len(vs) == 1)
    print(f'cleanup: {nthin} slivers under {tmin} mm merged; {len(groups)} materials, {len(keep)} volumes, '
          f'{len(alive)} faces', flush=True)
    return keep, new_owner, faces_of, metal_faces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--h', type=float, default=0.3, help='element size at the band and lead, mm')
    ap.add_argument('--hmetal', type=float, default=1.5, help='element size at the other metal, mm')
    ap.add_argument('--hfar', type=float, default=12.0, help='element size at the outer sphere, mm')
    ap.add_argument('--hmin', type=float, default=0.02, help='smallest element size at slivers, mm')
    ap.add_argument('--hthin', type=float, default=1e9, help='refine only faces thinner than this, mm')
    ap.add_argument('--growthin', type=float, default=1.0, help='the same away from a sliver')
    ap.add_argument('--drop', default='', type=lambda v: [x for x in v.split(',') if x],
                    help='properties to leave out, comma separated (the reduced model: air,air_bay,air_wide)')
    ap.add_argument('--sliver', type=float, default=0.0, help='merge volumes thinner than this into a neighbour, mm (0: off)')
    ap.add_argument('--snap', type=float, default=0.0, help='faces within this of each other made to meet, mm (0: off)')
    ap.add_argument('--gapfac', type=float, default=1.0, help='element size at a gap, in gap widths')
    ap.add_argument('--grow', type=float, default=0.4, help='element size growth per mm away from a feature')
    ap.add_argument('--copper', action='store_true', help="the conducting sheets as copper (openEMS's sigma and thickness), not PEC")
    ap.add_argument('--rsphere', type=float, default=180.0)
    ap.add_argument('--order', type=int, default=2)
    ap.add_argument('--amr', type=int, default=0, help='adaptive refinement passes')
    ap.add_argument('--fmin', type=float, default=0.95)
    ap.add_argument('--fmax', type=float, default=1.10)
    ap.add_argument('--fstep', type=float, default=0.002)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    s, fw = scene()
    if a.snap > 0:
        print(f'snap: {snap_scene(s.csx, a.snap)} coordinates moved onto a neighbour within {a.snap} mm', flush=True)
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 1)
    gmsh.model.add('flex')
    # near-coincident faces (the scene's coordinates differ by ~1e-7 where primitives meet) fuse
    gmsh.option.setNumber('Geometry.ToleranceBoolean', float(os.environ.get('PALACE_FLEX_TOL', '1e-3')))
    occ = gmsh.model.occ

    ents = []   # (dim, tag, info) info: dict(kind, name, prio, eps, tand, ...)
    f0 = 1e9
    EPS0 = 8.854187817e-12

    def rnd(v):
        # the scene's coordinates carry ~1e-7 mm noise where primitives meet: snap to 0.1 um
        return [round(float(x), 4) for x in v]

    def rect(p0, p1):
        """ an axis-aligned rectangle (one coordinate equal) """
        zero = [d for d in range(3) if abs(p1[d] - p0[d]) < 1e-12]
        assert len(zero) == 1, (p0, p1)
        n = zero[0]
        u, v = (n + 1) % 3, (n + 2) % 3
        pts = []
        for cu, cv in ((p0[u], p0[v]), (p1[u], p0[v]), (p1[u], p1[v]), (p0[u], p1[v])):
            c = [0, 0, 0]
            c[n], c[u], c[v] = p0[n], cu, cv
            pts.append(occ.addPoint(*c))
        ls = [occ.addLine(pts[i], pts[(i + 1) % 4]) for i in range(4)]
        return occ.addPlaneSurface([occ.addCurveLoop(ls)])

    def box(p0, p1):
        lo = [min(p0[d], p1[d]) for d in range(3)]
        hi = [max(p0[d], p1[d]) for d in range(3)]
        dz = [hi[d] - lo[d] for d in range(3)]
        nz = sum(1 for v in dz if v < 1e-9)
        if nz == 0:
            return 3, occ.addBox(*lo, *dz)
        if nz == 1:
            return 2, rect(lo, hi)
        return None, None

    def cyl(p0, p1, r):
        return occ.addCylinder(*p0, *(np.array(p1) - np.array(p0)), r)

    def linpoly(q):
        nd = q.GetNormDir()
        c = q.GetCoords()
        u, v = (nd + 1) % 3, (nd + 2) % 3
        pts = []
        for cu, cv in zip(c[0], c[1]):
            p = [0, 0, 0]
            p[nd], p[u], p[v] = round(q.GetElevation(), 4), round(cu, 4), round(cv, 4)
            pts.append(occ.addPoint(*p))
        ls = [occ.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
        surf = occ.addPlaneSurface([occ.addCurveLoop(ls)])
        d = [0, 0, 0]
        d[nd] = round(q.GetLength(), 4)
        out = occ.extrude([(2, surf)], *d)
        return [t for (dd, t) in out if dd == 3][0]

    for p in s.csx.GetAllProperties():
        kind = type(p).__name__
        name = p.GetName()
        if kind in ('CSPropDumpBox', 'CSPropProbeBox', 'CSPropExcitation') or name in a.drop:
            continue
        for q in p.GetAllPrimitives():
            t = type(q).__name__
            tr = q.GetTransform()
            assert tr is None or not tr.HasTransform(), f'transform on {name}'
            info = dict(name=name, prio=q.GetPriority())
            if kind == 'CSPropMetal':
                info['kind'] = 'metal'
            elif kind == 'CSPropMaterial':
                eps = p.GetMaterialProperty('epsilon')
                kap = p.GetMaterialProperty('kappa')
                info.update(kind='diel', eps=eps, tand=kap / (2 * math.pi * f0 * EPS0 * eps))
            elif kind == 'CSPropLumpedElement':
                info.update(kind='lumped', R=p.GetResistance(), L=p.GetInductance(), C=p.GetCapacity(), dir=p.GetDirection())
            elif kind == 'CSPropConductingSheet':
                info.update(kind='sheet', cond=(p.GetConductivity(), p.GetThickness()))
            else:
                print('skipped', kind, name, t)
                continue
            if t == 'CSPrimBox':
                st, sp = rnd(q.GetStart()), rnd(q.GetStop())
                if info['kind'] == 'lumped':
                    # a rectangle along its direction: across the box's middle in its thinnest other axis
                    d = info['dir']
                    others = [k for k in range(3) if k != d]
                    thin = min(others, key=lambda k: abs(sp[k] - st[k]))
                    mid = 0.5 * (st[thin] + sp[thin])
                    st[thin] = sp[thin] = mid
                    info['box'] = (st, sp)
                dim, tag = box(st, sp)
                if dim is None:
                    continue
            elif t == 'CSPrimCylinder':
                dim, tag = 3, cyl(rnd(q.GetStart()), rnd(q.GetStop()), round(q.GetRadius(), 4))
            elif t == 'CSPrimCylindricalShell':
                r, w = q.GetRadius(), q.GetShellWidth()
                o = cyl(rnd(q.GetStart()), rnd(q.GetStop()), round(r + w / 2, 4))
                i = cyl(rnd(q.GetStart()), rnd(q.GetStop()), round(r - w / 2, 4))
                out, _ = occ.cut([(3, o)], [(3, i)])
                dim, tag = 3, out[0][1]
            elif t == 'CSPrimLinPoly':
                dim, tag = 3, linpoly(q)
            elif t == 'CSPrimPolyhedron' and name == 'cu_conf':
                nv = q.GetNumVertices()
                if nv > 8:
                    continue   # the band: drawn below as the true helical strip
                V = [q.GetVertex(k) for k in range(nv)]
                pts = [occ.addPoint(*v) for v in V[:4]]
                ls = [occ.addLine(pts[k], pts[(k + 1) % 4]) for k in range(4)]
                dim, tag = 2, occ.addPlaneSurface([occ.addCurveLoop(ls)])
            else:
                print('skipped', kind, name, t)
                continue
            if info['kind'] == 'metal' and dim == 2:
                info['kind'] = 'sheet'
            ents.append((dim, tag, info))

    band_cond = next((i.get('cond') for (_, _, i) in ents if i['name'] == 'cu_conf'), None)
    # the band: a ruled surface between its two helical edges (flex_sheet.sheet_band's parametrization)
    R, L, n, w, zs = fw['r'], fw['length'], fw['turns'], fw['w'], fw['zs']
    y0 = fw.get('yc', 0.0)
    ph0 = math.atan2(-math.sqrt(R * R - (10.6 - y0) ** 2), 10.6 - y0) * -1.0
    wa = w * math.sqrt(1.0 + (L / (2 * math.pi * R * n)) ** 2)
    curves = []
    for dz in (-wa / 2, wa / 2):
        pts = []
        for i in range(61):
            d = 2 * math.pi * n * i / 60
            ph = d + math.pi / 2 + ph0
            pts.append(occ.addPoint(R * math.cos(ph), y0 + R * math.sin(ph), zs + L * d / (2 * math.pi * n) + dz))
        curves.append(occ.addSpline(pts))
    wires = [occ.addWire([c]) for c in curves]
    band = occ.addThruSections(wires, makeSolid=False, makeRuled=True)
    for (dd, tg) in band:
        ents.append((dd, tg, dict(kind='sheet', name='band', prio=15, cond=band_cond)))
    # air out to the sphere
    ctr = (0.0, 0.0, -15.0)
    sph = occ.addSphere(*ctr, a.rsphere)
    ents.append((3, sph, dict(kind='diel', name='air_out', prio=-100, eps=1.0, tand=0.0)))

    occ.synchronize()
    objs = [(d, t) for (d, t, _) in ents]
    out, omap = occ.fragment(objs, [])
    occ.synchronize()
    owner = {}   # (dim, tag) -> info of the highest-priority input
    for (d, t, info), pieces in zip(ents, omap):
        for pc in pieces:
            if pc not in owner or info['prio'] > owner[pc]['prio']:
                owner[pc] = info
    # volumes: drop metal, group the rest by material
    vols = [pc for pc in owner if pc[0] == 3]
    metal = [pc for pc in vols if owner[pc]['kind'] == 'metal']
    keep = [pc for pc in vols if owner[pc]['kind'] != 'metal']
    # the faces of the kept volumes
    faces_of = {}
    for v in keep:
        for (d, f) in gmsh.model.getBoundary([v], oriented=False, combined=False):
            faces_of.setdefault(f, []).append(v)
    metal_faces = set()
    for v in metal:
        for (d, f) in gmsh.model.getBoundary([v], oriented=False, combined=False):
            metal_faces.add(f)
    occ.remove(metal, recursive=False)
    occ.synchronize()
    # surfaces that bound no kept volume (inside the metal, or loose): gone
    loose = [(2, f) for (d, f) in gmsh.model.getEntities(2) if f not in faces_of]
    occ.remove(loose, recursive=True)
    occ.synchronize()
    alive = set(f for (d, f) in gmsh.model.getEntities(2))
    owner = {pc: info for pc, info in owner.items() if pc[0] != 2 or pc[1] in alive}
    metal_faces &= alive
    if a.sliver > 0:
        keep, owner, faces_of, metal_faces = clean(gmsh, occ, keep, owner, faces_of, a.sliver)
    # surfaces that remain: classify
    sheet, port, lumped, copper = [], [], {}, {}
    for pc, info in owner.items():
        if pc[0] != 2:
            continue
        if info['kind'] == 'sheet' and a.copper and info.get('cond'):
            copper.setdefault(info['cond'], []).append(pc[1])
        elif info['kind'] == 'sheet':
            sheet.append(pc[1])
        elif info['kind'] == 'port':
            port.append(pc[1])
        elif info['kind'] == 'lumped':
            lumped.setdefault(info['name'], (info, []))[1].append(pc[1])
    # faces bounding the kept volumes that belonged to metal
    cu_faces = set(f for fs in copper.values() for f in fs)
    pec = sorted((set(metal_faces) | set(sheet)) - cu_faces)
    outer = [f for (d, f) in gmsh.model.getBoundary([v for v in keep if owner[v]['name'] == 'air_out'], oriented=False)
             if f not in metal_faces]
    # the sphere's own surface: the faces of air_out with one volume only that lie on r = rsphere
    sphere_faces = []
    for f in set(faces_of):
        bb = gmsh.model.getBoundingBox(2, f)
        c = np.array([(bb[0] + bb[3]) / 2, (bb[1] + bb[4]) / 2, (bb[2] + bb[5]) / 2]) - np.array(ctr)
        ext = max(bb[3] - bb[0], bb[4] - bb[1], bb[5] - bb[2])
        if ext > a.rsphere:
            sphere_faces.append(f)
    pec = [f for f in pec if f not in sphere_faces and f not in port]
    # physical groups
    mats = {}
    for v in keep:
        info = owner[v]
        key = (round(info['eps'], 6), round(info['tand'], 8))
        mats.setdefault(key, []).append(v[1])
    attr = 1
    domains = []
    for (eps, tand), tags in mats.items():
        gmsh.model.addPhysicalGroup(3, tags, attr)
        domains.append(dict(Attributes=[attr], Permittivity=eps, LossTan=tand))
        attr += 1
    gmsh.model.addPhysicalGroup(2, pec, 100)
    conductivity = []
    for j, ((sig, th), tags) in enumerate(sorted(copper.items())):
        gmsh.model.addPhysicalGroup(2, tags, 110 + j)
        conductivity.append({'Attributes': [110 + j], 'Conductivity': sig, 'Thickness': th * 1e3})
        print(f'copper: {len(tags)} faces, sigma {sig:g} S/m, {th * 1e6:g} um, attribute {110 + j}')
    gmsh.model.addPhysicalGroup(2, sphere_faces, 101)
    ports = []
    k = 102
    for name, (info, tags) in sorted(lumped.items(), key=lambda kv: kv[0] != 'port_resist_1'):
        gmsh.model.addPhysicalGroup(2, tags, k)
        lp = dict(Index=len(ports) + 1, Attributes=[k], Direction='+' + 'XYZ'[info['dir']])
        if name == 'port_resist_1':
            lp['Excitation'] = True
        for key, val in (('R', info['R']), ('L', info['L']), ('C', info['C'])):
            if val == val and val > 0:
                lp[key] = val
        ports.append(lp)
        k += 1
    # mesh size: fine at the band and lead, medium at the metal, coarse far away
    fine_curves = []
    for f in sheet + port:
        fine_curves += [c for (d, c) in gmsh.model.getBoundary([(2, f)], oriented=False)]
    fd = gmsh.model.mesh.field
    d1 = fd.add('Distance')
    fd.setNumbers(d1, 'CurvesList', sorted(set(fine_curves)))
    fd.setNumber(d1, 'Sampling', 60)
    t1 = fd.add('Threshold')
    fd.setNumber(t1, 'InField', d1)
    fd.setNumber(t1, 'SizeMin', a.h)
    fd.setNumber(t1, 'SizeMax', a.hfar)
    fd.setNumber(t1, 'DistMin', 1.0)
    fd.setNumber(t1, 'DistMax', 1.0 + (a.hfar - a.h) / a.grow)
    d2 = fd.add('Distance')
    fd.setNumbers(d2, 'SurfacesList', [f for f in pec if f not in sheet])
    t2 = fd.add('Threshold')
    fd.setNumber(t2, 'InField', d2)
    fd.setNumber(t2, 'SizeMin', a.hmetal)
    fd.setNumber(t2, 'SizeMax', a.hfar)
    fd.setNumber(t2, 'DistMin', 2.0)
    fd.setNumber(t2, 'DistMax', 2.0 + (a.hfar - a.hmetal) / a.grow)
    # thin faces (slivers between primitives, e.g. a cylinder just past a plane): elements their width.
    # One distance field per size bucket (a field per face made the size lookups dominate the meshing).
    fields = [t1, t2]
    buckets = {}
    for (d, f) in gmsh.model.getEntities(2):
        area = gmsh.model.occ.getMass(2, f)
        per = sum(gmsh.model.occ.getMass(1, c) for (dd, c) in gmsh.model.getBoundary([(2, f)], oriented=False))
        th = 2 * area / per if per > 0 else 1e9
        if th < min(a.hmetal / 2, a.hthin):
            b = max(a.hmin, 2.0 ** math.floor(math.log2(th)))
            buckets.setdefault(b, set()).update(c for (dd, c) in gmsh.model.getBoundary([(2, f)], oriented=False))
    for b, cs in sorted(buckets.items()):
        ds = fd.add('Distance')
        fd.setNumbers(ds, 'CurvesList', sorted(cs))
        fd.setNumber(ds, 'Sampling', 20)
        ts = fd.add('Threshold')
        fd.setNumber(ts, 'InField', ds)
        fd.setNumber(ts, 'SizeMin', b)
        fd.setNumber(ts, 'SizeMax', a.hfar)
        fd.setNumber(ts, 'DistMin', 2 * b)
        fd.setNumber(ts, 'DistMax', 2 * b + (a.hfar - b) / a.growthin)
        fields.append(ts)
    print(f'thin faces: {sum(len(c) for c in buckets.values())} curves in buckets {sorted(buckets)}', flush=True)
    # thin gaps between faces (a real gap, e.g. the air round the cell): elements no larger than the gap there
    gaps = proximity(gmsh, a.hmetal * 0.7)
    gb = {}
    for f, g in gaps.items():
        b = max(a.hmin, 2.0 ** math.floor(math.log2(g * a.gapfac)))
        gb.setdefault(b, []).append(f)
    for b, fs in sorted(gb.items()):
        ds = fd.add('Distance')
        fd.setNumbers(ds, 'SurfacesList', sorted(fs))
        fd.setNumber(ds, 'Sampling', 30)
        ts = fd.add('Threshold')
        fd.setNumber(ts, 'InField', ds)
        fd.setNumber(ts, 'SizeMin', b)
        fd.setNumber(ts, 'SizeMax', a.hfar)
        fd.setNumber(ts, 'DistMin', b)
        fd.setNumber(ts, 'DistMax', b + (a.hfar - b) / a.growthin)
        fields.append(ts)
    if os.environ.get('PALACE_FLEX_GAPS'):
        for f, g in sorted(gaps.items(), key=lambda kv: kv[1])[:int(os.environ['PALACE_FLEX_GAPS'])]:
            bb = gmsh.model.getBoundingBox(2, f)
            print(f'  gap {g:.3f} face {f} ' + ' '.join(f'{v:.2f}' for v in bb))
    print(f'gaps: {len(gaps)} faces within {a.hmetal * 0.7:.2f} mm of another, by size ' +
          ', '.join(f'{b:g}: {len(fs)}' for b, fs in sorted(gb.items())), flush=True)
    mn = fd.add('Min')
    fd.setNumbers(mn, 'FieldsList', fields)
    fd.setAsBackgroundMesh(mn)
    gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
    gmsh.option.setNumber('Mesh.Algorithm3D', 10)   # HXT
    gmsh.option.setNumber('General.NumThreads', int(os.environ.get('PALACE_FLEX_THREADS', '8')))
    gmsh.option.setNumber('Mesh.MaxNumThreads2D', int(os.environ.get('PALACE_FLEX_THREADS', '8')))
    gmsh.option.setNumber('Mesh.MaxNumThreads3D', int(os.environ.get('PALACE_FLEX_THREADS', '8')))
    gmsh.option.setNumber('Mesh.MshFileVersion', 2.2)
    if os.environ.get('PALACE_FLEX_GAPS'):
        gmsh.finalize()
        return
    if os.environ.get('PALACE_FLEX_DEBUG'):
        gmsh.model.mesh.generate(2)
        seen = {}
        for (d, f) in gmsh.model.getEntities(2):
            for tri in gmsh.model.mesh.getElements(2, f)[2][0].reshape(-1, 3) if gmsh.model.mesh.getElements(2, f)[2] else []:
                key = tuple(sorted(tri))
                if key in seen and seen[key] != f:
                    o1 = [i['name'] + ':' + i['kind'] for pc, i in owner.items() if pc == (2, seen[key])]
                    o2 = [i['name'] + ':' + i['kind'] for pc, i in owner.items() if pc == (2, f)]
                    print('duplicate facet in surfaces', seen[key], o1, gmsh.model.getBoundingBox(2, seen[key]), 'and', f, o2, gmsh.model.getBoundingBox(2, f))
                    break
                seen[key] = f
        gmsh.finalize()
        return
    gmsh.model.mesh.generate(3)
    msh = os.path.join(a.out, 'flex.msh')
    gmsh.write(msh)
    ntet = sum(len(t[0]) for t in [gmsh.model.mesh.getElementsByType(4)])
    print(f'mesh: {ntet} tetrahedra, {len(pec)} PEC faces, {len(sphere_faces)} sphere faces, port {port}, lumped {list(lumped)}', flush=True)
    gmsh.finalize()
    cfg = {
        'Problem': {'Type': 'Driven', 'Verbose': 2, 'Output': os.path.join(a.out, 'postpro')},
        'Model': {'Mesh': msh, 'L0': 1e-3, 'Refinement': ({'MaxIts': a.amr, 'Tol': 1e-3, 'UpdateFraction': 0.3} if a.amr else {})},
        'Domains': {'Materials': domains},
        'Boundaries': {'PEC': {'Attributes': [100]}, 'Absorbing': {'Attributes': [101], 'Order': 2}, 'LumpedPort': ports,
                       **({'Conductivity': conductivity} if conductivity else {})},
        'Solver': {'Order': a.order, 'Device': 'CPU',
                   'Driven': {'Samples': [{'Type': 'Linear', 'MinFreq': a.fmin, 'MaxFreq': a.fmax, 'FreqStep': a.fstep}],
                              'AdaptiveTol': 1e-4, 'Save': []},
                   'Linear': {'Type': 'Default', 'KSPType': 'GMRES', 'Tol': 1e-8, 'MaxIts': 400}},
    }
    with open(os.path.join(a.out, 'flex.json'), 'w') as fh:
        json.dump(cfg, fh, indent=1)
    print('wrote', os.path.join(a.out, 'flex.json'))


if __name__ == '__main__':
    main()
