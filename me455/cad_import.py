"""Geometry import.

Parts (cavities)  : STEP / IGES / BREP (needs gmsh: py -m pip install gmsh) or STL (no extra package).
                    Every solid becomes one cavity: true volume, thickness = smallest extent, flow length
                    from the gate edge, position in the parting plane.
Runner layout     : DXF center lines (needs ezdxf: py -m pip install ezdxf). Layer names give the meaning:
                    GATE...           gate segments          (number in the name = diameter, e.g. GATE_1.6)
                    SPRUE...          a CIRCLE or POINT at the sprue
                    CAVITY (or KAVITE) closed polylines = cavity outlines (number = thickness, e.g. CAVITY_2)
                    any other layer   runner segments        (e.g. RUNNER_6 -> Ø6)
All lengths in mm.
"""
from __future__ import annotations

import math
import os
import re
import struct

import numpy as np


# ============================================================================= parts
def read_parts(path) -> list:
    """[{name, V [mm3], lo (3,), hi (3,), c (3,)}], one per solid."""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".stl",):
        return _stl_parts(path)
    if ext in (".step", ".stp", ".iges", ".igs", ".brep"):
        return _occ_parts(path)
    raise ValueError(f"Unsupported file type: {ext} (STEP, IGES, BREP or STL)")


def _occ_parts(path):
    try:
        import gmsh
    except ImportError as ex:
        raise RuntimeError("Reading STEP needs gmsh. In a terminal: py -m pip install gmsh") from ex
    init = not gmsh.isInitialized()
    if init:
        gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("import")
    try:
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.occ.importShapes(path)
        gmsh.model.occ.synchronize()
        out = []
        for i, (dim, tag) in enumerate(gmsh.model.getEntities(3), 1):
            V = gmsh.model.occ.getMass(dim, tag)
            c = gmsh.model.occ.getCenterOfMass(dim, tag)
            b = gmsh.model.getBoundingBox(dim, tag)
            out.append(dict(name=f"P{i}", V=abs(V), lo=np.array(b[:3]), hi=np.array(b[3:]), c=np.array(c)))
        if not out:
            raise ValueError("No solid found in the file.")
        return out
    finally:
        gmsh.model.remove()
        if init:
            gmsh.finalize()


def _stl_tris(path):
    with open(path, "rb") as fh:
        data = fh.read()
    if len(data) >= 84:
        n = struct.unpack("<I", data[80:84])[0]
        if 84 + 50 * n == len(data):
            rec = np.frombuffer(data[84:], dtype=np.dtype([("n", "<3f4"), ("v", "<9f4"), ("a", "<u2")]), count=n)
            return rec["v"].reshape(-1, 3, 3).astype(float)
    txt = data.decode("latin-1")
    v = np.array([list(map(float, m)) for m in re.findall(r"vertex\s+(\S+)\s+(\S+)\s+(\S+)", txt)])
    if len(v) == 0 or len(v) % 3:
        raise ValueError("The STL file could not be read.")
    return v.reshape(-1, 3, 3)


def _stl_parts(path):
    T = _stl_tris(path)
    P = T.reshape(-1, 3)
    key = np.round(P, 5)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.reshape(-1, 3)
    # connected components of triangles sharing a vertex (union-find)
    par = np.arange(inv.max() + 1)

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for a, b, c in inv:
        ra, rb, rc = find(a), find(b), find(c)
        par[rb] = ra
        par[find(rc)] = ra
    comp = np.array([find(a) for a in inv[:, 0]])
    out = []
    for i, cid in enumerate(np.unique(comp), 1):
        t = T[comp == cid]
        v6 = np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2]))
        V = abs(v6.sum()) / 6.0
        cen = ((t.sum(axis=1) / 4.0) * v6[:, None]).sum(axis=0) / v6.sum() if abs(v6.sum()) > 0 else t.mean((0, 1))
        pts = t.reshape(-1, 3)
        out.append(dict(name=f"P{i}", V=V, lo=pts.min(0), hi=pts.max(0), c=cen))
    return out


def parts_to_system(parts, *, gate="near", sprue_xy=None, L_gate=1.5, D_runner=5.0, D_gate=None,
                    runners=True) -> tuple:
    """Lay the parts in the parting plane and return (system dict, info text).
    Parting plane = the plane of the two largest extents of the whole assembly. Thickness of a part = its extent
    normal to that plane. gate='near': gate on the part edge closest to the sprue (assembly center by default)."""
    from .custom import auto_runners
    lo = np.min([p["lo"] for p in parts], axis=0)
    hi = np.max([p["hi"] for p in parts], axis=0)
    ext = hi - lo
    nrm = int(np.argmin(ext))
    u, v = [i for i in np.argsort(-ext) if i != nrm][:2]
    ctr = 0.5 * (lo + hi)
    sx, sy = sprue_xy if sprue_xy is not None else (0.0, 0.0)
    nodes, cavs = [dict(name="S", x=sx, y=sy)], []
    axn = "xyz"
    info = [f"Parting plane: {axn[u]}–{axn[v]} (thickness along {axn[nrm]}). Coordinates are relative to the assembly center."]
    for p in parts:
        H = p["hi"][nrm] - p["lo"][nrm]
        u0, u1 = p["lo"][u] - ctr[u], p["hi"][u] - ctr[u]
        v0, v1 = p["lo"][v] - ctr[v], p["hi"][v] - ctr[v]
        uc, vc = 0.5 * (u0 + u1), 0.5 * (v0 + v1)
        edges = [((u0, vc), 0.0, u1 - u0, v1 - v0), ((u1, vc), 180.0, u1 - u0, v1 - v0),
                 ((uc, v0), 90.0, v1 - v0, u1 - u0), ((uc, v1), 270.0, v1 - v0, u1 - u0)]
        if gate == "near":
            g = min(edges, key=lambda e: math.dist(e[0], (sx, sy)))
        else:
            g = max(edges, key=lambda e: e[2])                  # along the longest side
        (gx, gy), ang, L, W = g
        nm = p["name"]
        nodes.append(dict(name=f"G{nm}", x=round(gx, 4), y=round(gy, 4)))
        cavs.append(dict(name=nm, node=f"G{nm}", ang=ang, W=round(W, 4), L=round(L, 4), H=round(H, 4),
                         V=round(p["V"], 4)))
        info.append(f"{nm}: V = {p['V'] / 1000:.4f} cm³, thickness {H:.2f} mm, flow length {L:.2f} mm, "
                    f"width {W:.2f} mm (equivalent {p['V'] / (H * L):.2f} mm), gate at ({gx:.1f}, {gy:.1f})")
    sysd = dict(nodes=nodes, segs=[], cavs=cavs, sprue="S")
    if runners:
        Hm = max(c["H"] for c in cavs)
        dg = D_gate or round(0.6 * Hm / 0.1) * 0.1
        dr = max(D_runner, math.ceil((Hm + 1.5) / 0.5) * 0.5)
        sysd = auto_runners(sysd, D_runner=dr, D_gate=dg, L_gate=L_gate)
    return sysd, "\n".join(info)


# ============================================================================= DXF runner layout
def _cr(a, b):
    return float(a[0] * b[1] - a[1] * b[0])


def _layer_num(layer, default):
    m = re.search(r"(\d+(?:[.,]\d+)?)", layer)
    return float(m.group(1).replace(",", ".")) if m else default


def read_dxf(path, *, D_runner=5.0, D_gate=1.6, H=2.0, tol=0.01) -> tuple:
    try:
        import ezdxf
    except ImportError as ex:
        raise RuntimeError("Reading DXF needs ezdxf. In a terminal: py -m pip install ezdxf") from ex
    doc = ezdxf.readfile(path)
    msp = doc.modelspace()
    lines, outlines, sprue = [], [], None
    for e in msp:
        lay = e.dxf.layer.upper()
        t = e.dxftype()
        if lay.startswith(("KAVITE", "CAVITY")) and t in ("LWPOLYLINE", "POLYLINE"):
            pts = [tuple(p[:2]) for p in (e.get_points("xy") if t == "LWPOLYLINE" else
                                          [(v.dxf.location.x, v.dxf.location.y) for v in e.vertices])]
            outlines.append((pts, _layer_num(lay, H)))
        elif lay.startswith("SPRUE") and t in ("CIRCLE", "POINT"):
            p = e.dxf.center if t == "CIRCLE" else e.dxf.location
            sprue = (p.x, p.y)
        elif t == "LINE":
            kind = "gate" if "GATE" in lay else "runner"
            D = _layer_num(lay, D_gate if kind == "gate" else D_runner)
            lines.append([(e.dxf.start.x, e.dxf.start.y), (e.dxf.end.x, e.dxf.end.y), kind, D])
        elif t in ("LWPOLYLINE", "POLYLINE"):
            kind = "gate" if "GATE" in lay else "runner"
            D = _layer_num(lay, D_gate if kind == "gate" else D_runner)
            pts = [tuple(p[:2]) for p in e.get_points("xy")] if t == "LWPOLYLINE" else \
                [(v.dxf.location.x, v.dxf.location.y) for v in e.vertices]
            for a, b in zip(pts[:-1], pts[1:]):
                lines.append([a, b, kind, D])
    if not lines:
        raise ValueError("No runner line (LINE / POLYLINE) found in the DXF.")
    # split lines at T-junctions (an end point lying inside another line)
    ends = [p for l in lines for p in l[:2]] + ([sprue] if sprue is not None else [])
    changed = True
    while changed:
        changed = False
        for i, (a, b, k, D) in enumerate(lines):
            ab = np.subtract(b, a)
            Lab = float(np.hypot(*ab))
            for p in ends:
                t = float(np.dot(np.subtract(p, a), ab)) / (Lab * Lab)
                if 1e-6 < t < 1 - 1e-6 and abs(_cr(ab, np.subtract(p, a))) / Lab < tol:
                    lines[i] = [a, p, k, D]
                    lines.append([p, b, k, D])
                    changed = True
                    break
            if changed:
                break
    nodes, key = [], {}

    def node(p):
        k = (round(p[0] / tol), round(p[1] / tol))
        if k not in key:
            key[k] = f"N{len(key) + 1}"
            nodes.append(dict(name=key[k], x=round(p[0], 4), y=round(p[1], 4)))
        return key[k]

    segs = [dict(a=node(a), b=node(b), kind=k, D=D, group="", L="") for a, b, k, D in lines]
    deg = {}
    for s in segs:
        for n in (s["a"], s["b"]):
            deg[n] = deg.get(n, 0) + 1
    pos = {n["name"]: (n["x"], n["y"]) for n in nodes}
    if sprue is None:                                            # no sprue mark: the free end nearest the center
        leaves = [n for n, k in deg.items() if k == 1]
        c = np.mean([pos[n] for n in leaves], axis=0)
        sp = min(leaves, key=lambda n: math.dist(pos[n], c))
        info = [f"No mark on the SPRUE layer; the sprue was put on node {sp}."]
    else:
        sp = node(sprue)
        info = []
        if sp not in deg:
            raise ValueError("The sprue mark is not at the end of a runner line.")
    cavs = []
    for j, (pts, h) in enumerate(outlines, 1):
        poly = np.array(pts)
        hit = None
        for n, k in deg.items():
            if k == 1 and n != sp and _on_boundary(pos[n], poly, 0.05):
                hit = n
                break
        if hit is None:
            info.append(f"Cavity {j}: no runner end touches its outline, skipped.")
            continue
        A = 0.5 * abs(np.dot(poly[:, 0], np.roll(poly[:, 1], -1)) - np.dot(poly[:, 1], np.roll(poly[:, 0], -1)))
        ang, L = _inward(pos[hit], poly)
        cavs.append(dict(name=f"C{j}", node=hit, ang=round(ang, 3), W=round(A / L, 4), L=round(L, 4), H=h,
                         V=round(A * h, 4)))
        info.append(f"C{j}: area {A:.1f} mm², flow length {L:.1f} mm, thickness {h} mm, gate node {hit}")
    return dict(nodes=nodes, segs=segs, cavs=cavs, sprue=sp), "\n".join(info)


def _on_boundary(p, poly, tol):
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        ab = b - a
        L2 = float(ab @ ab)
        if L2 == 0:
            continue
        t = min(max(float((np.asarray(p) - a) @ ab) / L2, 0.0), 1.0)
        if np.hypot(*(a + t * ab - p)) < tol:
            return True
    return False


def _inward(p, poly):
    """Direction into the outline from boundary point p and the outline extent along it."""
    c = poly.mean(axis=0)
    best = None
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
        ab = b - a
        L2 = float(ab @ ab)
        if L2 == 0:
            continue
        t = float((np.asarray(p) - a) @ ab) / L2
        if -1e-6 <= t <= 1 + 1e-6 and abs(_cr(ab, np.asarray(p) - a)) / math.sqrt(L2) < 0.05:
            nrm = np.array([-ab[1], ab[0]]) / math.sqrt(L2)
            if nrm @ (c - p) < 0:
                nrm = -nrm
            best = nrm
            break
    if best is None:
        best = (c - p) / np.linalg.norm(c - p)
    proj = (poly - p) @ best
    return math.degrees(math.atan2(best[1], best[0])), float(proj.max())
