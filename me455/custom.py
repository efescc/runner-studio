"""User-defined runner system ("Custom system").

A system is plain data, stored in Project.custom (units mm):
  nodes : [{"name", "x", "y"}]                         points in the parting plane
  segs  : [{"a", "b", "kind", "D", "group", "L"}]      kind runner | gate; L empty -> straight distance a-b
  cavs  : [{"name", "node", "ang", "W", "L", "H", "V"}] strip cavity fed at `node`, flowing along angle `ang` [deg];
                                                        V empty -> W*L*H (an imported part keeps its true volume)
  sprue : name of the node under the sprue
Segments are entered without a direction; build() orients them as a tree from the sprue node.
"""
from __future__ import annotations

import math
from collections import defaultdict, deque

from .model import Design, Material, strip_load
from .solver import runnernet as R

KINDS = ("runner", "gate")


def empty():
    return dict(nodes=[], segs=[], cavs=[], sprue="")


def _num(v, default=None):
    if v is None or v == "":
        return default
    return float(v)


def check(sysd) -> list:
    """Problems that stop build(). Empty list = OK."""
    err = []
    names = [n["name"] for n in sysd["nodes"]]
    if len(set(names)) != len(names):
        err.append("Two nodes have the same name.")
    nodes = set(names)
    if sysd.get("sprue") not in nodes:
        err.append("No sprue node is selected, or it is not in the node list.")
    if not sysd["cavs"]:
        err.append("At least one cavity is needed.")
    adj = defaultdict(list)
    for i, s in enumerate(sysd["segs"]):
        if s["a"] not in nodes or s["b"] not in nodes:
            err.append(f"Segment {i + 1}: an end node is not in the list ({s['a']} – {s['b']}).")
            continue
        if s["a"] == s["b"]:
            err.append(f"Segment {i + 1}: both ends are the same node.")
        if s.get("kind") not in KINDS:
            err.append(f"Segment {i + 1}: kind must be 'runner' or 'gate'.")
        if not _num(s.get("D"), 0) or _num(s.get("D")) <= 0:
            err.append(f"Segment {i + 1}: the diameter must be positive.")
        adj[s["a"]].append(s["b"])
        adj[s["b"]].append(s["a"])
    if err:
        return err
    # tree: connected, no cycle
    seen, q, parent = {sysd["sprue"]}, deque([sysd["sprue"]]), {sysd["sprue"]: None}
    cyc = False
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v == parent[u]:
                continue
            if v in seen:
                cyc = True
                continue
            seen.add(v)
            parent[v] = u
            q.append(v)
    if cyc or len(sysd["segs"]) != len(seen) - 1:
        err.append("The runner system must be a tree: there is a loop, or a segment that is not connected to the sprue.")
    for c in sysd["cavs"]:
        if c["node"] not in seen:
            err.append(f"Cavity {c['name']}: its feed node ({c['node']}) is not connected to the sprue.")
        elif len(adj[c["node"]]) != 1:
            err.append(f"Cavity {c['name']}: its feed node must be an end node (one segment only).")
    cav_nodes = {c["node"] for c in sysd["cavs"]}
    for n in seen:
        if n != sysd["sprue"] and len(adj[n]) == 1 and n not in cav_nodes:
            err.append(f"Node {n} is a dead end: there is no cavity on it.")
    return err


def build(sysd, mat: Material, *, sprue=(6e-3, 25e-3), free_sprue=False, label="Custom system") -> Design:
    err = check(sysd)
    if err:
        raise ValueError("\n".join(err))
    mm = 1e-3
    xy = {n["name"]: (float(n["x"]), float(n["y"])) for n in sysd["nodes"]}
    adj = defaultdict(list)
    for i, s in enumerate(sysd["segs"]):
        adj[s["a"]].append((s["b"], i))
        adj[s["b"]].append((s["a"], i))
    S = [R.Seg("sprue", "root", sysd["sprue"], "sprue", sprue[1], sprue[0], free=free_sprue)]
    groups = {"sprue": ["sprue"]} if free_sprue else {}
    kind, dxy = {}, {}
    q, seen = deque([sysd["sprue"]]), {sysd["sprue"]}
    used = set()
    while q:                                                   # BFS: parents before children
        u = q.popleft()
        for v, i in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            q.append(v)
            s = sysd["segs"][i]
            nm = f"s{i + 1}"
            L = _num(s.get("L")) or math.dist(xy[u], xy[v])
            S.append(R.Seg(nm, u, v, s["kind"], max(L, 1e-3) * mm, float(s["D"]) * mm))
            g = (s.get("group") or "").strip() or nm
            if g in kind and kind[g] != s["kind"]:
                raise ValueError(f"Group '{g}' contains both runners and gates.")
            kind[g] = s["kind"]
            groups.setdefault(g, []).append(nm)
            dxy[nm] = (*xy[u], *xy[v])
            used.add(i)
    if free_sprue:
        kind["sprue"] = "runner"
    cavs, A, dims, cav_xy = [], [], {}, {}
    Hmax = 0.0
    phis, shapes = [], {}
    for c in sysd["cavs"]:
        W, L, H = float(c["W"]), float(c["L"]), float(c["H"])
        if (c.get("shape") or "plate") != "plate":              # other shapes: see cavity.py
            from . import cavity
            sh = cavity.make(c)
            cavs.append(R.Cavity(c["node"], sh.load(mat), c["name"]))
            A.append(sh.A)
            phis.append(sh.phi(mat.n))
            shapes[c["name"]] = sh
            W, L, H = sh.bw, sh.bl, sh.H_max / mm
        else:
            V = _num(c.get("V")) or W * L * H
            W_eff = V / (L * H)                                 # same volume, strip of length L
            cavs.append(R.Cavity(c["node"], strip_load(mat, W_eff * mm, H * mm, L * mm), c["name"]))
            A.append(V / H * mm * mm)
            phis.append(0.5)
        dims[c["name"]] = (W, L)
        x, y = xy[c["node"]]
        ang = float(c.get("ang", 90.0))
        cav_xy[c["name"]] = (x, y, 1 if math.sin(math.radians(ang)) >= 0 else -1, ang)
        Hmax = max(Hmax, H)
    seg_of_child = {s.child: s for s in S}
    d = Design(R.RunnerNet(S, cavs), groups, kind, A_cav=A[0], h_part=Hmax * mm,
               W=float(sysd["cavs"][0]["W"]) * mm, L_flow=float(sysd["cavs"][0]["L"]) * mm, label=label,
               xy=dxy, cav_xy=cav_xy, A_cavs=A, cav_dims=dims)
    d.gate_of = {c["name"]: seg_of_child[c["node"]].name for c in sysd["cavs"]}
    d.cav_phi, d.shapes = phis, shapes
    return d


def from_design(d: Design, cav_W, cav_L, cav_H) -> dict:
    """Turn a built-in layout into an editable custom system (same geometry, same diameters)."""
    nodes, pos = [], {}

    def node(p):
        key = (round(p[0], 3), round(p[1], 3))
        if key not in pos:
            pos[key] = f"N{len(pos) + 1}"
            nodes.append(dict(name=pos[key], x=round(p[0], 4), y=round(p[1], 4)))
        return pos[key]

    sprue = node((0.0, 0.0))
    group_of = {nm: g for g, nms in d.groups.items() for nm in nms}
    segs = []
    by_name = {s.name: s for s in d.net.segs}
    end_node = {}
    for nm, (x0, y0, x1, y1) in d.xy.items():
        s = by_name[nm]
        a, b = node((x0, y0)), node((x1, y1))
        L = s.L * 1e3
        segs.append(dict(a=a, b=b, kind=s.kind, D=round(s.D * 1e3, 4), group=group_of.get(nm, ""),
                         L="" if abs(L - math.dist((x0, y0), (x1, y1))) < 1e-6 else round(L, 4)))
        end_node[s.child] = b
    cavs = []
    for c in d.net.cavities:
        v = d.cav_xy[c.name]
        ang = v[3] if len(v) > 3 else 90 * v[2]
        cavs.append(dict(name=c.name, node=end_node[c.node], ang=ang, W=cav_W, L=cav_L, H=cav_H, V=""))
    return dict(nodes=nodes, segs=segs, cavs=cavs, sprue=sprue)


def auto_runners(sysd, *, D_runner=5.0, D_gate=1.6, L_gate=1.5, per_cavity_groups=True) -> dict:
    """Straight runner from the sprue to each cavity, then a short gate along the cavity direction.
    Keeps the nodes and cavities, replaces all segments."""
    sp = sysd["sprue"]
    pos = {n["name"]: (n["x"], n["y"]) for n in sysd["nodes"]}
    nodes = [dict(n) for n in sysd["nodes"]]
    segs = []
    for i, c in enumerate(sysd["cavs"], 1):
        gx, gy = pos[c["node"]]
        a = math.radians(float(c["ang"]))
        p = (round(gx - L_gate * math.cos(a), 4), round(gy - L_gate * math.sin(a), 4))
        nm = f"R{i}"
        nodes.append(dict(name=nm, x=p[0], y=p[1]))
        segs.append(dict(a=sp, b=nm, kind="runner", D=D_runner, group=f"arm{i}" if per_cavity_groups else "arm",
                         L=""))
        segs.append(dict(a=nm, b=c["node"], kind="gate", D=D_gate, group=f"gate{i}" if per_cavity_groups else "gate",
                         L=""))
    return dict(nodes=nodes, segs=segs, cavs=[dict(c) for c in sysd["cavs"]], sprue=sp)
