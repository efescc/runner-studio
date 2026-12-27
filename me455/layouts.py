"""Runner layouts. Every builder returns a Design whose diameters are grouped symmetrically
(group name -> segments) and which carries 2D drawing coordinates [mm] for the GUI."""
from __future__ import annotations

import math

from .model import Design, Material, strip_load
from .solver import runnernet as R

def fishbone(n_cav: int, mat: Material, *, D_main=6e-3, D_branch=4e-3, D_gate=1.6e-3, first=30e-3, pitch=60e-3,
             L_branch=15e-3, L_gate=1.5e-3, sprue=(6e-3, 25e-3), cav=(20e-3, 40e-3, 2e-3),
             free_sprue=False, shape=None) -> Design:
    """Center-fed fishbone (lecture Fig 6.12b): sprue in the middle, n_cav/4 stations per side, two cavities
    (top/bottom) per station. Groups are symmetric: trunk_k, branch_k, gate_k for station k (k=1 inner)."""
    if n_cav % 4:
        raise ValueError("n_cav must be a multiple of 4")
    W, Lc, H = cav
    load = shape.load(mat) if shape else strip_load(mat, W, H, Lc)
    S = [R.Seg("sprue", "root", "c", "sprue", sprue[1], sprue[0], free=free_sprue)]
    cavs, groups = [], ({"sprue": ["sprue"]} if free_sprue else {})
    k_st = n_cav // 4
    xy, cav_xy = {}, {}
    lb, lg = L_branch * 1e3, L_gate * 1e3
    for side, sg in (("L", -1), ("R", 1)):
        prev, x0 = "c", 0.0
        for k in range(1, k_st + 1):
            L = first if k == 1 else pitch
            nm = f"trunk{k}{side}"
            S.append(R.Seg(nm, prev, f"s{k}{side}", "runner", L, D_main))
            groups.setdefault(f"trunk{k}", []).append(nm)
            x1 = x0 + sg * L * 1e3
            xy[nm] = (x0, 0.0, x1, 0.0)
            prev, x0 = f"s{k}{side}", x1
            for ud, sy in (("U", 1), ("D", -1)):
                b = f"{k}{side}{ud}"
                S.append(R.Seg("branch" + b, prev, "b" + b, "runner", L_branch, D_branch))
                S.append(R.Seg("gate" + b, "b" + b, "g" + b, "gate", L_gate, D_gate))
                groups.setdefault(f"branch{k}", []).append("branch" + b)
                groups.setdefault(f"gate{k}", []).append("gate" + b)
                cavs.append(R.Cavity("g" + b, load, b))
                xy["branch" + b] = (x1, 0.0, x1, sy * lb)
                xy["gate" + b] = (x1, sy * lb, x1, sy * (lb + lg))
                cav_xy[b] = (x1, sy * (lb + lg), sy)
    kind = {g: ("gate" if g.startswith("gate") else "runner") for g in groups}
    return Design(R.RunnerNet(S, cavs), groups, kind, A_cav=W * Lc, h_part=H, W=W, L_flow=Lc,
                  label=f"fishbone {n_cav}-cavity", xy=xy, cav_xy=cav_xy)


def h_layout(n_cav: int, mat: Material, *, D_runner=(6e-3, 5e-3, 4e-3, 4e-3, 4e-3), D_branch=4e-3, D_gate=1.6e-3,
             first=30e-3, pitch=60e-3, L_branch=15e-3, L_gate=1.5e-3, sprue=(6e-3, 25e-3),
             cav=(20e-3, 40e-3, 2e-3), free_sprue=False, shape=None) -> Design:
    """Naturally balanced H layout (lecture Fig 6.12a) with the SAME cavity positions as the fishbone
    (stations at x = +-(first + k*pitch), a top and a bottom cavity per station), drawn so that no two
    runners overlap in the parting plane:
      level1     horizontal, sprue -> center of each side's stations (y = 0)
      level2     vertical split up/down by a        (only if a side has >= 2 stations)
      level3     horizontal split to the centers of the halves, at y = +-a
      level4     vertical stub of length a, level5 horizontal split ... (16 cavities)
      branch     vertical to the cavity row (y = +-L_branch), then the gate.
    a = L_branch / (log2(stations per side) + 1), so every sprue-to-gate path has the same length and the
    same diameters. n_cav = 4, 8, 16, 32. Groups: level1.., branch, gate (one diameter per level)."""
    k_st = n_cav // 4
    if n_cav % 4 or k_st & (k_st - 1):
        raise ValueError("H layout: n_cav must be 4, 8, 16, 32")
    W, Lc, H = cav
    load = shape.load(mat) if shape else strip_load(mat, W, H, Lc)
    S = [R.Seg("sprue", "root", "c", "sprue", sprue[1], sprue[0], free=free_sprue)]
    groups = {"sprue": ["sprue"]} if free_sprue else {}
    xy, cav_xy, cavs = {}, {}, []
    lb, lg = L_branch * 1e3, L_gate * 1e3
    a = lb / (int(math.log2(k_st)) + 1)                      # vertical step [mm]
    cnt = [0]

    def Dl(lev):
        return D_runner[min(lev - 1, len(D_runner) - 1)]

    def add(lev, node, p0, p1):
        cnt[0] += 1
        nm, child = f"level{lev}_{cnt[0]}", f"n{cnt[0]}"
        S.append(R.Seg(nm, node, child, "runner", math.dist(p0, p1) * 1e-3, Dl(lev)))
        groups.setdefault(f"level{lev}", []).append(nm)
        xy[nm] = (*p0, *p1)
        return child

    def station(node, x, y, sy):                             # branch to the cavity row + gate
        b = f"{x:+.0f}{'U' if sy > 0 else 'D'}"
        S.append(R.Seg("branch" + b, node, "b" + b, "runner", (lb - abs(y)) * 1e-3, D_branch))
        S.append(R.Seg("gate" + b, "b" + b, "g" + b, "gate", L_gate, D_gate))
        groups.setdefault("branch", []).append("branch" + b)
        groups.setdefault("gate", []).append("gate" + b)
        cavs.append(R.Cavity("g" + b, load, b))
        xy["branch" + b] = (x, y, x, sy * lb)
        xy["gate" + b] = (x, sy * lb, x, sy * (lb + lg))
        cav_xy[b] = (x, sy * (lb + lg), sy)

    def hsplit(node, x, y, sy, xs, lev):                     # horizontal binary split at height y
        if len(xs) == 1:
            station(node, x, y, sy)
            return
        h = len(xs) // 2
        for part in (xs[:h], xs[h:]):
            xc = sum(part) / len(part)
            child = add(lev, node, (x, y), (xc, y))
            if len(part) == 1:
                station(child, xc, y, sy)
            else:                                            # vertical stub before the next split
                y2 = y + sy * a
                hsplit(add(lev + 1, child, (xc, y), (xc, y2)), xc, y2, sy, part, lev + 2)

    for sg in (-1, 1):
        xs = sorted(sg * (first + k * pitch) * 1e3 for k in range(k_st))
        xc = sum(xs) / len(xs)
        n1 = add(1, "c", (0.0, 0.0), (xc, 0.0))
        if k_st == 1:
            for sy in (1, -1):
                station(n1, xc, 0.0, sy)
        else:
            for sy in (1, -1):
                hsplit(add(2, n1, (xc, 0.0), (xc, sy * a)), xc, sy * a, sy, xs, 3)
    kind = {g: ("gate" if g.startswith("gate") else "runner") for g in groups}
    return Design(R.RunnerNet(S, cavs), groups, kind, A_cav=W * Lc, h_part=H, W=W, L_flow=Lc,
                  label=f"H {n_cav}-cavity", xy=xy, cav_xy=cav_xy)


class _Builder:
    """Small helper for the extra layouts: segments placed by coordinates [mm], runner length from geometry."""

    def __init__(self, mat, cav, sprue, free_sprue, L_gate, shape=None):
        self.W, self.Lc, self.H = cav
        self.load = shape.load(mat) if shape else strip_load(mat, cav[0], cav[2], cav[1])
        self.S = [R.Seg("sprue", "root", "c", "sprue", sprue[1], sprue[0], free=free_sprue)]
        self.groups = {"sprue": ["sprue"]} if free_sprue else {}
        self.xy, self.cav_xy, self.cavs = {}, {}, []
        self.L_gate, self.n = L_gate, 0

    def runner(self, group, node, p0, p1, D):
        self.n += 1
        nm, child = f"{group}_{self.n}", f"n{self.n}"
        self.S.append(R.Seg(nm, node, child, "runner", math.dist(p0, p1) * 1e-3, D))
        self.groups.setdefault(group, []).append(nm)
        self.xy[nm] = (*p0, *p1)
        return child

    def cavity(self, gate_group, node, p0, ang_deg, D_gate, name):
        """Gate from p0 along direction ang_deg, then the strip cavity in the same direction."""
        lg = self.L_gate * 1e3
        p1 = (p0[0] + lg * math.cos(math.radians(ang_deg)), p0[1] + lg * math.sin(math.radians(ang_deg)))
        nm = "gate" + name
        self.S.append(R.Seg(nm, node, "g" + name, "gate", self.L_gate, D_gate))
        self.groups.setdefault(gate_group, []).append(nm)
        self.cavs.append(R.Cavity("g" + name, self.load, name))
        self.xy[nm] = (*p0, *p1)
        self.cav_xy[name] = (*p1, 1 if math.sin(math.radians(ang_deg)) >= 0 else -1, ang_deg)

    def design(self, label):
        kind = {g: ("gate" if g.startswith("gate") else "runner") for g in self.groups}
        return Design(R.RunnerNet(self.S, self.cavs), self.groups, kind, A_cav=self.W * self.Lc, h_part=self.H,
                      W=self.W, L_flow=self.Lc, label=label, xy=self.xy, cav_xy=self.cav_xy)


def end_fed(n_cav: int, mat: Material, *, D_main=6e-3, D_branch=4e-3, D_gate=1.6e-3, first=30e-3, pitch=60e-3,
            L_branch=15e-3, L_gate=1.5e-3, sprue=(6e-3, 25e-3), cav=(20e-3, 40e-3, 2e-3), free_sprue=False,
            shape=None) -> Design:
    """End-fed (series) fishbone: the sprue sits at one end, all n_cav/2 stations on one side.
    Worst case for balance: the last cavity is n_cav/2 stations away. Groups trunk_k, branch_k, gate_k."""
    if n_cav % 2:
        raise ValueError("n_cav must be even")
    b = _Builder(mat, cav, sprue, free_sprue, L_gate, shape)
    lb = L_branch * 1e3
    node, x0 = "c", 0.0
    for k in range(1, n_cav // 2 + 1):
        x1 = (first + (k - 1) * pitch) * 1e3
        node = b.runner(f"trunk{k}", node, (x0, 0.0), (x1, 0.0), D_main)
        x0 = x1
        for ud, sy in (("U", 1), ("D", -1)):
            nb = b.runner(f"branch{k}", node, (x1, 0.0), (x1, sy * lb), D_branch)
            b.cavity(f"gate{k}", nb, (x1, sy * lb), 90 * sy, D_gate, f"{k}{ud}")
    return b.design(f"end-fed {n_cav}-cavity")


def radial(n_cav: int, mat: Material, *, D_runner=5e-3, D_gate=1.6e-3, R_min=30e-3, gap=5e-3, L_gate=1.5e-3,
           sprue=(6e-3, 25e-3), cav=(20e-3, 40e-3, 2e-3), free_sprue=False, shape=None) -> Design:
    """Radial (star) layout: n_cav equal runners from the sprue, cavities pointing outwards. Naturally balanced,
    shortest path; the runner length grows with n_cav because the cavities must fit around the circle:
    R >= (W + gap) / (2 sin(pi/n)). Groups: runner, gate."""
    W = cav[0]
    Rr = max(R_min, (W + gap) / (2 * math.sin(math.pi / n_cav)))
    Rr = math.ceil(Rr * 1e3) * 1e-3
    b = _Builder(mat, cav, sprue, free_sprue, L_gate, shape)
    for i in range(n_cav):
        ang = 90.0 + 360.0 * i / n_cav
        p1 = (Rr * 1e3 * math.cos(math.radians(ang)), Rr * 1e3 * math.sin(math.radians(ang)))
        nb = b.runner("runner", "c", (0.0, 0.0), p1, D_runner)
        b.cavity("gate", nb, p1, ang, D_gate, f"r{i}")
    return b.design(f"radial {n_cav}-cavity")


def hybrid(n_cav: int, mat: Material, *, D_runner=(6e-3, 5e-3), D_trunk=5e-3, D_branch=4e-3, D_gate=1.6e-3,
           first=30e-3, pitch=60e-3, L_branch=15e-3, L_gate=1.5e-3, a=7.5e-3, sprue=(6e-3, 25e-3),
           cav=(20e-3, 40e-3, 2e-3), free_sprue=False, shape=None) -> Design:
    """H + fishbone hybrid (16 cavities and up): an H splits the melt into 4 equal sub-hubs (one per side and
    row), and each sub-hub feeds a small center-fed fishbone along its row. Same cavity stations as the
    fishbone. Only the sub-fishbones need balancing, with half as many stations as the plain fishbone.
    Groups: level1, level2 (H part), trunk_k, branch_k, gate_k (sub-fishbone, k=1 nearest the hub)."""
    k_st = n_cav // 4
    if n_cav % 8:
        raise ValueError("hybrid layout: n_cav must be a multiple of 8 (16, 24, ...)")
    b = _Builder(mat, cav, sprue, free_sprue, L_gate, shape)
    lb, A = L_branch * 1e3, a * 1e3
    for sg in (-1, 1):
        xs = sorted(sg * (first + k * pitch) * 1e3 for k in range(k_st))
        xc = sum(xs) / len(xs)
        n1 = b.runner("level1", "c", (0.0, 0.0), (xc, 0.0), D_runner[0])
        for ud, sy in (("U", 1), ("D", -1)):
            hub = b.runner("level2", n1, (xc, 0.0), (xc, sy * A), D_runner[1])
            for half in ([x for x in xs if x < xc][::-1], [x for x in xs if x > xc]):   # nearest first
                node, x0 = hub, xc
                for k, x in enumerate(half, 1):
                    node = b.runner(f"trunk{k}", node, (x0, sy * A), (x, sy * A), D_trunk)
                    x0 = x
                    nb = b.runner(f"branch{k}", node, (x, sy * A), (x, sy * lb), D_branch)
                    b.cavity(f"gate{k}", nb, (x, sy * lb), 90 * sy, D_gate, f"{x:+.0f}{ud}")
    return b.design(f"H+fishbone {n_cav}-cavity")


LAYOUTS = {"fishbone": fishbone, "H": h_layout, "end-fed": end_fed, "radial": radial, "hybrid": hybrid}

