"""Runner cross-section shapes + shape-specific flow constants + 2D Poisson FEM on the section (for checks and to
generate the constants).

Shapes (all convex, channel closed by the flat mold face on top; unit m):
  Circle(D) · Half(R) · Trap(w, d, ang) · U(w, d, r) · Rect(W, H)

Flow model: Kozicki–Chou–Tiu (1966) generalised Rabinowitsch:
    Δp = 4 τw L / D_h ,  D_h = 4A/P ,  Γ = 8V/D_h  (V = Q/A)
    γ̇w = ((a + b n)/n) · Γ        (n = local power-law index at the wall)
a, b are shape constants: 1/4, 3/4 for a circle; for a Newtonian fluid a+b = fRe/16. For the other shapes a and b come
from a linear fit (a + b n) to the non-linear (Picard) power-law Poisson solution on the section (n = 1, ~0.6, ~0.35)
and are cached by the dimensionless ratio key (independent of scale).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, fields
from functools import lru_cache

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import Delaunay

N_ARC = 48                       # polygon pieces per arc


def _arc(cx, cy, r, a0, a1, n=N_ARC):
    t = np.linspace(a0, a1, max(int(abs(a1 - a0) / (math.pi / 2) * n), 2))
    return np.column_stack([cx + r * np.cos(t), cy + r * np.sin(t)])


class Section:
    """Common interface. Subclasses are dataclasses; fields in SI [m] (angle: rad)."""
    kind = ""
    dims: tuple = ()             # (field name, label), in GUI order

    # ---- geometri
    def outline(self) -> np.ndarray:
        raise NotImplementedError

    def area(self) -> float:
        return _poly_area(self.outline())

    def perimeter(self) -> float:
        p = self.outline()
        return float(np.sum(np.hypot(*np.diff(np.vstack([p, p[:1]]), axis=0).T)))

    def valid(self) -> bool:
        return self.area() > 0 and all(getattr(self, f.name) > 0 for f in fields(self))

    @property
    def Dh(self) -> float:
        return 4.0 * self.area() / self.perimeter()

    @property
    def D_eq(self) -> float:
        return math.sqrt(4.0 * self.area() / math.pi)

    @property
    def hyd_ratio(self) -> float:
        """(A/P) / (A/P of the circle with the same area) = D_h / D_eq. 1 = as little wetted perimeter as a circle."""
        return self.Dh / self.D_eq

    def lerp(self, other: "Section", t: float) -> "Section":
        """Tapered segment: linear blend, field by field, between two sections of the same kind."""
        if other.kind != self.kind:
            raise ValueError("Both ends of a tapered segment must have the same section kind.")
        return type(self)(**{f.name: (1 - t) * getattr(self, f.name) + t * getattr(other, f.name) for f in fields(self)})

    def min_dim(self, dim: str) -> float:
        """Lower bound of dimension `dim` that keeps the section valid while the others stay fixed."""
        return 0.0

    def scaled(self, k: float, dim: str | None = None) -> "Section":
        """dim=None -> all lengths times k (shape kept); dim -> only that dimension."""
        kw = {f.name: getattr(self, f.name) for f in fields(self)}
        for name in ([dim] if dim else [n for n, _ in self.dims]):
            kw[name] = kw[name] * k
        return type(self)(**kw)

    # ---- flow constants
    def ratios(self) -> tuple:
        """Dimensionless ratios (scale-independent key)."""
        raise NotImplementedError

    def abn(self) -> tuple:
        return _abn(self.kind, _quant(self.ratios()))

    def flow_efficiency(self) -> float:
        """Newtonian flow rate / flow rate of the circle with the same area (same Δp, L, η). ≤ 1; circle = 1."""
        return self._q_newton() / _Circle_q(self.area())

    def _q_newton(self) -> float:
        """Birim (η=1, ΔP/L=1) Newtonian debi: Q = A·V ; τw = G A/P ; τw = η(a+b)8V/Dh → V = G A Dh/(8 P (a+b))."""
        a, b = self.abn()
        A, P = self.area(), self.perimeter()
        return A * (A / P) * self.Dh / (8.0 * (a + b))

    def to_dict(self) -> dict:
        d = {f.name: getattr(self, f.name) for f in fields(self)}
        d["kind"] = self.kind
        return d


def _Circle_q(A: float) -> float:
    """Unit Newtonian flow rate of the circle with the same area (Hagen–Poiseuille, η=1, G=1): πR⁴/8."""
    R = math.sqrt(A / math.pi)
    return math.pi * R ** 4 / 8.0


def _poly_area(p) -> float:
    x, y = p[:, 0], p[:, 1]
    return float(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


@dataclass(frozen=True)
class Circle(Section):
    D: float = 5e-3
    kind = "circle"
    dims = (("D", "Diameter D"),)

    def outline(self):
        return _arc(0, 0, self.D / 2, 0, 2 * math.pi, 4 * N_ARC)[:-1]

    def area(self): return math.pi * self.D ** 2 / 4
    def perimeter(self): return math.pi * self.D
    def ratios(self): return ()
    def abn(self): return 0.25, 0.75


@dataclass(frozen=True)
class Half(Section):
    R: float = 2.5e-3
    kind = "half"
    dims = (("R", "Radius R"),)

    def outline(self):
        return np.vstack([_arc(0, 0, self.R, 0, math.pi, 2 * N_ARC)])

    @property
    def D(self): return 2.0 * self.R

    def area(self): return math.pi * self.R ** 2 / 2
    def perimeter(self): return (math.pi + 2.0) * self.R
    def ratios(self): return ()


@dataclass(frozen=True)
class Trap(Section):
    """Top width w (parting face), depth d, side wall angle ang (from vertical, rad). Bottom width = w − 2 d tan(ang)."""
    w: float = 5e-3
    d: float = 4e-3
    ang: float = math.radians(15.0)
    kind = "trap"
    dims = (("w", "Top width"), ("d", "Depth"))

    @property
    def b(self): return self.w - 2.0 * self.d * math.tan(self.ang)

    def min_dim(self, dim): return 2.0 * self.d * math.tan(self.ang) * 1.02 + 1e-9 if dim == "w" else 0.0
    def valid(self): return self.w > 0 and self.d > 0 and 0 <= self.ang < math.radians(80) and self.b > 0

    def outline(self):
        o = (self.w - self.b) / 2
        return np.array([[0, 0], [self.w, 0], [self.w - o, -self.d], [o, -self.d]], float)

    def area(self): return (self.w + self.b) * self.d / 2

    def ratios(self): return (self.d / self.w, self.ang)


@dataclass(frozen=True)
class U(Section):
    """Channel with straight vertical walls and bottom corners rounded with radius r: width w, depth d, r ≤ min(w/2, d)."""
    w: float = 5e-3
    d: float = 4e-3
    r: float = 2.5e-3
    kind = "u"
    dims = (("w", "Width"), ("d", "Depth"), ("r", "Bottom radius"))

    def min_dim(self, dim): return 2.0 * self.r if dim == "w" else (self.r if dim == "d" else 0.0)
    def valid(self): return self.w > 0 and self.d > 0 and 0 < self.r <= min(self.w / 2, self.d) + 1e-12

    def outline(self):
        w, d, r = self.w, self.d, self.r
        pts = [np.array([[0.0, 0.0], [w, 0.0]])]
        pts.append(_arc(w - r, -d + r, r, 0.0, -math.pi / 2, N_ARC)[::1])
        pts.append(_arc(r, -d + r, r, -math.pi / 2, -math.pi, N_ARC))
        P = np.vstack(pts)
        # drop duplicate points
        keep = np.r_[True, np.hypot(*np.diff(P, axis=0).T) > 1e-12 * max(w, d)]
        return P[keep]

    def area(self): return self.w * self.d - self.r ** 2 * (2.0 - math.pi / 2.0)

    def perimeter(self): return 2 * self.w + 2 * self.d - 4 * self.r + math.pi * self.r

    def ratios(self): return (self.d / self.w, self.r / self.w)


@dataclass(frozen=True)
class Rect(Section):
    W: float = 8e-3
    H: float = 1e-3
    kind = "rect"
    dims = (("W", "Width W"), ("H", "Height H"))

    def outline(self): return np.array([[0, 0], [self.W, 0], [self.W, -self.H], [0, -self.H]], float)
    def area(self): return self.W * self.H
    def perimeter(self): return 2 * (self.W + self.H)
    def ratios(self): return (self.H / self.W,)


KINDS = {c.kind: c for c in (Circle, Half, Trap, U, Rect)}
BALANCE_DIM = {"circle": "D", "half": "R", "trap": "w", "u": "w", "rect": "W"}   # dimension scaled by default when balancing
KIND_NAMES = (("circle", "Circle"), ("half", "Half-round"), ("trap", "Trapezoid"),
              ("u", "U (rounded bottom)"), ("rect", "Rectangle / slit"))


def section_from_dict(d: dict) -> Section:
    d = dict(d); cls = KINDS[d.pop("kind")]
    return cls(**{f.name: float(d[f.name]) for f in fields(cls) if f.name in d})


def default_section(kind: str, like: Section | None = None) -> Section:
    """When the shape changes, carry the dimensions over to roughly the same area (no surprise for the user)."""
    A = like.area() if like is not None else math.pi * 2.5e-3 ** 2
    D = math.sqrt(4 * A / math.pi)
    if kind == "circle": return Circle(D)
    if kind == "half": return Half(math.sqrt(2 * A / math.pi))
    if kind == "trap":
        d = 0.8 * D; t = math.tan(math.radians(15)); w = A / d - 0 + d * t       # A = (w + w − 2 d t)/2 · d
        return Trap(w, d)
    if kind == "u":
        w = 1.1 * D; r = w / 2; d = (A + r * r * (2 - math.pi / 2)) / w
        return U(w, d, r)
    if kind == "rect": return Rect(math.sqrt(A * 4), math.sqrt(A / 4))
    raise ValueError(kind)


# ------------------------------------------------------------------ kesit FEM (P1)
def mesh_poly(poly: np.ndarray, n_target: int = 1500):
    """Delaunay triangulation of a convex polygon (boundary points + inner grid). -> (X, tri).
    For thin sections the mesh is up to 6 times coarser along the long direction (anisotropic); about n_target nodes."""
    poly = np.asarray(poly, float)
    lo, hi = poly.min(0), poly.max(0); ext = hi - lo
    asp = max(ext) / max(min(ext), 1e-30); s = min(asp, 6.0)                 # cell aspect along the long direction
    long_ax = int(np.argmax(ext)); hs = np.ones(2); hs[long_ax] = s          # relative step per axis
    h = math.sqrt(_poly_area(poly) / n_target / s)
    hx, hy = h * hs
    seg = np.vstack([poly, poly[:1]]); pts = []
    for p0, p1 in zip(seg[:-1], seg[1:]):
        e = p1 - p0; m = max(int(math.ceil(math.hypot(e[0] / hx, e[1] / hy))), 1)
        pts.append(p0 + e * (np.arange(m)[:, None] / m))
    B = np.vstack(pts)
    nx, ny = max(int(ext[0] / hx), 2), max(int(ext[1] / hy), 2)
    gx = lo[0] + (np.arange(nx) + 0.5) * ext[0] / nx; gy = lo[1] + (np.arange(ny) + 0.5) * ext[1] / ny
    G = np.array(np.meshgrid(gx, gy)).reshape(2, -1).T
    # drop inner points close to the boundary (avoids slivers); distance in the anisotropic (scaled) space
    sc = 1.0 / hs
    inside = _inside(poly, G) & (_dist_to_poly(poly * sc, G * sc) > 0.55 * min(ext[0] / nx * sc[0], ext[1] / ny * sc[1]))
    X = np.vstack([B, G[inside]])
    tri = Delaunay(X * sc).simplices                                          # Delaunay in the scaled space
    a, b, c = X[tri[:, 0]], X[tri[:, 1]], X[tri[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    tri = tri[area > 1e-9 * _poly_area(poly)]                                 # drop collinear (zero-area) triangles along the edge
    return X, tri


def _inside(poly, P):
    from matplotlib.path import Path
    return Path(poly).contains_points(P)


def _dist_to_poly(poly, P):
    seg = np.vstack([poly, poly[:1]]); d = np.full(len(P), np.inf)
    for p0, p1 in zip(seg[:-1], seg[1:]):
        e = p1 - p0; t = np.clip(((P - p0) @ e) / max(e @ e, 1e-30), 0, 1)
        d = np.minimum(d, np.hypot(*(P - (p0 + t[:, None] * e)).T))
    return d


def solve_duct(poly, eta=None, n_target: int = 1500, G: float = 1.0, iters: int = 80, tol: float = 1e-9):
    """−∇·(μ(γ̇)∇w) = G, w=0 duvarda. eta: None (μ=1) | callable γ̇→μ. → dict(Q, A, P, V, tau_w, Dh)."""
    X, tri = mesh_poly(poly, n_target)
    p0, p1, p2 = X[tri[:, 0]], X[tri[:, 1]], X[tri[:, 2]]
    x1, y1, x2, y2, x3, y3 = p0[:, 0], p0[:, 1], p1[:, 0], p1[:, 1], p2[:, 0], p2[:, 1]
    det = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    Ae = 0.5 * np.abs(det)
    b = np.column_stack([y2 - y3, y3 - y1, y1 - y2]) / det[:, None]      # dN/dx
    c = np.column_stack([x3 - x2, x1 - x3, x2 - x1]) / det[:, None]      # dN/dy
    I = np.repeat(tri, 3, axis=1).ravel(); J = np.tile(tri, (1, 3)).ravel()
    Kb = (b[:, :, None] * b[:, None, :] + c[:, :, None] * c[:, None, :]) * Ae[:, None, None]
    n = len(X)
    f = np.zeros(n); np.add.at(f, tri.ravel(), np.repeat(G * Ae / 3.0, 3))
    # boundary nodes: close to a polygon edge
    bd = _dist_to_poly(poly, X) < 1e-9 * max(np.ptp(poly, 0)) + 1e-14
    free = ~bd
    mu = np.ones(len(tri)); w = np.zeros(n)
    for it in range(iters if eta is not None else 1):
        K = sp.csr_matrix(((Kb * mu[:, None, None]).ravel(), (I, J)), shape=(n, n))
        w_new = np.zeros(n)
        w_new[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
        if eta is None:
            w = w_new; break
        gx = (b * w_new[tri]).sum(1); gy = (c * w_new[tri]).sum(1)
        gd = np.maximum(np.hypot(gx, gy), 1e-14)
        mu_new = np.asarray(eta(gd), float)
        mu_new = 0.5 * mu + 0.5 * mu_new if it < iters - 1 else mu_new          # damped Picard
        err = np.max(np.abs(w_new - w)) / max(np.max(np.abs(w_new)), 1e-300)
        w, mu = w_new, mu_new
        if err < tol:
            break
    A = float(Ae.sum()); P = float(np.sum(np.hypot(*np.diff(np.vstack([poly, poly[:1]]), axis=0).T)))
    Q = float(np.sum(Ae * w[tri].mean(1)))
    return dict(Q=Q, A=A, P=P, V=Q / A, tau_w=G * A / P, Dh=4 * A / P, nodes=n)


def powerlaw_eta(n: float, K: float = 1.0):
    return lambda gd: K * np.maximum(gd, 1e-14) ** (n - 1.0)


# ------------------------------------------------------------------ Kozicki sabitleri
N_FIT = (1.0, 0.6, 0.35)
Q_FEM = 800                       # constants: node target of the fine mesh; coarse mesh = Q_FEM/4 (Richardson, h² error -> ~O(h⁴))


def _quant(r, step=0.01):
    return tuple(round(math.log(max(x, 1e-9)) / step) for x in r)


def _unquant(k, step=0.01):
    return tuple(math.exp(i * step) for i in k)


def _from_ratios(kind, r):
    if kind == "half": return Half(1.0)
    if kind == "trap": return Trap(1.0, r[0], r[1])
    if kind == "u": return U(1.0, r[0], min(r[1], 0.5, r[0]))
    if kind == "rect": return Rect(1.0, r[0])
    raise ValueError(kind)


def duct_fit(poly, ns=N_FIT, n_fine=Q_FEM):
    """Values of f(n) = a + b n (based on Γ = 8V/D_h), Richardson-extrapolated from the coarse and fine mesh."""
    out = []
    for nn in ns:
        vals = []
        for nt in (n_fine // 4, n_fine):
            r = solve_duct(poly, None if nn == 1.0 else powerlaw_eta(nn), n_target=nt)
            vals.append(nn * r["tau_w"] ** (1.0 / nn) / (8.0 * r["V"] / r["Dh"]))      # K = 1 → γ̇w = τw^(1/n)
        out.append((4.0 * vals[1] - vals[0]) / 3.0)
    return np.array(out)


@lru_cache(maxsize=4096)
def _abn(kind: str, key: tuple):
    sec = _from_ratios(kind, _unquant(key))
    f = duct_fit(sec.outline())
    bq, aq = np.polyfit(np.array(N_FIT), f, 1)
    return float(aq), float(bq)


class SectionDp:
    """Shared by Rheo / PowerLawRheo: section Δp through tau_section(q, sec, ab) and dp_pipe."""
    slit_gates = False                  # True -> rectangular gates use the pure slit formula (lecture mode)

    def dp_section(self, q, sec, L, ab=None):
        """Δp = 4 τw L / D_h (kesit sabit uzunluk L boyunca)."""
        if sec.kind == "circle":
            return self.dp_pipe(q, sec.D, L)
        return 4.0 * self.tau_section(q, sec, ab) * L / sec.Dh

    def dp_taper(self, q, s0, s1, L, n=32):
        """Tapered segment: midpoint integral over n slices along the length; (a, b) linear between the end values."""
        if s1 is None or s1 == s0:
            return float(self.dp_section(q, s0, L))
        a0, a1 = (None, None) if s0.kind == "circle" else (s0.abn(), s1.abn())
        tot = 0.0
        for i in range(n):
            t = (i + 0.5) / n
            ab = None if a0 is None else (a0[0] + t * (a1[0] - a0[0]), a0[1] + t * (a1[1] - a0[1]))
            tot += float(self.dp_section(q, s0.lerp(s1, t), L / n, ab))
        return tot
