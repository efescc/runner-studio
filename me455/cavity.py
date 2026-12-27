"""Cavity shapes.

The network solver only needs one thing from a cavity: the pressure at its gate as a function of how full it is and
of the flow that enters it. Every shape here is reduced to a chain of flat slit sections (width W, thickness H,
length L) that the melt fills one after the other, starting at the gate. The pressure at the gate is the sum of the
slit pressure drops of the filled part. A plain plate is one section; a plate with a thickness step is two; a plate
with a hole has a narrower section where the hole is.

  shape          parameters [mm]                         sections
  plate          W, L, H                                 one strip, filled along L (gate on the short edge W)
  plate_side     W, L, H                                 one strip of width L filled along W (gate on the long edge)
  disk           D, H                                    strip of the same area: length D, width pi D / 4 (edge gate)
  stepped        W, L, H, H2, L2                         thickness H at the gate, H2 over the last L2 of the length
  holed          W, L, H, hole_D, hole_x                 through-hole of diameter hole_D, center hole_x from the gate
  general        V [cm3], A [cm2], L (flow length)       any part: thickness V/A, width A/L (e.g. from a CAD file)

Besides the load the shape gives the numbers the rest of the program needs: volume, projected area, the thickness
at the gate (gate and runner rules), the largest thickness (cooling time), the footprint in the parting plane and
the mean-pressure factor phi used for the clamp force (cavity force = phi x gate pressure x projected area;
phi = 0.5 for a plain strip).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from .solver import runnernet as R

SHAPES = {
    "plate": "Plate, gate on the short edge",
    "plate_side": "Plate, gate on the long edge",
    "disk": "Disk, gate on the rim",
    "stepped": "Plate with a thickness step",
    "holed": "Plate with a through-hole",
    "general": "General part (volume, area, flow length)",
}
# parameters each shape uses (Project field names without the "cav_" prefix)
PARAMS = {
    "plate": ("W", "L", "H"),
    "plate_side": ("W", "L", "H"),
    "disk": ("D", "H"),
    "stepped": ("W", "L", "H", "H2", "L2"),
    "holed": ("W", "L", "H", "hole_D", "hole_x"),
    "general": ("V", "A", "L"),
}
MM = 1e-3


@dataclass
class Shape:
    kind: str
    sections: list                 # [(W, H, L)] in meters, in filling order
    V: float                       # volume [m3]
    A: float                       # projected area [m2]
    H_gate: float                  # thickness at the gate [m]
    H_max: float                   # largest thickness [m]
    bw: float                      # footprint across the gate direction [mm]
    bl: float                      # footprint along the gate direction [mm]
    draw: dict = field(default_factory=dict)     # extras for the sketch: disk, hole (x, D), step (x)

    @property
    def W_eq(self):                # width of the first section (reference slit for the thermal viscosity ratio)
        return self.sections[0][0]

    @property
    def L_flow(self):
        return sum(s[2] for s in self.sections)

    def load(self, mat) -> R.CavityLoad:
        secs = self.sections
        Vs = [W * H * L for W, H, L in secs]
        scale = self.V / sum(Vs)                       # sections carry the true volume

        def fn(f, q):
            rh = mat.rheo()
            q = max(q, 1e-30)
            left = max(f, 1e-6) * self.V / scale
            p = 0.0
            for (W, H, L), Vi in zip(secs, Vs):
                x = L * min(left / Vi, 1.0)
                p += float(rh.dp_slit(q, W, H, x))
                left -= Vi
                if left <= 0:
                    break
            return p

        return R.CavityLoad(V=self.V, fn=fn)

    def phi(self, n: float = 0.35) -> float:
        """Mean pressure over the projected area / gate pressure, cavity full, power-law index n."""
        g = [W ** (-n) * H ** (-(2 * n + 1)) for W, H, L in self.sections]      # pressure gradient per length
        p_after = 0.0
        F = area = 0.0
        for (W, H, L), gi in zip(reversed(self.sections), reversed(g)):
            F += W * L * (p_after + 0.5 * gi * L)
            area += W * L
            p_after += gi * L
        return F / (p_after * area) if p_after > 0 else 0.5


def make(c: dict) -> Shape:
    """Shape from a parameter dict (mm; V in cm3, A in cm2). Unknown or missing shape -> plate."""
    kind = c.get("shape") or "plate"
    g = lambda k, default=0.0: float(c.get(k) or default)          # noqa: E731
    W, L, H = g("W", 20.0), g("L", 40.0), g("H", 2.0)
    if kind == "plate_side":
        return Shape(kind, [(L * MM, H * MM, W * MM)], W * L * H * MM ** 3, W * L * MM ** 2, H * MM, H * MM, L, W)
    if kind == "disk":
        D = g("D", 30.0)
        if D <= 0:
            raise ValueError("Disk: the diameter must be positive.")
        A = math.pi * D * D / 4 * MM ** 2
        return Shape(kind, [(math.pi * D / 4 * MM, H * MM, D * MM)], A * H * MM, A, H * MM, H * MM, D, D,
                     draw=dict(disk=D))
    if kind == "stepped":
        H2, L2 = g("H2", H), g("L2", L / 2)
        if not 0 < L2 < L or H2 <= 0:
            raise ValueError("Stepped plate: the second zone must be shorter than the plate and have a thickness.")
        secs = [(W * MM, H * MM, (L - L2) * MM), (W * MM, H2 * MM, L2 * MM)]
        return Shape(kind, secs, sum(a * b * e for a, b, e in secs), W * L * MM ** 2, H * MM, max(H, H2) * MM, W, L,
                     draw=dict(step=L - L2))
    if kind == "holed":
        Dh, xh = g("hole_D", 5.0), g("hole_x", L / 2)
        if Dh <= 0 or Dh >= W or xh - Dh / 2 <= 0 or xh + Dh / 2 >= L:
            raise ValueError("Plate with hole: the hole must lie inside the plate.")
        Wn = W - math.pi * Dh / 4                      # mean free width over the length of the hole
        secs = [(W * MM, H * MM, (xh - Dh / 2) * MM), (Wn * MM, H * MM, Dh * MM), (W * MM, H * MM, (L - xh - Dh / 2) * MM)]
        A = (W * L - math.pi * Dh * Dh / 4) * MM ** 2
        return Shape(kind, secs, A * H * MM, A, H * MM, H * MM, W, L, draw=dict(hole=(xh, Dh)))
    if kind == "general":
        V, A = g("V", 1.6) * 1e-6, g("A", 8.0) * 1e-4
        if V <= 0 or A <= 0 or L <= 0:
            raise ValueError("General part: volume, projected area and flow length must be positive.")
        Hm, Wm = V / A, A / (L * MM)
        return Shape(kind, [(Wm, Hm, L * MM)], V, A, Hm, Hm, Wm / MM, L)
    return Shape("plate", [(W * MM, H * MM, L * MM)], W * L * H * MM ** 3, W * L * MM ** 2, H * MM, H * MM, W, L)


def describe(sh: Shape) -> str:
    return (f"{SHAPES[sh.kind]}: volume {sh.V * 1e6:.2f} cm³, projected area {sh.A * 1e4:.2f} cm², "
            f"flow length {sh.L_flow * 1e3:.1f} mm, thickness at the gate {sh.H_gate * 1e3:.2f} mm")
