"""Thermal model of the runner system (Dec 2026): melt cooling by residence time + frozen layer in the runners.

Why: the isothermal model gives a pressure that keeps falling when the fill gets slower. Moldflow shows an almost
flat, U-shaped pressure / fill-time curve, because a slow fill leaves the melt more time to cool in the cold
runners. Three things are added here on top of the network solver:

1. Real flow rate. The machine fills runner system AND cavities in the fill time, so Q = shot volume / fill time
   (the isothermal model assumed a prefilled runner: Q = cavity volume / fill time). Moldflow's actual fill time is
   about 1.17 x the set time (compressibility, V/P switch-over); `t_ratio` carries that factor.
2. Melt cooling. A melt parcel that reaches a gate at the end of fill has spent tau = V_segment / q_segment in each
   segment on its way. In a segment of radius R it cools like a cylinder with a cold wall (Carslaw & Jaeger):
       theta = (T_mean - T_mold) / (T_in - T_mold) = sum_k 4 / lam_k^2 * exp(-lam_k^2 Fo),   Fo = alpha tau / R^2
   (lam_k: zeros of J0). The factors multiply along the path. Each segment gets the mean of its inlet and outlet
   temperature (Seg.T); the viscosity at that temperature comes from Cross-WLF. The cavity cools as a slab for
   half its own fill time. No fitted number in this part.
3. Frozen layer in sprue and runners. The melt next to the wall that is below the no-flow temperature does not
   move: delta = 2 eta sqrt(alpha t_contact), erf(eta) = (T_noflow - T_mold) / (T_melt - T_mold), and the flow
   diameter becomes D - 2 delta. This matters for narrow branches (it is what balances run E1b). In the gates
   a share of that layer forms (Machine.gate_freeze = 0.7): the very high shear rate keeps it thinner (viscous heating is not modelled, the share is fitted), but
   in a small gate (0.8 mm) it is what makes the gate throttle as hard as Moldflow shows.

With these, the gate entrance loss e drops from about 29 to 3.5. e = 3.5, gate_freeze = 0.7 and
T_noflow = 130 degC (Generic PP) were chosen on 22 Moldflow runs (pressure within 10 %, mean error 5 %). An
earlier setting (e = 5, no layer in the gates) had passed three blind runs but failed on 0.8 mm gates (-31 %).
The temperature dependence needs a Cross-WLF material; with a plain power law only the frozen layer acts.
"""
from __future__ import annotations

import math
from contextlib import contextmanager
from dataclasses import dataclass, field

import numpy as np
from scipy.special import erfinv, jn_zeros

from .solver import runnernet as R

_LZ = jn_zeros(0, 60)
_K = np.arange(60)


def phi_cyl(Fo: float) -> float:
    """Mean temperature of a cylinder, wall suddenly at 0, start at 1 (Fo = alpha t / R^2)."""
    return float(np.sum(4.0 / _LZ ** 2 * np.exp(-_LZ ** 2 * Fo)))


def phi_slab(Fo: float) -> float:
    """Mean temperature of a slab cooled on both faces (Fo = alpha t / (h/2)^2)."""
    return float(np.sum(8.0 / ((2 * _K + 1) ** 2 * np.pi ** 2) * np.exp(-(2 * _K + 1) ** 2 * np.pi ** 2 * Fo / 4.0)))


@dataclass
class ThermalState:
    Q: float                 # real flow rate [m3/s]
    t_total: float           # actual fill time [s]
    t_runner: float          # time to fill the runner system [s]
    T_seg: dict = field(default_factory=dict)     # segment name -> melt temperature [degC]
    T_cav: dict = field(default_factory=dict)     # cavity name -> melt temperature [degC]
    frozen: dict = field(default_factory=dict)    # segment name -> frozen layer thickness [m]
    D0: dict = field(default_factory=dict)        # segment name -> nominal diameter [m]


def _rheo_at(rh, T):
    at = getattr(rh, "at", None)
    return at(T) if at is not None else rh


@contextmanager
def thermal_state(d, mat, mc, t_fill: float):
    """Put the network of design `d` into its end-of-fill thermal state; everything is restored on exit."""
    net = d.net
    rh = mat.rheo()
    Vc, Vr = net.cavity_volume(), net.waste_volume()
    t = float(mc.t_ratio) * float(t_fill)
    Q = (Vc + Vr) / t
    t_rf, t_cf = Vr / Q, Vc / Q
    al, Tw, Tm = mat.alpha, mat.T_mold, mat.T_melt
    st = ThermalState(Q=Q, t_total=t, t_runner=t_rf)
    paths, A = net.structure()
    vc = np.array([c.V for c in net.cavities])
    qs = A @ (vc / vc.sum() * Q)                       # segment flow for the residence time: split by cavity volume
    child = {s.child: k for k, s in enumerate(net.segs)}

    def depth(k):
        n, s = 0, net.segs[k]
        while s.parent in child:
            s = net.segs[child[s.parent]]
            n += 1
        return n

    th_f = (mc.T_noflow - Tw) / (Tm - Tw) if mc.T_noflow else 0.0
    eta = float(erfinv(th_f)) if 0.0 < th_f < 1.0 else 0.0
    saved = [(s, s.D, s.D_end, s.T, s.sec) for s in net.segs]
    saved_cav = list(net.cavities)
    out = {}                                           # segment index -> (theta at outlet, age of the melt there)
    shrink = []
    for k in sorted(range(len(net.segs)), key=depth):
        s = net.segs[k]
        par = child.get(s.parent)
        th_in, age = (1.0, 0.0) if par is None else out[par]
        tau = min(net.seg_volume(s) / max(qs[k], 1e-30), max(t - age, 0.0))
        Rr = 0.5 * (min(s.D, s.D if s.D_end is None else s.D_end) if s.sec is None else s.section().Dh)
        th_o = th_in * (1.0 if s.hot else phi_cyl(al * tau / Rr ** 2))
        out[k] = (th_o, age + tau)
        st.D0[s.name] = s.D
        T = round(Tw + (Tm - Tw) * 0.5 * (th_in + th_o))
        st.T_seg[s.name] = T
        if eta and not s.hot:
            cg = float(getattr(mc, "gate_freeze", 0.0)) if s.kind == "gate" else 1.0
            if cg > 0.0:
                shrink.append((s, cg * 2.0 * eta * math.sqrt(al * max(t - age, 0.0))))
        s.T = T
    for s, dl in shrink:
        st.frozen[s.name] = dl
        if s.sec is not None:                          # non-round section: the layer grows on every wall
            sc = s.section()
            if sc.kind == "rect":
                s.sec = type(sc)(max(sc.W - 2 * dl, 0.2 * sc.W), max(sc.H - 2 * dl, 0.2 * sc.H))
                s.D = getattr(s.sec, s.dim)
            else:                                      # same loss of area as an inset by dl: k = 1 - 2 dl / D_h
                s.D *= max(1.0 - 2 * dl / sc.Dh, 0.2)
            continue
        s.D = max(s.D - 2 * dl, 0.2 * s.D)
        if s.D_end is not None:
            s.D_end = max(s.D_end - 2 * dl, 0.2 * s.D_end)
    H = d.h_part
    for j, c in enumerate(net.cavities):
        th_g = out[child[c.node]][0]
        th_c = th_g * phi_slab(al * 0.5 * t_cf / (0.5 * H) ** 2)
        T = round(Tw + (Tm - Tw) * 0.5 * (th_g + th_c))
        st.T_cav[c.name] = T
        W = (d.cav_dims.get(c.name, (d.W * 1e3,))[0]) * 1e-3
        rc = _rheo_at(rh, T)
        old = c.load

        def fn(f, q, old=old, W=W, rc=rc):
            q = max(q, 1e-30)
            return old.p(f, q) * float(rc.dp_slit(q, W, H, 1.0) / rh.dp_slit(q, W, H, 1.0))

        net.cavities[j] = R.Cavity(c.node, R.CavityLoad(V=old.V, fn=fn), c.name)
    try:
        yield st
    finally:
        for s, D, De, T, sec in saved:
            s.D, s.D_end, s.T, s.sec = D, De, T, sec
        net.cavities[:] = saved_cav
