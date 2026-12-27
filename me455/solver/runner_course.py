"""Lecture formulas (ME455 Ch6): pure power law η = m·γ̇^(n-1), isothermal, fully analytic.

  Round channel :  γ̇w = (3n+1)Q/(nπR³)          ΔP = 2mL/R · γ̇w^n
  Slit / gate   :  γ̇w = 2(2n+1)Q/(nWH²)         ΔP = 2mL/H · γ̇w^n          (W ≫ H, H full gap)
  Center-gated disc (R, h, t_fill): Q = πR²h/t,  p_g = 2m/h·[(2n+1)Q/(nπh²)]^n·R^(1-n)/(1-n),
                                    F = (1-n)/(3-n)·πR²·p_g

`PowerLawRheo` has the same interface as `runnernet.Rheo` (tau_pipe, tau_slit, gdot, dp_pipe, dp_slit) but no table,
so fill_network / balance_runners run on the lecture formulas.
"""
from __future__ import annotations

import math

import numpy as np

from .sections import SectionDp


def gdot_pipe(n, Q, R):
    return (3 * n + 1) * Q / (n * math.pi * R ** 3)


def gdot_slit(n, Q, W, H):
    return 2 * (2 * n + 1) * Q / (n * W * H * H)


def dp_pipe(m, n, Q, R, L):
    return 2 * m * L / R * gdot_pipe(n, Q, R) ** n


def dp_slit(m, n, Q, W, H, L):
    return 2 * m * L / H * gdot_slit(n, Q, W, H) ** n


class PowerLawRheo(SectionDp):
    """Analytic power law; stands in for `Rheo`. General section: Kozicki γ̇w = (a+bn)/n·8V/D_h, τ = m γ̇^n."""
    slit_gates = True

    def __init__(self, m, n):
        if m <= 0 or not 0 < n <= 1.5:
            raise ValueError("Power law: need m > 0 and 0 < n ≤ 1.5.")
        self.m, self.n = float(m), float(n)

    def tau_pipe(self, q, D):
        return self.m * gdot_pipe(self.n, np.asarray(q, float), 0.5 * D) ** self.n

    def tau_slit(self, q, w, h):
        return self.m * gdot_slit(self.n, np.asarray(q, float), w, h) ** self.n

    def tau_section(self, q, sec, ab=None):
        if sec.kind == "circle":
            return self.tau_pipe(q, sec.D)
        a, b = ab if ab is not None else sec.abn()
        return self.m * ((a + b * self.n) / self.n * 8.0 * np.asarray(q, float) / (sec.area() * sec.Dh)) ** self.n

    def gdot(self, tau):
        return (np.asarray(tau, float) / self.m) ** (1.0 / self.n)

    def dp_pipe(self, q, D, L):
        return 4.0 * self.tau_pipe(q, D) * L / D

    def dp_slit(self, q, w, h, L):
        return 2.0 * self.tau_slit(q, w, h) * L / h


def disc_center_gate(m, n, R, h, t_fill):
    """PP lid example: center-gated disc, constant flow rate. All values in SI."""
    if not 0 < n < 1:
        raise ValueError("The disc formula holds for 0 < n < 1 (it neglects the gate at r -> 0).")
    V = math.pi * R * R * h
    Q = V / t_fill
    G = (2 * n + 1) * Q / (n * math.pi * h * h)              # flow group [m/s]
    pg = 2 * m / h * G ** n * R ** (1 - n) / (1 - n)
    kf = (1 - n) / (3 - n)
    A = math.pi * R * R
    return dict(V=V, Q=Q, G=G, Gn=G ** n, p_g=pg, k_F=kf, A=A, F=kf * A * pg, F_full=A * pg,
                p_mean=kf * pg, gdot_rim=G / R)


def explain_disc(m, n, R, h, t_fill):
    d = disc_center_gate(m, n, R, h, t_fill)
    return "\n".join([
        f"Step 1  V = πR²h = π·({R:g})²·{h:g} = {d['V'] * 1e6:.1f} cm³;  Q = V/t = {d['Q'] * 1e6:.1f} cm³/s",
        f"Step 2  G = (2n+1)Q/(nπh²) = {(2 * n + 1):.3g}·{d['Q']:.3e}/({n:g}·π·{h:g}²) = {d['G']:.1f} m/s;  G^n = {d['Gn']:.3f}",
        f"Step 3  p_g = (2m/h)·G^n·R^(1-n)/(1-n) = {d['p_g'] / 1e6:.2f} MPa",
        f"Step 4  F = (1-n)/(3-n)·πR²·p_g = {d['k_F']:.3f}·{d['A']:.4f}·{d['p_g'] / 1e6:.2f} MPa = {d['F'] / 1e3:.0f} kN"
        f"  (full area: {d['F_full'] / 1e3:.0f} kN);  mean pressure = {d['p_mean'] / 1e6:.2f} MPa",
        f"Check γ̇ (rim) = G/R = {d['gdot_rim']:.0f} 1/s.  Isothermal -> lower bound (in reality ×1–3).",
    ])


def explain_net(net, rh: PowerLawRheo, Q, res):
    """ΔP and γ̇w of every segment written out with the formula; flow rate = the largest one fill_network saw in that
    segment (res.seg_q). With a frozen layer the effective section (1−frozen) is used; the ΔP of a tapered sprue is
    integrated in 8 slices (net.seg_dp)."""
    m, n = rh.m, rh.n
    out = [f"Power law m = {m:g} Pa·sⁿ, n = {n:g}; total Q = {Q * 1e6:.2f} cm³/s"]
    for i, s in enumerate(net.segs):
        q, k = float(res.seg_q[i]), (1.0 if s.hot else 1.0 - net.frozen)
        dp = net.seg_dp(rh, s, q)
        if s.sec is not None:
            sc = s.section(k)
            out.append(f"{s.name}: section {sc.kind}, D_h = {sc.Dh:.4g} m, A = {sc.area():.4g} m²: "
                       f"ΔP = 4τwL/D_h (Kozicki–Chou–Tiu) = {dp / 1e6:.4f} MPa"
                       + ("  (taper: sum of slices)" if s.sec_end is not None else ""))
        elif s.w is not None and s.h is not None:
            W, H = s.w * k, s.h * k
            g = gdot_slit(n, q, W, H)
            out.append(f"{s.name}: ΔP = 2mL/H·(2(2n+1)Q/(nWH²))ⁿ = 2·{m:g}·{s.L:g}/{H:g}·{g:.4g}^{n:g} = {dp / 1e6:.4f} MPa"
                       f"   γ̇w = {g:.4g} 1/s")
        else:
            R_ = 0.5 * s.D * k
            g = gdot_pipe(n, q, R_)
            tap = "  (taper: sum of slices)" if s.D_end and s.D_end != s.D else ""
            out.append(f"{s.name}: ΔP = 2mL/R·((3n+1)Q/(nπR³))ⁿ = 2·{m:g}·{s.L:g}/{R_:g}·{g:.4g}^{n:g} = {dp / 1e6:.4f} MPa"
                       f"   γ̇w = {g:.4g} 1/s{tap}")
    return "\n".join(out)
