"""1D runner network: sprue / runner / gate pressure drop, multi-cavity fill balance, diameter balancing, waste.

Model (SI, isothermal, runner system assumed full of melt):
  * Round section (sprue, runner, round gate): Q/(πR³) = (1/τw³)∫τ²γ̇(τ)dτ  (Rabinowitsch, any fluid)
    -> τw is looked up from a table for the given flow rate, Δp = 4·τw·L/D. A tapered sprue is integrated in 8 slices.
  * Rectangular gate (w×h, w ≫ h): Q/(w h²) = τw ψ(τw)/6 (same table as Hele-Shaw), Δp = 2·τw·L/h.
    For w/h < ~3 the side walls are neglected -> Δp is under-predicted.
  * Gate entrance loss (Bagley end correction): Δp_gate = 2 τw (L/R + e_gate), i.e. the gate acts as if it were
    e_gate radii longer. e_gate is a property of the network (RunnerNet.e_gate), 0 = no entrance loss.
  * Cavity: p_cav(f, q) = p_ref(f)·(q/q_ref)^n_eff, or an analytic function fn(f, q) (strip cavity).
  * The runner system is assumed to be full at t = 0: the different arrival times of the melt front at the
    branches (cold-runner filling) are not modelled; the runner volume is reported separately as V_runner/Q.
  * The pressure dependence of the viscosity (D3) is neglected in the runners.
  * Cold runner: `frozen` section loss (D_eff = D(1−frozen)); hot runner: no waste, no freezing.
Balancing: with constant flow rates (q_i = V_i/T) the diameters that equalise the path pressures at a few moments
of the cavity fill are found by least squares; the result is checked with the time-stepping solution.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares, root

from .sections import SectionDp

N_TAPER = 8


# ------------------------------------------------------------------ rheology tables
class _Inv:
    """Log-log inverse of a monotonically increasing table y(x); extended beyond the ends with the end slopes."""

    def __init__(self, x, y):
        lx, ly = np.log(y), np.log(x)                 # input: log of v = y -> output log(x)
        o = np.argsort(lx)
        self.lx, self.ly = lx[o], ly[o]
        self.s0 = (self.ly[1] - self.ly[0]) / (self.lx[1] - self.lx[0])
        self.s1 = (self.ly[-1] - self.ly[-2]) / (self.lx[-1] - self.lx[-2])

    def __call__(self, v):
        lv = np.log(np.maximum(np.asarray(v, float), 1e-300))
        r = np.interp(lv, self.lx, self.ly)
        r = np.where(lv < self.lx[0], self.ly[0] + self.s0 * (lv - self.lx[0]), r)
        r = np.where(lv > self.lx[-1], self.ly[-1] + self.s1 * (lv - self.lx[-1]), r)
        return np.exp(r)


class Rheo(SectionDp):
    """q <-> τw <-> Δp for pipe and slit from a fluidity table."""

    def __init__(self, fluid, n=1200, fluid_at=None):
        self.fluid = fluid
        self.fluid_at = fluid_at                       # T[°C] -> fluid (for a temperature per segment); None -> one temperature
        self._at = {}
        tau = np.exp(np.linspace(fluid.u0, fluid.u1, n))
        u = np.log(tau)
        gd = fluid.gdot_wall(tau, np.zeros(n))
        # pipe: Φp = ∫τ²γ̇dτ = ∫τ³γ̇du ; Newtonian below τ0
        f = tau ** 3 * gd
        eta0 = tau[0] / gd[0]
        phi = tau[0] ** 4 / (4.0 * eta0) + np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(u))])
        self._pipe = _Inv(tau, phi / tau ** 3)         # Q/(πR³) → τ
        slit = tau * fluid.fluidity(tau, np.zeros(n)) / 6.0
        self._slit = _Inv(tau, slit)                   # Q/(w h²) → τ
        self._tau, self._gd = tau, gd
        dl = np.gradient(np.log(gd), np.log(tau))                # d ln γ̇ / d ln τ = 1/n
        ok = np.isfinite(dl) & (np.abs(dl) > 1e-6)               # where the table is clipped (constant γ̇) use the nearest valid n
        idx = np.arange(n)
        nl = 1.0 / np.clip(np.where(ok, dl, np.nan)[np.where(ok)[0][np.abs(idx[:, None] - np.where(ok)[0][None, :]).argmin(1)]]
                           if ok.any() else np.ones(n), 0.2, 20.0)
        self._nloc = nl                                          # local power-law index at the wall n(τ)
        self._sec_inv = {}

    def at(self, T_C):
        """Rheo at another temperature (cached); itself when there is no fluid_at."""
        if self.fluid_at is None:
            return self
        key = round(float(T_C), 3)
        if key not in self._at:
            self._at[key] = Rheo(self.fluid_at(key), fluid_at=self.fluid_at)
        return self._at[key]

    # τw
    def tau_pipe(self, q, D):
        return self._pipe(np.asarray(q, float) / (np.pi * (0.5 * D) ** 3))

    def tau_slit(self, q, w, h):
        return self._slit(np.asarray(q, float) / (w * h * h))

    def tau_section(self, q, sec, ab=None):
        """General section: Kozicki–Chou–Tiu. τw from Γ = 8V/D_h = n/(a+bn)·γ̇w(τ). Circle: exact Rabinowitsch (tau_pipe)."""
        if sec.kind == "circle":
            return self.tau_pipe(q, sec.D)
        a, b = ab if ab is not None else sec.abn()
        inv = self._sec_inv.get((a, b)) if ab is None else None   # interpolated (taper) values are not cached
        if inv is None:
            G = np.maximum.accumulate(self._gd * self._nloc / (a + b * self._nloc))
            G = G * (1.0 + 1e-9 * np.arange(len(G)))             # strictly monotonic at the clipped ends
            inv = _Inv(self._tau, G)
            if ab is None:
                self._sec_inv[(a, b)] = inv
        return inv(8.0 * np.asarray(q, float) / (sec.area() * sec.Dh))

    def gdot(self, tau):
        return self.fluid.gdot_wall(np.asarray(tau, float), np.zeros(np.shape(tau)))

    def dp_pipe(self, q, D, L):
        return 4.0 * self.tau_pipe(q, D) * L / D

    def dp_slit(self, q, w, h, L):
        return 2.0 * self.tau_slit(q, w, h) * L / h


# ------------------------------------------------------------------ cavity load
@dataclass
class CavityLoad:
    """p_cav(f, q): pressure at the gate [Pa]; f = filled volume fraction, q = flow rate [m³/s]."""
    V: float
    f: np.ndarray | None = None
    p_ref: np.ndarray | None = None
    q_ref: float = 1.0
    n_eff: float = 1.0
    fn: object = None                                  # analytic: fn(f, q) -> p

    def p(self, f, q):
        if self.fn is not None:
            return self.fn(f, q)
        return np.interp(f, self.f, self.p_ref) * (np.maximum(q, 1e-30) / self.q_ref) ** self.n_eff

    @classmethod
    def from_fill(cls, mesh, gates, fluid, q_ref, **kw):
        """p_ref(f) and n_eff from the Hele-Shaw solver (two flow rates). Needs femtool; not used by Runner Studio."""
        from .fill import P_INJ_VOLFRAC, solve_fill
        a = solve_fill(mesh, gates, q_ref, fluid, defects=False, **kw)
        b = solve_fill(mesh, gates, 0.5 * q_ref, fluid, defects=False, **kw)
        keep = a.f_hist <= P_INJ_VOLFRAC
        f = np.concatenate([[0.0], a.f_hist[keep], [1.0]])
        p = np.concatenate([[0.0], a.p_hist[keep], [a.p_hist[keep][-1]]])
        o = np.maximum.accumulate(p)                     # monotonic (removes melt-front noise)
        n_eff = float(np.log(a.p_inj / b.p_inj) / np.log(2.0))
        return cls(V=float(mesh.geom.V.sum()), f=f, p_ref=o, q_ref=q_ref, n_eff=n_eff)


def _sections():
    from . import sections
    return sections


def _rheo(rh, s):
    at = getattr(rh, "at", None)
    return at(s.T) if (s.T is not None and at is not None) else rh


# ------------------------------------------------------------------ network
@dataclass
class Seg:
    name: str
    parent: str                                         # node names (tree)
    child: str
    kind: str                                           # "sprue" | "runner" | "gate"
    L: float
    D: float = 0.0                                      # diameter of a round section (unused for a rectangular gate)
    D_end: float | None = None                          # exit diameter of a tapered sprue
    w: float | None = None                              # rectangular gate width
    h: float | None = None                              # rectangular gate height
    free: bool = True                                   # may change when balancing
    hot: bool = False                                   # hot runner: no waste, no freezing
    sec: object = None                                  # Section template (None -> plain D / w×h); D = value of dimension `dim`
    sec_end: object = None                              # taper: end section (same kind)
    dim: str | None = None                              # dimension scaled when balancing (sections.BALANCE_DIM)
    T: float | None = None                              # own temperature of the segment [°C] (None -> T_melt); needs Rheo.at

    def section(self, k: float = 1.0, end: bool = False):
        """Effective section: dimension `dim` of the template is set to D (others fixed); k scales all dimensions (freezing)."""
        base = self.sec_end if (end and self.sec_end is not None) else self.sec
        r = self.D / getattr(self.sec, self.dim)
        out = base.scaled(r, self.dim if self.dim in getattr(base, "__dataclass_fields__", {}) else None)
        return out if k == 1.0 else out.scaled(k)

    def width(self) -> float:
        """Width seen in the parting plane (projected area = width x length)."""
        if self.sec is None:
            return self.w if (self.kind == "gate" and self.w is not None) else self.D
        return float(np.ptp(self.section().outline()[:, 0]))

    def min_size(self) -> float:
        """Lower bound of dimension `dim` for a valid section (trapezoid: bottom width > 0, U: w ≥ 2r)."""
        return 0.0 if self.sec is None else self.sec.min_dim(self.dim)


@dataclass
class Cavity:
    node: str
    load: CavityLoad
    name: str = ""

    @property
    def V(self):
        return self.load.V


@dataclass
class RunnerNet:
    segs: list
    cavities: list
    frozen: float = 0.0                                  # frozen-layer share of a cold runner (D_eff = D(1−frozen))
    e_gate: float = 0.0                                  # Bagley end correction of gates: L_eff = L + e_gate * R

    # ---- topology
    def structure(self):
        child_of = {s.child: i for i, s in enumerate(self.segs)}
        if len(child_of) != len(self.segs):
            raise ValueError("Runner net: every node may have only one parent segment.")
        cav_nodes = [c.node for c in self.cavities]
        paths = []
        for c in cav_nodes:
            if c not in child_of:
                raise ValueError(f"Runner net: cavity node '{c}' has no feeding segment.")
            p, node, guard = [], c, 0
            while node in child_of:
                i = child_of[node]; p.append(i); node = self.segs[i].parent; guard += 1
                if guard > len(self.segs):
                    raise ValueError("Runner net: cycle detected.")
            paths.append(p[::-1])
        roots = {self.segs[p[0]].parent for p in paths}
        if len(roots) != 1:
            raise ValueError("Runner net: segments must form a single tree from one root.")
        used = {i for p in paths for i in p}
        if len(used) != len(self.segs):
            raise ValueError("Runner net: some segments lead to no cavity.")
        A = np.zeros((len(self.segs), len(self.cavities)))      # does segment s feed cavity i
        for i, p in enumerate(paths):
            A[p, i] = 1.0
        return paths, A

    def copy(self):
        return copy.deepcopy(self)

    # ---- geometry / volume
    def seg_volume(self, s: Seg) -> float:
        if s.sec is not None:
            s0 = s.section()
            if s.sec_end is None:
                return s0.area() * s.L
            s1 = s.section(end=True)
            return float(np.mean([s0.lerp(s1, (i + 0.5) / 32).area() for i in range(32)]) * s.L)
        if s.kind == "gate" and s.w is not None:
            return s.w * s.h * s.L
        D1 = s.D; D2 = s.D if s.D_end is None else s.D_end
        return float(np.pi * s.L / 12.0 * (D1 * D1 + D1 * D2 + D2 * D2))

    def runner_volume(self) -> float:
        return sum(self.seg_volume(s) for s in self.segs)

    def waste_volume(self) -> float:
        """Cold runner volume (sprue, runner, gate); hot segments are not waste."""
        return sum(self.seg_volume(s) for s in self.segs if not s.hot)

    def cavity_volume(self) -> float:
        return sum(c.V for c in self.cavities)

    def waste_fraction(self) -> float:
        w = self.waste_volume()
        return w / (w + self.cavity_volume())

    # ---- hydraulics
    def seg_dp(self, rh: Rheo, s: Seg, q):
        k = 1.0 if s.hot else (1.0 - self.frozen)
        rh = _rheo(rh, s)
        gate = s.kind == "gate"
        if s.sec is not None and gate and s.sec_end is None:
            # gate with a non-round section: wall friction + the same entrance loss as a round gate,
            # dp_entrance = 2 tau_w e  ->  extra length e * D_h / 2 (D_h / 2 = R for a circle)
            sc = s.section(k)
            return float(rh.dp_section(q, sc, s.L + self.e_gate * 0.5 * sc.Dh))
        if s.sec is not None:
            return float(rh.dp_taper(q, s.section(k), s.section(k, end=True) if s.sec_end is not None else None, s.L))
        if gate and s.w is not None and rh.slit_gates:
            return float(rh.dp_slit(q, s.w * k, s.h * k, s.L + self.e_gate * 0.5 * s.h * k))
        if gate and s.w is not None:                # rectangular gate: section with side walls (also right for small w/h)
            return float(rh.dp_section(q, _sections().Rect(s.w * k, s.h * k), s.L + self.e_gate * 0.5 * s.h * k))
        D1 = s.D * k; D2 = (s.D if s.D_end is None else s.D_end) * k
        # entrance (Bagley) loss of a gate: dp = 2 tau_w (L/R + e)  ->  extra length e*R, R = smallest radius
        Dmin = min(D1, D2)
        if gate and D1 != D2:                       # tapered gate: wall friction over the cone + entrance loss at the
            Dm = D1 + (D2 - D1) * (np.arange(N_TAPER) + 0.5) / N_TAPER          # narrowest section (extra length e*R there)
            return float(np.sum(rh.dp_pipe(q, Dm, s.L / N_TAPER)) + rh.dp_pipe(q, Dmin, self.e_gate * 0.5 * Dmin))
        Ls = (s.L + (self.e_gate * 0.5 * Dmin if gate else 0.0)) / N_TAPER
        Dm = D1 + (D2 - D1) * (np.arange(N_TAPER) + 0.5) / N_TAPER
        return float(np.sum(rh.dp_pipe(q, Dm, Ls)))

    def seg_tau_gdot(self, rh: Rheo, s: Seg, q):
        k = 1.0 if s.hot else (1.0 - self.frozen)
        rh = _rheo(rh, s)
        if s.sec is not None:                                  # taper: the end with the smallest area governs
            ends = [s.section(k)] + ([s.section(k, end=True)] if s.sec_end is not None else [])
            tau = float(rh.tau_section(q, min(ends, key=lambda e: e.area())))
        elif s.kind == "gate" and s.w is not None and rh.slit_gates:
            tau = float(rh.tau_slit(q, s.w * k, s.h * k))
        elif s.kind == "gate" and s.w is not None:
            tau = float(rh.tau_section(q, _sections().Rect(s.w * k, s.h * k)))
        else:                                              # taper: the narrowest section (exit) governs
            D = min(s.D, s.D if s.D_end is None else s.D_end) * k
            tau = float(rh.tau_pipe(q, D))
        return tau, float(rh.gdot(tau))

    def path_dp(self, rh: Rheo, paths, A, q_cav):
        """Runner pressure drop to every cavity (root -> gate), segment flow rates q_s = A·q_cav."""
        qs = A @ np.asarray(q_cav, float)
        dps = np.array([self.seg_dp(rh, s, max(qs[i], 1e-30)) for i, s in enumerate(self.segs)])
        return np.array([dps[p].sum() for p in paths])


# ------------------------------------------------------------------ time-stepping solution
@dataclass
class NetResult:
    t_cav: np.ndarray                  # fill end time of every cavity [s] (from t=0, runner assumed full)
    t_hist: np.ndarray
    p_hist: np.ndarray                 # pressure at the root (sprue inlet) [Pa]
    q_hist: np.ndarray                 # flow rate (step, cavity) [m³/s]
    p_inj: float
    spread: float                      # (t_max − t_min)/t_mean
    t_runner: float                    # runner volume / Q [s]
    waste_volume: float
    waste_fraction: float
    seg_tau: np.ndarray                # largest τw per segment [Pa]
    seg_gdot: np.ndarray               # largest γ̇w per segment [1/s]
    seg_q: np.ndarray | None = None    # largest flow rate per segment [m³/s]
    seg_dp: np.ndarray | None = None   # pressure drop per segment at its largest flow rate [Pa]


def fill_network(net: RunnerNet, rh: Rheo, Q: float, n_step: int = 50) -> NetResult:
    paths, A = net.structure()
    m = len(net.cavities)
    V = np.array([c.V for c in net.cavities])
    T = V.sum() / Q
    f = np.zeros(m)
    active = np.ones(m, bool)
    t = 0.0
    t_cav = np.zeros(m)
    th, ph, qh = [], [], []
    qs_max = np.zeros(len(net.segs))
    q = V / V.sum() * Q

    def P_of(qa, idx, f_):
        qc = np.zeros(m); qc[idx] = qa
        pdp = net.path_dp(rh, paths, A, qc)
        return np.array([pdp[i] + net.cavities[i].load.p(f_[i], qc[i]) for i in idx])

    while active.any():
        idx = np.where(active)[0]
        k = len(idx)
        if k == 1:
            qa = np.array([Q])
            pr = P_of(qa, idx, f)[0]
        else:
            p0 = float(np.mean(P_of(np.full(k, Q / k), idx, f)))
            x0 = np.concatenate([np.clip(q[idx], 1e-3 * Q, Q) / Q, [1.0]])

            def F(x):
                qa = np.abs(x[:k]) * Q
                return np.concatenate([(P_of(qa, idx, f) - x[k] * p0) / p0, [(qa.sum() - Q) / Q]])
            sol = root(F, x0, method="hybr", tol=1e-10)
            if not sol.success and np.abs(F(sol.x)).max() > 1e-6:
                sol = root(F, x0, method="lm", tol=1e-12)
            if np.abs(F(sol.x)).max() > 1e-5:
                raise RuntimeError("Runner network flow split did not converge.")
            qa = np.abs(sol.x[:k]) * Q
            pr = sol.x[k] * p0
        q = np.zeros(m); q[idx] = qa
        dt = min(T / n_step, float(np.min((1.0 - f[idx]) * V[idx] / qa)))
        f[idx] += qa * dt / V[idx]
        t += dt
        qs_max = np.maximum(qs_max, A @ q)
        th.append(t); ph.append(pr); qh.append(q.copy())
        done = active & (f >= 1.0 - 1e-9)
        t_cav[done] = t
        f[done] = 1.0
        active &= ~done
    tau = np.zeros(len(net.segs)); gd = np.zeros(len(net.segs)); dp = np.zeros(len(net.segs))
    for i, s in enumerate(net.segs):
        tau[i], gd[i] = net.seg_tau_gdot(rh, s, max(qs_max[i], 1e-30))
        dp[i] = net.seg_dp(rh, s, max(qs_max[i], 1e-30))
    return NetResult(t_cav=t_cav, t_hist=np.array(th), p_hist=np.array(ph), q_hist=np.array(qh),
                     p_inj=float(np.max(ph)), spread=float((t_cav.max() - t_cav.min()) / t_cav.mean()),
                     t_runner=net.runner_volume() / Q, waste_volume=net.waste_volume(),
                     waste_fraction=net.waste_fraction(), seg_tau=tau, seg_gdot=gd, seg_q=qs_max, seg_dp=dp)


# ------------------------------------------------------------------ balancing
def _free_vars(net: RunnerNet, only_gates: bool = False, gate_vars=("h",)):
    """(segment index, attribute name): runner/sprue -> D; rectangular gate -> gate_vars ("h" depth, "w" width,
    "L" land length); round gate -> D. only_gates: only the gates change (balancing by gate size)."""
    out = []
    for i, s in enumerate(net.segs):
        if not s.free or (only_gates and s.kind != "gate"):
            continue
        if s.kind == "gate" and s.w is not None:
            out.extend((i, a) for a in gate_vars)
        else:
            out.append((i, "D"))
    return out


def balance_runners(net: RunnerNet, rh: Rheo, Q: float, *, d_min: float = 1.0e-3, d_max: float = 12.0e-3,
                    h_min: float = 0.3e-3, h_max: float = 3.0e-3, gamma_limit: float | None = None,
                    waste_weight: float = 0.2, pressure_weight: float = 0.05, balance_weight: float = 30.0,
                    f_points=(0.35, 0.7, 1.0), taper_ratio: bool = True,
                    only_gates: bool = False, gate_vars=("h",), w_min: float = 0.5e-3, w_max: float = 12.0e-3,
                    land_min: float = 0.2e-3, land_max: float = 5.0e-3) -> tuple[RunnerNet, dict]:
    """Sets the diameter/height of the free segments so that, at the moments f_points of the cavity fill, runner
    pressure drop + cavity pressure is the same for every cavity (constant flow rates q_i = V_i/T).
    When there are many solutions `waste_weight` picks the one with the least volume. The result is checked with
    the time-stepping solution (info['before'], info['after'])."""
    paths, A = net.structure()
    V = np.array([c.V for c in net.cavities])
    T = V.sum() / Q
    q_cav = V / T
    vars_ = _free_vars(net, only_gates, gate_vars)
    if not vars_:
        raise ValueError("No free segment to balance.")
    base = net.copy()
    x0 = np.log([getattr(base.segs[i], a) for i, a in vars_])
    bnd = {"h": (h_min, h_max), "w": (w_min, w_max), "L": (land_min, land_max), "D": (d_min, d_max)}
    lo = np.log([max(bnd[a][0], base.segs[i].min_size() if a == "D" else 0.0) for i, a in vars_])
    hi = np.log([bnd[a][1] for _, a in vars_])
    hi = np.maximum(hi, lo + 1e-6)
    x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
    P0 = None

    def apply(x):
        n = base.copy()
        for (i, a), v in zip(vars_, x):
            setattr(n.segs[i], a, float(np.exp(v)))
        return n

    def resid(x):
        n = apply(x)
        pdp = n.path_dp(rh, paths, A, q_cav)
        nonlocal P0
        r = []
        for f in f_points:
            P = pdp + np.array([c.load.p(f, q_cav[i]) for i, c in enumerate(n.cavities)])
            if P0 is None:
                P0 = P.mean()
            r.extend(balance_weight * (P - P.mean()) / P.mean())
            r.append(pressure_weight * P.mean() / P0)            # balance by opening the far branches, not by throttling the gates
        r.append(np.sqrt(waste_weight) * n.waste_volume() / V.sum())
        if gamma_limit:
            for i, s in enumerate(n.segs):
                if s.kind == "gate" and s.free:
                    g = n.seg_tau_gdot(rh, s, float((A @ q_cav)[i]))[1]
                    r.append(10.0 * max(0.0, g / gamma_limit - 1.0))
        return np.array(r)

    sol = least_squares(resid, x0, bounds=(lo, hi), max_nfev=200,
                        xtol=1e-10, ftol=1e-10)
    out = apply(sol.x)
    info = dict(before=fill_network(net, rh, Q), after=fill_network(out, rh, Q),
                cost=float(sol.cost), nfev=int(sol.nfev), status=int(sol.status))
    return out, info


# ------------------------------------------------------------------ ready-made layouts
def h_pattern(n_levels: int, load: CavityLoad, *, sprue=(3e-3, 6e-3, 60e-3), runner_D=5e-3, runner_L=40e-3,
              gate=(2e-3, 0.8e-3, 1e-3), hot=False) -> RunnerNet:
    """Naturally balanced H layout: sprue -> 2^n_levels cavities, splitting in two at every level. sprue=(D_in, D_out, L)."""
    segs = [Seg("sprue", "root", "n0", "sprue", sprue[2], sprue[0], sprue[1], free=False, hot=hot)]
    nodes = ["n0"]
    for lev in range(n_levels):
        nxt = []
        for k, nd in enumerate(nodes):
            for j in range(2):
                ch = f"{nd}{j}"
                L = runner_L / (2 ** lev)
                segs.append(Seg(f"runner{lev}_{len(nxt)}", nd, ch, "runner", L, runner_D / (1.25 ** lev), hot=hot))
                nxt.append(ch)
        nodes = nxt
    cavs = []
    for k, nd in enumerate(nodes):
        g = f"{nd}g"
        segs.append(Seg(f"gate{k}", nd, g, "gate", gate[2], w=gate[0], h=gate[1], hot=hot))
        cavs.append(Cavity(g, load, f"cavity{k}"))
    return RunnerNet(segs, cavs)


def fishbone(n: int, load: CavityLoad, *, pitch=30e-3, trunk_D=6e-3, branch_D=4e-3, branch_L=15e-3,
             sprue=(3e-3, 6e-3, 60e-3), gate=(2e-3, 0.8e-3, 1e-3), hot=False) -> RunnerNet:
    """Layout that is NOT naturally balanced: n cavities along a main runner (each on a short branch); far ones have a long path."""
    segs = [Seg("sprue", "root", "t0", "sprue", sprue[2], sprue[0], sprue[1], free=False, hot=hot)]
    cavs = []
    for k in range(n):
        if k > 0:
            segs.append(Seg(f"trunk{k}", f"t{k-1}", f"t{k}", "runner", pitch, trunk_D, hot=hot))
        segs.append(Seg(f"branch{k}", f"t{k}", f"b{k}", "runner", branch_L, branch_D, hot=hot))
        segs.append(Seg(f"gate{k}", f"b{k}", f"g{k}", "gate", gate[2], w=gate[0], h=gate[1], hot=hot))
        cavs.append(Cavity(f"g{k}", load, f"cavity{k}"))
    return RunnerNet(segs, cavs)
