"""Core model: material, machine, design container and evaluation (isothermal power-law, ME455 Ch6).

Equations (SI):
  tube      Δp = (2 m L / R) [ (3n+1)/n · Q/(π R³) ]^n
  slit      Δp = (2 m L / H) [ 2(2n+1)/n · Q/(W H²) ]^n      (cavity strip, rectangular gate)
  clamp     F  = Σ p_mean · A_projected  at V/P switch-over
  cooling   t_c = h²/(π² α) · ln[ (4/π)(T_m − T_w)/(T_e − T_w) ]
The runner network (tree of segments, flow split, time stepping) is femtool's runnernet (solver/).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import root

from .solver import runnernet as R
from .solver.runner_course import PowerLawRheo, dp_slit

G = 9.81
VP = 0.99          # velocity/pressure switch-over at 99 % filled volume


# --------------------------------------------------------------------------- material and machine
@dataclass
class Material:
    name: str = "PP (lecture)"
    m: float = 4.3e3            # Pa.s^n
    n: float = 0.38
    rho_solid: float = 900.0    # kg/m3
    alpha: float = 8.0e-8       # thermal diffusivity m2/s (assumed)
    T_melt: float = 230.0
    T_mold: float = 40.0
    T_eject: float = 93.0       # Moldflow generic PP ejection temperature
    gdot_max: float = 1.0e5     # max shear rate in gate, 1/s (Moldflow generic PP)
    price: float = 1.5          # currency/kg (assumed)
    model: str = "power"        # "power" (m, n above) | "cross_wlf" (coefficients in `cross`, evaluated at T_melt)
    cross: dict | None = None   # Cross-WLF coefficients: n, tau_star [Pa], D1 [Pa.s], D2 [K], A1 [-], A2 [K]

    def rheo(self):
        """Rheology object used by the network solver (cached). Power law: analytic lecture formulas.
        Cross-WLF: tabulated pipe/slit flow of the Cross fluid at the melt temperature (see rheology.py)."""
        key = (self.model, self.m, self.n, self.T_melt, tuple(sorted((self.cross or {}).items())))
        if getattr(self, "_rh_key", None) != key:
            if self.model == "cross_wlf":
                from .rheology import CrossWLF, cross_rheo
                self._rh = cross_rheo(CrossWLF.from_dict(self.cross), self.T_melt)
            else:
                self._rh = PowerLawRheo(self.m, self.n)
            self._rh_key = key
        return self._rh


@dataclass
class Machine:
    F_max_t: float | None = None     # clamp force limit [tonne]
    p_max: float | None = None       # injection pressure limit [Pa]
    shot_max: float | None = None    # shot volume limit [m3]
    rate_per_h: float = 30.0         # machine hour rate [currency/h] (assumed)
    t_reset: float = 8.4             # pack + open/eject/close [s]; makes the E1b cycle equal Moldflow's 17.1 s
    # one-point calibration to Moldflow (E1b, balanced): the isothermal model has no frozen layer and
    # under-predicts pressure; limits are compared with calibrated ("Moldflow-equivalent") values
    k_p: float = 1.0
    k_F: float = 1.0
    # physics-based correction (Dec 2026), replaces k_p:
    #   e_gate  Bagley end correction of the gates, dp_gate = 2 tau_w (L/R + e_gate)
    #   p_peak  injection pressure = highest pressure of the fill history (end of fill, as Moldflow reports it)
    e_gate: float = 0.0
    p_peak: bool = False
    # thermal model (see thermal.py): real flow rate, melt cooling by residence time, frozen layer in the runners
    thermal: bool = False
    T_noflow: float = 130.0          # no-flow temperature of the frozen layer [degC]
    t_ratio: float = 1.17            # actual fill time / set fill time (Moldflow runs)
    gate_freeze: float = 0.7         # share of the conduction frozen layer that also forms in the gates
    F_margin: float = 0.0            # safety margin on the clamp force when it is compared with the limit [-]


# --------------------------------------------------------------------------- layout
@dataclass
class Design:
    net: R.RunnerNet
    groups: dict                     # group name -> list of segment names
    kind: dict                       # group name -> "runner" | "gate"
    A_cav: float                     # projected area of ONE cavity [m2]
    h_part: float                    # part wall thickness [m]
    W: float                         # strip width (cavity) [m]
    L_flow: float                    # strip flow length [m]
    label: str = ""
    xy: dict = field(default_factory=dict)       # seg name -> (x0, y0, x1, y1) [mm], for drawing
    cav_xy: dict = field(default_factory=dict)   # cavity name -> (x, y at gate end, direction +1/-1) [mm]
    A_cavs: list | None = None                   # projected area per cavity [m2] when cavities differ
    cav_dims: dict = field(default_factory=dict) # cavity name -> (W, L) [mm] for drawing when cavities differ
    gate_of: dict = field(default_factory=dict)  # cavity name -> feeding segment name (custom systems)
    h_cool: float | None = None                  # thickness for the cooling time [m] when it differs from h_part
    cav_phi: list | None = None                  # per cavity: mean pressure / gate pressure (0.5 for a strip)
    shapes: dict = field(default_factory=dict)   # cavity name (or "*") -> cavity.Shape, for the sketches

    def phi(self, i):
        return self.cav_phi[i] if self.cav_phi else 0.5

    def seg(self, name):
        return next(s for s in self.net.segs if s.name == name)

    def get(self):
        return {g: self.seg(names[0]).D for g, names in self.groups.items()}

    def set(self, d: dict):
        for g, v in d.items():
            for nm in self.groups[g]:
                self.seg(nm).D = float(v)

    @property
    def n_cav(self):
        return len(self.net.cavities)


def strip_load(mat: Material, W, H, L):
    """Cavity = strip W x H filled along L (lecture slit formula); p at gate for fill fraction f, flow q."""
    V = W * H * L
    return R.CavityLoad(V=V, fn=lambda f, q: float(mat.rheo().dp_slit(max(q, 1e-30), W, H, max(f, 1e-6) * L)))



# --------------------------------------------------------------------------- evaluation
def _split(net: R.RunnerNet, rh, Q, f):
    """Steady flow split with all cavities flowing at fill fraction f: equal pressure at the sprue."""
    paths, A = net.structure()
    m = len(net.cavities)

    def P(qa):
        pdp = net.path_dp(rh, paths, A, qa)
        return np.array([pdp[i] + net.cavities[i].load.p(f, qa[i]) for i in range(m)])

    p0 = float(np.mean(P(np.full(m, Q / m))))
    x0 = np.concatenate([np.full(m, 1.0 / m), [1.0]])

    def F(x):
        qa = np.abs(x[:m]) * Q
        return np.concatenate([(P(qa) - x[m] * p0) / p0, [(qa.sum() - Q) / Q]])

    s = root(F, x0, method="hybr", tol=1e-10)
    return np.abs(s.x[:m]) * Q, s.x[m] * p0, paths, A


def _node_pressures(net, rh, q_cav, p_root, A):
    qs = A @ q_cav
    p = {net.segs[0].parent: p_root}
    order = list(range(len(net.segs)))
    done = False
    while not done:                     # tree: parents before children
        done = True
        for i in order:
            s = net.segs[i]
            if s.parent in p and s.child not in p:
                p[s.child] = p[s.parent] - (net.seg_dp(rh, s, qs[i]) if qs[i] > 0 else 0.0)
                done = False
    return p


def clamp_force(d: Design, rh, q_cav, p_root, A, q_zero_full=None):
    """Lecture Ch6: F = sum(p_mean * projected area) at V/P switch-over. Cavity (strip, linear pressure drop from
    gate to flow front): p_mean = p_gate/2. Runners/gates: mean of end pressures x D*L (sprue excluded).
    A cavity that filled early is also taken at p_gate/2 (over-packing after it fills is not modelled)."""
    net = d.net
    p = _node_pressures(net, rh, q_cav, p_root, A)
    F = 0.0
    for i, c in enumerate(net.cavities):
        pg = p[c.node]
        F += (d.A_cavs[i] if d.A_cavs else d.A_cav) * d.phi(i) * pg
    for s in net.segs:
        if s.kind == "sprue":
            continue
        F += s.width() * s.L * 0.5 * (p[s.parent] + p[s.child])
    return F


def clamp_history(d: Design, rh, res, A) -> float:
    """Highest clamp force of a fill history [N]: at every time step the pressure field is summed over the projected
    area. A cavity that is still filling carries a linear pressure drop over its filled part (area f*A, mean
    p_gate/2); a cavity that is already full carries no flow, so the whole of its area is at the pressure of the
    junction that feeds it. Runners and gates: mean of the end pressures x width x length (sprue excluded). The
    width is the segment's current diameter: in the thermal state that is the molten core inside the frozen layer.
    No fitted factor; checked against the clamp force of 16 Moldflow runs (-5 ... +23 %)."""
    net = d.net
    V = np.array([c.V for c in net.cavities])
    Ac = [d.A_cavs[i] if d.A_cavs else d.A_cav for i in range(len(V))]
    f, t_prev, F_max = np.zeros(len(V)), 0.0, 0.0
    for t, pr, q in zip(res.t_hist, res.p_hist, res.q_hist):
        f = np.minimum(f + q * (t - t_prev) / V, 1.0)
        t_prev = t
        p = _node_pressures(net, rh, q, pr, A)
        F = sum(Ac[i] * (f[i] * d.phi(i) if q[i] > 0 else 1.0) * p[c.node] for i, c in enumerate(net.cavities))
        F += sum(s.width() * s.L * 0.5 * (p[s.parent] + p[s.child]) for s in net.segs if s.kind != "sprue")
        F_max = max(F_max, float(F))
    return F_max


def cooling_time(mat: Material, h):
    """Slab, both sides cooled (lecture): t = h^2/(pi^2 a) ln[(4/pi)(Tm-Tw)/(Te-Tw)]."""
    return h * h / (math.pi ** 2 * mat.alpha) * math.log(4 / math.pi * (mat.T_melt - mat.T_mold) / (mat.T_eject - mat.T_mold))


def _clamp_state(d: Design, rh, Q):
    """Clamp force of the lecture model: steady split at V/P with all cavities flowing, WITHOUT the gate entrance
    loss. The entrance correction was fitted to injection pressure only; with it the clamp force of the five
    Moldflow runs gets worse, so the clamp force keeps the original formulation and its own factor k_F."""
    net = d.net
    e, net.e_gate = net.e_gate, 0.0
    try:
        q1, p1, _, A = _split(net, rh, Q, VP)
        return clamp_force(d, rh, q1, p1, A)
    finally:
        net.e_gate = e


def evaluate(d: Design, mat: Material, mc: Machine, t_fill: float, full: bool = True, n_step: int = 200) -> dict:
    """full=True: time-stepping fill (fill_network, 'truth'). full=False: fast steady estimate for the optimizer.

    Injection pressure p_inj:
      mc.p_peak False (original model)  steady split at V/P with all cavities flowing
      mc.p_peak True  (corrected model) highest pressure of the fill history. Late in the fill only the last
                      cavities flow, so the whole flow rate goes through their runners and gates; this end-of-fill
                      peak is what Moldflow reports. The fast estimate cannot see it (it has no fill history), so
                      the optimizer scales the fast value with the ratio found by the full solution.
    Gate entrance loss: mc.e_gate (Bagley end correction) is passed to the network, see RunnerNet.seg_dp."""
    rh = mat.rheo()
    net = d.net
    net.e_gate = mc.e_gate
    Vc = net.cavity_volume()
    Q = Vc / t_fill
    if mc.thermal:
        return _evaluate_thermal(d, mat, mc, t_fill, full, n_step)
    if full:
        res = R.fill_network(net, rh, Q, n_step=n_step)
        q1, p1, _, A = _split(net, rh, Q, VP)
        F = _clamp_state(d, rh, Q) if mc.e_gate else clamp_force(d, rh, q1, p1, A)
        p_inj = float(res.p_inj) if mc.p_peak else float(p1)
        spread = res.spread
        gd = max(res.seg_gdot[i] for i, s in enumerate(net.segs) if s.kind == "gate")
        t_cav = res.t_cav
        fill = res
    else:
        fill = None
        q0, _, _, _ = _split(net, rh, Q, 0.5)
        q1, p1, _, A = _split(net, rh, Q, VP)
        t_i = np.array([c.V for c in d.net.cavities]) / q0     # fill time ~ V/q
        spread = float((t_i.max() - t_i.min()) / t_i.mean())
        p_inj = p1
        F = _clamp_state(d, rh, Q) if mc.e_gate else clamp_force(d, rh, q1, p1, A)
        gd = max(float(net.seg_tau_gdot(rh, s, float((A @ q1)[i]))[1])
                 for i, s in enumerate(net.segs) if s.kind == "gate")
        t_cav = t_i
    Vr = net.waste_volume()
    shot = Vc + Vr
    t_cool = cooling_time(mat, d.h_cool or d.h_part)
    cycle = t_fill + t_cool + mc.t_reset
    mass = shot * mat.rho_solid
    cost = (mass * mat.price + mc.rate_per_h / 3600 * cycle) / d.n_cav
    return dict(spread=spread, p_inj=p_inj, F=F, F_t=F / (1000 * G), gate_gdot=gd, V_runner=Vr, shot=shot,
                t_fill=t_fill, t_cool=t_cool, cycle=cycle, cost=cost, t_cav=np.asarray(t_cav), mass_g=mass * 1e3,
                fill=fill)


def _evaluate_thermal(d: Design, mat: Material, mc: Machine, t_fill: float, full: bool, n_step: int = 200) -> dict:
    """Thermal model (thermal.py). Flow rate = shot volume / actual fill time; segment temperatures and frozen layers
    are those of the end of fill, where the pressure peaks. Cavity fill times include the runner fill time, so the
    imbalance is on the total fill time, as Moldflow reports it. Clamp force: the pressure field of the fill history
    summed over the projected area (clamp_history), no factor. The fast estimate has no history (all cavities
    flowing at V/P), so the optimizer scales it with the ratio found by the full solution, as it does for pressure."""
    from .thermal import thermal_state
    rh = mat.rheo()
    net = d.net
    Vc, Vr = net.cavity_volume(), net.waste_volume()
    with thermal_state(d, mat, mc, t_fill) as st:
        Q = st.Q
        if full:
            fill = R.fill_network(net, rh, Q, n_step=n_step)
            p_inj = float(fill.p_inj)
            F = clamp_history(d, rh, fill, net.structure()[1])
            t_cav = np.asarray(fill.t_cav) + st.t_runner
            gd = max(fill.seg_gdot[i] for i, s in enumerate(net.segs) if s.kind == "gate")
        else:
            fill = None
            q0, _, _, _ = _split(net, rh, Q, 0.5)
            q1, p_inj, _, A = _split(net, rh, Q, VP)
            F = clamp_force(d, rh, q1, p_inj, A)
            t_cav = np.array([c.V for c in net.cavities]) / q0 + st.t_runner
            gd = max(float(net.seg_tau_gdot(rh, s, float((A @ q1)[i]))[1])
                     for i, s in enumerate(net.segs) if s.kind == "gate")
    spread = float((t_cav.max() - t_cav.min()) / t_cav.mean())
    shot = Vc + Vr
    t_cool = cooling_time(mat, d.h_cool or d.h_part)
    cycle = t_fill + t_cool + mc.t_reset
    mass = shot * mat.rho_solid
    cost = (mass * mat.price + mc.rate_per_h / 3600 * cycle) / d.n_cav
    return dict(spread=spread, p_inj=float(p_inj), F=F, F_t=F / (1000 * G), gate_gdot=gd, V_runner=Vr, shot=shot,
                t_fill=t_fill, t_cool=t_cool, cycle=cycle, cost=cost, t_cav=t_cav, mass_g=mass * 1e3, fill=fill,
                thermal=dict(Q=st.Q, t_total=st.t_total, t_runner=st.t_runner, T_seg=st.T_seg, T_cav=st.T_cav,
                             frozen=st.frozen))


def calibrate(mc: Machine, mat: Material, p_mf: float, F_mf_t: float, D_inner=2.33e-3, t_fill=1.0) -> Machine:
    """Set k_p, k_F from one Moldflow run of the 8-cavity fishbone (default: E1b, 12.484 MPa, 4.341 t)."""
    from .layouts import fishbone
    d = fishbone(8, mat); d.set({"branch1": D_inner})
    e = evaluate(d, mat, mc, t_fill, full=True)
    mc.k_F = F_mf_t / e["F_t"]
    mc.k_p = 1.0 if mc.p_peak else p_mf / e["p_inj"]      # the corrected model needs no pressure factor
    return mc


def table_row(name, d: Design, e: dict):
    s = d.get()
    sz = " ".join(f"{g}={1e3 * D:.2f}" for g, D in s.items())
    return (f"{name:28s} dt={100 * e['spread']:5.1f}%  p={e['p_inj'] / 1e6:5.2f} MPa  F={e['F_t']:5.2f} t  "
            f"Vr={e['V_runner'] * 1e6:5.2f} cm3  gate={e['gate_gdot']:7.0f} 1/s  tf={e['t_fill']:.2f} s  "
            f"cost={1e3 * e['cost']:.2f}/1000  | {sz}")
