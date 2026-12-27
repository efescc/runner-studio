"""Project = every input of one study, kept as plain numbers in the units the user types (mm, MPa, t, s).

The GUI edits a Project, saves it as JSON, and calls build() / analyse() / run_optimize().
Nothing here imports Qt, so the same functions work from a script or a notebook.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field, fields

import numpy as np

from . import custom as CU
from . import layouts as LY
from .model import G, VP, Machine, Material, _node_pressures, _split, calibrate, cooling_time, evaluate
from .optimize import Limits, optimize, violations
from .solver import runnernet as R

# ----------------------------------------------------------------------------- layout catalogue
LAYOUT_INFO = {
    "fishbone": dict(title="Fishbone", note="Fed from the center, naturally unbalanced.",
                     n=[4, 8, 12, 16], geo=["first", "pitch", "L_branch"]),
    "H": dict(title="H (naturally balanced)", note="All paths are equal, naturally balanced.",
              n=[4, 8, 16], geo=["first", "pitch", "L_branch"]),
    "end-fed": dict(title="End-fed (series)", note="Sprue at one end. The hardest layout to balance.",
                    n=[2, 4, 6, 8, 10, 12], geo=["first", "pitch", "L_branch"]),
    "radial": dict(title="Radial / star", note="Arms of equal length, the shortest path.",
                   n=[2, 3, 4, 6, 8, 10, 12, 16], geo=["R_min", "gap"]),
    "custom": dict(title="Custom system (draw / import)", note="Define nodes, segments and cavities yourself or "
                   "import them from STEP/STL/DXF, in the System editor tab.", n=[], geo=[]),
    "hybrid": dict(title="H + fishbone hybrid", note="An H feeds 4 sub-centers, each with a small fishbone.",
                   n=[16, 24], geo=["first", "pitch", "L_branch", "a"]),
}

GEO_LABELS = {"first": "Distance to first station [mm]", "pitch": "Station pitch [mm]",
              "L_branch": "Branch length [mm]", "R_min": "Smallest radius [mm]", "gap": "Gap between cavities [mm]",
              "a": "H step length [mm]"}

OLD_MATERIAL_NAMES = {"PP (ders notu, 230 °C)": "PP, generic, 230 °C only",
                      "PP (lecture notes, 230 °C)": "PP, generic, 230 °C only",
                      "PP, Generic (Moldflow Adviser)": "PP, generic"}
PP_LECTURE = dict(name="PP, generic, 230 °C only", m=4300.0, n=0.38, rho=900.0, alpha=8.0e-8, T_melt=230.0,
                  T_mold=40.0, T_eject=93.0, gdot_max=1.0e5, price=1.5, model="power", cross=None, source="")


@dataclass
class Project:
    name: str = "New study"
    layout: str = "fishbone"
    n_cav: int = 8
    # cavity strip (W x L x H) [mm]
    cav_W: float = 20.0
    cav_L: float = 40.0
    cav_H: float = 2.0
    # cavity shape (cavity.py); the fields below are used by the shapes that need them
    cav_shape: str = "plate"            # plate | plate_side | disk | stepped | holed | general
    cav_D: float = 30.0                 # disk diameter
    cav_H2: float = 1.0                 # stepped plate: thickness of the far zone
    cav_L2: float = 20.0                # stepped plate: length of the far zone
    cav_hole_D: float = 5.0             # holed plate: hole diameter
    cav_hole_x: float = 20.0            # holed plate: hole center, measured from the gate
    cav_V: float = 1.6                  # general part: volume [cm3]
    cav_A: float = 8.0                  # general part: projected area [cm2]
    # layout geometry [mm]
    first: float = 30.0
    pitch: float = 60.0
    L_branch: float = 15.0
    L_gate: float = 1.5
    gate_shape: str = "round"           # gate cross-section: "round" | "rect" | "half"
    gate_W: float = 3.0                 # rectangular gate: width [mm]; the gate size in the table is then its thickness
    gate_D_in: float = 0.0              # tapered (conical) gates: diameter at the runner end [mm]; 0 = straight gate
    R_min: float = 30.0
    gap: float = 5.0
    a: float = 7.5
    sprue_D: float = 6.0
    sprue_L: float = 25.0
    # material
    mat: dict = field(default_factory=lambda: dict(PP_LECTURE))
    # process / machine
    t_fill: float = 1.0
    F_max: float | None = None          # t
    p_max: float | None = None          # MPa
    shot_max: float | None = None       # cm3
    rate_per_h: float = 30.0
    t_reset: float = 8.4
    # calibration to one Moldflow run (8-cavity fishbone, inner branch 2.33 mm = E1b)
    calibrate: bool = False             # kept only so that old study files load; no longer used
    cal_p: float = 12.484               # MPa
    cal_F: float = 4.341                # t
    # model correction against Moldflow (replaces the pressure factor k_p when on)
    correction: bool = True             # end-of-fill pressure + gate entrance (Bagley) loss
    e_gate: float = 22.5                # Bagley end correction, fitted to five Moldflow runs (Dec 2026)
    # thermal model (thermal.py): real flow rate + melt cooling + frozen layer; uses its own, smaller gate loss
    thermal: bool = False
    e_th: float = 3.5                   # gate end correction with the thermal model (22 Moldflow runs, Generic PP)
    T_noflow: float = 130.0             # no-flow temperature of the frozen layer [degC]
    t_ratio: float = 1.17               # actual / set fill time
    gate_freeze: float = 0.7            # share of the frozen layer that also forms in the gates (thermal model)
    clamp_margin: float = 0.0           # safety margin on the clamp force against the machine limit [%]
    # optimization
    objective: str = "volume"           # volume | cost
    free_tfill: bool = False
    free_sprue: bool = False
    spread: float = 2.0                 # %
    freeze_rule: bool = True
    gate_lo: float = 0.4
    gate_hi: float = 1.0
    gate_min: float = 1.2               # smallest gate diameter the optimizer may choose [mm] (model is sensitive below)
    D_runner_max: float = 10.0
    step_runner: float = 0.5
    step_gate: float = 0.05
    ratio_max: float = 2.0
    # diameters per group [mm]; groups not listed keep the layout defaults
    diameters: dict = field(default_factory=dict)
    # optimization: groups whose diameter stays as entered
    fixed_groups: list = field(default_factory=list)
    # design wizard (wizard.py): usable area of the mold plate and spacing [mm]
    plate_W: float = 300.0
    plate_H: float = 300.0
    plate_gap: float = 10.0
    plate_edge: float = 10.0
    # user-defined system (layout == "custom"), see me455/custom.py
    custom: dict = field(default_factory=lambda: CU.empty())

    # ---- persistence
    def to_json(self) -> str:
        return json.dumps(asdict(self), indent=2, ensure_ascii=False)

    @classmethod
    def from_json(cls, text: str) -> "Project":
        raw = json.loads(text)
        known = {f.name for f in fields(cls)}
        p = cls(**{k: v for k, v in raw.items() if k in known})
        p.mat = {**PP_LECTURE, **p.mat}
        p.mat["name"] = OLD_MATERIAL_NAMES.get(p.mat["name"], p.mat["name"])     # files of earlier versions
        if p.name == "Yeni çalışma":
            p.name = "New study"
        return p

    # ---- model objects
    def material(self) -> Material:
        m = self.mat
        mat = Material(name=m["name"], m=m["m"], n=m["n"], rho_solid=m["rho"], alpha=m["alpha"],
                       T_melt=m["T_melt"], T_mold=m["T_mold"], T_eject=m["T_eject"], gdot_max=m["gdot_max"],
                       price=m["price"], model=m.get("model") or "power", cross=m.get("cross"))
        if mat.model == "cross_wlf":
            # m, n of the fitted power law, for information and for anything that still wants a power law
            from .rheology import CrossWLF
            mat.m, mat.n = CrossWLF.from_dict(mat.cross).power_law(mat.T_melt)
        return mat

    def machine(self) -> Machine:
        mc = Machine(rate_per_h=self.rate_per_h, t_reset=self.t_reset)
        if self.correction:
            mc.e_gate, mc.p_peak = float(self.e_gate), True
        if self.thermal:                # thermal model: no pressure or clamp factor, own gate loss
            mc.thermal, mc.p_peak, mc.k_p, mc.k_F = True, True, 1.0, 1.0
            mc.e_gate, mc.T_noflow, mc.t_ratio = float(self.e_th), float(self.T_noflow), float(self.t_ratio)
            mc.gate_freeze = float(self.gate_freeze)
        mc.F_margin = float(self.clamp_margin) / 100.0
        mc.F_max_t = self.F_max or None
        mc.p_max = self.p_max * 1e6 if self.p_max else None
        mc.shot_max = self.shot_max * 1e-6 if self.shot_max else None
        return mc

    def limits(self) -> Limits:
        return Limits(spread=self.spread / 100, freeze_rule=self.freeze_rule, gate_rule=(self.gate_lo, self.gate_hi), gate_min=self.gate_min * 1e-3,
                      D_runner_max=self.D_runner_max * 1e-3, step_runner=self.step_runner * 1e-3,
                      step_gate=self.step_gate * 1e-3, ratio_max=self.ratio_max)

    def shape(self):
        from . import cavity
        return cavity.make(dict(shape=self.cav_shape, W=self.cav_W, L=self.cav_L, H=self.cav_H, D=self.cav_D,
                                H2=self.cav_H2, L2=self.cav_L2, hole_D=self.cav_hole_D, hole_x=self.cav_hole_x,
                                V=self.cav_V, A=self.cav_A))

    def build(self, mat: Material | None = None, apply_diameters: bool = True):
        """Design with the layout defaults, then the user's group diameters on top."""
        mat = mat or self.material()
        mm = 1e-3
        sh = self.shape()
        kw = dict(cav=(sh.bw * mm, sh.bl * mm, sh.H_gate), sprue=(self.sprue_D * mm, self.sprue_L * mm),
                  free_sprue=self.free_sprue, L_gate=self.L_gate * mm, shape=sh)
        lay = self.layout
        if lay == "custom":
            kw.pop("shape")
            d = CU.build(self.custom, mat, sprue=kw["sprue"], free_sprue=self.free_sprue,
                         label=f"Custom system, {len(self.custom['cavs'])} cavities")
            if apply_diameters:
                d.set({g: v * mm for g, v in self.diameters.items() if g in d.groups})
            return self._taper(d)
        if lay == "radial":
            d = LY.radial(self.n_cav, mat, R_min=self.R_min * mm, gap=self.gap * mm, **kw)
        else:
            kw.update(first=self.first * mm, pitch=self.pitch * mm, L_branch=self.L_branch * mm)
            if lay == "hybrid":
                d = LY.hybrid(self.n_cav, mat, a=self.a * mm, **kw)
            else:
                d = LY.LAYOUTS[lay](self.n_cav, mat, **kw)
        d.label = f"{LAYOUT_INFO[lay]['title']}, {self.n_cav} cavities"
        d.A_cav, d.h_part, d.h_cool, d.W, d.L_flow = sh.A, sh.H_gate, sh.H_max, sh.W_eq, sh.L_flow
        d.cav_phi, d.shapes = [sh.phi(mat.n)] * d.n_cav, {"*": sh}
        if apply_diameters:
            d.set({g: v * mm for g, v in self.diameters.items() if g in d.groups})
        return self._taper(d)

    def _taper(self, d):
        """Conical gates: the group diameter is the narrow end at the cavity, gate_D_in the wide end at the runner.
        The solver integrates wall friction over the cone and takes the entrance loss at the narrow end."""
        d.gate_shape = self.gate_shape if self.gate_shape in ("rect", "half") else "round"
        if d.gate_shape != "round":
            from .solver.sections import Half, Rect
            for s in d.net.segs:
                if s.kind == "gate" and s.w is None:
                    if d.gate_shape == "rect":
                        s.sec, s.dim = Rect(self.gate_W * 1e-3, s.D), "H"
                    else:
                        s.sec, s.dim = Half(0.5 * s.D), "D"
        elif self.gate_D_in and self.gate_D_in > 0:
            for s in d.net.segs:
                if s.kind == "gate" and s.w is None:
                    s.D_end = self.gate_D_in * 1e-3
        return d


# ----------------------------------------------------------------------------- analysis
def analyse(p: Project, d=None) -> dict:
    """Full evaluation of the current design plus everything the GUI plots."""
    mat, mc = p.material(), p.machine()
    d = d or p.build(mat)
    e = evaluate(d, mat, mc, p.t_fill, full=True)
    return _extras(p, d, mat, mc, e, p.t_fill)


def _extras_body(p, d, mat, mc, e, t_fill, st=None, viol=None):
    net = d.net
    net.e_gate = mc.e_gate
    rh = mat.rheo()
    Q = st.Q if st else net.cavity_volume() / t_fill
    t0 = st.t_runner if st else 0.0                 # thermal model: times count from the start of injection
    res = e.get("fill") or R.fill_network(net, rh, Q, n_step=200)
    V = np.array([c.V for c in net.cavities])
    dt = np.diff(np.concatenate([[0.0], res.t_hist]))
    frac = np.cumsum(res.q_hist * dt[:, None], axis=0) / V
    t_h = np.concatenate([[0.0], res.t_hist]) + t0
    frac = np.vstack([np.zeros(len(V)), np.minimum(frac, 1.0)])
    p_h = np.concatenate([[res.p_hist[0]], res.p_hist])

    q1, p1, paths, A = _split(net, rh, Q, VP)
    if mc.p_peak:
        # pressure budget at the moment of highest pressure (end of fill). Cavities that are already full carry
        # no flow: the pressure left after the runners they share with flowing cavities is shown as "cavity".
        k = int(np.argmax(res.p_hist))
        qb, fb, p_tot = res.q_hist[k], frac[k], float(res.p_hist[k])
        when = float(t_h[k])
    else:
        # original model: steady split at V/P with all cavities flowing
        qb, fb, p_tot, when = q1, np.full(len(V), VP), float(p1), VP * t_fill
    qs = A @ qb
    seg_dp = np.array([net.seg_dp(rh, s, qs[i]) if qs[i] > 0 else 0.0 for i, s in enumerate(net.segs)])
    budget = []
    for i, c in enumerate(net.cavities):
        parts = dict(sprue=0.0, runner=0.0, gate=0.0)
        for j in paths[i]:
            parts[net.segs[j].kind] += seg_dp[j]
        if qb[i] > 0:
            parts["cavity"] = float(c.load.p(fb[i], qb[i]))
        else:
            parts["cavity"], parts["held"] = 0.0, max(p_tot - sum(parts.values()), 0.0)
        budget.append({k_: v * mc.k_p for k_, v in parts.items()})
    # segment table: flow, pressure drop and wall shear rate at the largest flow each segment sees during the fill
    qm = res.seg_q if mc.p_peak else A @ q1
    group_of = {nm: g for g, nms in d.groups.items() for nm in nms}
    segs = []
    for i, s in enumerate(net.segs):
        q_i = max(float(qm[i]), 1e-30)
        tau, gd = net.seg_tau_gdot(rh, s, q_i)
        segs.append(dict(name=s.name, group=group_of.get(s.name, "-"), kind=s.kind, L=s.L * 1e3,
                         D=(st.D0[s.name] if st else s.D) * 1e3, T=(st.T_seg[s.name] if st else mat.T_melt),
                         q=q_i * 1e6, dp=net.seg_dp(rh, s, q_i) * mc.k_p / 1e6, gdot=gd))
    e = dict(e)
    e.update(p_cal=mc.k_p * e["p_inj"], F_cal=mc.k_F * e["F_t"], k_p=mc.k_p, k_F=mc.k_F, corrected=mc.p_peak,
             e_gate=mc.e_gate, budget_t=when, is_thermal=bool(st),
             cav_names=[c.name for c in net.cavities], cav_V=V, hist_t=t_h, hist_f=frac, hist_p=p_h * mc.k_p,
             budget=budget, segs=segs, q_vp=q1,
             viol=viol if viol is not None else violations(e, d, mat, mc, p.limits()))
    return e


GATE_TESTED = 1.2e-3     # below this gate diameter the model is sensitive to the frozen layer in the gate


def _extras(p, d, mat, mc, e, t_fill):
    if mc.thermal:
        from .thermal import thermal_state
        viol = violations(e, d, mat, mc, p.limits())      # size rules are checked on the nominal diameters
        with thermal_state(d, mat, mc, t_fill) as st:
            e = _extras_body(p, d, mat, mc, e, t_fill, st, viol)
    else:
        e = _extras_body(p, d, mat, mc, e, t_fill)
    small = sorted({round(s.D * 1e3, 2) for s in d.net.segs
                    if s.kind == "gate" and s.w is None and s.sec is None and s.D < GATE_TESTED - 1e-9})
    e["warnings"] = ([f"Gate Ø {', '.join(f'{x:g}' for x in small)} mm is below {GATE_TESTED * 1e3:g} mm: in gates this small the "
                      f"result depends strongly on how much of the gate freezes (pressure ±25 % at 0.8 mm), and the "
                      f"model has been checked against a full flow simulation at one such design only. Treat the numbers as a rough guide."]
                     if small else [])
    return dict(design=d, result=e, project=p)


def run_optimize(p: Project, n_starts: int | None = None) -> dict:
    mat, mc = p.material(), p.machine()
    d = p.build(mat)
    fixed = [g for g in p.fixed_groups if g in d.groups]
    if len(fixed) == len(d.groups):
        raise ValueError("Every diameter is marked as fixed; nothing is left to optimize.")
    for g in fixed:                                   # fixed groups leave the variable list, sizes stay
        d.groups.pop(g)
        d.kind.pop(g)
    r = optimize(d, mat, mc, p.limits(), objective=p.objective, t_fill=None if p.free_tfill else p.t_fill,
                 n_starts=n_starts or (3 if p.n_cav <= 8 else 1))
    out = _extras(p, r["design"], mat, mc, r["result"], r["t_fill"])
    out.update(opt=r)
    return out


def summary_rows(e: dict) -> list:
    """(label, value, unit) rows used by the GUI cards, the CSV export and the comparison table."""
    return [("Imbalance", 100 * e["spread"], "%"), ("Injection pressure", e["p_cal"] / 1e6, "MPa"),
            ("Clamp force", e["F_cal"], "t"), ("Runner volume", e["V_runner"] * 1e6, "cm³"),
            ("Shot volume", e["shot"] * 1e6, "cm³"), ("Gate shear rate", e["gate_gdot"] / 1e3, "10³ 1/s"),
            ("Fill time", e["t_fill"], "s"), ("Cooling time", e["t_cool"], "s"), ("Cycle time", e["cycle"], "s"),
            ("Cost per 1000 parts", 1e3 * e["cost"], "units")]
