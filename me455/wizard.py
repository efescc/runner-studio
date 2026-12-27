"""Design wizard: from a part, a mold plate and a machine to runner-system proposals.

Two layers.

Scan      Every ready layout and cavity count is placed on the plate with a spacing derived from the footprint of the
          part. Candidates that fit are sized by rule and calculated once (screening). The most promising ones are
          then optimized (diameters of runners and gates) and checked against the limits of the machine.
Advisor   For candidates that fail, the wizard works out which limit fails and by how much, then tries small changes
          one at a time and in pairs: gate on the other edge, thicker wall, other melt / mold temperature, other
          fill time, tighter spacing. Every change is calculated with the model, so each piece of advice comes
          with the numbers it would give. Changes that touch the part itself are marked: they need the consent of
          the part designer.

Everything here works on copies of the Project; the user's project changes only when a proposal is applied.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field

from .model import evaluate
from .optimize import _bounds, violations
from .project import LAYOUT_INFO, Project, run_optimize

HARD = ("injection pressure", "clamp force", "shot volume", "gate shear rate")
UNIT = {"injection pressure": "MPa", "clamp force": "t", "shot volume": "cm³", "gate shear rate": "1/s",
        "imbalance": "%"}
N_SCREEN = 60          # time steps of the screening calculation (the final check uses 200)


class Cancelled(Exception):
    pass


@dataclass
class Advice:
    text: str                      # the sentence shown to the user
    changes: list                  # short labels of the changes
    part_change: bool              # True: the part itself changes
    project: Project | None = None
    res: dict | None = None
    feasible: bool = False
    confirmed: bool = False        # True: checked by a full optimization


@dataclass
class Proposal:
    layout: str
    n: int
    project: Project
    title: str
    changes: list = field(default_factory=list)       # changes the wizard made to make it fit the plate
    part_change: bool = False
    box: tuple = (0.0, 0.0)                           # space the layout needs [mm]
    fits: bool = True
    res: dict | None = None                           # numbers of the last calculation
    viol: dict = field(default_factory=dict)
    optimized: bool = False
    feasible: bool = False
    status: str = ""
    advice: list = field(default_factory=list)

    @property
    def worst(self):
        """Largest relative violation of a machine / material limit (screening: sizes and balance ignored)."""
        v = [self.viol.get(k, -1.0) for k in HARD]
        if self.optimized:
            v.append(self.viol.get("imbalance", -1.0))
        return max(v) if v else -1.0


# ----------------------------------------------------------------------------- geometry
def place(p: Project, layout: str, n: int, gap: float) -> None:
    """Set the layout dimensions of project p from the footprint of its part and the steel gap between cavities."""
    sh = p.shape()
    p.layout, p.n_cav, p.diameters, p.fixed_groups = layout, n, {}, []
    p.pitch = sh.bw + gap
    p.first = p.pitch / 2 if layout != "end-fed" else sh.bw / 2 + gap
    p.L_branch = max(gap / 2, 4.0)
    if layout == "H":
        levels = int(math.log2(max(n // 4, 1))) + 1
        p.L_branch = max(gap / 2, 7.5 * levels)
    if layout == "hybrid":
        p.a, p.L_branch = 7.5, max(gap / 2, 15.0)
    p.R_min, p.gap = max(gap, 10.0), gap


def footprint(d, W0, L0):
    """Bounding box (width, height) [mm] of runners and cavities in the parting plane."""
    xs, ys = [0.0], [0.0]
    for x0, y0, x1, y1 in d.xy.values():
        xs += [x0, x1]
        ys += [y0, y1]
    for c, v in d.cav_xy.items():
        x, y, sy = v[:3]
        ang = math.radians(v[3] if len(v) > 3 else 90 * sy)
        sh = d.shapes.get(c) or d.shapes.get("*")
        W, L = (sh.bw, sh.bl) if sh else d.cav_dims.get(c, (W0, L0))
        ux, uy = math.cos(ang), math.sin(ang)
        for a, b in ((W / 2, 0), (-W / 2, 0), (W / 2, L), (-W / 2, L)):
            xs.append(x - a * uy + b * ux)
            ys.append(y + a * ux + b * uy)
    return max(xs) - min(xs), max(ys) - min(ys)


def _fits(box, plate, edge):
    w, h = box[0] + 2 * edge, box[1] + 2 * edge
    return (w <= plate[0] + 1e-9 and h <= plate[1] + 1e-9) or (w <= plate[1] + 1e-9 and h <= plate[0] + 1e-9)


# ----------------------------------------------------------------------------- sizing and calculation
def rule_sizes(p: Project) -> None:
    """First sizes by rule of thumb: runners 1 mm above their smallest allowed diameter, gates at 0.6 x wall."""
    d = p.build(apply_diameters=False)
    lim = p.limits()
    b = _bounds(d, lim)
    out = {}
    for g, k in d.kind.items():
        lo, hi = b[g]
        if k == "gate":
            D = min(max(0.6 * d.h_part, lo), hi)
            D = round(D / lim.step_gate) * lim.step_gate
        else:
            D = min(math.ceil((lo + 1.0e-3) / lim.step_runner - 1e-9) * lim.step_runner, hi)
        out[g] = round(D * 1e3, 4)
    p.diameters = out


def clip_sizes(p: Project) -> None:
    """Bring the stored diameters back inside the size rules (they move when the wall thickness changes)."""
    d = p.build(apply_diameters=False)
    lim = p.limits()
    b = _bounds(d, lim)
    for g, D in list(p.diameters.items()):
        if g not in b:
            p.diameters.pop(g)
            continue
        lo, hi = b[g]
        st = lim.step_gate if d.kind[g] == "gate" else lim.step_runner
        lo_s, hi_s = math.ceil(lo / st - 1e-9) * st, math.floor(hi / st + 1e-9) * st
        p.diameters[g] = round(min(max(D * 1e-3, lo_s), hi_s) * 1e3, 4)


def _numbers(p, d, e, mc):
    return dict(p=mc.k_p * e["p_inj"] / 1e6, F=mc.k_F * e["F_t"], spread=100 * e["spread"],
                gdot=e["gate_gdot"], V_runner=e["V_runner"] * 1e6, shot=e["shot"] * 1e6, cost=1e3 * e["cost"],
                cycle=e["cycle"], t_cool=e["t_cool"], n=d.n_cav, t_fill=e["t_fill"],
                scrap=100 * e["V_runner"] / e["shot"], per_hour=3600.0 / e["cycle"] * d.n_cav)


def screen(p: Project):
    """One full calculation with the sizes stored in p (no optimization). Returns (numbers, violations)."""
    mat, mc = p.material(), p.machine()
    d = p.build(mat)
    e = evaluate(d, mat, mc, p.t_fill, full=True, n_step=N_SCREEN)
    return _numbers(p, d, e, mc), violations(e, d, mat, mc, p.limits())


def optimize(p: Project):
    """Optimize the diameters of p; the optimum is written back into p. Returns (numbers, violations, feasible)."""
    out = run_optimize(p, n_starts=1)
    r = out["opt"]
    p.diameters = {g: round(D * 1e3, 4) for g, D in r["sizes"].items()}
    p.fixed_groups = []
    if p.free_tfill:
        p.t_fill = float(r["t_fill"])
    e = out["result"]
    return _numbers(p, r["design"], e, p.machine()), dict(e["viol"]), bool(r["feasible"])


def _limit_value(p: Project, key):
    return {"injection pressure": p.p_max, "clamp force": p.F_max, "shot volume": p.shot_max,
            "gate shear rate": p.mat["gdot_max"], "imbalance": p.spread}.get(key)


def _value(res, key, p=None):
    v = {"injection pressure": res["p"], "clamp force": res["F"], "shot volume": res["shot"],
         "gate shear rate": res["gdot"], "imbalance": res["spread"]}[key]
    if key == "clamp force" and p is not None and p.clamp_margin:
        v *= 1 + p.clamp_margin / 100
    return v


def _fmt(key, v):
    if key == "gate shear rate":
        return f"{v:,.0f} 1/s".replace(",", " ")
    return f"{v:.2f} {UNIT[key]}" if key != "imbalance" else f"{v:.1f} %"


def diagnose(pr: Proposal) -> list:
    """Sentences that say which limits fail and by how much."""
    out = []
    keys = HARD + (("imbalance",) if pr.optimized else ())
    for k in keys:
        v = pr.viol.get(k)
        if v is not None and v > 1e-3:
            lim = _limit_value(pr.project, k)
            out.append(f"{k} is {_fmt(k, _value(pr.res, k, pr.project))} against a limit of {_fmt(k, lim)} "
                       f"({100 * v:.0f} % over)")
    return out


# ----------------------------------------------------------------------------- remedies
def remedies(p: Project, gap: float) -> list:
    """Small changes to try on a failing design: (label, sentence, changed project, part_change)."""
    out = []

    def add(label, text, part, fn, replace=False):
        q = copy.deepcopy(p)
        fn(q)
        if replace:
            sizes = dict(q.diameters)
            place(q, q.layout, q.n_cav, q.gap)
            q.diameters = sizes
        try:
            clip_sizes(q)
        except Exception:                                    # noqa: BLE001 - a change that gives no valid part
            return
        out.append((label, text, q, part))

    sh = p.cav_shape
    if sh in ("plate", "plate_side"):
        other = "plate_side" if sh == "plate" else "plate"
        a, b = (p.cav_L, p.cav_W) if sh == "plate" else (p.cav_W, p.cav_L)
        if abs(a - b) > 1e-6:
            add("gate edge", f"move the gate to the {'long' if sh == 'plate' else 'short'} edge of the plate "
                             f"(flow length {a:g} → {b:g} mm)", False,
                lambda q: setattr(q, "cav_shape", other), replace=True)
    if sh == "stepped" and p.cav_H < p.cav_H2:
        def flip(q):
            q.cav_H, q.cav_H2, q.cav_L2 = q.cav_H2, q.cav_H, q.cav_L - q.cav_L2
        add("gate at thick end", "gate the part at its thick end, so that the melt flows from thick to thin", False, flip)
    for dH in (0.2, 0.5):
        def thicker(q, dH=dH):
            if q.cav_shape == "general":
                H = q.cav_V / q.cav_A * 10.0                    # cm3 / cm2 -> cm -> mm
                q.cav_V *= (H + dH) / H
            else:
                q.cav_H += dH
                if q.cav_shape == "stepped":
                    q.cav_H2 += dH
        add(f"wall +{dH:g} mm", f"make the wall {dH:g} mm thicker", True, thicker)
    for dT in (20.0,):
        add(f"melt +{dT:g} °C", f"raise the melt temperature from {p.mat['T_melt']:g} to {p.mat['T_melt'] + dT:g} °C",
            False, lambda q, dT=dT: q.mat.__setitem__("T_melt", q.mat["T_melt"] + dT))
        add(f"mold +{dT:g} °C", f"raise the mold temperature from {p.mat['T_mold']:g} to {p.mat['T_mold'] + dT:g} °C",
            False, lambda q, dT=dT: q.mat.__setitem__("T_mold", q.mat["T_mold"] + dT))
    for f in (0.5, 1.5, 2.0):
        add(f"fill time ×{f:g}", f"{'shorten' if f < 1 else 'lengthen'} the fill time from {p.t_fill:g} to "
                                 f"{p.t_fill * f:.2f} s", False, lambda q, f=f: setattr(q, "t_fill", q.t_fill * f))
    if p.gap > 6.0:
        g2 = max(6.0, round(0.6 * p.gap, 1))
        add("tighter spacing", f"reduce the steel between cavities from {p.gap:g} to {g2:g} mm (shorter runners)",
            False, lambda q: setattr(q, "gap", g2), replace=True)
    return out


def _gain(viol_old, viol_new):
    """How much of the worst violation a change removes (positive = better)."""
    w0 = max(viol_old.get(k, -1.0) for k in HARD)
    w1 = max(viol_new.get(k, -1.0) for k in HARD)
    return w0 - w1, w1


def advise(pr: Proposal, gap, tick, confirm=True) -> None:
    """Fill pr.advice: single changes first, pairs of the most effective ones if no single change is enough."""
    base = pr.project
    tried = []
    for label, text, q, part in remedies(base, gap):
        tick(f"advisor: {pr.title}: {label}")
        try:
            res, viol = screen(q)
        except Exception:                                    # noqa: BLE001
            continue
        gain, worst = _gain(pr.viol, viol)
        tried.append(dict(label=label, text=text, q=q, part=part, res=res, viol=viol, gain=gain, worst=worst))
    tried.sort(key=lambda t: (t["worst"] > 1e-3, t["part"], t["worst"]))
    fixes = [t for t in tried if t["worst"] <= 1e-3]
    if not fixes:                                            # pairs of the three most effective single changes
        best = sorted([t for t in tried if t["gain"] > 0.01], key=lambda t: -t["gain"])[:3]
        for i, a in enumerate(best):
            for b in best[i + 1:]:
                if a["label"].split()[0] == b["label"].split()[0]:
                    continue
                tick(f"advisor: {pr.title}: {a['label']} + {b['label']}")
                q = None
                for label, text, qq, part in remedies(a["q"], gap):
                    if label == b["label"]:
                        q = qq
                if q is None:
                    continue
                try:
                    res, viol = screen(q)
                except Exception:                            # noqa: BLE001
                    continue
                gain, worst = _gain(pr.viol, viol)
                t = dict(label=f"{a['label']} + {b['label']}", text=f"{a['text']} and {b['text']}", q=q, pair=True,
                         part=a["part"] or b["part"], res=res, viol=viol, gain=gain, worst=worst)
                tried.append(t)
                if worst <= 1e-3:
                    fixes.append(t)
        fixes.sort(key=lambda t: (t["part"], t["worst"]))
    done = 0
    for t in fixes[:3]:
        adv = Advice(text="", changes=[t["label"]], part_change=t["part"], project=t["q"], res=t["res"],
                     feasible=True)
        if confirm and done < 1:                             # confirm the best fix with a full optimization
            tick(f"advisor: optimizing {pr.title} with {t['label']}")
            try:
                res, viol, ok = optimize(t["q"])
                adv.res, adv.feasible, adv.confirmed = res, ok, True
                done += 1
            except Exception:                                # noqa: BLE001
                pass
        r = adv.res
        state = ("confirmed by a full optimization" if adv.confirmed and adv.feasible else
                 "not confirmed: after optimization a limit still fails" if adv.confirmed else
                 "screening result, not yet optimized")
        adv.text = (f"{t['text'][0].upper()}{t['text'][1:]}: pressure {r['p']:.1f} MPa, clamp force {r['F']:.2f} t, "
                    f"shot {r['shot']:.1f} cm³, cost {r['cost']:.2f} per 1000 parts ({state})."
                    + (" This changes the part and needs the consent of the part designer." if t["part"] else ""))
        pr.advice.append(adv)
    if not fixes:
        helpers = sorted([t for t in tried if t["gain"] > 0.01], key=lambda t: -t["gain"])[:3]
        for t in helpers:
            pr.advice.append(Advice(
                text=(f"{t['text'][0].upper()}{t['text'][1:]} "
                      f"{'help but are not enough even together' if t.get('pair') else 'helps but is not enough on its own'}"
                      f": the worst limit "
                      f"is then {100 * t['worst']:.0f} % over (now {100 * pr.worst:.0f} %)."
                      + (" This changes the part." if t["part"] else "")),
                changes=[t["label"]], part_change=t["part"], project=t["q"], res=t["res"], feasible=False))
        if not helpers:
            pr.advice.append(Advice(text="None of the small changes brings this design inside the limits; fewer "
                                         "cavities or a larger machine are needed.", changes=[], part_change=False))


# ----------------------------------------------------------------------------- the wizard
def run(base: Project, plate=(300.0, 300.0), gap=10.0, edge=10.0, n_min=2, n_max=16, layouts=None, top_k=3,
        depth="full", progress=None, cancelled=None) -> dict:
    """base: project that carries the part, material, process, machine limits, rules and model settings.
    plate: usable width and height of the mold plate [mm]; gap: steel between neighboring cavities [mm];
    edge: free margin to the plate edge [mm]. depth: 'quick' = screening only, 'full' = optimize the best top_k and
    run the advisor. Returns dict(proposals, summary)."""
    layouts = layouts or [k for k in LAYOUT_INFO if k != "custom"]
    steps = [0]

    def tick(msg):
        steps[0] += 1
        if cancelled and cancelled():
            raise Cancelled()
        if progress:
            progress(steps[0], msg)

    props, misfit = [], []
    for lay in layouts:
        for n in LAYOUT_INFO[lay]["n"]:
            if not n_min <= n <= n_max:
                continue
            variants = [([], None)]
            if base.cav_shape in ("plate", "plate_side"):
                other = "plate_side" if base.cav_shape == "plate" else "plate"
                variants.append((["gate on the other edge of the plate (cavities turned by 90°)"], other))
            g2 = max(6.0, round(0.6 * gap, 1))
            found = False
            for changes, shape in variants:
                for gp in ([gap, g2] if g2 < gap else [gap]):
                    q = copy.deepcopy(base)
                    if shape:
                        q.cav_shape = shape
                    place(q, lay, n, gp)
                    try:
                        d = q.build(apply_diameters=False)
                    except Exception:                        # noqa: BLE001
                        continue
                    box = footprint(d, q.cav_W, q.cav_L)
                    ch = list(changes) + ([f"steel between cavities reduced from {gap:g} to {gp:g} mm"] if gp < gap else [])
                    if _fits(box, plate, edge):
                        title = f"{LAYOUT_INFO[lay]['title'].split(' (')[0]}, {n} cavities"
                        props.append(Proposal(lay, n, q, title, changes=ch, box=box))
                        found = True
                        break
                    if not ch:
                        first_box = box
                if found:
                    break
            if not found:
                misfit.append((lay, n, first_box))

    summary = []
    n_all = len(props) + len(misfit)
    summary.append(f"{n_all} combinations of layout and cavity count were placed on the {plate[0]:g} × {plate[1]:g} mm "
                   f"plate; {len(props)} of them fit" + (f", {sum(1 for p_ in props if p_.changes)} only after a "
                   f"change of spacing or gate edge." if any(p_.changes for p_ in props) else "."))
    if misfit:
        big = sorted(misfit, key=lambda m: m[1])[:4]
        summary.append("Too large for the plate: " + "; ".join(
            f"{LAYOUT_INFO[l]['title'].split(' (')[0]} {n} ({b[0] + 2 * edge:.0f} × {b[1] + 2 * edge:.0f} mm)"
            for l, n, b in big) + (" and others." if len(misfit) > len(big) else "."))

    # ---- screening
    for pr in props:
        tick(f"screening: {pr.title}")
        try:
            rule_sizes(pr.project)
            pr.res, pr.viol = screen(pr.project)
            w = pr.worst
            pr.status = ("screened: inside the limits" if w <= 1e-3 else
                         f"screened: {100 * w:.0f} % over a limit")
        except Exception as ex:                              # noqa: BLE001
            pr.status, pr.fits = f"could not be calculated: {str(ex).splitlines()[0]}", False
    props = [pr for pr in props if pr.res]
    props.sort(key=lambda pr: pr.res["cost"])

    if depth == "full" and props:
        # ---- optimize the cheapest promising candidates until top_k feasible ones are found
        balanced = ("H", "radial")

        def try_opt(pr):
            tick(f"optimizing: {pr.title}")
            try:
                pr.res, pr.viol, pr.feasible = optimize(pr.project)
                pr.optimized = True
                if pr.feasible:
                    pr.status = "optimized: all limits met"
                else:
                    bad = [k for k, v in pr.viol.items() if v > 1e-3]
                    pr.status = "optimized: fails " + ", ".join(bad)
            except Exception as ex:                          # noqa: BLE001
                pr.status = f"optimization failed: {str(ex).splitlines()[0]}"
            return pr.feasible

        # With rule-of-thumb sizes an unbalanced layout over-packs its early cavities, which inflates its clamp
        # force; so such a layout is given the benefit of the doubt up to a larger screening violation.
        def promising(pr):
            return pr.worst <= (0.35 if pr.layout in balanced else 1.5)

        good, tries = 0, 0
        order = sorted(props, key=lambda pr: (pr.layout == "end-fed", pr.res["cost"]))
        for pr in order:
            if good >= top_k or tries >= top_k + 5:
                break
            if top_k < 10 ** 5 and not promising(pr):  # "all that fit": every placed design is optimized
                continue
            tries += 1
            good += try_opt(pr)
        if good == 0:                                        # nothing yet: the designs closest to the limits
            rest = sorted([pr for pr in props if not pr.optimized], key=lambda pr: (pr.worst, pr.res["cost"]))
            for pr in rest[:3]:
                if try_opt(pr):
                    break
        # ---- advisor: failing candidates that would give more parts per hour than the best feasible one
        feas = [pr for pr in props if pr.feasible]
        best_rate = max((pr.res["per_hour"] for pr in feas), default=0.0)
        failing = [pr for pr in props if not pr.feasible and pr.worst > 1e-3 and pr.res["per_hour"] > best_rate]
        failing.sort(key=lambda pr: (not pr.optimized, pr.worst))
        if not feas and not failing:
            failing = sorted([pr for pr in props if not pr.feasible], key=lambda pr: pr.worst)
        studied = extra = 0
        for pr in failing:
            if studied >= 2:
                break
            if not pr.optimized:
                # advice is only meaningful for an optimized design; the end-fed layout is left out here (it is
                # slow to optimize and the hardest to balance, so it is rarely the design worth rescuing)
                if pr.layout == "end-fed" or extra >= 2 or pr.worst > 2.0:
                    continue
                extra += 1
                if try_opt(pr):
                    continue
            if pr.optimized and not pr.feasible:
                advise(pr, gap, tick)
                studied += 1

    # ---- order: feasible first (by cost), then optimized failures, then screened
    props.sort(key=lambda pr: (not pr.feasible, not pr.optimized, max(pr.worst, 0.0), pr.res["cost"]))
    feas = [pr for pr in props if pr.feasible]
    if feas:
        b = feas[0]
        r = b.res
        summary.append(f"Recommended: {b.title}" + (f" ({'; '.join(b.changes)})" if b.changes else "") +
                       f". Runner volume {r['V_runner']:.2f} cm³ ({r['scrap']:.0f} % of the shot), injection pressure "
                       f"{r['p']:.1f} MPa, clamp force {r['F']:.2f} t, imbalance {r['spread']:.1f} %, cycle "
                       f"{r['cycle']:.1f} s, {r['per_hour']:.0f} parts per hour, cost {r['cost']:.2f} per 1000 parts.")
        if len(feas) > 1:
            summary.append("Other designs that meet all limits: " + "; ".join(
                f"{pr.title} ({pr.res['cost']:.2f} per 1000, {pr.res['p']:.1f} MPa, {pr.res['F']:.2f} t)"
                for pr in feas[1:4]) + ".")
    elif depth == "full" and props:
        summary.append("None of the ready layouts meets all limits as it stands. The advisor below says which limit "
                       "fails for the closest designs and which small changes would bring them inside.")
    elif not props:
        summary.append("Nothing fits the plate. Use a larger plate, fewer cavities or a smaller gap between cavities.")
    for pr in props:
        if pr.advice:
            diag = diagnose(pr)
            summary.append(f"{pr.title} does not work as it stands: " + ("; ".join(diag) if diag else pr.status) + ".")
            for a in pr.advice:
                summary.append("  • " + a.text)
            ok = [a for a in pr.advice if a.confirmed and a.feasible]
            if ok and feas and ok[0].res["cost"] < feas[0].res["cost"]:
                a = ok[0]
                summary.append(f"  With that change {pr.title} would cost {a.res['cost']:.2f} per 1000 parts, less than "
                               f"the recommended design ({feas[0].res['cost']:.2f}): worth considering if the change "
                               f"is acceptable.")
    if depth != "full" and props:
        summary.append("This was the quick scan: sizes by rule of thumb, no optimization. Run the full wizard, or "
                       "apply a proposal and optimize it, before trusting a verdict.")
    return dict(proposals=props, summary=summary, plate=plate, gap=gap, edge=edge)


def table(result) -> list:
    """Rows for the proposal table: list of dicts with display strings."""
    rows = []
    for pr in result["proposals"]:
        r = pr.res
        rows.append(dict(
            design=pr.title + (" *" if pr.changes else ""), n=pr.n, box=f"{pr.box[0]:.0f} × {pr.box[1]:.0f}",
            V=f"{r['V_runner']:.2f}", scrap=f"{r['scrap']:.0f}", p=f"{r['p']:.1f}", F=f"{r['F']:.2f}",
            spread=f"{r['spread']:.1f}", rate=f"{r['per_hour']:.0f}", cost=f"{r['cost']:.2f}", status=pr.status,
            state="ok" if pr.feasible else ("bad" if pr.optimized else "open")))
    return rows
