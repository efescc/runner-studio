"""Constraint-driven optimization of runner and gate diameters (and optionally the fill time)."""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import minimize

from .model import G, Design, Machine, Material, evaluate

# --------------------------------------------------------------------------- optimization
@dataclass
class Limits:
    spread: float = 0.02                 # fill imbalance limit
    freeze_rule: bool = True             # runner D >= h + 1.5 mm
    gate_rule: tuple = (0.4, 1.0)        # gate D / h range
    gate_min: float = 0.0                # smallest gate diameter [m]; never above the upper gate bound
    D_runner_max: float = 10e-3
    step_runner: float = 0.5e-3
    step_gate: float = 0.05e-3
    ratio_max: float = 2.0               # parent/child runner diameter ratio in [1, ratio_max]
    t_fill_range: tuple = (0.4, 3.0)     # s (isothermal model: no freezing limit, so keep a practical window)


def _bounds(d: Design, lim: Limits):
    b = {}
    for g, k in d.kind.items():
        if k == "gate":
            hi = lim.gate_rule[1] * d.h_part
            b[g] = (min(max(lim.gate_rule[0] * d.h_part, lim.gate_min), hi), hi)
        else:
            lo = d.h_part + 1.5e-3 if lim.freeze_rule else 1.0e-3
            b[g] = (lo, lim.D_runner_max)
    return b


PROXY = 3.3   # fast (start-of-fill) imbalance is ~3.3x the time-stepping one (checked for 8-cavity fishbone)


def violations(e: dict, d: Design, mat: Material, mc: Machine, lim: Limits, spread_lim=None) -> dict:
    """Relative violations (>0 means violated)."""
    v = {"imbalance": e["spread"] / (spread_lim or lim.spread) - 1.0,
         "gate shear rate": e["gate_gdot"] / mat.gdot_max - 1.0}
    if mc.p_max:
        v["injection pressure"] = mc.k_p * e["p_inj"] / mc.p_max - 1.0
    if mc.F_max_t:
        v["clamp force"] = mc.k_F * e["F_t"] * (1.0 + mc.F_margin) / mc.F_max_t - 1.0
    if mc.shot_max:
        v["shot volume"] = e["shot"] / mc.shot_max - 1.0
    by_child = {s.child: s for s in d.net.segs}
    tap = -1.0
    for s in d.net.segs:
        par = by_child.get(s.parent)
        if s.kind == "runner" and par is not None and par.kind in ("runner", "sprue"):
            r = par.D / s.D
            tap = max(tap, 1.0 / r - 1.0, r / lim.ratio_max - 1.0)
    v["runner taper"] = tap
    b = _bounds(d, lim)
    for g, D in d.get().items():
        lo, hi = b[g]
        v[f"{g} size"] = max(lo / D - 1.0, D / hi - 1.0)
    return v


def _objective(e, objective):
    return e["V_runner"] * 1e6 if objective == "volume" else e["cost"] * 1e3


def optimize(d: Design, mat: Material, mc: Machine, lim: Limits = Limits(), *, objective="volume",
             t_fill: float | None = 1.0, verbose=False, n_starts: int = 3, candidates=()) -> dict:
    """objective: 'volume' (runner volume) or 'cost' (cost per part). t_fill=None -> fill time is a variable too.
    candidates: extra size dicts (e.g. a known feasible design) that are kept if nothing better is found.
    Step 1: continuous SLSQP on log-diameters (+ fill time) with the fast steady model.
    Step 2: snap to standard sizes, local +-1 step search; check with the full time-stepping fill."""
    d = replace(d, net=d.net.copy())
    names = list(d.groups)
    b = _bounds(d, lim)
    var_t = t_fill is None
    x0 = [math.log(min(max(d.get()[g], b[g][0] * 1.001), b[g][1] * 0.999)) for g in names]
    lo = [math.log(b[g][0]) for g in names]
    hi = [math.log(b[g][1]) for g in names]
    if var_t:
        x0.append(math.log(1.0)); lo.append(math.log(lim.t_fill_range[0])); hi.append(math.log(lim.t_fill_range[1]))
    cache = {}
    pfac = [1.0]      # end-of-fill peak pressure / fast steady pressure, updated from the full solution (p_peak)
    # Clamp force of the thermal model. Its true value is the peak of the fill history. The fast steady model has
    # no history and its clamp value can even move the wrong way when a diameter changes, so it cannot steer the
    # search. Instead the full solution is linearized around the current design: F(x) = F_ref + grad . (x - x_ref)
    # in the log-diameters (and log fill time), with the gradient from finite differences of the full solution.
    # The outer loop below renews the linearization at every design the search proposes. The peak of a history is
    # not a smooth function, so a second search takes the clamp force as proportional to the fast injection
    # pressure (right when the cavities dominate the projected area); the better verified design of the two wins.
    f_proxy = bool(mc.thermal and mc.F_max_t)
    flin = {}
    fmode = ["prop"]

    def linearize(sizes, t):
        xr = np.array([math.log(sizes[g]) for g in names] + ([math.log(t)] if var_t else []))
        d.set(sizes)
        F0 = evaluate(d, mat, mc, t, full=True)["F_t"]
        grad = np.zeros(len(xr))
        for i in range(len(xr)):
            h = 0.06 if i < len(names) else 0.1
            xx = xr.copy(); xx[i] += h
            d.set({g: math.exp(v) for g, v in zip(names, xx)})
            grad[i] = (evaluate(d, mat, mc, math.exp(xx[-1]) if var_t else t, full=True)["F_t"] - F0) / h
        d.set(sizes)
        flin.update(x=xr, F=F0, g=grad)

    def fast(t):
        e = evaluate(d, mat, mc, t, full=False)
        p_raw = e["p_inj"]
        e["p_inj"] = e["p_inj"] * pfac[0]
        if f_proxy and fmode[0] == "prop":
            e["F_t"] = flin["k"] * p_raw
            e["F"] = e["F_t"] * 1000 * G
        elif f_proxy:
            now = d.get()
            x = np.array([math.log(now[g]) for g in names] + ([math.log(t)] if var_t else []))
            e["F_t"] = max(flin["F"] + float(flin["g"] @ (x - flin["x"])), 0.3 * flin["F"])
            e["F"] = e["F_t"] * 1000 * G
        return e

    def renew(sizes, t):
        """Tie the clamp estimate of the fast model to the full solution at this design."""
        if fmode[0] == "lin":
            linearize(sizes, t)
        else:
            d.set(sizes)
            flin["k"] = evaluate(d, mat, mc, t, full=True)["F_t"] / evaluate(d, mat, mc, t, full=False)["p_inj"]

    start = {g: math.exp(v) for g, v in zip(names, x0)}
    if f_proxy:
        renew(start, 1.0 if var_t else t_fill)

    def ev(x):
        k = tuple(np.round(x, 10))
        if k not in cache:
            d.set({g: math.exp(v) for g, v in zip(names, x)})
            cache[k] = fast(math.exp(x[-1]) if var_t else t_fill)
        return cache[k]

    scale = _objective(ev(np.array(x0)), objective)

    def solve(slim):
        def cons(x):
            e = ev(x)
            v = violations(e, d, mat, mc, lim, slim)
            r = e["t_cav"] / e["t_cav"].mean() - 1.0           # smooth per-cavity balance constraints
            out = list(0.5 * slim - r) + list(0.5 * slim + r)
            out = [c / slim for c in out]
            by_child = {s.child: s for s in d.net.segs}
            for s in d.net.segs:                                # smooth per-pair taper constraints
                par = by_child.get(s.parent)
                if s.kind == "runner" and par is not None and par.kind in ("runner", "sprue"):
                    out += [par.D / s.D - 1.0, 1.0 - par.D / s.D / lim.ratio_max]
            out += [-val for kname, val in v.items()
                    if not (kname.endswith("size") or kname in ("imbalance", "runner taper"))]
            return np.array(out)

        best = None
        starts = [np.array(x0), 0.5 * (np.array(lo) + np.array(hi)), np.array(hi) - 0.1 * (np.array(hi) - np.array(lo))]
        for xs in starts[:n_starts]:                       # multi-start
            sol = minimize(lambda x: _objective(ev(x), objective) / scale, xs, method="COBYLA",
                           constraints=[{"type": "ineq", "fun": cons},
                                        {"type": "ineq", "fun": lambda x: x - np.array(lo)},
                                        {"type": "ineq", "fun": lambda x: np.array(hi) - x}],
                           options=dict(maxiter=2000, rhobeg=0.15, tol=1e-6))
            ok = cons(sol.x).min() > -1e-3
            f = _objective(ev(sol.x), objective)
            if best is None or (ok, -f) > (best[0], -best[1]):
                best = (ok, f, sol)
        sol = best[2]
        cont = {g: math.exp(v) for g, v in zip(names, sol.x)}
        t_opt = math.exp(sol.x[-1]) if var_t else t_fill

        # ---- snap to standard sizes + local search on the penalised objective.
        # Geometric rules (size bounds, taper) are hard: a candidate that breaks them is never visited.
        def step(g):
            return lim.step_gate if d.kind[g] == "gate" else lim.step_runner

        grid = {g: (math.ceil(b[g][0] / step(g) - 1e-9) * step(g), math.floor(b[g][1] / step(g) + 1e-9) * step(g))
                for g in names}

        def snap(g, D):
            return min(max(round(D / step(g)) * step(g), grid[g][0]), grid[g][1])

        def geo_ok(dd):
            if any(dd[g] < grid[g][0] - 1e-12 or dd[g] > grid[g][1] + 1e-12 for g in names):
                return False
            d.set(dd)
            by_child = {s.child: s for s in d.net.segs}
            for s in d.net.segs:
                par = by_child.get(s.parent)
                if s.kind == "runner" and par is not None and par.kind in ("runner", "sprue"):
                    if par.D < s.D - 1e-12 or par.D > lim.ratio_max * s.D + 1e-12:
                        return False
            return True

        feas = {}                                   # best feasible candidate seen: (objective, sizes, t)

        def score(dd, t):
            d.set(dd)
            e = fast(t)
            pen = sum(max(0.0, v) for k, v in violations(e, d, mat, mc, lim, slim).items()
                      if not (k.endswith("size") or k == "runner taper"))
            ob = _objective(e, objective) / scale
            if pen == 0.0 and geo_ok(dict(dd)) and ob < feas.get("ob", np.inf):
                feas.update(ob=ob, sizes=dict(dd), t=t)
            d.set(dd)
            return ob + 100.0 * pen

        cur = {g: snap(g, D) for g, D in cont.items()}
        if not geo_ok(cur):                       # repair taper after rounding: make parents >= children
            for _ in range(10):
                by_child = {s.child: s for s in d.net.segs}
                gof = {nm: g for g, nms in d.groups.items() for nm in nms}
                for s in d.net.segs:
                    par = by_child.get(s.parent)
                    if s.kind == "runner" and par is not None and par.name in gof and gof.get(s.name):
                        gp, gc = gof[par.name], gof[s.name]
                        if cur[gp] < cur[gc]:
                            cur[gp] = cur[gc]
                        if cur[gp] > lim.ratio_max * cur[gc]:      # child too thin for its parent: thicken it
                            cur[gc] = min(math.ceil(cur[gp] / lim.ratio_max / step(gc) - 1e-9) * step(gc), grid[gc][1])
                    if s.kind == "runner" and par is not None and par.kind == "sprue" and s.name in gof:
                        cur[gof[s.name]] = min(cur[gof[s.name]], par.D)
                if geo_ok(cur):
                    break
        t_cur = round(t_opt / 0.05) * 0.05 if var_t else t_opt
        bst = score(cur, t_cur)
        moves = [(g, s_) for g in names for s_ in (-1, 1)]
        pairs = [((g1, s1), (g2, s2)) for i, g1 in enumerate(names) for g2 in names[i + 1:]
                 for s1 in (-1, 1) for s2 in (-1, 1)]
        for _ in range(60):
            improved = False
            for mv in [(m,) for m in moves]:
                trial = dict(cur)
                for g, sgn in mv:
                    trial[g] = round((cur[g] + sgn * step(g)) / step(g)) * step(g)
                if not geo_ok(trial):
                    continue
                sc = score(trial, t_cur)
                if sc < bst - 1e-12:
                    bst, cur, improved = sc, trial, True
            if var_t:
                for dt in (-0.05, 0.05):
                    t2 = min(max(t_cur + dt, lim.t_fill_range[0]), lim.t_fill_range[1])
                    sc = score(cur, t2)
                    if sc < bst - 1e-12:
                        bst, t_cur, improved = sc, t2, True
            if not improved:                      # pair moves only when no single move helps
                for mv in pairs:
                    trial = dict(cur)
                    for g, sgn in mv:
                        trial[g] = round((cur[g] + sgn * step(g)) / step(g)) * step(g)
                    if not geo_ok(trial):
                        continue
                    sc = score(trial, t_cur)
                    if sc < bst - 1e-12:
                        bst, cur, improved = sc, trial, True
                        break
            if not improved:
                break
        for cand in candidates:                     # known designs, e.g. from a neighboring run
            cs = {g: cand[g] for g in names}
            if geo_ok(cs):
                score(cs, t_cur)
        if feas and score(cur, t_cur) > feas["ob"] + 1e-12:
            cur, t_cur = feas["sizes"], feas["t"]
        d.set(cur)
        return cur, cont, t_cur, sol

    # calibrate-and-verify: optimize with the fast model, check with the time-stepping fill,
    # tighten the fast imbalance limit if the real imbalance is still above the limit
    # The injection pressure limit gets the same treatment when the end-of-fill peak is used (mc.p_peak).
    best = None                                   # best design checked with the full solution
    for mode in (("prop", "lin") if f_proxy else ("",)):
        if mode == "lin" and not best[0][0]:      # the quick search already found a design inside all limits
            break
        fmode[0], pfac[0], slim = mode, 1.0, lim.spread * PROXY
        cache.clear()
        if mode == "lin":
            renew(start, 1.0 if var_t else t_fill)
        for _ in range(7):
            cur, cont, t_cur, sol = solve(slim)
            e = evaluate(d, mat, mc, t_cur, full=True)
            v = violations(e, d, mat, mc, lim)
            worst = max(max(v.values()), 0.0)
            key = (worst > 1e-3, worst if worst > 1e-3 else 0.0, _objective(e, objective))
            if best is None or key < best[0]:
                best = (key, dict(cur), cont, t_cur, sol, e)
            settled = True                        # the fast model agrees with the full solution here
            if mc.p_peak and mc.p_max:
                ratio = e["p_inj"] * pfac[0] / fast(t_cur)["p_inj"]
                settled = settled and abs(ratio / pfac[0] - 1.0) < 0.01
                pfac[0] = ratio
                cache.clear()
            if f_proxy:
                settled = settled and abs(fast(t_cur)["F_t"] / e["F_t"] - 1.0) < 0.01
                renew(dict(cur), t_cur)
                cache.clear()
            if e["spread"] > lim.spread * 1.0001:
                slim *= 0.8 * lim.spread / e["spread"]
            elif settled:
                break
    _, cur, cont, t_cur, sol, e = best
    d.set(cur)
    v = violations(e, d, mat, mc, lim)
    active = sorted(v.items(), key=lambda kv: -kv[1])[:3]
    return dict(design=d, sizes=cur, continuous=cont, t_fill=t_cur, result=e, violations=v,
                feasible=all(val <= 1e-3 for val in v.values()), binding=active, slsqp=sol.message)


