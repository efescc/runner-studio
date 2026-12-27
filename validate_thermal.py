"""Thermal model against all Moldflow runs of the project (Moldflow Generic PP).   Run:  py validate_thermal.py

Columns: Moldflow pressure, corrected isothermal model (e = 29.1), thermal model (e = 3.5, gate layer 0.7, no-flow 130 degC), and the
fill-time imbalance (t_max - t_min) / total fill time: Moldflow where the cavity times were read, and thermal model.
All 22 runs were used to choose e and the gate layer share (Dec 22). B1-B3, K20, K70 and E2_opt had been predicted
blind with the earlier setting (e = 5, no gate layer): -4, -5, +1, +8, -1.5 and -31 %.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from me455.materials import load_db, to_project  # noqa: E402
from me455.project import Project, analyse  # noqa: E402

GPP = next(r for r in load_db() if r["name"] == "PP, generic")


def ex(name):
    with open(os.path.join(HERE, "examples", name), encoding="utf-8") as fh:
        return Project.from_json(fh.read())


def tp(D_runner=5.0, gates=(1.8, 1.8), L_gate=1.5):
    """Two-plate test part with other runner / gate sizes (base: run M0)."""
    p = ex("Two_plate_part_A.rsj")
    for n in p.custom["nodes"]:
        if n["name"] in ("R1", "R2"):
            n["x"] = (46.5 - L_gate) * (1 if n["name"] == "R1" else -1)
    for s in p.custom["segs"]:
        if s["kind"] == "runner":
            s["D"] = D_runner
        elif s["group"] == "gate1":
            s["D"] = gates[0]
        elif s["group"] == "gate2":
            s["D"] = gates[1]
    p.diameters = {}
    return p


# name, project, Moldflow pressure [MPa], set fill time [s], melt [degC], Moldflow imbalance [%] or None
RUNS = [
    ("E0_new  8-cav, branches 4", lambda: ex("E0_new.rsj"), 12.873, 1.0, 230, 16.4),
    ("E1a     inner branch 3.16", lambda: ex("E1a.rsj"), 12.860, 1.0, 230, 13.0),
    ("E1b     inner branch 2.33", lambda: ex("E1b.rsj"), 12.484, 1.0, 230, 2.1),
    ("M0      test part 5 / 1.8", tp, 5.193, 1.0, 230, 1.0),
    ("M1      4.5 / 1.20, 1.25", lambda: tp(4.5, (1.2, 1.25)), 7.619, 1.0, 230, 2.0),
    ("S1      gates 1.0", lambda: tp(gates=(1.0, 1.0)), 8.195, 1.0, 230, 0.3),
    ("S2      gates 2.5", lambda: tp(gates=(2.5, 2.5)), 4.529, 1.0, 230, 0.5),
    ("S3      gate length 3.0", lambda: tp(L_gate=3.0), 5.530, 1.0, 230, 0.1),
    ("S4      runners 8", lambda: tp(D_runner=8.0), 4.673, 1.0, 230, 0.0),
    ("S5      fill 0.5 s", tp, 5.437, 0.5, 230, None),
    ("S6      fill 2.0 s", tp, 5.385, 2.0, 230, None),
    ("S7      melt 200", tp, 6.353, 1.0, 200, None),
    ("S8      melt 260", tp, 4.387, 1.0, 260, None),
    ("B1 blind  E1b, fill 2.0 s", lambda: ex("E1b.rsj"), 12.306, 2.0, 230, 3.4),
    ("B2 blind  E0_new, fill 0.5 s", lambda: ex("E0_new.rsj"), 14.322, 0.5, 230, 17.0),
    ("B3 blind  3.5 / 1.4, fill 1.5 s", lambda: tp(3.5, (1.4, 1.4)), 8.188, 1.5, 230, 0.9),
]


def old(D=5.0, gate=1.0, taper=3.0, base="E0_new.rsj"):
    """Runs with conical 3 -> 1 mm gates (Adviser default): the first E0 and the first test-part run."""
    if base is None:
        p = tp(gates=(gate, gate))
    else:
        p = ex(base)
        p.diameters = dict(trunk1=D, trunk2=D, branch1=D, branch2=D, gate1=gate, gate2=gate)
    p.gate_D_in = taper
    return p


def e2(gates=None):
    """Optimized fishbone E2_opt; gates = per-cavity diameters of the run where three old gates had survived."""
    p = ex("E0_new.rsj")
    p.diameters = dict(trunk1=5, trunk2=5, branch1=3.5, gate1=0.8, branch2=4.5, gate2=1.85)
    p._gates = gates
    return p


MIX = {"1LU": 1.6, "1LD": 0.8, "1RU": 0.8, "1RD": 1.6, "2LU": 1.85, "2LD": 1.6, "2RU": 1.85, "2RD": 1.85}
T_MOLD = {"K20": 20.0, "K70": 70.0}
RUNS += [
    ("K20     test part, mold 20", tp, 5.296, 1.0, 230, None),
    ("K70     test part, mold 70", tp, 5.033, 1.0, 230, None),
    ("E0_old  all 5, gates 3 -> 1", old, 14.96, 1.0, 230, 22.3),
    ("T_taper test part, gates 3 -> 1", lambda: old(base=None), 6.083, 1.0, 230, None),
    ("E2_opt  gates 0.8 / 1.85", e2, 19.687, 1.0, 230, None),
    ("E2_mix  three old 1.6 gates", lambda: e2(MIX), 25.339, 1.0, 230, None),
]


def run(make, t_fill, T, thermal, name=""):
    p = make()
    p.mat = dict(to_project(GPP), T_melt=float(T), T_mold=T_MOLD.get(name[:3], 40.0))
    p.e_gate, p.correction, p.thermal, p.t_fill = GPP.get("e_gate", 29.1), True, thermal, t_fill
    d = p.build()
    for s in d.net.segs:
        if s.kind == "gate" and getattr(p, "_gates", None):
            s.D = p._gates[s.name[4:]] * 1e-3
    e = analyse(p, d)["result"]
    t = e["t_cav"]
    total = float(t.max()) if thermal else float(t.max())
    return e["p_cal"] / 1e6, 100 * float(t.max() - t.min()) / total, float(e["F_cal"])


# Moldflow clamp force [t], same order as RUNS
F_MF = [4.875, 4.760, 4.341, 0.209, 0.327, 0.375, 0.172, 0.224, 0.295, 0.219, 0.216, 0.253, 0.180, 4.391, 5.489, 0.253,
        0.215, 0.206, 5.45, 0.262, 6.943, 13.408]


def main():
    print(f"{'run':34s} {'Moldflow':>9s} {'corrected':>10s} {'error':>6s} {'thermal':>9s} {'error':>6s}   "
          f"{'imbalance MF':>12s} {'thermal':>8s}")
    sq_c = sq_t = 0.0
    clamp = []
    for name, make, p_mf, tf, T, imb in RUNS:
        pc, _, Fc = run(make, tf, T, False, name)
        pt, it, Ft = run(make, tf, T, True, name)
        clamp.append((name, F_MF[len(clamp)], Fc, Ft))
        ec, et = 100 * (pc / p_mf - 1), 100 * (pt / p_mf - 1)
        sq_c, sq_t = sq_c + ec * ec, sq_t + et * et
        print(f"{name:34s} {p_mf:9.2f} {pc:10.2f} {ec:+5.0f}% {pt:9.2f} {et:+5.0f}%   "
              f"{'' if imb is None else format(imb, '11.1f') + '%':>12s} {it:7.1f}%")
    n = len(RUNS)
    print(f"\nrms pressure error: corrected {(sq_c / n) ** 0.5:.1f} %, thermal {(sq_t / n) ** 0.5:.1f} %")
    print(f"\nClamp force [t]: corrected model = lecture formula x k_F, thermal model = pressure field of the fill "
          f"history over the projected area (no factor)\n{'run':34s} {'Moldflow':>9s} {'corrected':>10s} {'error':>6s} "
          f"{'thermal':>9s} {'error':>6s}")
    sq_c = sq_t = 0.0
    for name, F, Fc, Ft in clamp:
        ec, et = 100 * (Fc / F - 1), 100 * (Ft / F - 1)
        sq_c, sq_t = sq_c + ec * ec, sq_t + et * et
        print(f"{name:34s} {F:9.3f} {Fc:10.3f} {ec:+5.0f}% {Ft:9.3f} {et:+5.0f}%")
    print(f"\nrms clamp force error: corrected {(sq_c / n) ** 0.5:.1f} %, thermal {(sq_t / n) ** 0.5:.1f} %")


if __name__ == "__main__":
    main()
