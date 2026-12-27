"""Compare Runner Studio with the Moldflow runs done so far.   Run:  py validate.py

For every run the table shows the Moldflow value and the model value with the correction switched off
(original model, pressure x k_p) and on (end-of-fill pressure + gate entrance loss, no pressure multiplier), both
with the lecture PP power law, and on with Moldflow's own Generic PP (Cross-WLF, "corr. GPP").
"first/last" is the fill time of the first cavity divided by that of the last one (1.00 = balanced).
To add a run: save the study as .rsj in examples/ and add a line to RUNS with the Moldflow numbers.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from me455.materials import load_db, to_project  # noqa: E402
from me455.project import Project, analyse  # noqa: E402

# name, study file, Moldflow: pressure [MPa], clamp force [t], first/last fill-time ratio, which cavities fill first
RUNS = [
    ("E0_new (8-cav fishbone, all branches Ø4)", "E0_new.rsj", 12.873, 4.875, 0.84),
    ("E1a (inner branch Ø3.16)", "E1a.rsj", 12.860, 4.760, 0.87),
    ("E1b (inner branch Ø2.33)", "E1b.rsj", 12.484, 4.341, 0.98),
    ("M0 (test part, runners Ø5, gates Ø1.8)", "Two_plate_part_A.rsj", 5.193, 0.209, 0.99),
    ("M1 (test part, runners Ø4.5, gates Ø1.20/1.25)", "Two_plate_part_B.rsj", 7.619, 0.327, 0.98),
]


def run(file, correction, material=None):
    with open(os.path.join(HERE, "examples", file), encoding="utf-8") as fh:
        p = Project.from_json(fh.read())
    p.correction = correction
    if material:                                   # a record of the material database, with its own e_gate
        rec = next(r for r in load_db() if r["name"] == material)
        p.mat, p.e_gate = to_project(rec), rec.get("e_gate", p.e_gate)
    e = analyse(p)["result"]
    t = e["t_cav"]
    first = e["cav_names"][int(t.argmin())]
    return e["p_cal"] / 1e6, e["F_cal"], float(t.min() / t.max()), first


def main():
    print(f"{'run':48s} {'':10s} {'p [MPa]':>9s} {'error':>7s} {'F [t]':>8s} {'error':>7s} {'first/last':>11s}  first to fill")
    for name, file, p_mf, F_mf, r_mf in RUNS:
        print(f"{name:48s} {'Moldflow':10s} {p_mf:9.2f} {'':>7s} {F_mf:8.3f} {'':>7s} {r_mf:11.2f}")
        for label, corr, mat in (("original", False, None), ("corrected", True, None),
                                 ("corr. GPP", True, "PP, generic")):
            p, F, r, first = run(file, corr, mat)
            print(f"{'':48s} {label:10s} {p:9.2f} {100 * (p / p_mf - 1):+6.0f}% {F:8.3f} {100 * (F / F_mf - 1):+6.0f}% "
                  f"{r:11.2f}  {first}")
        print()


if __name__ == "__main__":
    main()
