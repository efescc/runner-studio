"""Reproduces Example 1 of the project (balancing an 8-cavity fishbone by the inner branch diameter).

Run:   python reproduce_example.py          (needs only numpy and scipy; no window opens)

Two cases are compared by changing ONE input, the diameter of the inner branch runners:
    case A  all branches 4.00 mm (baseline)
    case B  inner branches 2.33 mm (the value from the lecture-note radius rule)
Everything else is the same: 8 plates of 20 x 40 x 2 mm, sprue and main runner 6 mm, gates 1.6 mm, generic PP,
melt 230 degC, mold 40 degC, fill time 1.0 s, thermal flow model.

The script prints the results next to the values of the same two designs in Autodesk Moldflow Adviser 2027
(data/comparison_examples.csv) and checks that the model output equals the reference values of the README.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from me455.materials import load_db, to_project  # noqa: E402
from me455.project import Project, analyse  # noqa: E402


def study(inner_branch_mm):
    """8-cavity fishbone with the generic PP and the thermal model; only the inner branch diameter is set."""
    p = Project(name="Fishbone 8", layout="fishbone", n_cav=8)
    rec = next(r for r in load_db() if r["name"] == "PP, generic")
    p.mat = to_project(rec)
    p.e_gate = float(rec["e_gate"])
    p.thermal = True
    if inner_branch_mm != 4.0:
        p.diameters = {"branch1": inner_branch_mm}
    return p


def run(inner_branch_mm):
    r = analyse(study(inner_branch_mm))["result"]
    t = dict(zip(r["cav_names"], r["t_cav"]))
    inner = min(v for k, v in t.items() if k.startswith("1"))
    outer = max(v for k, v in t.items() if k.startswith("2"))
    return dict(imbalance=100 * r["spread"], pressure=r["p_cal"] / 1e6, clamp=r["F_cal"],
                volume=r["V_runner"] * 1e6, inner=inner, outer=outer)


# reference values: model output on the development machine, and Moldflow Adviser 2027 for the same design
EXPECTED = {4.00: dict(imbalance=22.4, pressure=12.43, clamp=5.12, volume=7.33, inner=0.934, outer=1.170),
            2.33: dict(imbalance=1.3, pressure=12.23, clamp=4.98, volume=6.83, inner=1.170, outer=1.155)}
MOLDFLOW = {4.00: dict(pressure=12.87, clamp=4.875, volume=7.33, inner=0.972, outer=1.162),
            2.33: dict(pressure=12.48, clamp=4.34, volume=6.83, inner=1.172, outer=1.147)}
ROWS = [("Fill imbalance [%]", "imbalance", "%.1f"), ("Injection pressure [MPa]", "pressure", "%.2f"),
        ("Clamp force [t]", "clamp", "%.2f"), ("Runner volume [cm3]", "volume", "%.2f"),
        ("Inner cavities full at [s]", "inner", "%.3f"), ("Outer cavities full at [s]", "outer", "%.3f")]

if __name__ == "__main__":
    ok = True
    res = {d: run(d) for d in (4.00, 2.33)}
    print("\nExample 1: 8-cavity fishbone, one input changed (inner branch diameter)\n")
    print("%-28s %14s %14s %14s %14s" % ("", "A: model", "A: Moldflow", "B: model", "B: Moldflow"))
    print("%-28s %14s %14s %14s %14s" % ("Inner branch diameter [mm]", "4.00", "4.00", "2.33", "2.33"))
    for label, key, fmt in ROWS:
        cells = []
        for d in (4.00, 2.33):
            cells.append(fmt % res[d][key])
            cells.append(fmt % MOLDFLOW[d][key] if key in MOLDFLOW[d] else "-")
            ok &= abs(res[d][key] - EXPECTED[d][key]) <= 0.006 * max(1.0, abs(EXPECTED[d][key])) + 0.05 * (key == "imbalance")
        print("%-28s %14s %14s %14s %14s" % (label, *cells))
    print("\nReading: the inner flow path is shorter, so with equal diameters the inner cavities are full first."
          "\nA thinner inner branch adds resistance to the short path (pressure loss grows steeply as the radius"
          "\ngets smaller), so all eight cavities are full at almost the same time. Moldflow shows the same step."
          "\nNote: Moldflow's imbalance is not printed; from its fill times it is about 16 % (A) and 2 % (B).")
    print("\nCHECK: model output %s the reference values of the README." % ("equals" if ok else "DOES NOT equal"))
    sys.exit(0 if ok else 1)
