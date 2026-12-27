"""Plain-language names and explanations of diameter groups and geometry fields."""
from __future__ import annotations

import re


def group_title(g):
    m = re.fullmatch(r"(trunk|branch|gate|level)(\d*)", g)
    base = {"trunk": "Main runner", "branch": "Branch", "gate": "Gate", "level": "H level"}
    if m:
        return f"{base[m.group(1)]} {m.group(2)}".strip()
    m = re.fullmatch(r"(arm|kol)(\d*)", g)                 # "kol" = same thing in files saved by the Turkish version
    if m:
        return f"Arm {m.group(2)}".strip()
    return {"runner": "Arm", "sprue": "Sprue"}.get(g, g)


def group_help(g, layout, n_seg):
    """One or two sentences: where this group is in the mold."""
    m = re.fullmatch(r"(trunk|branch|gate|level)(\d*)", g)
    k = int(m.group(2)) if m and m.group(2) else None
    kind = m.group(1) if m else g
    cnt = f" This group has {n_seg} segment{'s' if n_seg != 1 else ''}, all with the same diameter."
    if g == "sprue":
        return "Sprue: the vertical channel from the machine nozzle down to the runner." + cnt
    if layout in ("fishbone", "end-fed", "hybrid") and kind in ("trunk", "branch", "gate"):
        where = ("the station closest to the sprue (inner)" if k == 1 else f"station {k} counted from the sprue")
        if layout == "hybrid":
            where = ("the station closest to the sub-center" if k == 1 else f"station {k} counted from the sub-center")
        if kind == "trunk":
            return (f"Main runner {k}: the piece of the main line from {'the sprue' if k == 1 else 'the previous station'} "
                    f"to {where}." + cnt)
        if kind == "branch":
            return f"Branch {k}: the short channels that leave the main runner towards the cavities at {where}." + cnt
        return f"Gate {k}: the inlet of the cavities at {where}." + cnt
    if layout == "H" and kind == "level":
        return (f"H level {k}: level {k} of the H runner. Level 1 is the first channel leaving the sprue; each "
                f"further level splits the melt in two and comes closer to the cavities." + cnt)
    if layout == "hybrid" and kind == "level":
        return f"H level {k}: the H part that distributes the melt to the 4 sub-centers." + cnt
    if kind == "branch":
        return "Branch: the short channels from the last H level to the row of cavities." + cnt
    if kind == "gate":
        return "Gate: the inlet of the cavities." + cnt
    if g == "runner":
        return "Arm: the straight channel from the sprue to each cavity, all of equal length." + cnt
    return f"Group '{g}', defined by you." + cnt


GEO_HELP = {
    "cav_W": "Width of the cavity (across the gate direction).",
    "cav_L": "Flow length of the cavity: from the gate to the far end.",
    "cav_H": "Wall thickness (at the gate). Sets the cooling time and the gate / runner rules.",
    "cav_D": "Diameter of the disk. The gate is on the rim; the disk fills like a strip of the same area.",
    "cav_H2": "Stepped plate: wall thickness of the zone far from the gate.",
    "cav_L2": "Stepped plate: length of the far zone, measured back from the end of the plate.",
    "cav_hole_D": "Diameter of the through-hole. The flow section is narrower where the hole is.",
    "cav_hole_x": "Distance from the gate to the center of the hole, along the flow.",
    "cav_V": "Volume of one part, e.g. from CAD. Thickness is taken as volume / projected area.",
    "cav_A": "Area of one part seen in the opening direction of the mold (it sets the clamp force).",
    "first": "Length of the main runner from the sprue center to the first station (first branch-off).",
    "pitch": "Distance between two stations along the main runner.",
    "L_branch": "Length of a branch from the main runner to the gate.",
    "R_min": "Radial layout: arm length from sprue to gate (grows automatically if the cavities do not fit).",
    "gap": "Radial layout: gap between neighboring cavities.",
    "a": "Hybrid layout: length of the vertical step of the H part.",
    "L_gate": "Length of the gate channel.",
    "gate_D_in": "Conical gate: diameter at the runner end. 0 means a straight gate.",
    "sprue_D": "Mean diameter of the sprue.",
    "sprue_L": "Sprue length (from the machine nozzle to the parting plane).",
}
