"""Matplotlib drawings used by the app (no Qt here, so they also work in scripts)."""
from __future__ import annotations

import logging
import math

import matplotlib
import numpy as np
from matplotlib import cm, colors
from matplotlib.patches import Circle, Polygon

INK = "#1d2433"
MUTED = "#6b7280"
RUNNER = "#5b7db1"
GATE = "#1d2433"
ACCENT = "#2563eb"
def size_text(d, kind, D):
    """Size label of a segment [mm]: Ø for round sections, width x thickness for rectangular gates."""
    gs = getattr(d, "gate_shape", "round") if kind == "gate" else "round"
    if gs == "rect":
        w = next((s.sec.W * 1e3 for s in d.net.segs if s.kind == "gate" and s.sec is not None), 0.0)
        return f"{w:g}×{D:.2f}"
    return f"half Ø{D:.2f}" if gs == "half" else f"Ø{D:.2f}"


PARTS = {"sprue": ("Sprue", "#94a3b8"), "runner": ("Runner", "#5b7db1"), "gate": ("Gate", "#f59e0b"),
         "cavity": ("Cavity", "#10b981"), "held": ("Held (cavity already full)", "#a7f3d0")}
FILL_CMAP = colors.LinearSegmentedColormap.from_list(
    "fill", ["#93c5fd", "#bbf7d0", "#fde68a", "#fdba74", "#fca5a5"])
SERIES = ["#2563eb", "#f97316", "#10b981", "#e11d48", "#7c3aed", "#0891b2", "#ca8a04", "#4b5563"]


# equal-scale views that fill the panel let matplotlib stretch one pair of limits; that is intended, so no console note
logging.getLogger("matplotlib.axes._base").addFilter(lambda r: "Ignoring fixed" not in r.getMessage())

def style_axes(ax, title=None):
    ax.set_facecolor("white")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#cbd5e1")
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(alpha=0.25, lw=0.6)
    if title:
        ax.set_title(title, fontsize=10, color=INK, loc="left", pad=8, fontweight="bold")


def _shape_of(d, c):
    sh = getattr(d, "shapes", None) or {}
    return sh.get(c) or sh.get("*")


def _dims(d, c, W0, L0):
    sh = _shape_of(d, c)
    if sh is not None:
        return sh.bw, sh.bl
    return d.cav_dims.get(c, (W0, L0))


def _cav_poly(x, y, ang, W, L, frac=1.0, sh=None):
    """Outline of a cavity whose gate is at (x, y) and which extends along `ang`; frac < 1: the filled part."""
    ux, uy = math.cos(ang), math.sin(ang)
    vx, vy = -uy, ux
    Lf = L * frac
    if sh is not None and "disk" in sh.draw:                      # circle, cut at the melt front
        r = L / 2
        pts = []
        for k in range(48):
            a = 2 * math.pi * k / 48
            u, v = min(r - r * math.cos(a), Lf), r * math.sin(a)
            pts.append((x + u * ux + v * vx, y + u * uy + v * vy))
        return pts
    return [(x + W / 2 * vx, y + W / 2 * vy), (x - W / 2 * vx, y - W / 2 * vy),
            (x - W / 2 * vx + Lf * ux, y - W / 2 * vy + Lf * uy), (x + W / 2 * vx + Lf * ux, y + W / 2 * vy + Lf * uy)]


def _cav_extras(ax, x, y, ang, W, sh, z=4):
    """Hole and thickness step of a cavity shape, drawn over its outline."""
    if sh is None:
        return
    ux, uy = math.cos(ang), math.sin(ang)
    vx, vy = -uy, ux
    if "hole" in sh.draw:
        xh, Dh = sh.draw["hole"]
        ax.add_patch(Circle((x + xh * ux, y + xh * uy), Dh / 2, facecolor="white", edgecolor=INK, lw=0.8, zorder=z))
    if "step" in sh.draw:
        xs = sh.draw["step"]
        ax.plot([x + xs * ux + W / 2 * vx, x + xs * ux - W / 2 * vx], [y + xs * uy + W / 2 * vy, y + xs * uy - W / 2 * vy],
                color=INK, lw=0.8, ls="--", zorder=z)


def draw_layout(fig, d, e, W0, L0, frame=None, show_labels=True):
    """Layout in the parting plane. Cavity color = fill end time (frame=None) or the melt front at
    animation step `frame` (cavity filled from its gate up to the current fraction)."""
    fig.clear()
    ax = fig.add_subplot(111)
    names = e["cav_names"]
    tc = dict(zip(names, e["t_cav"]))
    tmin, tmax = min(tc.values()), max(tc.values())
    tm = 0.5 * (tmin + tmax)
    half = max(0.5 * (tmax - tmin), 0.05 * tm)            # at least +-5 %: a balanced layout looks uniform
    tmin, tmax = tm - half, tm + half
    cmap = FILL_CMAP
    norm = colors.Normalize(tmin, tmax)
    seg_D = {s.name: s.D * 1e3 for s in d.net.segs}
    group_of = {nm: g for g, nms in d.groups.items() for nm in nms}
    labelled = set()
    seg_kind = {s.name: s.kind for s in d.net.segs}
    gate_of = getattr(d, "gate_of", {})
    sym = not d.cav_dims                                       # built-in layouts: label one quadrant only
    for nm, (x0, y0, x1, y1) in d.xy.items():
        D = seg_D[nm]
        gate = seg_kind[nm] == "gate"
        ax.plot([x0, x1], [y0, y1], color=GATE if gate else RUNNER, lw=max(0.9 * D, 1.0), solid_capstyle="round",
                zorder=2)
        g = group_of.get(nm, nm)
        if show_labels and not gate and g not in labelled and (not sym or ((x0 >= 0 or x1 > 0) and y0 >= -1e-9
                                                                            and y1 >= -1e-9)):
            labelled.add(g)
            ax.annotate(f"Ø{D:.2f}", ((x0 + x1) / 2, (y0 + y1) / 2), xytext=(3, 4), textcoords="offset points",
                        fontsize=7.5, color="#1e3a8a", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
    fi = None if frame is None else e["hist_f"][frame]
    for i, c in enumerate(names):
        v = d.cav_xy[c]
        x, y, sy = v[:3]
        ang = math.radians(v[3] if len(v) > 3 else 90 * sy)
        ux, uy = math.cos(ang), math.sin(ang)
        W, L = _dims(d, c, W0, L0)
        sh = _shape_of(d, c)
        gname = gate_of.get(c, "gate" + c)
        if fi is None:
            ax.add_patch(Polygon(_cav_poly(x, y, ang, W, L, sh=sh), facecolor=cmap(norm(tc[c])), edgecolor=INK, lw=0.8,
                                 zorder=3))
            if show_labels:
                txt = INK
                lp = 0.5                                   # label position along the cavity; keep clear of a hole
                if sh is not None and "hole" in sh.draw:
                    xh, Dh = sh.draw["hole"]
                    lp = (xh + Dh / 2 + L) / (2 * L) if xh < 0.6 * L else (xh - Dh / 2) / (2 * L)
                ax.text(x + ux * L * lp, y + uy * L * lp, f"{c}\n{tc[c]:.3f} s\ngate {size_text(d, 'gate', seg_D[gname])}", ha="center",
                        va="center", fontsize=7, color=txt, fontweight="bold", zorder=4)
        else:
            f = float(fi[i])
            ax.add_patch(Polygon(_cav_poly(x, y, ang, W, L, sh=sh), facecolor="#f1f5f9", edgecolor=INK, lw=0.8, zorder=3))
            if f > 0:
                ax.add_patch(Polygon(_cav_poly(x, y, ang, W, L, f, sh=sh), facecolor="#fca5a5" if f >= 1 else "#93c5fd",
                                     edgecolor="none", alpha=0.85, zorder=3))
            ax.text(x + ux * L / 2, y + uy * L / 2, f"{100 * f:.0f} %", ha="center", va="center", fontsize=8,
                    color=INK, fontweight="bold", zorder=4)
        _cav_extras(ax, x, y, ang, W, sh, z=3.5)
    ax.plot(0, 0, "o", color="#e11d48", ms=9, zorder=6)
    ax.plot(0, 0, "o", color="white", ms=4, zorder=7)
    ax.set_aspect("equal", adjustable="datalim")
    ax.margins(0.06)
    style_axes(ax)
    ax.set_xlabel("x [mm]", fontsize=8, color=MUTED)
    ax.set_ylabel("y [mm]", fontsize=8, color=MUTED)
    if fi is None:
        sm = cm.ScalarMappable(norm=norm, cmap=cmap)
        cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02)
        cb.set_label("Fill end time [s]", fontsize=8, color=MUTED)
        cb.ax.tick_params(labelsize=7, colors=MUTED)
        ax.set_title(f"{d.label}: cavity color shows the fill end time", fontsize=10, loc="left", color=INK,
                     fontweight="bold")
    else:
        ax.set_title(f"t = {e['hist_t'][frame]:.3f} s   (blue: filling, red: full)", fontsize=10, loc="left",
                     color=INK, fontweight="bold")
    fig.tight_layout()


def key_sketch(fig, rect, d, W0, L0, colors):
    """Small map of the mold in a corner of a plot: every cavity with its name, so the names used on the axes
    and in the legends can be found. colors: {cavity name: color} for the cavities the plot shows."""
    if d is None or not getattr(d, "cav_xy", None):
        return None
    ax = fig.add_axes(rect)
    ax.set_axis_off()
    for (x0, y0, x1, y1) in d.xy.values():
        ax.plot([x0, x1], [y0, y1], color="#94a3b8", lw=1.2, solid_capstyle="round", zorder=2)
    n = len(d.cav_xy)
    fs = 6.5 if n <= 8 else 5.5 if n <= 12 else 4.5
    for c, v in d.cav_xy.items():
        x, y, sy = v[:3]
        ang = math.radians(v[3] if len(v) > 3 else 90 * sy)
        W, L = _dims(d, c, W0, L0)
        col = colors.get(c)
        poly = _cav_poly(x, y, ang, W, L, sh=_shape_of(d, c))
        ax.add_patch(Polygon(poly, facecolor=col or "#f1f5f9", edgecolor=col or "#cbd5e1", lw=0.6,
                             alpha=0.9 if col else 1.0, zorder=1))
        cx, cy = np.mean(np.asarray(poly), axis=0)
        ax.text(cx, cy, c, ha="center", va="center", fontsize=fs, color="white" if col else "#475569",
                fontweight="bold" if col else "normal", zorder=3)
    ax.plot(0, 0, "o", color="#e11d48", ms=4, zorder=4)
    ax.set_aspect("equal", adjustable="datalim")
    ax.autoscale_view()
    ax.set_title("Where the cavities are (red dot = sprue)", fontsize=7, color=MUTED, pad=2)
    return ax


def draw_fill_curves(fig, e, frame=None, d=None, W0=20.0, L0=40.0):
    fig.clear()
    ax1 = fig.add_subplot(121)
    ax2 = fig.add_subplot(122)
    t = e["hist_t"]
    F = e["hist_f"]
    t_c = np.asarray(e["t_cav"])
    # one line per distinct fill time (symmetric cavities overlap)
    seen = []
    key_cols = {}
    for i, nm in enumerate(e["cav_names"]):
        key = round(float(t_c[i]), 4)
        if key in seen:
            continue
        seen.append(key)
        col = SERIES[(len(seen) - 1) % len(SERIES)]
        for n_ in (n for j, n in enumerate(e["cav_names"]) if round(float(t_c[j]), 4) == key):
            key_cols[n_] = col
        same = [n for j, n in enumerate(e["cav_names"]) if round(float(t_c[j]), 4) == key]
        lab = same[0] if len(same) == 1 else f"{same[0]} (+{len(same) - 1})"
        ax1.plot(t, 100 * F[:, i], color=col, lw=2, label=f"{lab}: {t_c[i]:.3f} s")
    style_axes(ax1, "Filled fraction of each cavity")
    ax1.set_xlabel("t [s]", fontsize=8, color=MUTED)
    ax1.set_ylabel("filled volume [%]", fontsize=8, color=MUTED)
    ax1.legend(fontsize=7, frameon=False, loc="lower right")
    tot = (F * np.asarray(e["cav_V"])).sum(axis=1) / np.sum(e["cav_V"])
    if e.get("corrected"):
        # corrected model: the whole history; the peak near the end of fill is the reported injection pressure
        ax2.plot(t, e["hist_p"] / 1e6, color=ACCENT, lw=2)
        kp = int(np.argmax(e["hist_p"]))
        ax2.plot(t[kp], e["hist_p"][kp] / 1e6, "o", color="#e11d48", ms=6)
        ax2.annotate(f"injection pressure {e['hist_p'][kp] / 1e6:.2f} MPa", (t[kp], e["hist_p"][kp] / 1e6),
                     xytext=(-8, -4), textcoords="offset points", ha="right", va="top", fontsize=8, color="#e11d48")
        style_axes(ax2, "Pressure at the sprue inlet (rises when early cavities are full)")
    else:
        # original model: up to V/P (99 % of the total volume); after that the last cavity fills alone
        k = int(min(np.searchsorted(tot, 0.99) + 1, len(t)))
        ax2.plot(t[:k], e["hist_p"][:k] / 1e6, color=ACCENT, lw=2)
        ax2.axvline(t[k - 1], color=MUTED, lw=1, ls=":")
        ax2.text(t[k - 1], ax2.get_ylim()[0], " V/P", fontsize=7.5, color=MUTED, va="bottom")
        style_axes(ax2, "Pressure at the sprue inlet, up to V/P")
    ax2.set_xlabel("t [s]", fontsize=8, color=MUTED)
    ax2.set_ylabel("p [MPa]", fontsize=8, color=MUTED)
    if frame is not None:
        for ax in (ax1, ax2):
            ax.axvline(t[frame], color="#ef4444", lw=1, ls="--")
    fig.tight_layout()
    if d is not None and getattr(d, "cav_xy", None):
        fig.subplots_adjust(bottom=0.36)
        key_sketch(fig, (0.25, 0.01, 0.5, 0.24), d, W0, L0, key_cols)


def draw_budget(fig, e, d=None, W0=20.0, L0=40.0):
    """Stacked pressure budget along each distinct cavity path: at the moment of highest pressure (corrected
    model) or at V/P switch-over (original model)."""
    fig.clear()
    ax = fig.add_subplot(111)
    rows, labels = [], []
    for nm, b in zip(e["cav_names"], e["budget"]):
        key = tuple(round(v / 1e4) for v in b.values())
        if key in [tuple(round(v / 1e4) for v in r.values()) for r in rows]:
            continue
        rows.append(b)
        labels.append(nm)
    keys = [tuple(round(v / 1e4) for v in r.values()) for r in rows]
    same = {l: [nm for nm, b in zip(e["cav_names"], e["budget"]) if tuple(round(v / 1e4) for v in b.values()) == k]
            for l, k in zip(labels, keys)}
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    for k, (lab, col) in PARTS.items():
        vals = np.array([r.get(k, 0.0) / 1e6 for r in rows])
        if not vals.any():
            continue
        ax.barh(y, vals, left=left, color=col, label=lab, height=0.55, edgecolor="white")
        for yi, (l0, v) in enumerate(zip(left, vals)):
            if v > 0.06 * max(1e-9, (left + vals).max()):
                ax.text(l0 + v / 2, yi, f"{v:.2f}", ha="center", va="center", fontsize=7.5, color="white",
                        fontweight="bold")
        left += vals
    for yi, tot in enumerate(left):
        ax.text(tot, yi, f"  {tot:.2f} MPa", va="center", fontsize=8, color=INK)
    ax.set_yticks(y, [f"cavity {l}" + (f"\n(same: {', '.join(same[l][1:4])}{'…' if len(same[l]) > 4 else ''})"
                                       if len(same[l]) > 1 else "") for l in labels], fontsize=8)
    for tick, col in zip(ax.get_yticklabels(), SERIES):
        tick.set_color(col)
    ax.invert_yaxis()
    style_axes(ax, (f"Pressure budget at the pressure peak, t = {e['budget_t']:.3f} s (sprue → cavity)"
                    if e.get("corrected") else "Pressure budget at V/P switch-over (sprue → cavity)"))
    ax.set_xlabel("pressure drop [MPa]", fontsize=8, color=MUTED)
    ax.set_xlim(0, left.max() * 1.2)
    ax.legend(fontsize=8, frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    fig.tight_layout()
    if d is not None and getattr(d, "cav_xy", None):
        fig.subplots_adjust(bottom=0.42)
        key_sketch(fig, (0.25, 0.01, 0.5, 0.25), d, W0, L0,
                   {nm: SERIES[i % len(SERIES)] for i, l in enumerate(labels) for nm in same[l]})


def draw_compare(fig, runs):
    fig.clear()
    if not runs:
        ax = fig.add_subplot(111)
        ax.axis("off")
        ax.text(0.5, 0.5, "Use \"Add to comparison\" to collect results here.", ha="center",
                va="center", fontsize=10, color=MUTED, transform=ax.transAxes)
        return
    keys = [("Imbalance", "%"), ("Injection pressure", "MPa"), ("Clamp force", "t"), ("Runner volume", "cm³")]
    names = [r["label"] for r in runs]
    for k, (key, unit) in enumerate(keys):
        ax = fig.add_subplot(1, 4, k + 1)
        vals = [r["values"][key] for r in runs]
        ax.bar(range(len(runs)), vals, color=[SERIES[i % len(SERIES)] for i in range(len(runs))], width=0.6)
        for i, v in enumerate(vals):
            ax.text(i, v, f"{v:.2f}", ha="center", va="bottom", fontsize=7, color=INK)
        ax.set_xticks(range(len(runs)), [str(i + 1) for i in range(len(runs))], fontsize=8)
        style_axes(ax, f"{key} [{unit}]")
        ax.set_ylim(0, max(vals + [1e-9]) * 1.2)
    fig.text(0.01, 0.01, "   ".join(f"{i + 1}: {n}" for i, n in enumerate(names)), fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.05, 1, 1))


GROUP_COLS = ["#2563eb", "#f97316", "#10b981", "#a855f7", "#e11d48", "#0891b2", "#ca8a04", "#64748b",
              "#db2777", "#4f46e5"]


def draw_schematic(fig, d, title_of, layout, geo, highlight=None):
    """Small explanatory sketch: every diameter group in its own color with its name, dimension arrows for the
    geometry fields, the selected group highlighted."""
    fig.clear()
    ax = fig.add_axes((0.01, 0.01, 0.98, 0.98))
    ax.set_axis_off()
    group_of = {nm: g for g, nms in d.groups.items() for nm in nms}
    gcol = {g: GROUP_COLS[i % len(GROUP_COLS)] for i, g in enumerate(d.groups)}
    seg_D = {s.name: s.D * 1e3 for s in d.net.segs}
    seg_kind = {s.name: s.kind for s in d.net.segs}
    W0, L0 = geo.get("cav_W", 20.0), geo.get("cav_L", 40.0)
    for c, v in d.cav_xy.items():
        x, y, sy = v[:3]
        ang = math.radians(v[3] if len(v) > 3 else 90 * sy)
        W, L = _dims(d, c, W0, L0)
        sh = _shape_of(d, c)
        ax.add_patch(Polygon(_cav_poly(x, y, ang, W, L, sh=sh), facecolor="#f1f5f9", edgecolor="#cbd5e1", lw=0.6,
                             zorder=1))
        _cav_extras(ax, x, y, ang, W, sh, z=1.5)
        k = 0.22 if not d.cav_dims else 0.5          # near the gate: the quarter view cuts the far end off
        ax.text(x + k * L * math.cos(ang), y + k * L * math.sin(ang), (c if d.cav_dims else f"cavity\n{c}"), ha="center", va="center",
                fontsize=6.5 if len(d.cav_xy) <= 8 else 5.5, color="#475569", zorder=1.6, clip_on=True)
    done = set()
    sym = not d.cav_dims
    for nm, (x0, y0, x1, y1) in d.xy.items():
        g = group_of.get(nm)
        hl = highlight is not None and g == highlight
        col = gcol.get(g, "#94a3b8")
        if highlight is not None and not hl:
            col = "#cbd5e1"
        ax.plot([x0, x1], [y0, y1], color=col, lw=(4.5 if hl else 2.4), solid_capstyle="round", zorder=3 if hl else 2)
        if g and g not in done and (not sym or (max(x0, x1) > 0 and min(y0, y1) >= -1e-9)):
            done.add(g)
            ax.annotate(f"{title_of(g)}  {size_text(d, seg_kind[nm], seg_D[nm])}", ((x0 + x1) / 2, (y0 + y1) / 2), xytext=(4, 4),
                        textcoords="offset points", fontsize=7, color=gcol[g] if (highlight in (None, g)) else MUTED,
                        fontweight="bold" if hl else "normal", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.plot(0, 0, "o", color="#e11d48", ms=7, zorder=6)
    ax.annotate("sprue", (0, 0), xytext=(-4, -11), textcoords="offset points", fontsize=7, color="#e11d48",
                ha="right")
    # dimension arrows (built-in layouts, upper-left quadrant so they do not hide the labels)
    arr = dict(arrowstyle="<->", color=MUTED, lw=0.8, shrinkA=0, shrinkB=0)

    def dim(p0, p1, text, off=(0, 0)):
        ax.annotate("", p0, p1, arrowprops=arr, zorder=4)
        ax.text((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1], text, fontsize=6.5, color=MUTED,
                ha="center", va="center", zorder=4, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))

    if layout in ("fishbone", "end-fed", "H") and "first" in geo:
        sgn = 1
        f, pch, lb = geo["first"], geo["pitch"], geo["L_branch"]
        xmax_ = max(v for (x0, y0, x1, y1) in d.xy.values() for v in (x0, x1))
        yy = -lb * 0.45
        dim((0, yy), (sgn * f, yy), "first station")
        if d.n_cav >= (4 if layout == "end-fed" else 8):
            dim((sgn * f, yy), (sgn * (f + pch), yy), "station pitch")
        x = sgn * f
        if layout != "H":
            dim((x - 0.05 * xmax_, 0), (x - 0.05 * xmax_, lb), "branch\nlength", off=(-0.07 * xmax_, 0))
    if layout == "radial" and d.xy:
        x0, y0, x1, y1 = next(iter(d.xy.values()))
        dim((x0 - 4, y0), (x1 - 4, y1), "arm length", off=(-8, 0))
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.margins(0.04)
    if sym and d.xy:                     # symmetric layout: show the upper-right quarter, enlarged
        xs = [v for (x0, y0, x1, y1) in d.xy.values() for v in (x0, x1)]
        ys = [v for (x0, y0, x1, y1) in d.xy.values() for v in (y0, y1)]
        xmax = max(xs) + W0 / 2
        yg = max(ys)
        ax.set_aspect("auto")                # a sketch: fill the panel instead of keeping the scale
        ax.set_xlim(-0.15 * xmax, 1.25 * xmax)
        ax.set_ylim(-0.5 * yg - 4, yg + 0.45 * L0)
        ax.text(0.99, 0.01, "upper right quarter; the other cavities mirror it", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=6.5, color=MUTED)
    return gcol


def draw_message(fig, text):
    fig.clear()
    ax = fig.add_subplot(111)
    ax.axis("off")
    ax.text(0.5, 0.5, text, ha="center", va="center", fontsize=10, color=MUTED, transform=ax.transAxes, wrap=True)


def draw_viscosity(fig, mat: dict, segs=None):
    """Viscosity against shear rate at the melt temperature. Cross-WLF: also at +-20 degC and the fitted power
    law. Markers: wall shear rate of the sprue, runners and gates of the last result (largest flow of each)."""
    from me455.rheology import CrossWLF
    fig.clear()
    ax = fig.add_subplot(111)
    g = np.logspace(0, 6, 300)
    T = float(mat["T_melt"])
    if (mat.get("model") or "power") == "cross_wlf":
        cw = CrossWLF.from_dict(mat.get("cross"))
        for dT, col, lw in ((-20, "#93c5fd", 1.3), (20, "#fca5a5", 1.3), (0, ACCENT, 2.4)):
            ax.loglog(g, cw.eta(g, T + dT), color=col, lw=lw, label=f"Cross-WLF at {T + dT:g} °C")
        m, n = cw.power_law(T)
        gw = np.logspace(2, 4, 20)
        ax.loglog(gw, m * gw ** (n - 1), color=INK, lw=1.2, ls="--",
                  label=f"closest power law, 100–10 000 1/s: m = {m:.4g}, n = {n:.3f}")
        eta = lambda x: cw.eta(x, T)                                            # noqa: E731
        title = f"{mat.get('name', '')}: Cross-WLF viscosity"
    else:
        m, n = float(mat["m"]), float(mat["n"])
        ax.loglog(g, m * g ** (n - 1), color=ACCENT, lw=2.4, label=f"power law: m = {m:.4g} Pa·sⁿ, n = {n:.3g}")
        eta = lambda x: m * x ** (n - 1)                                        # noqa: E731
        title = f"{mat.get('name', '')}: power-law viscosity (one temperature)"
    if segs:
        seen = set()
        for s in segs:
            gd = float(s["gdot"])
            if not gd > 0:
                continue
            lab, col = PARTS[s["kind"]]
            ax.loglog(gd, eta(gd), "o", ms=7, color=col, mec="white", mew=0.8, zorder=5,
                      label=f"{lab.lower()} wall shear rate (this design)" if s["kind"] not in seen else None)
            seen.add(s["kind"])
    style_axes(ax, title)
    ax.set_xlabel("shear rate γ̇ [1/s]", fontsize=8, color=MUTED)
    ax.set_ylabel("viscosity η [Pa·s]", fontsize=8, color=MUTED)
    ax.grid(alpha=0.25, lw=0.6, which="both")
    ax.legend(fontsize=8, frameon=False, loc="lower left")
    fig.tight_layout()
