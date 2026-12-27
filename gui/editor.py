"""System editor: draw or import a runner system, edit it in tables, see it live."""
from __future__ import annotations

import copy
import math

import numpy as np
from matplotlib.patches import Polygon
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QButtonGroup, QFileDialog, QHBoxLayout, QHeaderView, QLabel,
                               QMessageBox, QPushButton, QSplitter, QTableWidget, QTableWidgetItem, QTabWidget,
                               QVBoxLayout, QWidget)

from me455 import custom as CU

from . import plots
from .widgets import NumField, PlotPanel

MODES = [("select", "☝ Browse", "Just look, zoom and pan."),
         ("runner", "━ Draw runner", "Click: start, click: end. The chain goes on; right click ends it. "
                                     "A click close to an existing node connects to that node."),
         ("gate", "▬ Draw gate", "Drawn like a runner, makes a segment of kind gate."),
         ("cavity", "▭ Add cavity", "Click an end node: a cavity with the default size, along the direction of the segment."),
         ("sprue", "◎ Sprue", "Click the node the sprue sits on."),
         ("delete", "✕ Delete", "Click a node: the node and everything attached to it is removed. Click the middle of a "
                                "segment: the segment is removed.")]

NODE_COLS = ["Name", "x [mm]", "y [mm]"]
SEG_COLS = ["A", "B", "Kind", "Ø initial", "Ø current", "Group", "L [mm]"]
SEG_KEYS = ["a", "b", "kind", "D", "Dnow", "group", "L"]   # Dnow is shown only: the group diameter in use
CAV_COLS = ["Name", "Node", "Direction [°]", "W [mm]", "L [mm]", "H [mm]", "V [mm³] (empty = W·L·H)"]
CAV_KEYS = ["name", "node", "ang", "W", "L", "H", "V"]


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


class SystemEditor(QWidget):
    changed = Signal()
    request_from_layout = Signal()

    def __init__(self, get_project):
        super().__init__()
        self.get_project = get_project
        self.mode = "select"
        self._fit = True
        self.chain = None                                     # node the next drawn segment starts from
        v = QVBoxLayout(self)
        v.setContentsMargins(6, 6, 6, 6)

        tb = QHBoxLayout()
        for text, fn, tip in (("Empty system", self.clear, "Delete everything and start empty."),
                              ("Start from the selected layout", self.request_from_layout.emit,
                               "Turn the ready-made layout of the left panel (e.g. fishbone) into an editable system."),
                              ("Import parts (STEP/STL)…", self.import_parts,
                               "Every solid becomes a cavity; a straight arm is drawn from the sprue to each part."),
                              ("Import runners (DXF)…", self.import_dxf,
                               "Layer names: RUNNER_6, GATE_1.6, CAVITY_2, SPRUE."),
                              ("Automatic straight arms", self.auto,
                               "Delete the segments, then a straight arm + gate from the sprue to every cavity.")):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            tb.addWidget(b)
        tb.addStretch(1)
        v.addLayout(tb)

        mb = QHBoxLayout()
        self.mode_grp = QButtonGroup(self)
        for key, text, tip in MODES:
            b = QPushButton(text)
            b.setCheckable(True)
            b.setToolTip(tip)
            b.setObjectName("modeBtn")
            b.setChecked(key == "select")
            self.mode_grp.addButton(b)
            b.clicked.connect(lambda _=False, k=key, t=tip: self.set_mode(k, t))
            mb.addWidget(b)
        mb.addSpacing(12)
        mb.addWidget(QLabel("Runner Ø"))
        self.d_run = NumField(5.0, width=52)
        mb.addWidget(self.d_run)
        mb.addWidget(QLabel("Gate Ø"))
        self.d_gate = NumField(1.6, width=52)
        mb.addWidget(self.d_gate)
        mb.addWidget(QLabel("Cavity W×L×H"))
        self.cw, self.cl, self.ch = NumField(20.0, width=44), NumField(40.0, width=44), NumField(2.0, width=44)
        for f in (self.cw, self.cl, self.ch):
            mb.addWidget(f)
        mb.addWidget(QLabel("Grid"))
        self.grid = NumField(0.5, width=44)
        mb.addWidget(self.grid)
        mb.addStretch(1)
        v.addLayout(mb)
        b = QPushButton("⤢ Fit")
        b.clicked.connect(self.fit)
        mb.insertWidget(mb.count() - 1, b)
        self.hint = QLabel(MODES[0][2])
        self.hint.setObjectName("hint")
        v.addWidget(self.hint)

        sp = QSplitter(Qt.Horizontal)
        self.plot = PlotPanel(figsize=(7, 5))
        self.plot.canvas.mpl_connect("button_press_event", self._click)
        sp.addWidget(self.plot)
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        self.tabs = QTabWidget()
        self.t_nodes = self._table(NODE_COLS)
        self.t_segs = self._table(SEG_COLS)
        self.t_cavs = self._table(CAV_COLS)
        for t, name in ((self.t_nodes, "Nodes"), (self.t_segs, "Segments"), (self.t_cavs, "Cavities")):
            w = QWidget()
            wl = QVBoxLayout(w)
            wl.setContentsMargins(0, 4, 0, 0)
            wl.addWidget(t)
            row = QHBoxLayout()
            b = QPushButton("Add row")
            b.clicked.connect(lambda _=False, t=t: self._add_row(t))
            row.addWidget(b)
            b = QPushButton("Delete selected row")
            b.clicked.connect(lambda _=False, t=t: self._del_row(t))
            row.addWidget(b)
            row.addStretch(1)
            wl.addLayout(row)
            self.tabs.addTab(w, name)
        rv.addWidget(self.tabs, 1)
        self.msg = QLabel()
        self.msg.setWordWrap(True)
        rv.addWidget(self.msg)
        sp.addWidget(right)
        sp.setSizes([640, 520])
        v.addWidget(sp, 1)

    # ------------------------------------------------------------------ helpers
    @property
    def sys(self):
        return self.get_project().custom

    @staticmethod
    def _d_now(sg, diam):
        """Diameter the analysis uses [mm]: the group value (optimized or typed) if there is one, else the drawn one."""
        g = sg.get("group")
        return _f(diam[g]) if g and g in diam else _f(sg.get("D"))

    @staticmethod
    def _seg_len(sg, pos):
        """Length used by the model [mm]: the typed L, otherwise the straight distance between the two nodes."""
        try:
            if sg.get("L") not in ("", None):
                return float(sg["L"])
            return math.dist(pos[sg["a"]], pos[sg["b"]])
        except (KeyError, TypeError, ValueError):
            return None

    def _table(self, cols):
        t = QTableWidget(0, len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.verticalHeader().setVisible(False)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        t.setSelectionBehavior(QAbstractItemView.SelectRows)
        t.itemChanged.connect(lambda it, t=t: self._edited(t, it))
        return t

    def set_mode(self, k, tip):
        self.mode = k
        self.chain = None
        self.hint.setText(tip)
        self.redraw()

    def _new_node(self, x, y):
        names = {n["name"] for n in self.sys["nodes"]}
        i = len(names) + 1
        while f"N{i}" in names:
            i += 1
        self.sys["nodes"].append(dict(name=f"N{i}", x=round(x, 4), y=round(y, 4)))
        return f"N{i}"

    def _pos(self):
        return {n["name"]: (float(n["x"]), float(n["y"])) for n in self.sys["nodes"]}

    def _near_node(self, x, y, r):
        best, bd = None, r
        for nm, p in self._pos().items():
            dd = math.dist(p, (x, y))
            if dd < bd:
                best, bd = nm, dd
        return best

    # ------------------------------------------------------------------ mouse
    def _click(self, ev):
        if ev.inaxes is None or self.mode == "select" or self.plot.tb.mode:
            return
        ax = ev.inaxes
        x0, x1 = ax.get_xlim()
        r = 0.025 * abs(x1 - x0)
        g = self.grid.value() or 0.0
        x, y = ev.xdata, ev.ydata
        if g > 0:
            x, y = round(x / g) * g, round(y / g) * g
        s = self.sys
        if ev.button == 3:                                         # right click ends a chain
            self.chain = None
            self.redraw()
            return
        hit = self._near_node(ev.xdata, ev.ydata, r)
        if self.mode in ("runner", "gate"):
            node = hit or self._new_node(x, y)
            if not s["nodes"] or (len(s["nodes"]) == 1 and not s.get("sprue")):
                s["sprue"] = s["sprue"] or node
            if self.chain is None:
                self.chain = node
            elif node != self.chain:
                D = (self.d_gate if self.mode == "gate" else self.d_run).value() or 1.0
                s["segs"].append(dict(a=self.chain, b=node, kind=self.mode, D=D, group="", L=""))
                self.chain = node
        elif self.mode == "sprue" and hit:
            s["sprue"] = hit
        elif self.mode == "cavity" and hit:
            pos = self._pos()
            nb = [sg["a"] if sg["b"] == hit else sg["b"] for sg in s["segs"] if hit in (sg["a"], sg["b"])]
            ang = 90.0
            if len(nb) == 1:
                (ax_, ay_), (bx, by) = pos[nb[0]], pos[hit]
                ang = math.degrees(math.atan2(by - ay_, bx - ax_))
            names = {c["name"] for c in s["cavs"]}
            i = len(names) + 1
            while f"C{i}" in names:
                i += 1
            s["cavs"] = [c for c in s["cavs"] if c["node"] != hit]
            s["cavs"].append(dict(name=f"C{i}", node=hit, ang=round(ang, 3), W=self.cw.value() or 20.0,
                                  L=self.cl.value() or 40.0, H=self.ch.value() or 2.0, V=""))
        elif self.mode == "delete":
            if hit:
                s["nodes"] = [n for n in s["nodes"] if n["name"] != hit]
                s["segs"] = [sg for sg in s["segs"] if hit not in (sg["a"], sg["b"])]
                s["cavs"] = [c for c in s["cavs"] if c["node"] != hit]
                if s.get("sprue") == hit:
                    s["sprue"] = ""
            else:
                pos = self._pos()
                best, bd = None, r
                for i, sg in enumerate(s["segs"]):
                    m = np.mean([pos[sg["a"]], pos[sg["b"]]], axis=0)
                    dd = math.dist(m, (ev.xdata, ev.ydata))
                    if dd < bd:
                        best, bd = i, dd
                if best is not None:
                    del s["segs"][best]
        self.refresh()
        self.changed.emit()

    # ------------------------------------------------------------------ tables
    def refresh(self):
        s = self.sys
        self._fill(self.t_nodes, [[n["name"], n["x"], n["y"]] for n in s["nodes"]])
        self._fill(self.t_segs, [[sg.get(k, "") for k in SEG_KEYS] for sg in s["segs"]])
        pos = self._pos()
        diam = self.get_project().diameters
        self.t_segs.horizontalHeaderItem(SEG_KEYS.index("D")).setToolTip("The diameter you drew or imported at the start.")
        self.t_segs.horizontalHeaderItem(SEG_KEYS.index("Dnow")).setToolTip(
            "The diameter the analysis uses. After an optimization the optimized value shows here. "
            "You can also type one; empty the cell to go back to the initial diameter.")
        self.t_segs.blockSignals(True)
        for i, sg in enumerate(s["segs"]):                  # diameter in use: group override, else the drawn one
            now = self._d_now(sg, diam)
            it = QTableWidgetItem("" if now is None else f"{now:.4g}")
            if sg.get("group") in diam and now != _f(sg.get("D")):
                f = it.font()
                f.setBold(True)
                it.setFont(f)
                it.setForeground(QColor("#047857"))
            else:
                it.setForeground(QColor("#6b7280"))
            self.t_segs.setItem(i, SEG_KEYS.index("Dnow"), it)
        self.t_segs.blockSignals(False)
        self.t_segs.blockSignals(True)                      # empty L = length taken from the drawing: show it in grey
        for i, sg in enumerate(s["segs"]):
            if sg.get("L") in ("", None):
                L = self._seg_len(sg, pos)
                it = QTableWidgetItem("" if L is None else f"{L:.4g}")
                it.setForeground(QColor("#6b7280"))
                it.setToolTip("Length measured from the drawing. Type here to use another length; "
                              "empty the cell to go back to the drawing.")
                self.t_segs.setItem(i, SEG_KEYS.index("L"), it)
        self.t_segs.blockSignals(False)
        self._fill(self.t_cavs, [[c.get(k, "") for k in CAV_KEYS] for c in s["cavs"]])
        self.redraw()

    def _fill(self, t, rows):
        t.blockSignals(True)
        t.setRowCount(len(rows))
        for i, r in enumerate(rows):
            for j, val in enumerate(r):
                t.setItem(i, j, QTableWidgetItem("" if val is None else (f"{val:.6g}" if isinstance(val, float)
                                                                        else str(val))))
        t.blockSignals(False)

    def _edited(self, t, it):
        s = self.sys
        r, c = it.row(), it.column()
        txt = it.text().strip()

        def num(x):
            return float(x.replace(",", ".")) if x != "" else ""
        try:
            if t is self.t_nodes:
                n = s["nodes"][r]
                if c == 0:
                    old = n["name"]
                    n["name"] = txt
                    for sg in s["segs"]:
                        sg["a"] = txt if sg["a"] == old else sg["a"]
                        sg["b"] = txt if sg["b"] == old else sg["b"]
                    for cv in s["cavs"]:
                        cv["node"] = txt if cv["node"] == old else cv["node"]
                    if s.get("sprue") == old:
                        s["sprue"] = txt
                else:
                    n["xy"[c - 1]] = num(txt)
            elif t is self.t_segs:
                k = SEG_KEYS[c]
                if k == "Dnow":
                    diam, g = self.get_project().diameters, s["segs"][r].get("group")
                    if not g:
                        QMessageBox.information(self, "Runner Studio", "Give this segment a group name first.")
                    elif txt == "":
                        diam.pop(g, None)
                    elif num(txt) > 0:
                        diam[g] = num(txt)
                else:
                    s["segs"][r][k] = num(txt) if k in ("D", "L") else txt
            else:
                k = CAV_KEYS[c]
                s["cavs"][r][k] = txt if k in ("name", "node") else num(txt)
        except ValueError:
            QMessageBox.warning(self, "Runner Studio", "This cell needs a number.")
        self.refresh()
        self.changed.emit()

    def _add_row(self, t):
        s = self.sys
        if t is self.t_nodes:
            self._new_node(0.0, 0.0)
        elif t is self.t_segs:
            ns = [n["name"] for n in s["nodes"]]
            s["segs"].append(dict(a=ns[0] if ns else "", b=ns[-1] if ns else "", kind="runner",
                                  D=self.d_run.value() or 5.0, group="", L=""))
        else:
            s["cavs"].append(dict(name=f"C{len(s['cavs']) + 1}", node="", ang=90.0, W=self.cw.value() or 20.0,
                                  L=self.cl.value() or 40.0, H=self.ch.value() or 2.0, V=""))
        self.refresh()
        self.changed.emit()

    def _del_row(self, t):
        rows = sorted({i.row() for i in t.selectedIndexes()}, reverse=True)
        key = {id(self.t_nodes): "nodes", id(self.t_segs): "segs", id(self.t_cavs): "cavs"}[id(t)]
        for r in rows:
            if key == "nodes":
                nm = self.sys["nodes"][r]["name"]
                self.sys["segs"] = [sg for sg in self.sys["segs"] if nm not in (sg["a"], sg["b"])]
                self.sys["cavs"] = [c for c in self.sys["cavs"] if c["node"] != nm]
            del self.sys[key][r]
        self.refresh()
        self.changed.emit()

    # ------------------------------------------------------------------ actions
    def clear(self):
        p = self.get_project()
        p.custom = CU.empty()
        self.chain = None
        self._fit = True
        self.refresh()
        self.changed.emit()

    def set_system(self, sysd, info=""):
        p = self.get_project()
        p.custom = sysd
        p.diameters = {}
        self.chain = None
        self._fit = True
        self.refresh()
        self.changed.emit()
        if info:
            QMessageBox.information(self, "Imported", info)

    def import_parts(self):
        from me455.cad_import import parts_to_system, read_parts
        fn, _ = QFileDialog.getOpenFileName(self, "Import parts", "", "CAD (*.step *.stp *.iges *.igs *.brep *.stl)")
        if not fn:
            return
        try:
            parts = read_parts(fn)
            sysd, info = parts_to_system(parts)
        except Exception as ex:                                  # noqa: BLE001
            QMessageBox.critical(self, "Runner Studio", f"The import failed:\n{ex}")
            return
        self.set_system(sysd, info + "\n\nThe sprue was put at the assembly center, with a straight arm and a gate "
                                     "to every part. You can change them with the drawing tools or in the tables.")

    def import_dxf(self):
        from me455.cad_import import read_dxf
        fn, _ = QFileDialog.getOpenFileName(self, "Import runners", "", "DXF (*.dxf)")
        if not fn:
            return
        try:
            sysd, info = read_dxf(fn, D_runner=self.d_run.value() or 5.0, D_gate=self.d_gate.value() or 1.6,
                                  H=self.ch.value() or 2.0)
        except Exception as ex:                                  # noqa: BLE001
            QMessageBox.critical(self, "Runner Studio", f"The import failed:\n{ex}")
            return
        self.set_system(sysd, info)

    def auto(self):
        if not self.sys.get("sprue") or not self.sys["cavs"]:
            QMessageBox.information(self, "Runner Studio", "A sprue node and cavities are needed first.")
            return
        keep = {self.sys["sprue"]} | {c["node"] for c in self.sys["cavs"]}
        base = dict(self.sys, nodes=[n for n in self.sys["nodes"] if n["name"] in keep])
        self.set_system(CU.auto_runners(base, D_runner=self.d_run.value() or 5.0, D_gate=self.d_gate.value() or 1.6))

    # ------------------------------------------------------------------ drawing
    def fit(self):
        self._fit = True
        self.redraw()

    def redraw(self):
        fig = self.plot.fig
        keep = None
        if fig.axes:
            keep = (fig.axes[0].get_xlim(), fig.axes[0].get_ylim())
        fig.clear()
        ax = fig.add_subplot(111)
        s = self.sys
        pos = self._pos()
        for sg in s["segs"]:
            if sg["a"] in pos and sg["b"] in pos:
                (x0, y0), (x1, y1) = pos[sg["a"]], pos[sg["b"]]
                gate = sg["kind"] == "gate"
                D0 = _f(sg.get("D")) or 1.0
                D = self._d_now(sg, self.get_project().diameters) or D0
                ax.plot([x0, x1], [y0, y1], color=plots.GATE if gate else plots.RUNNER, lw=max(0.9 * D, 1.0),
                        solid_capstyle="round", zorder=2)
                L = self._seg_len(sg, pos)
                lab = (f"Ø{D0:g} → Ø{D:g}" if abs(D - D0) > 1e-9 else f"Ø{D:g}") + (f" × {L:.3g} mm" if L is not None else "")
                if sg.get("group"):
                    lab += f" [{sg['group']}]"
                horiz = abs(x1 - x0) >= abs(y1 - y0)
                # gate labels go on the other side of the line so they do not sit on the runner label next to them
                off = ((0, -12) if gate else (0, 6)) if horiz else ((-6, 0) if gate else (6, 0))
                ax.annotate(lab, ((x0 + x1) / 2, (y0 + y1) / 2), xytext=off, textcoords="offset points", fontsize=7,
                            color="#9a3412" if gate else "#1e3a8a", zorder=5,
                            ha="center" if horiz else ("right" if gate else "left"),
                            va=("top" if gate else "bottom") if horiz else "center")
        for c in s["cavs"]:
            if c["node"] not in pos:
                continue
            x, y = pos[c["node"]]
            try:
                ang = math.radians(float(c["ang"]))
                W, L = float(c["W"]), float(c["L"])
            except (TypeError, ValueError):
                continue
            ax.add_patch(Polygon(plots._cav_poly(x, y, ang, W, L), facecolor="#d1fae5", edgecolor=plots.INK, lw=0.8,
                                 zorder=1))
            ax.text(x + math.cos(ang) * L / 2, y + math.sin(ang) * L / 2, c["name"], ha="center", va="center",
                    fontsize=8, color=plots.INK, zorder=4)
        for nm, (x, y) in pos.items():
            sp = nm == s.get("sprue")
            ax.plot(x, y, "o", ms=9 if sp else 4, color="#e11d48" if sp else plots.INK,
                    mfc="white" if sp else plots.INK, mew=2 if sp else 1, zorder=6)
            ax.annotate(nm, (x, y), xytext=(0, 8), textcoords="offset points", fontsize=6.5, color=plots.MUTED, ha="center",
                        zorder=6)
        if self.chain in pos:
            ax.plot(*pos[self.chain], "o", ms=12, mfc="none", mec="#f59e0b", mew=2, zorder=7)
        # true scale, but the axes fill the whole panel (the limits stretch instead of the box shrinking), so a long
        # thin system is not squeezed into a strip and stays inside the frame while panning or zooming
        ax.set_aspect("equal", adjustable="datalim")
        plots.style_axes(ax, "System (red ring = sprue)")
        if not pos:
            ax.set_xlim(-100, 100)
            ax.set_ylim(-70, 70)
        elif keep and not self._fit:
            ax.set_xlim(*keep[0])
            ax.set_ylim(*keep[1])
        else:
            ax.margins(0.1)
        self._fit = False
        fig.tight_layout()
        self.plot.draw()
        err = CU.check(s) if s["nodes"] else ["The system is empty. Start drawing or import one."]
        if err:
            self.msg.setText("<span style='color:#b45309'>⚠ " + "<br>⚠ ".join(err[:6]) + "</span>")
        else:
            self.msg.setText(f"<span style='color:#047857'>✔ The system is valid: {len(s['segs'])} segments, "
                             f"{len(s['cavs'])} cavities. You can press Evaluate.</span>")
