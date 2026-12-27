"""Runner Studio main window."""
from __future__ import annotations

import copy
import csv
import os
import time
import traceback

from PySide6.QtCore import QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QIcon, QKeySequence, QPixmap
from PySide6.QtWidgets import (QAbstractItemView, QButtonGroup, QCheckBox, QComboBox, QFileDialog, QFrame,
                               QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit, QListWidget,
                               QListWidgetItem, QMainWindow, QMessageBox,
                               QProgressBar, QPushButton, QRadioButton, QScrollArea, QSlider, QSplitter,
                               QTableWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QVBoxLayout, QWidget)

from me455.project import GEO_LABELS, LAYOUT_INFO, Project, analyse, run_optimize, summary_rows
from me455.rheology import CrossWLF

from me455 import cavity as CAV
from me455 import custom as CU
from me455 import materials as MATDB

from . import plots
from .describe import GEO_HELP, group_help, group_title
from .editor import SystemEditor
from .widgets import Kpi, NumField, PlotPanel, Section, WheelToPane

APP = "Runner Studio"
VERSION = "1.0"
GATE_SHAPES = {"round": "Round", "rect": "Rectangular", "half": "Half-round"}
FLOW_MODELS = [("thermal", "Thermal (recommended)"),
               ("entrance", "Isothermal with gate entrance loss"),
               ("basic", "Isothermal, basic")]
FLOW_HELP = {
    "thermal": "The melt cools on its way through the cold runners and a frozen layer narrows runners and gates. "
               "Use it with a Cross-WLF material. Right for any fill time; the clamp force comes from the pressure "
               "field of the fill.",
    "entrance": "The melt keeps its temperature. The injection pressure is read at the end of the fill and the "
                "gates have an entrance loss. Good near a 1 s fill time; too sensitive to the fill time otherwise.",
    "basic": "The textbook network model: power-law or Cross-WLF flow in round channels and flat cavities at one "
             "temperature, no entrance loss. Useful for hand checks and for learning how a runner system balances.",
}


def _example_file(name):
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples", name),
              encoding="utf-8") as fh:
        return Project.from_json(fh.read())


def default_project(**kw):
    """New studies start with the generic PP (Cross-WLF) and the thermal model."""
    p = Project(**kw)
    rec = next((r for r in MATDB.load_db() if r["name"] == "PP, generic"), None)
    if rec is not None:
        p.mat = MATDB.to_project(rec)
        if rec.get("e_gate"):
            p.e_gate = float(rec["e_gate"])
        p.thermal = True
    return p


def examples():
    fb = dict(layout="fishbone", n_cav=8)
    out = _examples_builtin(fb)
    for title, fn in (("Two-plate test part: runners Ø5, gates Ø1.8", "Two_plate_part_A.rsj"),
                      ("Two-plate test part: runners Ø4.5, gates Ø1.20 / Ø1.25", "Two_plate_part_B.rsj"),
                      ("Disk part, 8 cavities", "Disk_8cavity.rsj"),
                      ("Design wizard: plate part, 6 t machine (press F7)", "Wizard_start.rsj"),
                      ("Design wizard: thin strip that needs a geometry change (press F7)",
                       "Thin_strip_geometry_change.rsj")):
        try:
            out[title] = _example_file(fn)
        except OSError:
            pass
    return out


def _examples_builtin(fb):
    P = default_project
    return {
        "Fishbone, 8 cavities: baseline (all branches Ø4)": P(name="Fishbone 8, baseline", **fb),
        "Fishbone, 8 cavities: inner branch Ø3.16": P(name="Fishbone 8, inner branch 3.16",
                                                        diameters={"branch1": 3.16}, **fb),
        "Fishbone, 8 cavities: inner branch Ø2.33 (balanced by hand)": P(name="Fishbone 8, inner branch 2.33",
                                                                           diameters={"branch1": 2.33}, **fb),
        "Fishbone, 8 cavities: optimized for the least runner volume": P(
            name="Fishbone 8, optimized", diameters=dict(trunk1=5.5, branch1=3.5, gate1=1.2, trunk2=5.5, branch2=5.0,
                                                         gate2=1.95), **fb),
        "H layout, 8 cavities": P(name="H layout, 8 cavities", layout="H", n_cav=8),
        "Radial layout, 8 cavities": P(name="Radial layout, 8 cavities", layout="radial", n_cav=8),
    }


class Worker(QObject):
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn, *args):
        super().__init__()
        self.fn, self.args = fn, args

    def run(self):
        try:
            self.done.emit(self.fn(*self.args))
        except Exception as ex:                                      # noqa: BLE001
            self.failed.emit(f"{ex}\n\n{traceback.format_exc(limit=4)}")


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP)
        self.resize(1480, 900)
        self.p = Project()
        self.path = None
        self.res = None
        self.runs = []
        self._loading = False
        self._thread = None
        self.settings = QSettings("RunnerStudio", "RunnerStudio")

        root = QWidget(objectName="root")
        self.setCentralWidget(root)
        outer = QVBoxLayout(root)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        outer.addWidget(self._header())
        split = QSplitter(Qt.Horizontal)
        split.setHandleWidth(6)
        split.addWidget(self._left())
        split.addWidget(self._right())
        split.setSizes([390, 1090])
        split.setStretchFactor(1, 1)
        body = QWidget()
        bl = QVBoxLayout(body)
        bl.setContentsMargins(10, 10, 10, 6)
        bl.addWidget(split)
        outer.addWidget(body, 1)
        self._menus()
        self._status()
        self.load_project(default_project())
        self.tabs.setCurrentWidget(self.pl_layout)
        QTimer.singleShot(300, self._auto_eval)
        self.timer = QTimer(self, interval=60)
        self.timer.timeout.connect(self._tick)

    # ================================================================= construction
    def _header(self):
        w = QFrame(objectName="header")
        w.setFixedHeight(62)
        h = QHBoxLayout(w)
        h.setContentsMargins(16, 6, 16, 6)
        t = QVBoxLayout()
        t.setSpacing(0)
        t.addWidget(QLabel(APP, objectName="appTitle"))
        t.addWidget(QLabel("Runner and gate design for multi-cavity injection molds",
                           objectName="appSub"))
        h.addLayout(t)
        h.addStretch(1)
        h.addWidget(QLabel("Study:"))
        self.ed_name = QLineEdit(objectName="projName")
        self.ed_name.textEdited.connect(lambda s: setattr(self.p, "name", s))
        h.addWidget(self.ed_name)
        h.addSpacing(10)
        self.badge = QLabel("not calculated", objectName="stale")
        h.addWidget(self.badge, 0, Qt.AlignVCenter)
        h.addSpacing(10)
        self.btn_eval = QPushButton("Evaluate", objectName="primary")
        self.btn_eval.setToolTip("Solve the fill with the diameters as entered (F5)")
        self.btn_eval.clicked.connect(self.evaluate)
        self.btn_opt = QPushButton("Optimize", objectName="accent")
        self.btn_opt.setToolTip("Find the best diameters that satisfy the rules (F6)")
        self.btn_opt.clicked.connect(self.optimize)
        self.btn_add = QPushButton("Add to comparison", objectName="ghost")
        self.btn_add.clicked.connect(self.add_run)
        self.btn_wiz = QPushButton("Design wizard", objectName="ghost")
        self.btn_wiz.setToolTip("Propose layouts and cavity counts for the part, a mold plate and the machine "
                                "limits, with advice where nothing fits (F7)")
        self.btn_wiz.clicked.connect(self.open_wizard)
        for b in (self.btn_wiz, self.btn_eval, self.btn_opt, self.btn_add):
            h.addWidget(b)
        return w

    def _left(self):
        self.left_tabs = QTabWidget()
        self.left_tabs.setMinimumWidth(370)
        self.left_tabs.tabBar().setExpanding(True)
        self.left_tabs.setUsesScrollButtons(False)
        pages = []
        self._panes = []
        for title in ("System", "Material and process", "Optimization"):
            sc = QScrollArea()
            sc.setWidgetResizable(True)
            inner = QWidget(objectName="leftPane")
            lay = QVBoxLayout(inner)
            lay.setContentsMargins(4, 6, 8, 6)
            lay.setSpacing(8)
            sc.setWidget(inner)
            self.left_tabs.addTab(sc, title)
            pages.append(lay)
            self._panes.append(sc)
        self.f = {}

        def num(key, sec, label, optional=False, tip=""):
            tip = tip or GEO_HELP.get(key, "")
            fld = NumField(optional=optional)
            fld.changed.connect(lambda k=key, f=fld: self._num_changed(k, f))
            self.f[key] = fld
            return sec.row(label, fld, tip)

        # layout
        s = Section("1 · Layout")
        self.cb_layout = QComboBox()
        for k, info in LAYOUT_INFO.items():
            self.cb_layout.addItem(info["title"], k)
        self.cb_layout.currentIndexChanged.connect(self._layout_changed)
        s.row("Layout type", self.cb_layout)
        self.cb_n = QComboBox()
        self.cb_n.currentIndexChanged.connect(self._n_changed)
        s.row("Number of cavities", self.cb_n)
        self.lbl_note = s.add(QLabel(objectName="hint"))
        self.lbl_note.setWordWrap(True)
        self.btn_editor = QPushButton("Open the system editor")
        self.btn_editor.clicked.connect(lambda: self.tabs.setCurrentWidget(self.editor))
        s.add(self.btn_editor)
        pages[0].addWidget(s)

        self.row_n = self.cb_n.parentWidget()
        s = Section("2 · Part (cavity)", "All cavities are the same part. The model fills it from the gate as a chain "
                                         "of flat sections; pick the shape that is closest to the part.")
        self.cb_shape = QComboBox()
        for k, title in CAV.SHAPES.items():
            self.cb_shape.addItem(title, k)
        self.cb_shape.currentIndexChanged.connect(self._shape_changed)
        s.row("Shape", self.cb_shape)
        self.shape_rows = {
            "W": num("cav_W", s, "Width W [mm]"),
            "L": num("cav_L", s, "Flow length L [mm]"),
            "D": num("cav_D", s, "Disk diameter [mm]"),
            "H": num("cav_H", s, "Wall thickness H [mm]"),
            "H2": num("cav_H2", s, "Thickness of the far zone [mm]"),
            "L2": num("cav_L2", s, "Length of the far zone [mm]"),
            "hole_D": num("cav_hole_D", s, "Hole diameter [mm]"),
            "hole_x": num("cav_hole_x", s, "Hole center from the gate [mm]"),
            "V": num("cav_V", s, "Part volume [cm³]"),
            "A": num("cav_A", s, "Projected area [cm²]"),
        }
        self.lbl_shape = s.add(QLabel(objectName="hint"))
        self.lbl_shape.setWordWrap(True)
        self.sec_part = s
        pages[0].addWidget(s)

        s = Section("3 · Runner geometry")
        self.geo_rows = {}
        for k, lab in GEO_LABELS.items():
            self.geo_rows[k] = num(k, s, lab)
        self.row_lgate = num("L_gate", s, "Gate length [mm]")
        self.cb_gshape = QComboBox()
        for k, title in GATE_SHAPES.items():
            self.cb_gshape.addItem(title, k)
        self.cb_gshape.currentIndexChanged.connect(self._gshape_changed)
        s.row("Gate cross-section", self.cb_gshape,
              "Round: the gate size in the table is the diameter. Rectangular: the gate has the width given below "
              "and the size in the table is its thickness. Half-round: the size in the table is the diameter of the "
              "half circle.")
        self.row_gw = num("gate_W", s, "Gate width [mm]", tip="Rectangular gate: width in the parting plane.")
        self.row_gin = num("gate_D_in", s, "Gate Ø at runner end [mm]",
            tip="Conical (tapered) gate: diameter at the runner end. "
                "The gate diameter in the table is then the narrow end at the cavity. 0 = straight gate.")
        num("sprue_D", s, "Sprue diameter [mm]")
        num("sprue_L", s, "Sprue length [mm]")
        pages[0].addWidget(s)

        s = Section("4 · Diameters", "Each color in the sketch is one diameter group. Click a row in the table "
                                     "to highlight that group. Type in the Ø cell to change a diameter. Hover over "
                                     "a group name to read what it is. Cavity names are written in the cavities; "
                                     "the Layout tab shows all of them.")
        self.sch = PlotPanel(figsize=(3.4, 2.4), toolbar=False)
        self.sch.setMinimumHeight(300)
        s.add(self.sch)
        self.tbl_d = QTableWidget(0, 4)
        self._d_before = None          # diameters before the last Optimize, {group: mm}
        self.tbl_d.itemSelectionChanged.connect(self._draw_schematic)
        self.tbl_d.setHorizontalHeaderLabels(["Group", "Kind", "Ø [mm]", "Before Optimize"])
        self.tbl_d.setColumnHidden(3, True)
        self.tbl_d.verticalHeader().setVisible(False)
        self.tbl_d.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.tbl_d.itemChanged.connect(self._diam_changed)
        s.add(self.tbl_d)
        b = QPushButton("Reset to the default diameters of the layout")
        b.clicked.connect(self._reset_diams)
        s.add(b)
        pages[0].addWidget(s)

        s = Section("Material", "Pick a material from the database or type your own values. The viscosity is either "
                                "a power law (m, n at one temperature) or Cross-WLF (valid at any melt temperature).")
        self.cb_db = QComboBox()
        self.cb_db.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.cb_db.setMinimumContentsLength(24)
        self.cb_db.activated.connect(self._db_pick)
        s.row("Database", self.cb_db)
        self.lbl_src = s.add(QLabel(objectName="hint"))
        self.lbl_src.setWordWrap(True)
        self.ed_mat = QLineEdit()
        self.ed_mat.textEdited.connect(lambda t: self.p.mat.__setitem__("name", t))
        s.row("Name", self.ed_mat)
        self.cb_model = QComboBox()
        self.cb_model.addItem("Power law: η = m·γ̇^(n−1)", "power")
        self.cb_model.addItem("Cross-WLF: η(γ̇, T)", "cross_wlf")
        self.cb_model.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.cb_model.setMinimumContentsLength(20)
        self.cb_model.currentIndexChanged.connect(self._model_changed)
        s.row("Viscosity model", self.cb_model)
        self.rows_power = [num("mat.m", s, "m [Pa·sⁿ]", tip="Consistency index of the power law at the melt temperature."),
                           num("mat.n", s, "n [–]", tip="Power-law index: 1 = Newtonian, smaller = more shear thinning.")]
        self.rows_cross = [
            num("cw.n", s, "n [–]", tip="Cross-WLF: power-law index of the shear-thinning branch."),
            num("cw.tau_star", s, "τ* [Pa]", tip="Cross-WLF: shear stress at which the melt starts to shear-thin."),
            num("cw.D1", s, "D1 [Pa·s]", tip="Cross-WLF: zero-shear viscosity at the reference temperature D2."),
            num("cw.D2", s, "D2 [K]", tip="Cross-WLF: reference temperature (near the glass transition), in kelvin."),
            num("cw.A1", s, "A1 [–]", tip="Cross-WLF: first WLF constant (temperature sensitivity)."),
            num("cw.A2", s, "A2 [K]", tip="Cross-WLF: second WLF constant, usually 51.6 K.")]
        self.lbl_visc = s.add(QLabel(objectName="hint"))
        self.lbl_visc.setWordWrap(True)
        for k, lab in (("rho", "Solid density [kg/m³]"),
                       ("alpha", "Thermal diffusivity α [m²/s]"), ("T_melt", "Melt temperature [°C]"),
                       ("T_mold", "Mold temperature [°C]"), ("T_eject", "Ejection temperature [°C]"),
                       ("gdot_max", "Allowed γ̇ in the gate [1/s]"), ("price", "Price [units/kg]")):
            num("mat." + k, s, lab)
        row = QVBoxLayout()
        for text, fn, tip in (("Save to my materials", self._db_save,
                               "Store the values above in materials_user.json so they appear in the database list."),
                              ("Delete from my materials", self._db_delete,
                               "Remove the selected entry, if it is one you saved yourself.")):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            row.addWidget(b)
        hw = QWidget()
        hw.setLayout(row)
        row.setContentsMargins(0, 0, 0, 0)
        s.add(hw)
        pages[1].addWidget(s)

        s = Section("Process and machine", "A limit that is left empty is not used.")
        num("t_fill", s, "Fill time [s]")
        num("F_max", s, "Clamp force limit [t]", True)
        num("p_max", s, "Injection pressure limit [MPa]", True)
        num("shot_max", s, "Shot capacity [cm³]", True)
        num("clamp_margin", s, "Clamp force safety margin [%]",
            tip="Added to the calculated clamp force before it is compared with the limit. The model covers the "
                "filling phase only; the packing phase can need more force. 0 = compare the calculated value.")
        num("rate_per_h", s, "Machine hourly rate [units/h]")
        num("t_reset", s, "Packing + open/close [s]")
        pages[1].addWidget(s)

        s = Section("Flow model")
        self.cb_flow = QComboBox()
        for key, title in FLOW_MODELS:
            self.cb_flow.addItem(title, key)
        self.cb_flow.currentIndexChanged.connect(self._flow_changed)
        s.row("Model", self.cb_flow)
        self.lbl_flow = s.add(QLabel(objectName="hint"))
        self.lbl_flow.setWordWrap(True)
        # the two switches behind the list (kept as state holders, not shown)
        self.ck_corr = QCheckBox()
        self.ck_corr.toggled.connect(lambda on: self._set("correction", on))
        self.ck_th = QCheckBox()
        self.ck_th.toggled.connect(lambda on: self._set("thermal", on))
        self.ck_corr.hide()
        self.ck_th.hide()
        pages[1].addWidget(s)

        s = Section("Advanced model constants", "Calibrated defaults. Change them only if you have reference "
                                                "simulations or measurements of your own.", collapsed=True)
        self.rows_iso = [num("e_gate", s, "Gate entrance loss e [–]",
                             tip="Isothermal model: pressure loss where the melt squeezes from the runner into the "
                                 "gate, Δp = 2·τw·(L/R + e). The gate acts as if it were e radii longer. The value "
                                 "belongs to the viscosity data; picking a database material sets it.")]
        self.rows_th = [
            num("e_th", s, "Gate entrance loss e [–]",
                tip="Thermal model: pressure loss where the melt squeezes from the runner into the gate, "
                    "Δp = 2·τw·(L/R + e). Smaller than in the isothermal model, because the cooling of the melt is "
                    "now calculated separately."),
            num("gate_freeze", s, "Frozen layer in the gates [share]",
                tip="Share of the frozen layer of the runners that also forms in the gates. It matters for small "
                    "gates (below about 1.2 mm). 0 = no frozen layer in the gates."),
            num("T_noflow", s, "No-flow temperature [°C]",
                tip="Melt colder than this does not move: it forms the frozen layer on the runner wall. "
                    "About 130 °C for PP."),
            num("t_ratio", s, "Actual / set fill time [–]",
                tip="A machine (and a flow simulation) needs a little longer than the set fill time because the "
                    "flow slows down near the end. Typical value 1.1 to 1.25.")]
        b = QPushButton("Restore the default constants")
        b.clicked.connect(self._model_defaults)
        s.add(b)
        pages[1].addWidget(s)

        s = Section("Optimization rules")
        self.rb_vol = QRadioButton("Least runner volume (scrap)")
        self.rb_cost = QRadioButton("Lowest cost per part")
        grp = QButtonGroup(self)
        grp.addButton(self.rb_vol)
        grp.addButton(self.rb_cost)
        self.rb_vol.toggled.connect(lambda on: self._set("objective", "volume" if on else "cost"))
        s.add(self.rb_vol)
        s.add(self.rb_cost)
        self.ck_tf = QCheckBox("Optimize the fill time too")
        self.ck_tf.toggled.connect(lambda on: self._set("free_tfill", on))
        s.add(self.ck_tf)
        self.ck_sprue = QCheckBox("Let the sprue diameter vary too")
        self.ck_sprue.toggled.connect(lambda on: self._set("free_sprue", on, rebuild=True))
        s.add(self.ck_sprue)
        num("spread", s, "Allowed imbalance [%]")
        self.ck_freeze = QCheckBox("Runner ≥ wall + 1.5 mm (freeze rule)")
        self.ck_freeze.toggled.connect(lambda on: self._set("freeze_rule", on))
        s.add(self.ck_freeze)
        num("gate_lo", s, "Gate / wall ratio, min")
        num("gate_hi", s, "Gate / wall ratio, max")
        num("gate_min", s, "Smallest gate Ø [mm]",
            tip="The optimizer and the wizard never choose a gate smaller than this (unless the wall is thinner). "
                "Below about 1.2 mm the result depends strongly on how much of the gate freezes, in the model and "
                "in a real mold (hesitation), so such designs are not robust.")
        num("D_runner_max", s, "Largest runner diameter [mm]")
        num("step_runner", s, "Runner diameter step [mm]")
        num("step_gate", s, "Gate diameter step [mm]")
        num("ratio_max", s, "Main/branch diameter ratio, max")
        pages[2].addWidget(s)
        s = Section("Diameters to keep fixed",
                    "Ticked groups do not change during optimization; they keep the value you entered. Set up the "
                    "system in the System tab and look at its analysis with Evaluate first, then choose the settings here.")
        self.lst_fixed = QListWidget()
        self.lst_fixed.setMinimumHeight(140)
        self.lst_fixed.itemChanged.connect(self._fixed_changed)
        s.add(self.lst_fixed)
        pages[2].addWidget(s)
        b = QPushButton("Optimize with these settings", objectName="accent")
        b.setMinimumHeight(36)
        b.clicked.connect(self.optimize)
        self.btn_opt2 = b
        pages[2].addWidget(b)
        for lay in pages:
            lay.addStretch(1)
        self.tbl_d.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        for sc in self._panes:
            sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
            WheelToPane(sc).attach(sc.widget())
        return self.left_tabs

    def _right(self):
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(4, 0, 0, 0)
        v.setSpacing(8)
        k = QHBoxLayout()
        k.setSpacing(8)
        self.kpi = {}
        for key, title, unit in (("spread", "Fill imbalance", "%"), ("p", "Injection pressure", "MPa"),
                                 ("F", "Clamp force", "t"), ("V", "Runner volume", "cm³"),
                                 ("g", "Gate shear rate", "10³ 1/s"), ("cyc", "Cycle time", "s"),
                                 ("cost", "Cost per 1000 parts", "units")):
            self.kpi[key] = Kpi(title, unit)
            k.addWidget(self.kpi[key])
        v.addLayout(k)

        self.tabs = QTabWidget()
        self.editor = SystemEditor(lambda: self.p)
        self.editor.changed.connect(self._editor_changed)
        self.editor.request_from_layout.connect(self._custom_from_layout)
        self.tabs.addTab(self.editor, "System editor")
        self.pl_layout = PlotPanel()
        self.tabs.addTab(self.pl_layout, "Layout")

        anim = QWidget()
        av = QVBoxLayout(anim)
        self.pl_anim = PlotPanel(toolbar=False)
        av.addWidget(self.pl_anim, 1)
        ctl = QHBoxLayout()
        self.btn_play = QPushButton("▶ Play")
        self.btn_play.clicked.connect(self._play)
        self.sl = QSlider(Qt.Horizontal)
        self.sl.valueChanged.connect(self._frame)
        self.lbl_t = QLabel("t = –")
        self.cb_speed = QComboBox()
        self.cb_speed.addItems(["0.25×", "0.5×", "1×", "2×"])
        self.cb_speed.setCurrentIndex(2)
        ctl.addWidget(self.btn_play)
        ctl.addWidget(self.sl, 1)
        ctl.addWidget(self.lbl_t)
        ctl.addWidget(QLabel("speed"))
        ctl.addWidget(self.cb_speed)
        av.addLayout(ctl)
        self.tabs.addTab(anim, "Fill animation")

        self.pl_curves = PlotPanel()
        self.tabs.addTab(self.pl_curves, "Fill curves")
        self.pl_budget = PlotPanel()
        self.tabs.addTab(self.pl_budget, "Pressure budget")

        self.pl_visc = PlotPanel()
        self.tabs.addTab(self.pl_visc, "Viscosity")

        self.tbl_seg = QTableWidget(0, 8)
        self.tbl_seg.setHorizontalHeaderLabels(["Segment", "Group", "Kind", "L [mm]", "Ø [mm]", "Q [cm³/s]",
                                                "Δp [MPa]", "γ̇ [1/s]"])
        self._table_style(self.tbl_seg)
        self.tabs.addTab(self.tbl_seg, "Segments")

        self.tbl_cav = QTableWidget(0, 6)
        self.tbl_cav.setHorizontalHeaderLabels(["Cavity", "Position (gate, from the sprue)", "Fill end [s]", "Deviation from mean [%]",
                                                "Flow rate at V/P [cm³/s]", "Gate Ø [mm]"])
        self._table_style(self.tbl_cav)
        self.tabs.addTab(self.tbl_cav, "Cavities")

        self.txt_opt = QTextBrowser()
        self.tabs.addTab(self.txt_opt, "Constraint check")

        cmp_ = QWidget()
        cv = QVBoxLayout(cmp_)
        self.pl_cmp = PlotPanel(figsize=(8, 3.2))
        cv.addWidget(self.pl_cmp, 3)
        self.tbl_runs = QTableWidget(0, 0)
        self._table_style(self.tbl_runs)
        cv.addWidget(self.tbl_runs, 2)
        cb = QHBoxLayout()
        for text, fn in (("Delete selected", self._del_run), ("Clear all", self._clear_runs),
                         ("Save as CSV", self._export_runs), ("Load selected design", self._load_run)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            cb.addWidget(b)
        cb.addStretch(1)
        cv.addLayout(cb)
        self.tabs.addTab(cmp_, "Comparison")

        self.txt_model = QTextBrowser()
        self.txt_model.setOpenExternalLinks(True)
        self.txt_model.setHtml(MODEL_HTML)
        self.tabs.addTab(self.txt_model, "Model and assumptions")
        v.addWidget(self.tabs, 1)
        plots.draw_compare(self.pl_cmp.fig, [])
        return w

    def _table_style(self, t):
        t.verticalHeader().setVisible(False)
        t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        t.setSelectionBehavior(QAbstractItemView.SelectRows)
        t.setAlternatingRowColors(True)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)

    def _menus(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        for text, key, fn in (("New study", QKeySequence.New, self.new), ("Open…", QKeySequence.Open, self.open),
                              ("Save", QKeySequence.Save, self.save), ("Save as…", QKeySequence.SaveAs,
                                                                         lambda: self.save(as_new=True))):
            a = QAction(text, self, shortcut=key)
            a.triggered.connect(fn)
            m.addAction(a)
        m.addSeparator()
        a = QAction("Save the open plot as PNG…", self)
        a.triggered.connect(self.export_png)
        m.addAction(a)
        a = QAction("Save the results as CSV…", self)
        a.triggered.connect(self.export_csv)
        m.addAction(a)
        m.addSeparator()
        a = QAction("Exit", self, shortcut=QKeySequence.Quit)
        a.triggered.connect(self.close)
        m.addAction(a)
        m = mb.addMenu("&Run")
        a = QAction("Evaluate", self, shortcut="F5")
        a.triggered.connect(self.evaluate)
        m.addAction(a)
        a = QAction("Optimize", self, shortcut="F6")
        a.triggered.connect(self.optimize)
        m.addAction(a)
        a = QAction("Add to comparison", self, shortcut="Ctrl+K")
        a.triggered.connect(self.add_run)
        m.addAction(a)
        a = QAction("Design wizard…", self, shortcut="F7")
        a.triggered.connect(self.open_wizard)
        m.addAction(a)
        m = mb.addMenu("&Examples")
        for name, pr in examples().items():
            a = QAction(name, self)
            a.triggered.connect(lambda _=False, pr=pr: (self.load_project(copy.deepcopy(pr)), self.evaluate()))
            m.addAction(a)
        m = mb.addMenu("&Help")
        a = QAction("Model and assumptions", self)
        a.triggered.connect(lambda: self.tabs.setCurrentWidget(self.txt_model))
        m.addAction(a)
        a = QAction(f"About {APP}", self)
        a.triggered.connect(lambda: QMessageBox.about(
            self, APP, f"<b>{APP}</b> {VERSION}<br>Runner and gate design for multi-cavity injection molds."
                       "<br><br>A one-dimensional flow network of sprue, runners, gates and cavities with power-law or "
                       "Cross-WLF viscosity, an isothermal and a thermal fill model, a rule-based optimizer and a "
                       "design wizard.<br><br>Developed as a project of the course ME455 (Fall 2026-27). The "
                       "relations follow the injection molding chapter of the course; the thermal model and the "
                       "clamp force were calibrated against commercial flow simulations."))
        m.addAction(a)

    def _status(self):
        sb = self.statusBar()
        self.lbl_status = QLabel("Ready.")
        sb.addWidget(self.lbl_status, 1)
        self.prog = QProgressBar()
        self.prog.setRange(0, 0)
        self.prog.setFixedWidth(160)
        self.prog.setVisible(False)
        sb.addPermanentWidget(self.prog)

    # ================================================================= project <-> widgets
    def load_project(self, p: Project):
        self._loading = True
        self.p = p
        self._d_before = None
        self.ed_name.setText(p.name)
        self.cb_layout.setCurrentIndex(self.cb_layout.findData(p.layout))
        self._fill_n()
        for key, fld in self.f.items():
            fld.set(self._get(key))
            fld.setProperty("bad", False)
        self.ed_mat.setText(p.mat["name"])
        self.cb_model.setCurrentIndex(self.cb_model.findData(p.mat.get("model") or "power"))
        self.cb_shape.setCurrentIndex(max(self.cb_shape.findData(p.cav_shape), 0))
        self.cb_gshape.setCurrentIndex(max(self.cb_gshape.findData(p.gate_shape), 0))
        self._fill_db()
        self.ck_corr.setChecked(p.correction)
        self.ck_th.setChecked(p.thermal)
        self._flow_sync()
        (self.rb_vol if p.objective == "volume" else self.rb_cost).setChecked(True)
        self.ck_tf.setChecked(p.free_tfill)
        self.ck_sprue.setChecked(p.free_sprue)
        self.ck_freeze.setChecked(p.freeze_rule)
        self._loading = False
        self._geo_visibility()
        self._model_rows()
        self.editor._fit = True
        self.editor.refresh()
        self._refresh_diams()
        self.res = None
        for k in self.kpi.values():
            k.set(None)
        self._draw_viscosity()
        self._mark(stale=True, text="not calculated")
        self.setWindowTitle(f"{APP} · {p.name}")

    def _fill_n(self):
        lay = self.cb_layout.currentData()
        ns = LAYOUT_INFO[lay]["n"]
        self.lbl_note.setText(LAYOUT_INFO[lay]["note"])
        if not ns:
            return
        old = self._loading
        self._loading = True
        self.cb_n.clear()
        for n in ns:
            self.cb_n.addItem(str(n), n)
        if self.p.n_cav not in ns:
            self.p.n_cav = 8 if 8 in ns else ns[0]
        self.cb_n.setCurrentIndex(ns.index(self.p.n_cav))
        self._loading = old
        self.lbl_note.setText(LAYOUT_INFO[lay]["note"])

    def _geo_visibility(self):
        used = LAYOUT_INFO[self.p.layout]["geo"]
        for k, row in self.geo_rows.items():
            row.setVisible(k in used)
        used = CAV.PARAMS.get(self.p.cav_shape, CAV.PARAMS["plate"])
        for k, row in self.shape_rows.items():
            row.setVisible(k in used)
        cu = self.p.layout == "custom"
        self.row_n.setVisible(not cu)
        self.sec_part.setVisible(not cu)
        self.row_lgate.setVisible(not cu)
        self.row_gw.setVisible(self.p.gate_shape == "rect")
        self.row_gin.setVisible(self.p.gate_shape not in ("rect", "half"))
        self.tbl_d.setHorizontalHeaderLabels(["Group", "Kind", "Ø [mm]" if self.p.gate_shape not in ("rect", "half")
                                              else "Ø, gate size [mm]", "Before Optimize"])
        self.btn_editor.setVisible(cu)
        if cu:
            self.tabs.setCurrentWidget(self.editor)

    def _editor_changed(self):
        self._refresh_diams()
        self._mark(stale=True)

    def _custom_from_layout(self):
        lay = self.p.layout if self.p.layout != "custom" else getattr(self, "_last_std", "fishbone")
        q = copy.deepcopy(self.p)
        q.layout = lay
        if q.n_cav not in LAYOUT_INFO[lay]["n"]:
            q.n_cav = 8 if 8 in LAYOUT_INFO[lay]["n"] else LAYOUT_INFO[lay]["n"][0]
        q.free_sprue = False
        d = q.build()
        self.p.custom = CU.from_design(d, q.cav_W, q.cav_L, q.cav_H)
        if q.cav_shape != "plate":                    # the editable copy keeps the cavity shape
            extra = dict(shape=q.cav_shape, D=q.cav_D, H2=q.cav_H2, L2=q.cav_L2, hole_D=q.cav_hole_D,
                         hole_x=q.cav_hole_x, V=q.cav_V, A=q.cav_A)
            for c in self.p.custom["cavs"]:
                c.update(extra)
        self.p.diameters = {}
        if self.p.layout != "custom":
            self.cb_layout.setCurrentIndex(self.cb_layout.findData("custom"))
        self.editor._fit = True
        self.editor.refresh()
        self._editor_changed()
        self.tabs.setCurrentWidget(self.editor)

    def _layout_changed(self, _):
        if self._loading:
            return
        if self.p.layout != "custom":
            self._last_std = self.p.layout
        self.p.layout = self.cb_layout.currentData()
        self._d_before = None
        self._fill_n()
        self._geo_visibility()
        self._refresh_diams()
        self._mark(stale=True)

    def _shape_changed(self, _):
        if self._loading:
            return
        self.p.cav_shape = self.cb_shape.currentData()
        self._geo_visibility()
        self._refresh_diams()
        self._mark(stale=True)

    def _gshape_changed(self, _):
        if self._loading:
            return
        self.p.gate_shape = self.cb_gshape.currentData()
        self._geo_visibility()
        self._refresh_diams()
        self._mark(stale=True)

    def _n_changed(self, _):
        if self._loading or self.cb_n.currentData() is None:
            return
        self.p.n_cav = self.cb_n.currentData()
        self._refresh_diams()
        self._mark(stale=True)

    def _num_changed(self, key, fld):
        if self._loading:
            return
        val = fld.value()
        if key.startswith("mat."):
            self.p.mat[key[4:]] = val
        elif key.startswith("cw."):
            self.p.mat["cross"] = dict(self.p.mat.get("cross") or {}, **{key[3:]: val})
        else:
            setattr(self.p, key, val)
        if key.startswith(("mat.", "cw.")):
            self._model_rows()
            self._draw_viscosity()
        if key in GEO_LABELS or key.startswith(("cav_", "sprue", "L_gate", "gate_D_in")):
            self._refresh_diams()
        self._mark(stale=True)

    def _flow_key(self):
        return "thermal" if self.p.thermal else ("entrance" if self.p.correction else "basic")

    def _flow_sync(self):
        """Show the model of the project in the list and only the constants that model uses."""
        key = self._flow_key()
        self.cb_flow.blockSignals(True)
        self.cb_flow.setCurrentIndex(self.cb_flow.findData(key))
        self.cb_flow.blockSignals(False)
        self.lbl_flow.setText(FLOW_HELP[key])
        for r in self.rows_th:
            r.setVisible(key == "thermal")
        for r in self.rows_iso:
            r.setVisible(key == "entrance")

    def _flow_changed(self, _):
        key = self.cb_flow.currentData()
        self.ck_th.setChecked(key == "thermal")
        self.ck_corr.setChecked(key != "basic")
        self._flow_sync()

    def _model_defaults(self):
        ref = Project()
        for k in ("e_th", "gate_freeze", "T_noflow", "t_ratio"):
            setattr(self.p, k, getattr(ref, k))
            self.f[k].set(getattr(self.p, k))
        i = self.cb_db.currentData()
        if i is not None and self.db[i].get("e_gate"):
            self.p.e_gate = float(self.db[i]["e_gate"])
            self.f["e_gate"].set(self.p.e_gate)
        self._mark(stale=True)

    def _set(self, key, val, rebuild=False):
        if self._loading:
            return
        setattr(self.p, key, val)
        if rebuild:
            self._refresh_diams()
        self._mark(stale=True)

    def _refresh_diams(self):
        try:
            d = self.p.build()
        except Exception as ex:                                       # noqa: BLE001
            self.lbl_status.setText("The system cannot be calculated yet: " + str(ex).split(chr(10))[0])
            self.tbl_d.setRowCount(0)
            self.lst_fixed.clear()
            return
        self.lbl_status.setText("Ready.")
        try:
            self.lbl_shape.setText(CAV.describe(self.p.shape()))
        except Exception as ex:                                       # noqa: BLE001
            self.lbl_shape.setText(str(ex))
        self.lst_fixed.blockSignals(True)
        self.lst_fixed.clear()
        for g in d.groups:
            it = QListWidgetItem(f"{group_title(g)}  ({d.kind[g]})")
            it.setToolTip(group_help(g, self.p.layout, len(d.groups[g])))
            it.setData(Qt.UserRole, g)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if g in self.p.fixed_groups else Qt.Unchecked)
            self.lst_fixed.addItem(it)
        self.lst_fixed.blockSignals(False)
        self._loading_tbl = True
        self.tbl_d.blockSignals(True)
        self.tbl_d.setRowCount(0)
        cur = d.get()
        before = self._d_before if self._d_before and set(self._d_before) == set(cur) else None
        self.tbl_d.setColumnHidden(3, before is None)
        for g, D in cur.items():
            r = self.tbl_d.rowCount()
            self.tbl_d.insertRow(r)
            it = QTableWidgetItem(group_title(g))
            it.setData(Qt.UserRole, g)
            it.setToolTip(group_help(g, self.p.layout, len(d.groups[g])))
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.tbl_d.setItem(r, 0, it)
            kd = QTableWidgetItem(d.kind[g])
            kd.setFlags(kd.flags() & ~Qt.ItemIsEditable)
            self.tbl_d.setItem(r, 1, kd)
            vi = QTableWidgetItem(f"{D * 1e3:.3g}")
            vi.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            if g in self.p.diameters:
                f = vi.font()
                f.setBold(True)
                vi.setFont(f)
            self.tbl_d.setItem(r, 2, vi)
            if before is not None:
                bi = QTableWidgetItem(f"{before[g]:.3g}")
                bi.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                bi.setFlags(bi.flags() & ~Qt.ItemIsEditable)
                bi.setToolTip("Diameter before the last Optimize run.")
                if abs(before[g] - D * 1e3) < 5e-4:
                    bi.setForeground(Qt.gray)
                self.tbl_d.setItem(r, 3, bi)
        self.tbl_d.blockSignals(False)
        self._sch_design = d
        self._draw_schematic()
        self.tbl_d.resizeRowsToContents()
        h = self.tbl_d.horizontalHeader().height() + self.tbl_d.verticalHeader().length() + 6
        self.tbl_d.setFixedHeight(max(h, 80))

    def _draw_schematic(self):
        d = getattr(self, "_sch_design", None)
        if d is None:
            return
        rows = sorted({i.row() for i in self.tbl_d.selectedIndexes()})
        hl = self.tbl_d.item(rows[0], 0).data(Qt.UserRole) if rows else None
        geo = {k: getattr(self.p, k) for k in ("first", "pitch", "L_branch", "cav_W", "cav_L")}
        gcol = plots.draw_schematic(self.sch.fig, d, group_title, self.p.layout, geo, highlight=hl)
        for r in range(self.tbl_d.rowCount()):
            it = self.tbl_d.item(r, 0)
            pm = QPixmap(12, 12)
            pm.fill(QColor(gcol.get(it.data(Qt.UserRole), "#94a3b8")))
            it.setIcon(QIcon(pm))
        self.sch.draw()
        if hl:
            self.lbl_status.setText(group_help(hl, self.p.layout, len(d.groups[hl])))

    def _fixed_changed(self, _):
        self.p.fixed_groups = [self.lst_fixed.item(i).data(Qt.UserRole) for i in range(self.lst_fixed.count())
                               if self.lst_fixed.item(i).checkState() == Qt.Checked]

    def _diam_changed(self, item):
        if item.column() != 2:
            return
        g = self.tbl_d.item(item.row(), 0).data(Qt.UserRole)
        try:
            v = float(item.text().replace(",", "."))
            if v <= 0:
                raise ValueError
        except ValueError:
            QMessageBox.warning(self, APP, "The diameter must be a positive number.")
            self._refresh_diams()
            return
        self.p.diameters[g] = v
        self._refresh_diams()
        self.editor.refresh()
        self._mark(stale=True)

    def _reset_diams(self):
        self.p.diameters = {}
        self._refresh_diams()
        self.editor.refresh()
        self._mark(stale=True)

    # ---- material: database, viscosity model
    def _get(self, key):
        if key.startswith("mat."):
            return self.p.mat.get(key[4:])
        if key.startswith("cw."):
            return (self.p.mat.get("cross") or {}).get(key[3:])
        return getattr(self.p, key)

    def _fill_db(self):
        self.db = MATDB.load_db()
        self.cb_db.blockSignals(True)
        self.cb_db.clear()
        self.cb_db.addItem("(values typed below)", None)
        for i, r in enumerate(self.db):
            self.cb_db.addItem(f"{r['name']}{'  (my material)' if r['user'] else ''}", i)
        names = [r["name"] for r in self.db]
        nm = self.p.mat.get("name")
        self.cb_db.setCurrentIndex(names.index(nm) + 1 if nm in names else 0)
        self.cb_db.blockSignals(False)
        self._db_note()

    def _db_note(self):
        i = self.cb_db.currentData()
        r = self.db[i] if i is not None else None
        txt = (self.p.mat.get("source") or "") if r is None else f"Data: {r.get('source') or '-'}"
        if r is not None and r.get("notes"):
            txt += f"<br>{r['notes']}"
        self.lbl_src.setText(txt)
        self.lbl_src.setVisible(bool(txt))

    def _db_pick(self, _):
        i = self.cb_db.currentData()
        if i is None:
            self._db_note()
            return
        self.p.mat = MATDB.to_project(self.db[i])
        if self.db[i].get("e_gate"):                       # correction fitted with this material
            self.p.e_gate = float(self.db[i]["e_gate"])
            self.f["e_gate"].set(self.p.e_gate)
        self._mat_to_fields()

    def _mat_to_fields(self):
        self._loading = True
        for key, fld in self.f.items():
            if key.startswith(("mat.", "cw.")):
                fld.set(self._get(key))
                fld.setProperty("bad", False)
                fld.style().unpolish(fld)
                fld.style().polish(fld)
        self.ed_mat.setText(self.p.mat["name"])
        self.cb_model.setCurrentIndex(self.cb_model.findData(self.p.mat.get("model") or "power"))
        self._loading = False
        self._model_rows()
        self._db_note()
        self._draw_viscosity()
        self._mark(stale=True)

    def _model_changed(self, _):
        if self._loading:
            return
        self.p.mat["model"] = self.cb_model.currentData()
        self._model_rows()
        self._draw_viscosity()
        self._mark(stale=True)

    def _model_rows(self):
        """Show the fields of the chosen viscosity model and a one-line summary of the curve."""
        cross = (self.p.mat.get("model") or "power") == "cross_wlf"
        for r in self.rows_power:
            r.setVisible(not cross)
        for r in self.rows_cross:
            r.setVisible(cross)
        for k in ("cw.n", "cw.tau_star", "cw.D1", "cw.D2", "cw.A1", "cw.A2"):
            self.f[k].optional = not cross
        txt = ""
        if cross:
            try:
                cw = CrossWLF.from_dict(self.p.mat.get("cross"))
                T = float(self.p.mat["T_melt"])
                m, n = cw.power_law(T)
                self.p.mat["m"], self.p.mat["n"] = m, n
                txt = (f"At {T:g} °C: zero-shear viscosity η₀ = {cw.eta0(T):.4g} Pa·s. Closest power law between "
                       f"100 and 10 000 1/s: m = {m:.4g} Pa·sⁿ, n = {n:.3f} (for reference; the solver "
                       f"uses the full curve).")
            except Exception as ex:                                   # noqa: BLE001
                txt = f"<span style='color:#b45309'>Cross-WLF coefficients are not complete: {ex}</span>"
        self.lbl_visc.setText(txt)
        self.lbl_visc.setVisible(bool(txt))

    def _draw_viscosity(self):
        segs = self.res["result"]["segs"] if self.res else None
        try:
            plots.draw_viscosity(self.pl_visc.fig, self.p.mat, segs)
        except Exception as ex:                                       # noqa: BLE001
            plots.draw_message(self.pl_visc.fig, f"The viscosity curve cannot be drawn yet: {ex}")
        self.pl_visc.draw()

    def _db_save(self):
        name = (self.p.mat.get("name") or "").strip()
        if not name:
            QMessageBox.information(self, APP, "Give the material a name first.")
            return
        if any(r["name"] == name and not r["user"] for r in self.db):
            QMessageBox.information(self, APP, "A built-in material has this name. Change the name, then save.")
            return
        src, ok = QInputDialog.getText(self, APP, "Where do these values come from? (data sheet, simulation database, paper…)",
                                       text=self.p.mat.get("source") or "")
        if not ok:
            return
        self.p.mat["source"] = src
        MATDB.save_user(self.p.mat)
        self._fill_db()
        self.lbl_status.setText(f"Saved to my materials: {name}")

    def _db_delete(self):
        i = self.cb_db.currentData()
        if i is None or not self.db[i]["user"]:
            QMessageBox.information(self, APP, "Select one of your own materials in the database list first. "
                                               "Built-in materials cannot be deleted.")
            return
        MATDB.delete_user(self.db[i]["name"])
        self._fill_db()

    def _mark(self, stale, text=None):
        if stale:
            self.badge.setObjectName("stale")
            self.badge.setText(text or ("inputs changed, run again" if self.res else "not calculated"))
        else:
            self.badge.setObjectName("fresh")
            self.badge.setText(text or "results are up to date")
        self.badge.style().unpolish(self.badge)
        self.badge.style().polish(self.badge)

    # ================================================================= running
    def _check_inputs(self):
        bad = [k for k, f in self.f.items() if not f.valid()]
        if bad:
            QMessageBox.warning(self, APP, "Some number fields are not valid (red boxes). Please correct them.")
            return False
        return True

    def _run(self, fn, label, on_done):
        if self._thread is not None or not self._check_inputs():
            return
        self.timer.stop()
        self.btn_play.setText("▶ Play")
        self._t0 = time.time()
        self.lbl_status.setText(label)
        self.prog.setVisible(True)
        for b in (self.btn_eval, self.btn_opt, self.btn_add, self.btn_opt2):
            b.setEnabled(False)
        p = copy.deepcopy(self.p)
        self._thread = QThread(self)
        self._worker = Worker(fn, p)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.done.connect(on_done)
        self._worker.failed.connect(self._failed)
        self._worker.done.connect(self._finish)
        self._worker.failed.connect(self._finish)
        self._thread.start()

    def _finish(self, *_):
        self._thread.quit()
        self._thread.wait()
        self._thread = None
        self.prog.setVisible(False)
        for b in (self.btn_eval, self.btn_opt, self.btn_add, self.btn_opt2):
            b.setEnabled(True)

    def _failed(self, msg):
        self.lbl_status.setText("The calculation failed.")
        QMessageBox.critical(self, APP, f"The calculation failed:\n{msg}")

    def open_wizard(self):
        if not self._check_inputs():
            return
        if getattr(self, "_wiz", None) is None:
            from .wizard_dialog import WizardDialog
            self._wiz = WizardDialog(self, lambda: self.p, self._wizard_apply)
        self._wiz.refresh_inputs()
        self._wiz.show()
        self._wiz.raise_()

    def _wizard_apply(self, q):
        """Load a proposal of the wizard as the current study and calculate it."""
        self.path = None
        self.load_project(q)
        self.evaluate()

    def _auto_eval(self):
        """Show results right after a study is opened, so the window never starts with empty or old numbers."""
        if self.p.layout == "custom" and not (self.p.custom or {}).get("segs"):
            return
        if all(f.valid() for f in self.f.values()):
            self.evaluate()

    def evaluate(self):
        self._run(analyse, "Solving the fill…", self._show)

    def optimize(self):
        n = self.p.n_cav
        slow = n > 8 or (self.p.thermal and self.p.F_max)       # a clamp limit needs extra full solutions
        self._run(run_optimize, f"Optimizing… ({'may take a few minutes' if slow else '~10–60 s'})",
                  self._show_opt)

    def _show_opt(self, out):
        r = out["opt"]
        try:
            self._d_before = {g: D * 1e3 for g, D in self.p.build().get().items()}
        except Exception:                                             # noqa: BLE001
            self._d_before = None
        self.p.diameters = {g: round(v * 1e3, 4) for g, v in r["sizes"].items()}
        if self.p.free_tfill:
            self.p.t_fill = round(r["t_fill"], 3)
            self.f["t_fill"].set(self.p.t_fill)
        self._refresh_diams()
        self.editor.refresh()
        self._show(out)
        self.tabs.setCurrentWidget(self.txt_opt)

    def _show(self, out):
        self.res = out
        d, e = out["design"], out["result"]
        p = out["project"]
        el = time.time() - self._t0
        warn = e.get("warnings") or []
        self.lbl_status.setText(f"Done ({el:.1f} s). {d.label}, fill {e['t_fill']:.2f} s."
                                + ("   ⚠ A gate is below 1.2 mm: the result is sensitive there, see the Constraint check tab."
                                   if warn else ""))
        self.lbl_status.setStyleSheet("color:#b45309; font-weight:600" if warn else "")
        self._mark(stale=False, text="optimized" if "opt" in out else "results are up to date")
        v = e["viol"]

        def st(key):
            if key not in v:
                return "ok"
            return "bad" if v[key] > 1e-3 else ("warn" if v[key] > -0.1 else "ok")

        sp = 100 * e["spread"]
        self.kpi["spread"].set(sp, "{:.1f}", st("imbalance"), f"limit {p.spread:g} %")
        self.kpi["p"].set(e["p_cal"] / 1e6, "{:.2f}", st("injection pressure"),
                          (f"thermal model, gate loss e = {e['e_gate']:g}" if e.get("is_thermal") else
                           f"end of fill, gate loss e = {e['e_gate']:g}" if e["corrected"] else
                           "isothermal, basic model"))
        self.kpi["F"].set(e["F_cal"], "{:.2f}", st("clamp force"),
                          (f"limit {p.F_max:g} t" + (f", margin {p.clamp_margin:g} %" if p.clamp_margin else "")) if p.F_max
                          else ("pressure field × area" if e.get("is_thermal") else
                                f"model × {e['k_F']:.2f}" if e["k_F"] != 1 else "no limit"))
        self.kpi["V"].set(e["V_runner"] * 1e6, "{:.2f}", "",
                          f"shot {e['shot'] * 1e6:.2f} cm³, scrap {100 * e['V_runner'] / e['shot']:.0f} %")
        self.kpi["g"].set(e["gate_gdot"] / 1e3, "{:.1f}", st("gate shear rate"),
                          f"limit {p.mat['gdot_max'] / 1e3:.0f}")
        self.kpi["cyc"].set(e["cycle"], "{:.1f}", "", f"cooling {e['t_cool']:.1f} s")
        self.kpi["cost"].set(1e3 * e["cost"], "{:.2f}", "", f"{d.n_cav} cavities")

        plots.draw_layout(self.pl_layout.fig, d, e, p.cav_W, p.cav_L)
        self.pl_layout.draw()
        plots.draw_fill_curves(self.pl_curves.fig, e, d=d, W0=p.cav_W, L0=p.cav_L)
        self.pl_curves.draw()
        plots.draw_budget(self.pl_budget.fig, e, d, p.cav_W, p.cav_L)
        self.pl_budget.draw()
        n = len(e["hist_t"])
        self.sl.blockSignals(True)
        self.sl.setRange(0, n - 1)
        self.sl.setValue(n - 1)
        self.sl.blockSignals(False)
        self._frame(n - 1)
        if self.tabs.currentWidget() is self.editor:
            self.tabs.setCurrentWidget(self.pl_layout)
        self._fill_tables(d, e)
        self._opt_report(out)
        self._draw_viscosity()

    def _fill_tables(self, d, e):
        t = self.tbl_seg
        t.setRowCount(0)
        for s in e["segs"]:
            r = t.rowCount()
            t.insertRow(r)
            vals = [s["name"], group_title(s["group"]) if s["group"] != "-" else "-", s["kind"], f"{s['L']:.1f}",
                    f"{s['D']:.2f}", f"{s['q']:.3f}", f"{s['dp']:.3f}", f"{s['gdot']:.0f}"]
            for c, val in enumerate(vals):
                it = QTableWidgetItem(val)
                if c >= 3:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                t.setItem(r, c, it)
        t = self.tbl_cav
        t.setRowCount(0)
        tc = e["t_cav"]
        mean = float(tc.mean())
        gD = {s["name"]: s["D"] for s in e["segs"]}
        gate_of = getattr(d, "gate_of", {})
        for i, nm in enumerate(e["cav_names"]):
            r = t.rowCount()
            t.insertRow(r)
            xy = getattr(d, "cav_xy", {}).get(nm)
            pos = ""
            if xy is not None:
                side = "left" if xy[0] < -1e-6 else "right" if xy[0] > 1e-6 else "center"
                vert = "above" if xy[1] > 1e-6 else "below" if xy[1] < -1e-6 else "on the axis"
                pos = f"{side}, {vert}  (x {xy[0]:+.0f}, y {xy[1]:+.0f} mm)"
            vals = [nm, pos, f"{tc[i]:.4f}", f"{100 * (tc[i] / mean - 1):+.2f}", f"{e['q_vp'][i] * 1e6:.3f}",
                    f"{gD.get(gate_of.get(nm, 'gate' + nm), float('nan')):.2f}"]
            for c, val in enumerate(vals):
                it = QTableWidgetItem(val)
                if c >= 2:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                t.setItem(r, c, it)

    def _opt_report(self, out):
        e = out["result"]
        v = e["viol"]
        names = {"imbalance": "Fill imbalance", "gate shear rate": "Gate shear rate",
                 "injection pressure": "Injection pressure", "clamp force": "Clamp force",
                 "shot volume": "Shot volume", "runner taper": "Runner taper rule (main ≥ branch, at most 2×)"}
        def nm_of(k):
            return names.get(k, (group_title(k[:-5]) + " diameter range") if k.endswith(" size") else k)

        rows = []
        for k, val in sorted(v.items(), key=lambda kv: -kv[1]):
            nm = nm_of(k)
            if val > 1e-3:
                badge = "<span style='color:#b91c1c;font-weight:600'>exceeded</span>"
            elif val > -0.05:
                badge = "<span style='color:#b45309;font-weight:600'>at the limit</span>"
            else:
                badge = "<span style='color:#047857'>ok</span>"
            rows.append(f"<tr><td>{nm}</td><td align=right>{100 * val:+.1f} %</td><td>{badge}</td></tr>")
        head = ""
        if "opt" in out:
            r = out["opt"]
            ok = r["feasible"]
            head = (f"<h3 style='color:{'#047857' if ok else '#b91c1c'}'>Optimization: "
                    f"{'all rules are satisfied' if ok else 'some rules could not be satisfied'}</h3>"
                    f"<p>Objective: <b>{'least runner volume' if out['project'].objective == 'volume' else 'lowest cost'}"
                    f"</b>. The diameters found were written to the table in the left panel; you can change them by "
                    f"hand and evaluate again.</p><p>Binding constraints: <b>"
                    + ", ".join(nm_of(k) for k, val in r["binding"] if val > -0.02) + "</b></p>")
        self.txt_opt.setHtml(
            "<div style='font-family:Segoe UI;font-size:10pt'>" + head +
            "".join(f"<p style='background:#fef3c7;color:#92400e;padding:8px'><b>Warning.</b> {w}</p>"
                    for w in (out["result"].get("warnings") or [])) +
            "<h3>Constraint check</h3><p style='color:#64748b'>Value = relative distance from the limit. Negative: "
            "below the limit (ok). Positive: the limit is exceeded.</p><table cellpadding=5 cellspacing=0 width=100% "
            "style='border-collapse:collapse'><tr style='background:#f1f5f9'><th align=left>Rule</th>"
            "<th align=right>Margin</th><th align=left>Status</th></tr>" + "".join(rows) + "</table></div>")

    # ================================================================= animation
    def _frame(self, i):
        if not self.res:
            return
        e = self.res["result"]
        p = self.res["project"]
        plots.draw_layout(self.pl_anim.fig, self.res["design"], e, p.cav_W, p.cav_L, frame=i, show_labels=False)
        self.pl_anim.draw()
        self.lbl_t.setText(f"t = {e['hist_t'][i]:.3f} s")

    def _play(self):
        if not self.res:
            return
        if self.timer.isActive():
            self.timer.stop()
            self.btn_play.setText("▶ Play")
            return
        if self.sl.value() >= self.sl.maximum():
            self.sl.setValue(0)
        self._anim_clock = time.time()
        self._anim_t0 = self.res["result"]["hist_t"][self.sl.value()]
        self.btn_play.setText("⏸ Pause")
        self.timer.start()

    def _tick(self):
        e = self.res["result"]
        speed = [0.25, 0.5, 1.0, 2.0][self.cb_speed.currentIndex()]
        # play the fill in ~4 s at 1x whatever the fill time is
        t_target = self._anim_t0 + (time.time() - self._anim_clock) * speed * e["hist_t"][-1] / 4.0
        import numpy as np
        i = int(min(np.searchsorted(e["hist_t"], t_target), len(e["hist_t"]) - 1))
        if i != self.sl.value():
            self.sl.setValue(i)
        if i >= len(e["hist_t"]) - 1:
            self.timer.stop()
            self.btn_play.setText("▶ Play")

    # ================================================================= comparison
    def add_run(self):
        if not self.res:
            QMessageBox.information(self, APP, "Run Evaluate or Optimize first.")
            return
        d, e, p = self.res["design"], self.res["result"], self.res["project"]
        label, ok = QInputDialog.getText(self, APP, "A short name for this result:", text=p.name)
        if not ok:
            return
        self.runs.append(dict(label=label or p.name, layout=d.label, project=copy.deepcopy(p),
                              values={k: v for k, v, _ in summary_rows(e)},
                              sizes=", ".join(f"{group_title(g)} {1e3 * D:.2f}" for g, D in d.get().items())))
        self._refresh_runs()
        self.tabs.setCurrentIndex(self.tabs.count() - 2)

    def _refresh_runs(self):
        t = self.tbl_runs
        cols = ["#", "Name", "Layout"] + [k for k, _, _ in summary_rows(self._dummy())] + ["Diameters [mm]"]
        t.setColumnCount(len(cols))
        t.setHorizontalHeaderLabels(cols)
        t.setRowCount(0)
        for i, r in enumerate(self.runs):
            t.insertRow(i)
            vals = [str(i + 1), r["label"], r["layout"]] + [f"{v:.2f}" for v in r["values"].values()] + [r["sizes"]]
            for c, val in enumerate(vals):
                t.setItem(i, c, QTableWidgetItem(val))
        t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        t.horizontalHeader().setStretchLastSection(True)
        plots.draw_compare(self.pl_cmp.fig, self.runs)
        self.pl_cmp.draw()

    @staticmethod
    def _dummy():
        import numpy as np
        z = dict(spread=0, p_cal=0, F_cal=0, V_runner=0, shot=0, gate_gdot=0, t_fill=0, t_cool=0, cycle=0, cost=0,
                 t_cav=np.zeros(1))
        return z

    def _sel_run(self):
        rows = sorted({i.row() for i in self.tbl_runs.selectedIndexes()})
        return rows[0] if rows else None

    def _del_run(self):
        i = self._sel_run()
        if i is not None:
            del self.runs[i]
            self._refresh_runs()

    def _clear_runs(self):
        self.runs = []
        self._refresh_runs()

    def _load_run(self):
        i = self._sel_run()
        if i is not None:
            self.load_project(copy.deepcopy(self.runs[i]["project"]))
            self.evaluate()

    def _export_runs(self):
        if not self.runs:
            return
        fn, _ = QFileDialog.getSaveFileName(self, APP, self._dir("comparison.csv"), "CSV (*.csv)")
        if not fn:
            return
        with open(fn, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            keys = list(self.runs[0]["values"])
            w.writerow(["Name", "Layout"] + keys + ["Diameters [mm]"])
            for r in self.runs:
                w.writerow([r["label"], r["layout"]] + [f"{r['values'][k]:.4f}" for k in keys] + [r["sizes"]])
        self._remember(fn)

    # ================================================================= files
    def _dir(self, name):
        return os.path.join(self.settings.value("lastdir", os.path.expanduser("~")), name)

    def _remember(self, fn):
        self.settings.setValue("lastdir", os.path.dirname(fn))
        self.lbl_status.setText(f"Saved: {fn}")

    def new(self):
        self.path = None
        self.load_project(default_project())
        self._auto_eval()

    def open(self):
        fn, _ = QFileDialog.getOpenFileName(self, APP, self._dir(""), "Runner Studio study (*.rsj *.json)")
        if not fn:
            return
        try:
            with open(fn, encoding="utf-8") as fh:
                self.load_project(Project.from_json(fh.read()))
            self.path = fn
            self._remember(fn)
            self._auto_eval()
        except Exception as ex:                                       # noqa: BLE001
            QMessageBox.critical(self, APP, f"The file could not be opened:\n{ex}")

    def save(self, as_new=False):
        fn = self.path
        if as_new or not fn:
            fn, _ = QFileDialog.getSaveFileName(self, APP, self._dir(f"{self.p.name}.rsj"),
                                                "Runner Studio study (*.rsj)")
            if not fn:
                return
        with open(fn, "w", encoding="utf-8") as fh:
            fh.write(self.p.to_json())
        self.path = fn
        self.setWindowTitle(f"{APP} · {self.p.name}")
        self._remember(fn)

    def export_png(self):
        w = self.tabs.currentWidget()
        panel = w if isinstance(w, PlotPanel) else (self.pl_anim if w.findChild(PlotPanel) is self.pl_anim
                                                    else self.pl_cmp if w.findChild(PlotPanel) is self.pl_cmp
                                                    else None)
        if panel is None:
            QMessageBox.information(self, APP, "There is no plot in the open tab.")
            return
        fn, _ = QFileDialog.getSaveFileName(self, APP, self._dir(f"{self.p.name}.png"), "PNG (*.png)")
        if fn:
            panel.fig.savefig(fn, dpi=200, bbox_inches="tight")
            self._remember(fn)

    def export_csv(self):
        if not self.res:
            QMessageBox.information(self, APP, "Run a calculation first.")
            return
        fn, _ = QFileDialog.getSaveFileName(self, APP, self._dir(f"{self.p.name}_results.csv"), "CSV (*.csv)")
        if not fn:
            return
        e, d = self.res["result"], self.res["design"]

        def f(x):
            return f"{x:.5g}" if isinstance(x, float) else x

        with open(fn, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            w.writerow(["Study", self.p.name])
            w.writerow(["Layout", d.label])
            w.writerow([])
            for k, v, u in summary_rows(e):
                w.writerow([k, f(float(v)), u])
            w.writerow([])
            w.writerow(["Cavity", "Fill end [s]"])
            for nm, t in zip(e["cav_names"], e["t_cav"]):
                w.writerow([nm, f(float(t))])
            w.writerow([])
            w.writerow(["Segment", "Group", "Kind", "L [mm]", "D [mm]", "Q [cm3/s]", "dp [MPa]", "gdot [1/s]"])
            for s in e["segs"]:
                w.writerow([s["name"], s["group"], s["kind"]] + [f(float(s[k])) for k in
                                                                ("L", "D", "q", "dp", "gdot")])
        self._remember(fn)


MODEL_HTML = """
<div style="font-family:Segoe UI; font-size:10pt; line-height:145%">
<h2>Model and assumptions</h2>
<p>Runner Studio solves the runner system as a <b>1D tree network</b>: sprue → runner segments → gate → cavity.
The flow rate is shared between the cavities so that the total pressure drop along every path is the same
(conservation of mass + one common sprue pressure). The time-stepping solution repeats this split as the cavities
fill; when a cavity is full its share of the flow goes to the others.</p>
<h3>Basic relations</h3>
<ul>
<li>Power-law viscosity: η = m·γ̇<sup>n−1</sup> (for example PP at 230 °C: m = 4300 Pa·sⁿ, n = 0.38).</li>
<li>Round channel: Δp = (2mL/R)·[(3n+1)/n · Q/(πR³)]ⁿ</li>
<li>Cavity (strip, slit flow): Δp = (2mL/H)·[2(2n+1)/n · Q/(WH²)]ⁿ, L = filled length. Other cavity shapes
(plate gated on the long edge, disk, plate with a thickness step, plate with a hole, general part) are chains of
such strips filled one after the other.</li>
<li>Balance rule (two branches): R₂/R₁ = (L₂/L₁)<sup>1/(3n+1)</sup></li>
<li>Clamp force: F = Σ p̄·A (at V/P switch-over; in the cavity p̄ = p<sub>gate</sub>/2).</li>
<li>Cooling time (slab cooled from both faces): t = h²/(π²α)·ln[(4/π)(T<sub>m</sub>−T<sub>w</sub>)/(T<sub>e</sub>−T<sub>w</sub>)]</li>
<li>Imbalance: δt = (t<sub>max</sub> − t<sub>min</sub>)/t<sub>mean</sub></li>
</ul>
<h3>Cross-WLF viscosity (optional)</h3>
<p>η(γ̇, T) = η₀(T) / [1 + (η₀·γ̇/τ*)<sup>1−n</sup>], with η₀(T) = D1·exp[−A1·(T−D2)/(A2+T−D2)] (T in kelvin).
One set of six coefficients describes the material at every melt temperature, and the curve levels off at η₀ for
low shear rates, which a power law cannot do. The solver evaluates the curve at the melt temperature and uses the
exact pipe and slit flow of that fluid (Rabinowitsch integration) instead of the power-law formulas above. In the
isothermal models the temperature only sets which viscosity curve is used. The Viscosity tab shows the curve
and where the runners and gates of the current design sit on it.</p>
<h3>The three flow models</h3>
<p>The model is chosen under <i>Material and process → Flow model</i>. All three use the same network and the same
viscosity data; they differ in what happens to the melt on its way.</p>
<ul>
<li><b>Isothermal, basic.</b> The relations above at one melt temperature, runners taken as full at the start, the
pressure read at switch-over while all cavities are flowing. This is the textbook model: transparent and good for
comparing designs, but it gives too low a pressure and clamp force in absolute terms.</li>
<li><b>Isothermal with gate entrance loss.</b> Two additions. The injection pressure is the highest pressure of
the fill history: late in the fill only the last cavities are still filling, so the whole flow goes through their
runners and gates. And the gate has an entrance loss (Bagley end correction),
Δp<sub>gate</sub> = 2·τ<sub>w</sub>·(L/R + e): the melt has to squeeze from the wide runner into the small gate,
which costs pressure even for a gate of zero length. e is a fitted number that belongs to the viscosity data
(22.5 for the single-temperature PP, 29.1 for the generic PP). Against full 3D flow simulations the pressure is
within about 6 % for fill times near 1 s; at 0.5 s or 2 s it is off by 20 to 30 %, and the clamp force is too
low.</li>
<li><b>Thermal (recommended).</b> The flow rate is the whole shot divided by the actual fill time. The melt cools
while it travels through the cold runners (mean temperature of a cylinder with a cold wall, Carslaw &amp; Jaeger;
viscosity from Cross-WLF at that temperature), and a frozen layer
δ = 2η·√(α·t), erf η = (T<sub>no-flow</sub> − T<sub>mold</sub>)/(T<sub>melt</sub> − T<sub>mold</sub>)
narrows sprue and runners; a share of it (0.7) also forms in the gates. The entrance loss then needs only
e = 3.5. Cavity fill times include the runner fill time. Against 22 full 3D flow simulations (PP; 8-cavity and
2-cavity molds; runner Ø3.5 to 8, gate Ø0.8 to 2.5, fill time 0.5 to 2 s, melt 200 to 260 °C, mold 20 to 70 °C)
the injection pressure is within 10 % in every case, 5 % on average.</li>
<li><b>Clamp force with the thermal model.</b> At every step of the fill the pressure field is summed over the
projected area: a cavity that is still filling carries a falling pressure over its filled part, a full cavity
carries the pressure of its junction over its whole area, runners and gates carry their mean pressure over the
width of the molten core. The highest value of the fill is reported, with no scale factor. Against the same
simulations it is between −5 % and +23 % (12 % on average). The packing phase is not modeled; a safety margin
can be set under Process and machine.</li>
</ul>
<h3>Assumptions and limits</h3>
<ul>
<li>One-dimensional flow: a gate is a short round channel plus the entrance loss, a cavity is a chain of flat
strips. Jetting, weld lines, air traps and warpage are outside the model.</li>
<li>Incompressible melt, no packing phase, no shear heating.</li>
<li>The thermal model was calibrated with one material (PP). It reacts about 2.7 times too strongly to the mold
temperature, although the result stays within 8 % between 20 and 70 °C.</li>
<li>Gates below Ø1.2 mm: the result depends strongly on how much of the gate freezes, so the optimizer does not go
below this size unless you change the rule, and the program warns when a design has such a gate.</li>
<li>Use the numbers to compare designs and to size a runner system; confirm the final design with a full flow
simulation or a mold trial.</li>
</ul>
<h3>Optimization rules</h3>
<ul>
<li>Imbalance ≤ limit (default 2 %). This rule is checked with the time-stepping solution.</li>
<li>Runner diameter ≥ wall thickness + 1.5 mm, otherwise the runner freezes before the part.</li>
<li>Gates can be round (straight or conical), rectangular or half-round. For a rectangular gate the width is fixed and the optimizer changes the thickness; the gate entrance loss is taken as for a round gate, on the hydraulic diameter. Rectangular and half-round gates have not been compared with a full flow simulation yet.</li>
<li>Gate diameter = (0.4…1.0) × wall thickness and not below the smallest gate Ø (default 1.2 mm). Gate shear rate ≤ the limit of the material.</li>
<li>Main runner ≥ branch, at most twice as large. Standard steps: runner 0.5 mm, gate 0.05 mm.</li>
<li>Machine limits (pressure, clamp force, shot) are compared with the results of the chosen flow model.</li>
</ul>
<p>Method: COBYLA with a fast steady-state model (several starts), then rounding to standard sizes and a local
search. The final design is checked with the full time-stepping solution.</p>
</div>
"""
