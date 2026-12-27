"""Design wizard window: plate and search settings on the left, proposals and the advisor's text on the right."""
from __future__ import annotations

import copy
import time
import traceback

from PySide6.QtCore import QObject, Qt, QThread, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDialog, QFormLayout, QGroupBox, QHBoxLayout,
                               QHeaderView, QLabel, QListWidget, QListWidgetItem, QMessageBox, QProgressBar,
                               QPushButton, QSplitter, QTableWidget, QTableWidgetItem, QTextBrowser, QVBoxLayout,
                               QWidget)

from me455 import cavity as CAV
from me455 import wizard as WZ
from me455.project import LAYOUT_INFO

from .widgets import NumField

COLS = [("design", "Design"), ("status", "Status"), ("box", "Needs [mm]"), ("V", "Runner [cm³]"), ("scrap", "Scrap [%]"),
        ("p", "Pressure [MPa]"), ("F", "Clamp [t]"), ("spread", "Imbalance [%]"), ("rate", "Parts/h"),
        ("cost", "Cost/1000")]
STATE_COL = {"ok": "#dcfce7", "bad": "#fee2e2", "open": "#ffffff"}


class WizardWorker(QObject):
    progress = Signal(int, str)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, base, kw):
        super().__init__()
        self.base, self.kw, self.stop = base, kw, False

    def run(self):
        try:
            self.done.emit(WZ.run(self.base, progress=self.progress.emit, cancelled=lambda: self.stop, **self.kw))
        except WZ.Cancelled:
            self.done.emit(None)
        except Exception as ex:                                      # noqa: BLE001
            self.failed.emit(f"{ex}\n\n{traceback.format_exc(limit=4)}")


class WizardDialog(QDialog):
    """apply(project) is called with the project of the proposal or advice the user picks."""

    def __init__(self, parent, get_project, apply):
        super().__init__(parent)
        self.setWindowTitle("Design wizard")
        self.resize(1320, 780)
        self.setWindowFlag(Qt.WindowMaximizeButtonHint, True)
        self.get_project, self.apply = get_project, apply
        self.result, self._thread, self._worker = None, None, None

        lay = QHBoxLayout(self)
        split = QSplitter(Qt.Horizontal)
        lay.addWidget(split)

        # ---------------- left: inputs
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 6, 0)
        intro = QLabel("The wizard takes the part, material, process, machine limits and rules of the open study, "
                       "places every ready layout on the mold plate and proposes runner systems. Where nothing "
                       "works it says why and which small changes would help.")
        intro.setWordWrap(True)
        intro.setObjectName("hint")
        lv.addWidget(intro)
        self.lbl_part = QLabel()
        self.lbl_part.setWordWrap(True)
        lv.addWidget(self.lbl_part)

        g = QGroupBox("Mold plate")
        f = QFormLayout(g)
        self.f = {}
        for key, label, tip in (
                ("plate_W", "Usable width [mm]", "Width of the area of the parting plane that cavities and runners may use."),
                ("plate_H", "Usable height [mm]", "Height of that area. The layout may also be turned by 90°."),
                ("plate_gap", "Steel between cavities [mm]", "Smallest wall of steel between two neighboring cavities."),
                ("plate_edge", "Margin to the plate edge [mm]", "Free border kept around the whole layout.")):
            fld = NumField()
            fld.setToolTip(tip)
            self.f[key] = fld
            f.addRow(label, fld)
        lv.addWidget(g)

        g = QGroupBox("Search")
        f = QFormLayout(g)
        self.cb_min, self.cb_max = QComboBox(), QComboBox()
        for n in (2, 3, 4, 6, 8, 10, 12, 16, 24):
            self.cb_min.addItem(str(n), n)
            self.cb_max.addItem(str(n), n)
        self.cb_max.setCurrentIndex(self.cb_max.findData(16))
        f.addRow("Fewest cavities", self.cb_min)
        f.addRow("Most cavities", self.cb_max)
        self.ck_lay = {}
        box = QVBoxLayout()
        for k, info in LAYOUT_INFO.items():
            if k == "custom":
                continue
            ck = QCheckBox(info["title"])
            ck.setChecked(True)
            ck.setToolTip(info["note"])
            self.ck_lay[k] = ck
            box.addWidget(ck)
        w = QWidget()
        w.setLayout(box)
        box.setContentsMargins(0, 0, 0, 0)
        f.addRow("Layouts", w)
        self.cb_depth = QComboBox()
        self.cb_depth.addItem("Full: optimize the best designs and give advice (minutes)", "full")
        self.cb_depth.addItem("Quick scan: rule-of-thumb sizes only (under a minute)", "quick")
        f.addRow("Depth", self.cb_depth)
        self.cb_top = QComboBox()
        for n in (1, 2, 3, 5):
            self.cb_top.addItem(str(n), n)
        self.cb_top.addItem("All that fit (slow)", 10 ** 6)
        self.cb_top.setCurrentIndex(2)
        self.cb_top.setToolTip("The wizard optimizes the cheapest candidates until this many meet all limits. "
                               "\"All that fit\" optimizes every design that fits the plate: complete, but it can "
                               "take half an hour or more.")
        f.addRow("Proposals to optimize", self.cb_top)
        lv.addWidget(g)

        self.lbl_lim = QLabel()
        self.lbl_lim.setWordWrap(True)
        self.lbl_lim.setObjectName("hint")
        lv.addWidget(self.lbl_lim)
        lv.addStretch(1)
        self.btn_run = QPushButton("Run the wizard", objectName="primary")
        self.btn_run.clicked.connect(self.start)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.clicked.connect(self.stop)
        self.btn_stop.setEnabled(False)
        hb = QHBoxLayout()
        hb.addWidget(self.btn_run, 1)
        hb.addWidget(self.btn_stop)
        lv.addLayout(hb)
        self.prog = QProgressBar()
        self.prog.setRange(0, 0)
        self.prog.setVisible(False)
        lv.addWidget(self.prog)
        self.lbl_prog = QLabel("")
        self.lbl_prog.setWordWrap(True)
        self.lbl_prog.setObjectName("hint")
        lv.addWidget(self.lbl_prog)
        split.addWidget(left)

        # ---------------- right: results
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(6, 0, 0, 0)
        self.txt = QTextBrowser()
        self.txt.setHtml("<p style='color:#64748b'>Set the plate and press <b>Run the wizard</b>.</p>")
        rv.addWidget(self.txt, 3)
        self.tbl = QTableWidget(0, len(COLS))
        self.tbl.setHorizontalHeaderLabels([c[1] for c in COLS])
        self.tbl.verticalHeader().setVisible(False)
        self.tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.setSelectionMode(QAbstractItemView.SingleSelection)
        self.tbl.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.tbl.itemSelectionChanged.connect(self._sel)
        rv.addWidget(self.tbl, 4)
        rv.addWidget(QLabel("Advice for the selected design (double-click an advice to load it into the study):"))
        self.lst = QListWidget()
        self.lst.setWordWrap(True)
        self.lst.setSpacing(3)
        self.lst.itemDoubleClicked.connect(self._apply_advice)
        rv.addWidget(self.lst, 2)
        hb = QHBoxLayout()
        self.btn_apply = QPushButton("Load the selected design into the study", objectName="accent")
        self.btn_apply.clicked.connect(self._apply_prop)
        self.btn_apply.setEnabled(False)
        self.btn_adv = QPushButton("Load the selected advice into the study")
        self.btn_adv.clicked.connect(self._apply_advice)
        self.btn_adv.setEnabled(False)
        self.lst.itemSelectionChanged.connect(lambda: self.btn_adv.setEnabled(self._advice() is not None))
        hb.addStretch(1)
        hb.addWidget(self.btn_adv)
        hb.addWidget(self.btn_apply)
        rv.addLayout(hb)
        split.addWidget(right)
        split.setSizes([360, 880])
        self.refresh_inputs()

    # ------------------------------------------------------------------ inputs
    def refresh_inputs(self):
        p = self.get_project()
        for k, fld in self.f.items():
            fld.set(float(getattr(p, k)))
        try:
            self.lbl_part.setText("<b>Part:</b> " + CAV.describe(p.shape()))
        except Exception as ex:                                      # noqa: BLE001
            self.lbl_part.setText(f"<b>Part:</b> {ex}")
        lim = [f"clamp force ≤ {p.F_max:g} t" + (f" (margin {p.clamp_margin:g} %)" if p.clamp_margin else "")
               if p.F_max else None,
               f"injection pressure ≤ {p.p_max:g} MPa" if p.p_max else None,
               f"shot ≤ {p.shot_max:g} cm³" if p.shot_max else None]
        lim = [x for x in lim if x]
        self.lbl_lim.setText(
            ("Machine limits of the study: " + ", ".join(lim) + ". " if lim else
             "No machine limit is set in the study (Material and process tab, Process and machine): every design that can be balanced "
             "will pass. ") + f"Material {p.mat['name']}, fill time {p.t_fill:g} s, "
            + ("thermal model." if p.thermal else "isothermal model: choose the thermal flow model (Material and process tab) for a "
                                                  "trustworthy clamp force and fill-time effect."))

    def _kw(self):
        p = self.get_project()
        for k, fld in self.f.items():
            if not fld.valid() or fld.value() is None or fld.value() < 0:
                raise ValueError("Check the plate values.")
            setattr(p, k, fld.value())
        lays = [k for k, ck in self.ck_lay.items() if ck.isChecked()]
        if not lays:
            raise ValueError("Tick at least one layout.")
        n0, n1 = self.cb_min.currentData(), self.cb_max.currentData()
        if n0 > n1:
            raise ValueError("The fewest cavities must not be more than the most.")
        return dict(plate=(p.plate_W, p.plate_H), gap=p.plate_gap, edge=p.plate_edge, n_min=n0, n_max=n1,
                    layouts=lays, depth=self.cb_depth.currentData(), top_k=self.cb_top.currentData())

    # ------------------------------------------------------------------ running
    def start(self):
        if self._thread is not None:
            return
        try:
            kw = self._kw()
        except ValueError as ex:
            QMessageBox.warning(self, "Design wizard", str(ex))
            return
        self.refresh_inputs()
        self._t0 = time.time()
        self.btn_run.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.prog.setVisible(True)
        self.lbl_prog.setText("starting…")
        self._thread = QThread(self)
        self._worker = WizardWorker(copy.deepcopy(self.get_project()), kw)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.progress.connect(lambda i, msg: self.lbl_prog.setText(f"step {i}: {msg}"))
        self._worker.done.connect(self._done)
        self._worker.failed.connect(self._failed)
        self._thread.start()

    def stop(self):
        if self._worker is not None:
            self._worker.stop = True
            self.lbl_prog.setText("stopping after the current step…")

    def _end(self):
        self._thread.quit()
        self._thread.wait()
        self._thread = self._worker = None
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.prog.setVisible(False)

    def _failed(self, msg):
        self._end()
        self.lbl_prog.setText("The wizard failed.")
        QMessageBox.critical(self, "Design wizard", f"The wizard failed:\n{msg}")

    def _done(self, result):
        self._end()
        if result is None:
            self.lbl_prog.setText("Stopped.")
            return
        self.result = result
        self.lbl_prog.setText(f"Finished in {time.time() - self._t0:.0f} s.")
        self.show_result()

    def closeEvent(self, ev):
        self.stop()
        if self._thread is not None:
            self._thread.quit()
            self._thread.wait(100)
        super().closeEvent(ev)

    # ------------------------------------------------------------------ results
    def show_result(self):
        r = self.result
        html = ["<div style='font-family:Segoe UI; font-size:10pt; line-height:140%'>"]
        for line in r["summary"]:
            if line.startswith("  • "):
                html.append(f"<p style='margin:2px 0 2px 22px'>• {line[4:]}</p>")
            elif line.startswith("  "):
                html.append(f"<p style='margin:2px 0 2px 22px'><b>{line.strip()}</b></p>")
            else:
                html.append(f"<p style='margin:6px 0'>{line}</p>")
        if any(pr.changes for pr in r["proposals"]):
            html.append("<p style='color:#64748b'>* in the table: the wizard changed something to make this layout "
                        "fit the plate; select the row to read what.</p>")
        html.append("</div>")
        self.txt.setHtml("".join(html))
        rows = WZ.table(r)
        self.tbl.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, (key, _) in enumerate(COLS):
                it = QTableWidgetItem(row[key])
                if j > 1:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                it.setBackground(QColor(STATE_COL[row["state"]]))
                self.tbl.setItem(i, j, it)
        if rows:
            self.tbl.selectRow(0)
        self._sel()

    def _prop(self):
        rows = sorted({i.row() for i in self.tbl.selectedIndexes()})
        if self.result is None or not rows:
            return None
        return self.result["proposals"][rows[0]]

    def _sel(self):
        pr = self._prop()
        self.btn_apply.setEnabled(pr is not None)
        self.lst.clear()
        if pr is None:
            return
        for ch in pr.changes:
            it = QListWidgetItem("Changed to fit the plate: " + ch)
            it.setFlags(it.flags() & ~Qt.ItemIsSelectable)
            self.lst.addItem(it)
        for d in WZ.diagnose(pr):
            it = QListWidgetItem("Fails: " + d)
            it.setFlags(it.flags() & ~Qt.ItemIsSelectable)
            self.lst.addItem(it)
        for a in pr.advice:
            it = QListWidgetItem(a.text)
            it.setData(Qt.UserRole, a)
            if a.project is None:
                it.setFlags(it.flags() & ~Qt.ItemIsSelectable)
            self.lst.addItem(it)
        if self.lst.count() == 0:
            it = QListWidgetItem("No advice for this design." if pr.feasible or not pr.optimized else
                                 "The advisor did not look at this design (it studies the two closest failures).")
            it.setFlags(it.flags() & ~Qt.ItemIsSelectable)
            self.lst.addItem(it)

    def _advice(self):
        it = self.lst.currentItem()
        a = it.data(Qt.UserRole) if it is not None else None
        return a if a is not None and a.project is not None else None

    def _apply_prop(self):
        pr = self._prop()
        if pr is not None:
            self._load(pr.project, pr.title)

    def _apply_advice(self, *_):
        a, pr = self._advice(), self._prop()
        if a is not None and pr is not None:
            self._load(a.project, f"{pr.title}, {' + '.join(a.changes)}")

    def _load(self, project, title):
        q = copy.deepcopy(project)
        q.name = title
        self.apply(q)
