"""Small reusable widgets: number field, collapsible section, KPI card, plot canvas."""
from __future__ import annotations

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6.QtCore import QEvent, QObject, Qt, Signal
from PySide6.QtWidgets import (QAbstractItemView, QAbstractSpinBox, QApplication, QComboBox, QFrame, QHBoxLayout, QLabel, QLineEdit, QSizePolicy, QToolButton, QVBoxLayout,
                               QWidget)


class WheelToPane(QObject):
    """Mouse-wheel events over lists, tables and number boxes of a scrolling pane move the pane, not the widget.

    Without it the wheel stops as soon as the pointer is over a table or a drop-down list, and a list changes its
    value by accident while the user only wants to scroll the pane."""

    def __init__(self, scroll_area):
        super().__init__(scroll_area)
        self.area = scroll_area

    def attach(self, root):
        for w in root.findChildren(QWidget):
            if isinstance(w, (QComboBox, QAbstractSpinBox)):
                w.setFocusPolicy(Qt.StrongFocus)
                w.installEventFilter(self)
            elif isinstance(w, QAbstractItemView):
                w.installEventFilter(self)
                w.viewport().installEventFilter(self)
                for sub in w.findChildren(QWidget):          # headers and scroll bars of the table
                    sub.installEventFilter(self)
            elif isinstance(w, FigureCanvasQTAgg):           # a plot takes the wheel for itself otherwise
                w.installEventFilter(self)

    def eventFilter(self, obj, ev):
        if ev.type() == QEvent.Wheel:
            QApplication.sendEvent(self.area.verticalScrollBar(), ev)
            return True
        return False


class NumField(QLineEdit):
    """Number entry that accepts a comma or a dot. optional=True allows an empty field (= no limit)."""
    changed = Signal()

    def __init__(self, value=None, optional=False, width=86, placeholder=""):
        super().__init__()
        self.optional = optional
        self.setFixedWidth(width)
        self.setAlignment(Qt.AlignRight)
        self.setPlaceholderText(placeholder or ("no limit" if optional else ""))
        self.set(value)
        self.textEdited.connect(self._edited)

    def _edited(self, _):
        ok = self.valid()
        self.setProperty("bad", not ok)
        self.style().unpolish(self); self.style().polish(self)
        if ok:
            self.changed.emit()

    def valid(self):
        t = self.text().strip().replace(",", ".")
        if t == "":
            return self.optional
        try:
            float(t)
            return True
        except ValueError:
            return False

    def value(self):
        t = self.text().strip().replace(",", ".")
        if t == "":
            return None
        return float(t)

    def set(self, v):
        if v is None:
            self.setText("")
        elif isinstance(v, float):
            self.setText(f"{v:.6g}")
        else:
            self.setText(str(v))


class Section(QFrame):
    """Card with a clickable header that folds its body."""

    def __init__(self, title, subtitle="", collapsed=False):
        super().__init__()
        self.setObjectName("card")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 8, 12, 10)
        lay.setSpacing(6)
        self.btn = QToolButton(text=title)
        self.btn.setObjectName("sectionHeader")
        self.btn.setCheckable(True)
        self.btn.setChecked(not collapsed)
        self.btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn.setArrowType(Qt.DownArrow if not collapsed else Qt.RightArrow)
        self.btn.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.btn.toggled.connect(self._toggle)
        lay.addWidget(self.btn)
        self.body = QWidget()
        self.form = QVBoxLayout(self.body)
        self.form.setContentsMargins(0, 0, 0, 0)
        self.form.setSpacing(5)
        if subtitle:
            s = QLabel(subtitle)
            s.setObjectName("hint")
            s.setWordWrap(True)
            self.form.addWidget(s)
        lay.addWidget(self.body)
        self.body.setVisible(not collapsed)

    def _toggle(self, on):
        self.body.setVisible(on)
        self.btn.setArrowType(Qt.DownArrow if on else Qt.RightArrow)

    def row(self, label, widget, tip=""):
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        lab = QLabel(label)
        lab.setObjectName("fieldLabel")
        if tip:
            lab.setToolTip(tip)
            widget.setToolTip(tip)
        h.addWidget(lab, 1)
        h.addWidget(widget)
        self.form.addWidget(w)
        return w

    def add(self, widget):
        self.form.addWidget(widget)
        return widget


class Kpi(QFrame):
    def __init__(self, title, unit):
        super().__init__()
        self.setObjectName("kpi")
        v = QVBoxLayout(self)
        v.setContentsMargins(12, 8, 12, 8)
        v.setSpacing(0)
        self.t = QLabel(title)
        self.t.setObjectName("kpiTitle")
        self.v = QLabel("–")
        self.v.setObjectName("kpiValue")
        self.u = QLabel(unit)
        self.u.setObjectName("kpiUnit")
        h = QHBoxLayout()
        h.setSpacing(4)
        h.addWidget(self.v)
        h.addWidget(self.u, 0, Qt.AlignBottom)
        h.addStretch(1)
        self.note = QLabel("")
        self.note.setObjectName("kpiNote")
        v.addWidget(self.t)
        v.addLayout(h)
        v.addWidget(self.note)

    def set(self, value, fmt="{:.2f}", state="", note=""):
        self.v.setText(fmt.format(value) if value is not None else "–")
        self.setProperty("state", state)
        self.style().unpolish(self); self.style().polish(self)
        self.note.setText(note)


class PlotPanel(QWidget):
    """Matplotlib figure + compact toolbar (zoom, pan, save)."""

    def __init__(self, figsize=(8, 4.5), toolbar=True):
        super().__init__()
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        self.fig = Figure(figsize=figsize, dpi=100, facecolor="white")
        self.canvas = FigureCanvasQTAgg(self.fig)
        if toolbar:
            self.tb = NavigationToolbar2QT(self.canvas, self)
            self.tb.setIconSize(self.tb.iconSize() * 0.8)
            v.addWidget(self.tb)
        v.addWidget(self.canvas, 1)

    def draw(self):
        self.canvas.draw_idle()
