QSS = """
* { font-family: "Segoe UI", "Inter", "Noto Sans", sans-serif; font-size: 9.5pt; color: #1d2433; }
QMainWindow, #root { background: #f3f5f9; }
#header { background: #17233b; border-bottom: 1px solid #0f1830; }
#header QLabel { color: #d5dcea; }
#header QLabel#appTitle { font-size: 13pt; font-weight: 600; color: #ffffff; letter-spacing: 0.5px; }
#header QLabel#appSub { color: #9fb0cc; font-size: 8.5pt; }
#projName { background: #f8fafc; color: #0f172a; border: 1px solid #cbd5e1; border-radius: 3px; padding: 5px 8px;
            min-width: 220px; }
QPushButton { background: white; border: 1px solid #b6c2d2; border-radius: 3px; padding: 6px 16px; }
QPushButton:hover { background: #f1f5f9; }
QPushButton:disabled { color: #94a3b8; }
QPushButton#primary { background: #1f5fbf; color: white; border: 1px solid #1a4f9f; font-weight: 600; }
QPushButton#primary:hover { background: #1a4f9f; }
QPushButton#primary:disabled { background: #93c5fd; border-color: #93c5fd; }
QPushButton#accent { background: #0f766e; color: white; border: 1px solid #0b5f58; font-weight: 600; }
QPushButton#accent:hover { background: #0b5f58; }
QPushButton#accent:disabled { background: #99cfc9; border-color: #99cfc9; }
QPushButton#ghost { background: white; color: #1d2433; border: 1px solid #cbd5e1; }
QPushButton#ghost:hover { background: #f1f5f9; }
#card { background: white; border: 1px solid #d8dfe9; border-radius: 4px; }
#sectionHeader { border: none; font-weight: 600; font-size: 9.5pt; color: #17233b; text-align: left; padding: 2px 0; }
#hint { color: #64748b; font-size: 8.5pt; }
#fieldLabel { color: #334155; }
QLineEdit { background: #f8fafc; border: 1px solid #cbd5e1; border-radius: 3px; padding: 3px 6px; }
QLineEdit:focus { border: 1px solid #2563eb; background: white; }
QLineEdit[bad="true"] { border: 1px solid #ef4444; background: #fef2f2; }
QComboBox { background: #f8fafc; border: 1px solid #cbd5e1; border-radius: 3px; padding: 3px 6px; min-height: 20px; }
QCheckBox, QRadioButton { spacing: 6px; }
QScrollArea { border: none; background: transparent; }
#leftPane { background: #f3f5f9; }
#kpi { background: white; border: 1px solid #d8dfe9; border-radius: 4px; border-left: 4px solid #cbd5e1; }
#kpi[state="ok"] { border-left: 4px solid #10b981; }
#kpi[state="warn"] { border-left: 4px solid #f59e0b; }
#kpi[state="bad"] { border-left: 4px solid #ef4444; }
#kpiTitle { color: #64748b; font-size: 8.5pt; }
#kpiValue { font-size: 15pt; font-weight: 600; }
#kpiUnit { color: #64748b; padding-bottom: 3px; }
#kpiNote { color: #94a3b8; font-size: 8pt; }
QTabWidget::pane { border: 1px solid #d8dfe9; border-radius: 4px; background: white; top: -1px; }
QTabBar::tab { background: transparent; padding: 7px 14px; margin-right: 2px; color: #64748b; border: none;
               border-bottom: 2px solid transparent; }
QTabBar::tab:selected { color: #17233b; border-bottom: 2px solid #1f5fbf; font-weight: 600; }
QTabBar::tab:hover { color: #0f172a; }
QTableWidget { border: none; gridline-color: #eef2f7; selection-background-color: #dbeafe; selection-color: #0f172a; }
QHeaderView::section { background: #f8fafc; border: none; border-bottom: 1px solid #e2e8f0; padding: 5px;
                       font-weight: 600; color: #475569; }
QStatusBar { background: white; border-top: 1px solid #e2e8f0; }
#header QLabel#stale, #stale { background: #fef3c7; color: #92400e; border-radius: 3px; padding: 2px 10px; font-size: 8.5pt; }
#header QLabel#fresh, #fresh { background: #d1fae5; color: #065f46; border-radius: 3px; padding: 2px 10px; font-size: 8.5pt; }
QTextBrowser { border: none; background: white; }
QToolTip { background: #fffbeb; color: #1d2433; border: 1px solid #fcd34d; padding: 4px; }
QMenuBar, QMenu { background: white; color: #1d2433; }
QMenu::item:selected { background: #dbeafe; }
QTableWidget, QListWidget { background: white; alternate-background-color: #f8fafc; }
QComboBox QAbstractItemView { background: white; selection-background-color: #dbeafe; }
QSlider::groove:horizontal { height: 6px; background: #e2e8f0; border-radius: 3px; }
QSlider::handle:horizontal { background: #2563eb; width: 16px; margin: -6px 0; border-radius: 8px; }
QSlider::sub-page:horizontal { background: #93c5fd; border-radius: 3px; }
"""


def light_palette():
    """Fixed light palette, so Windows dark mode does not turn the app dark."""
    from PySide6.QtGui import QColor, QPalette
    p = QPalette()
    c = {QPalette.Window: "#f3f5f9", QPalette.WindowText: "#1d2433", QPalette.Base: "#ffffff",
         QPalette.AlternateBase: "#f8fafc", QPalette.ToolTipBase: "#fffbeb", QPalette.ToolTipText: "#1d2433",
         QPalette.Text: "#1d2433", QPalette.Button: "#ffffff", QPalette.ButtonText: "#1d2433",
         QPalette.BrightText: "#b91c1c", QPalette.Highlight: "#2563eb", QPalette.HighlightedText: "#ffffff",
         QPalette.PlaceholderText: "#94a3b8", QPalette.Light: "#ffffff", QPalette.Midlight: "#e2e8f0",
         QPalette.Mid: "#cbd5e1", QPalette.Dark: "#94a3b8", QPalette.Shadow: "#64748b"}
    for role, col in c.items():
        p.setColor(role, QColor(col))
    for role in (QPalette.Text, QPalette.WindowText, QPalette.ButtonText):
        p.setColor(QPalette.Disabled, role, QColor("#94a3b8"))
    return p
