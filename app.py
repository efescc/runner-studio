"""Runner Studio: runner and gate design for multi-cavity injection molds.   Run:  py app.py"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def main():
    from PySide6.QtWidgets import QApplication
    from PySide6.QtGui import QFont
    import matplotlib
    matplotlib.use("QtAgg")
    from gui.main_window import MainWindow
    from gui.theme import QSS, light_palette

    if hasattr(sys, "getwindowsversion"):                     # own taskbar icon/group on Windows
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("RunnerStudio.App")
    app = QApplication(sys.argv)
    app.setApplicationName("Runner Studio")
    try:                                                       # Qt >= 6.8: ignore the Windows dark mode
        from PySide6.QtCore import Qt
        app.styleHints().setColorScheme(Qt.ColorScheme.Light)
    except Exception:                                          # noqa: BLE001
        pass
    app.setStyle("Fusion")
    app.setPalette(light_palette())
    app.setFont(QFont("Segoe UI", 9))
    app.setStyleSheet(QSS)
    w = MainWindow()
    w.show()
    if "--demo" in sys.argv:
        w.evaluate()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
