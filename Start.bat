@echo off
rem Runner Studio launcher: installs the packages if needed, then opens the app.
cd /d "%~dp0"
py -c "import numpy, scipy, matplotlib, PySide6, gmsh, ezdxf" 2>nul
if errorlevel 1 (
    echo Installing the required packages, this can take a few minutes the first time...
    py -m pip install -r requirements.txt
)
py app.py
if errorlevel 1 pause
