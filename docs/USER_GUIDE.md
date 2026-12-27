# Runner Studio: user guide

Desktop application for the design of runners and gates in multi-cavity injection molds. You describe the part,
the layout of the cavities and the machine; the program calculates how the cavities fill (balance), the injection
pressure, the clamp force, the runner volume, the cycle time and the cost per part, optimizes the diameters of
runners and gates, and proposes whole designs with its design wizard.

The model is a 1D runner network (sprue, runner segments, gates, cavities) with a power-law or Cross-WLF
viscosity. Three flow models can be chosen: two isothermal ones and a thermal one (melt cooling and frozen layer)
that was calibrated against 22 full flow simulations (Autodesk Moldflow Adviser). The program was developed as a
project of the course ME455 (Fall 2026-27).

## Running it (Windows)
1. Install Python 3.10 or newer from python.org (tick "Add python.exe to PATH" in the installer).
2. Copy the folder to a plain path, for example `C:\MF\runner_app`.
3. Double-click `Start.bat`. On the first start it installs the packages it needs (numpy, scipy, matplotlib,
   PySide6, gmsh, ezdxf); this takes a few minutes. From a terminal: `py -m pip install -r requirements.txt`, then
   `py app.py`.

## The usual workflow
1. **System tab:** pick a layout and the number of cavities, describe the part (shape and dimensions) and the
   runner geometry. Or pick *Custom system (draw / import)* and draw your own system in the System editor.
2. **Material and process tab:** pick the material, set the fill time and the limits of the machine. The flow
   model is chosen here too; the default (thermal) is the recommended one.
3. **Evaluate (F5)** calculates the fill and shows the layout, the fill animation, the pressure budget and tables.
4. **Optimize (F6)** finds the smallest runner system (or the lowest cost) that keeps the rules of the Optimization tab.
5. **Design wizard (F7)** does the whole job for you: see below.
6. **Add to comparison (Ctrl+K)** collects designs side by side.

A new study is calculated as soon as it opens. Try the Examples menu first: every entry loads a study and
calculates it.

## Design wizard (F7)
The wizard takes the part, the material, the process, the machine limits and the rules of the open study, plus the
usable area of the mold plate, and answers the question "how many cavities, in which layout, with which runners?".

- **Scan.** Every ready layout (fishbone, H, end-fed, radial, H + fishbone) and every cavity count is placed on the
  plate, with a spacing taken from the footprint of the part and the steel you want between cavities. Designs that
  do not fit are tried again with the gate on the other edge of the part and with a tighter spacing. What fits is
  sized by rule of thumb and calculated once.
- **Optimize.** The cheapest promising designs are optimized and checked against the machine limits (injection
  pressure, clamp force with your safety margin, shot volume), the gate shear rate and the balance rule.
- **Advisor.** For designs that fail, the wizard says which limit fails and by how much, then tries small changes
  on its own, one at a time and in pairs: gate on the other edge, wall 0.2 or 0.5 mm thicker, melt or mold 20 °C
  hotter, shorter or longer fill, tighter spacing. Each piece of advice was calculated with the model and comes with
  its numbers; the best one is confirmed by a full optimization. Advice that changes the part itself is marked.
- Select a row to read its diagnosis and advice. **Load the selected design into the study** (or an advice) puts
  it into the main window, where you can inspect, change and save it like any other study.
- The quick scan takes under a minute. The full run takes a few minutes, more with many cavities.

## Part (cavity) shapes
All cavities of a ready layout are the same part. The model fills a cavity from its gate as a chain of flat
sections, so every shape below is an approximation by strips:

| Shape | What you enter | How it is modelled |
|---|---|---|
| Plate, gate on the short edge | W, L, H | one strip filled along L |
| Plate, gate on the long edge | W, L, H | one strip of width L filled along W |
| Disk, gate on the rim | D, H | strip of the same area, as long as the diameter |
| Plate with a thickness step | W, L, H, far thickness, far length | two strips of different thickness |
| Plate with a through-hole | W, L, H, hole diameter and position | narrower strip where the hole is |
| General part | volume, projected area, flow length | strip with thickness = volume / area |

In a custom system each cavity can have its own dimensions (and its own shape, when it was made with *Start from
the selected layout*); imported CAD parts keep their true volume.

## Flow models ("Material and process" tab, section "Flow model")
One list selects the model; new studies start with the thermal model and the generic PP.
- **Thermal (recommended):** real flow rate (shot volume / actual fill time), cooling of the melt while it travels
  through the cold runners (viscosity from Cross-WLF at the lower temperature), a frozen layer that narrows sprue
  and runners (and, by a share of 0.7, the gates), and a gate entrance loss with `e` = 3.5. Use it with a Cross-WLF
  material. The clamp force is the pressure field of the fill summed over the projected area, without any factor.
- **Isothermal with gate entrance loss:** the injection pressure is the highest pressure of the fill history, and
  the gates get an entrance loss `dp_gate = 2 tau_w (L/R + e)` (Bagley). `e` = 22.5 with the single-temperature PP,
  29.1 with the generic PP. Good near a 1 s fill time only.
- **Isothermal, basic:** the textbook network model, pressure read while all cavities fill. For hand checks and
  for learning how a runner system balances.
- The constants of the models (`e`, frozen-layer share, no-flow temperature, fill-time ratio) are in the folded section "Advanced model constants".
- Checked against Moldflow (`py validate_thermal.py` prints the tables): injection pressure of 22 runs within
  10 % (mean error 5 %); `e` and the gate share were chosen on these runs. Clamp force of the same runs between -5 and +23 % (mean error 12 %).
- Not modelled: packing phase, shear heating, hot runners, weld lines, materials other than PP were not checked.
  Set a clamp force safety margin (Material and process tab) if the packing phase matters.

## Material database and Cross-WLF
- A material is one record with either a power law (`m`, `n` at one temperature) or the six Cross-WLF coefficients
  (`n`, `tau_star`, `D1`, `D2`, `A1`, `A2`), which are valid at every melt temperature.
- Built-in records: `me455/data/materials.json` (each names its source). Your own records are written to
  `materials_user.json` next to `app.py` by **Save to my materials**.
- To add a Moldflow material: in Moldflow open the material details, tab *Rheological Properties*, copy the
  Cross-WLF coefficients into the fields (D3 is not used), set the temperatures and save.
- The **Viscosity** tab plots the curve and marks the wall shear rates of the current design.

## System editor (custom systems)
- Tools: Draw runner, Draw gate (click-click, right click ends the chain), Add cavity (click an end node), Sprue,
  Delete.
- Tables: nodes (x, y), segments (ends, kind, diameter, group, optional length), cavities (W, L, H, direction,
  volume). Segments with the same group name share one diameter and change together in the optimization.
- **Import parts (STEP/IGES/STL):** every solid becomes a cavity. Real volume, thickness (smallest extent), flow
  length and position are read; the gate goes on the edge facing the sprue, the sprue at the assembly center, and
  straight arms are drawn.
- **Import runners (DXF):** draw the runner center lines in CAD. Layer names: `RUNNER_6` (Ø6 runner), `GATE_1.6`
  (Ø1.6 gate), `CAVITY_2` (closed polyline, 2 mm thick), `SPRUE` (circle). Example: `examples/example_fishbone8.dxf`.
- **Start from the selected layout:** turns a ready-made layout into an editable system.

## Files
- File menu: save/open a study (`.rsj`, plain JSON), save the plot as PNG, save the results as CSV.
- `examples/`: the studies of the Examples menu that are stored as files (a two-plate part imported from STEP, a
  disk part, two starting points for the design wizard) and a DXF drawing for the runner import.

## Code layout
```
app.py                  starts the application
validate.py             the five reference Moldflow runs against the original and the corrected model
validate_thermal.py     all 22 Moldflow runs against the corrected and the thermal model (pressure, balance, clamp)
me455/                  calculation core (no Qt; usable from scripts)
  model.py              material, machine, Design, evaluate (fill, pressure, clamp force, cycle, cost)
  rheology.py           Cross-WLF viscosity and its link to the network solver
  thermal.py            thermal model: melt cooling, frozen layer, real flow rate
  cavity.py             cavity shapes as chains of slit sections
  materials.py          material database (JSON)
  layouts.py            fishbone, H, end-fed, radial, H + fishbone layouts
  optimize.py           constraints and optimization
  wizard.py             design wizard: scan, optimize, advisor
  custom.py             custom system (nodes/segments/cavities) -> Design
  cad_import.py         STEP/STL parts and DXF runners
  project.py            all inputs (Project, JSON), build / analyse / run_optimize
  solver/               runner network solver (femtool runnernet, runner_course, sections)
gui/                    interface (PySide6)
  main_window.py        main window
  wizard_dialog.py      design wizard window
  editor.py             system editor
  plots.py              plots
  widgets.py, theme.py  widgets and look
```

Use from a script:
```python
from me455.project import Project, analyse, run_optimize
from me455 import wizard

p = Project(layout="fishbone", n_cav=8, thermal=True, F_max=6.0)
e = analyse(p)["result"]
print(e["spread"], e["p_cal"] / 1e6, e["F_cal"])          # imbalance, pressure [MPa], clamp force [t]

r = wizard.run(p, plate=(260, 120), depth="quick")
print("\n".join(r["summary"]))
```

## Conical (tapered) gates

Moldflow Adviser draws conical gates by default (3 mm at the runner, 1 mm at the cavity). Enter the wide end in
"Gate Ø at runner end [mm]" (System tab, section 3); the gate diameter in the diameter table is then the narrow end at
the cavity. 0 means a straight gate. The model integrates the wall friction over the cone and takes the gate
entrance loss at the narrow end. Checked on two old Moldflow runs with 3 → 1 mm gates (thermal model): 8-cavity
fishbone 15.03 vs 14.96 MPa, two-plate test part 6.70 vs 6.08 MPa.
