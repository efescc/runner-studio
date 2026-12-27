# Runner Studio: Runner and Gate Design for Multi-Cavity Injection Molds

**ME455 Manufacturing of Polymeric Structures, Fall 2026-27, Middle East Technical University**
**Project 3.2, Group 6: Runner and Gate Design**

Group members:

- Efe Sencer Çoban
- Meral Şahin

Runner Studio is a desktop application that predicts how the cavities of a multi-cavity injection mold fill, and
sizes the runners and gates so that they fill together. It calculates the fill balance, the injection pressure,
the clamp force and the runner volume of a sprue, runner and gate system in a few seconds, optimizes the
diameters automatically, and was checked against Autodesk Moldflow Adviser 2027 at every step.

![Main window](docs/screenshots/main_window.png)

## 1. The engineering problem

In a multi-cavity mold the melt reaches the cavities through a sprue, runners and gates. When the flow paths
are not equal, the cavities near the sprue are full first and are packed while the others still fill. Part
quality drops and the clamp force rises. Thicker runners help, but runners are scrap. The objective of the
project is a model that predicts balance, pressure and clamp force quickly enough to try many designs, and that
finds the smallest runner system that still fills all cavities together.

## 2. The model

The runner system is a one-dimensional flow network (sprue, runner segments, gates, cavities), solved in time
steps while the cavities fill.

| Part of the model | What it does | Source |
| --- | --- | --- |
| Network | Mass balance at every junction; every open path from the sprue has the same total pressure loss | Lecture notes, Chapter 6 |
| Pressure loss in a channel | Tube flow of a shear-thinning melt, `Δp = (2mL/R) · [(3n+1)Q / (nπR³)]ⁿ` for a power law; cavities are slit flow | Lecture notes, Chapter 6 |
| Viscosity | Cross-WLF: `η = η₀ / [1 + (η₀γ̇/τ*)^(1−n)]`, `η₀ = D₁ exp[−A₁(T−D₂) / (A₂+T−D₂)]`. Used in all three flow models | Cross (1965), Williams, Landel and Ferry (1955); coefficients of the generic PP of Moldflow Adviser |
| Gate entrance loss | The gate acts as if it were longer by `e·R` | Bagley (1957); the value of `e` is ours |
| Melt cooling in the runners | Transient heat conduction in a cylinder; each segment gets its own melt temperature | Carslaw and Jaeger |
| Frozen layer | `δ = 2ξ √(αt)`, `erf ξ = (T_noflow − T_mold) / (T_melt − T_mold)`; the flow diameter becomes `D − 2δ` | Carslaw and Jaeger; Janeschitz-Kriegl (1979), Richardson (1985) |
| Clamp force | Cavity pressure summed over the projected area at every time step | Lecture notes, Chapter 6 (pressure times projected area) |
| Optimization | Smallest runner volume (or cost) under design rules; COBYLA search from several starting points, rounding to standard sizes, final check with the full model | Powell (1994), SciPy |

Three flow models can be selected. All three use the same Cross-WLF viscosity.

1. **Isothermal, basic:** the lecture-note network model at the melt temperature.
2. **Isothermal with gate entrance loss:** adds the Bagley correction at the gates.
3. **Thermal (default):** real flow rate, melt cooling in the runners, frozen layer in sprue, runners and gates.

Constants that are ours and were fitted to 22 Moldflow runs with polypropylene, not taken from the literature:
entrance loss `e` = 3.5, no-flow temperature 130 °C, 70 % of the frozen layer in the gates. The ratio of actual
to set fill time (1.17) is read from the Moldflow runs. The thermal diffusivity 8·10⁻⁸ m²/s is an assumed value.

## 3. Assumptions and limits

| Assumption | Effect on the results |
| --- | --- |
| One-dimensional channels; cavities are flat strips | Good for 2 mm plates. Clamp force is 22 to 50 % too low for a thin, long part (1.2 mm) |
| Filling only, no packing phase | No shrinkage or warpage; add a safety margin to the clamp force |
| No shear (viscous) heating; the wall stays at the mold temperature | A symmetric layout always looks perfectly balanced. Cold and slow filling is over-predicted (pressure +39 %) |
| Constants fitted on polypropylene only | ABS fails: 92 MPa against 38 MPa in Moldflow |
| Frozen layer in small gates is very sensitive | Gates under Ø1.2 mm are 31 % too low in pressure; the optimizer keeps gates at Ø1.2 mm or more |
| Validation against simulation only | Checked against Moldflow, not against real moldings |

Inside the tested range (PP, runners Ø3.5 to 8 mm, gates Ø1.2 to 2 mm, fill time near 1 s) the injection
pressure is within 10 % of Moldflow in 12 of 13 comparison runs, and the clamp force within 15 % in 8 of 12.
All comparison examples are in [`data/comparison_examples.csv`](data/comparison_examples.csv).

## 4. Software dependencies

- Python 3.10 or newer (developed and tested with Python 3.13)
- `numpy`, `scipy`: the calculation core
- `matplotlib`, `PySide6`: the application window and plots
- `gmsh`, `ezdxf`: only for importing CAD parts (STEP, STL) and DXF runner drawings

Install them with:

```
python -m pip install -r requirements.txt
```

On Windows you can also double-click `Start.bat`: it installs the packages on the first start and opens the
application. If `python` is not found on Windows, use `py` instead of `python` in every command.

## 5. Reproducing one example

The example is the first live comparison of the presentation: **two cases, one input changed.** An 8-cavity
fishbone mold (plates of 20 × 40 × 2 mm, PP at 230 / 40 °C, fill time 1.0 s) is calculated with all branch
runners at Ø4 mm, and again with the inner branch runners at Ø2.33 mm.

### 5.1 From the command line

```
python reproduce_example.py
```

This needs only `numpy` and `scipy`, opens no window and takes a few seconds. Expected output:

```
                                   A: model    A: Moldflow       B: model    B: Moldflow
Inner branch diameter [mm]             4.00           4.00           2.33           2.33
Fill imbalance [%]                     22.4              -            1.3              -
Injection pressure [MPa]              12.43          12.87          12.23          12.48
Clamp force [t]                        5.12           4.88           4.98           4.34
Runner volume [cm3]                    7.33           7.33           6.83           6.83
Inner cavities full at [s]            0.934          0.972          1.170          1.172
Outer cavities full at [s]            1.170          1.162          1.155          1.147

CHECK: model output equals the reference values of the README.
```

The script compares its own result with these reference values and ends with an error code if they differ.

### 5.2 In the application

1. Start the application: `python app.py` (or `Start.bat` on Windows).
2. Menu **Examples > Fishbone, 8 cavities: baseline (all branches Ø4)**. The study is calculated when it opens.
   The cards at the top show: imbalance 22.4 %, injection pressure 12.43 MPa, clamp force 5.12 t,
   runner volume 7.33 cm³.
3. Open the tab **Fill animation** and press **Play**: the four inner cavities are full first.
4. On the left, tab **System**, section **4 · Diameters**: type `2.33` in the Ø cell of the row `branch1`.
5. Press **Evaluate (F5)**. The cards now show: imbalance 1.3 %, 12.23 MPa, 4.98 t, 6.83 cm³.

### 5.3 Why the result changes

The inner flow path is 60 mm shorter than the outer one, so it has less resistance and the inner cavities fill
first. The pressure loss of a channel grows very steeply as its radius gets smaller (as 1/R to the power 3n+1),
so a slightly thinner inner branch adds enough resistance to delay the inner cavities until all melt fronts
arrive together. Moldflow shows the same step for the same two designs: its imbalance falls from about 16 % to
about 2 %.

## 6. Checking the whole model against Moldflow

```
python validate_thermal.py
```

prints the injection pressure, fill imbalance and clamp force of the 22 Moldflow runs that were used while the
model was developed, next to the model results. `python validate.py` does the same for the first five runs
and the two isothermal models.

## 7. What is in the repository

```
README.md                 this file
requirements.txt          Python packages
Start.bat                 Windows launcher (installs the packages, starts the application)
app.py                    starts the application
reproduce_example.py      the example of section 5, without a window
validate.py               5 reference Moldflow runs against the isothermal models
validate_thermal.py       22 Moldflow runs against the thermal model
me455/                    calculation core (no window needed; usable from scripts)
  model.py                material, machine, evaluation of a design (fill, pressure, clamp force, cycle, cost)
  rheology.py             Cross-WLF viscosity
  thermal.py              thermal model: melt cooling, frozen layer, real flow rate
  cavity.py               cavity shapes as chains of slit sections
  layouts.py              fishbone, H, end-fed, radial layouts
  optimize.py             design rules and optimization
  wizard.py               design wizard (layout and cavity count from part, plate and machine)
  project.py              all inputs of a study; analyse() and run_optimize()
  solver/                 runner network solver
  data/materials.json     material database (Cross-WLF coefficients and their sources)
gui/                      application window (PySide6)
examples/                 studies of the Examples menu (.rsj, plain JSON) and a DXF runner drawing
data/
  comparison_examples.csv          the twelve comparison examples, model against Moldflow
  moldflow_runner_files/           runner systems as imported into Moldflow Adviser (.udm, plain text)
  thin_strip_cad/                  STEP files of the thin-strip example (8 cavities, two gate positions)
docs/
  USER_GUIDE.md                    how to use every part of the application
  screenshots/
```

## 8. References

- Yıldırım, E. (2026). ME455 Manufacturing of Polymeric Structures, lecture notes, Chapter 6: Injection Molding; Filling Pressure and Clamp Force. Middle East Technical University.
- Autodesk Moldflow Adviser 2027. Comparison analyses and the Cross-WLF data of Generic PP and Generic ABS.
- Bagley, E. B. (1957). End corrections in the capillary flow of polyethylene. Journal of Applied Physics, 28.
- Cross, M. M. (1965). Rheology of non-Newtonian fluids: a new flow equation for pseudoplastic systems. Journal of Colloid Science, 20, 417–437.
- Williams, M. L., Landel, R. F., & Ferry, J. D. (1955). The temperature dependence of relaxation mechanisms in amorphous polymers and other glass-forming liquids. Journal of the American Chemical Society, 77, 3701–3707.
- Kozicki, W., Chiou, C. H., & Tiu, C. (1966). Non-Newtonian flow in ducts of arbitrary cross-sectional shape. Chemical Engineering Science, 21, 665–679.
- Powell, M. J. D. (1994). A direct search optimization method that models the objective and constraint functions by linear interpolation. In Advances in Optimization and Numerical Analysis, Kluwer, 51–67.
- Carslaw, H. S., & Jaeger, J. C. Conduction of Heat in Solids. Oxford University Press.
- Janeschitz-Kriegl, H. (1979). Rheologica Acta, 18, 693; Richardson, S. M. (1985). Rheologica Acta, 24, 509.
- Ma et al. (2022). Polymers, 14, 4085. Material data of the second ABS record in the database.
