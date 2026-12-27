"""Material database.

One material = one record (a dict, stored as JSON). The viscosity is stored in one of two forms:

  model "power"      m [Pa.s^n] and n at ONE temperature (the lecture form). Simple, but a new temperature
                     needs a new record.
  model "cross_wlf"  the six Cross-WLF coefficients n, tau_star, D1, D2, A1, A2 (see rheology.py). They do not
                     depend on temperature, so one record covers every melt temperature: the program works out
                     the viscosity curve at the melt temperature typed in the process settings. These are the
                     same coefficients Moldflow lists for each grade (material details, rheological properties),
                     so a Moldflow material can be copied here field by field.

The other fields are the same for both: rho (solid density, kg/m3), alpha (thermal diffusivity, m2/s), T_melt,
T_mold, T_eject (deg C), gdot_max (allowed shear rate in the gate, 1/s), price (per kg), source and notes.
Optional: e_gate, the gate end correction (Bagley) fitted to Moldflow runs made with this material. Picking such a
material in the GUI also sets the correction field; a material without it leaves the field as it is.

Two files are read:
  me455/data/materials.json       shipped with the program, every entry names its source
  materials_user.json             next to app.py, written by "Save to my materials"; survives program updates
"""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BUILTIN = os.path.join(HERE, "data", "materials.json")
USER = os.path.join(os.path.dirname(HERE), "materials_user.json")

FIELDS = ("name", "family", "model", "m", "n", "cross", "rho", "alpha", "T_melt", "T_mold", "T_eject", "gdot_max",
          "price", "source", "notes", "e_gate")


def _read(path):
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_db() -> list:
    """All materials: built-in first, then the user's. Each record gets "user": True/False."""
    out = [dict(r, user=False) for r in _read(BUILTIN)]
    out += [dict(r, user=True) for r in _read(USER)]
    return out


def to_project(rec: dict) -> dict:
    """Record -> the `mat` dict of a Project (missing power-law numbers are filled from the Cross-WLF fit)."""
    m = {k: rec.get(k) for k in FIELDS if k not in ("family", "notes", "e_gate")}
    m["model"] = m.get("model") or "power"
    m["cross"] = dict(rec["cross"]) if rec.get("cross") else None
    m["source"] = rec.get("source") or ""
    if m["model"] == "cross_wlf":
        from .rheology import CrossWLF
        m["m"], m["n"] = CrossWLF.from_dict(m["cross"]).power_law(m["T_melt"])
    return m


def save_user(mat: dict, family: str = "", notes: str = "") -> None:
    """Add the Project material `mat` to materials_user.json (replaces a user entry with the same name)."""
    rec = {k: mat.get(k) for k in FIELDS if k not in ("family", "notes", "e_gate")}
    rec.update(family=family, notes=notes, source=mat.get("source") or "entered by the user")
    rows = [r for r in _read(USER) if r.get("name") != rec["name"]] + [rec]
    with open(USER, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=2, ensure_ascii=False)


def delete_user(name: str) -> bool:
    rows = _read(USER)
    keep = [r for r in rows if r.get("name") != name]
    if len(keep) == len(rows):
        return False
    with open(USER, "w", encoding="utf-8") as fh:
        json.dump(keep, fh, indent=2, ensure_ascii=False)
    return True
