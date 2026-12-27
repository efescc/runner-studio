"""Cross-WLF viscosity model and its link to the runner network solver.

Cross-WLF (the model used by Moldflow and by most material data sheets):

    eta(gdot, T) = eta0(T) / [ 1 + (eta0(T) * gdot / tau_star)^(1 - n) ]
    eta0(T)      = D1 * exp[ -A1 (T - D2) / (A2 + T - D2) ]           (T and D2 in kelvin)

  eta0      zero-shear viscosity [Pa.s]: the viscosity of the melt at rest, falls quickly with temperature
  tau_star  shear stress at which the melt starts to shear-thin [Pa]
  n         power-law index of the shear-thinning branch [-]
  D1, D2, A1, A2   WLF constants that give the temperature dependence (D2 is close to the glass transition)

The pressure dependence of the viscosity (D3) is left out: the model is isothermal and incompressible.

At high shear rate the model turns into the lecture power law eta = m * gdot^(n-1) with m = eta0^n * tau_star^(1-n).
At low shear rate it levels off at eta0, which a pure power law cannot do.

Two ways to use a Cross-WLF material in Runner Studio:
  * cross_rheo(): exact isothermal pipe and slit flow of the Cross fluid (Rabinowitsch integration, tabulated).
    The network solver then uses the full curve at the melt temperature.
  * CrossWLF.power_law(): the power law (m, n) that fits the curve best over a shear-rate window, for the
    analytic lecture formulas and for a quick look at how the material compares with the lecture PP.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .solver import runnernet as R

KELVIN = 273.15
KEYS = ("n", "tau_star", "D1", "D2", "A1", "A2")


@dataclass
class CrossWLF:
    n: float            # [-]
    tau_star: float     # [Pa]
    D1: float           # [Pa.s]
    D2: float           # [K]
    A1: float           # [-]
    A2: float           # [K]

    @classmethod
    def from_dict(cls, c: dict) -> "CrossWLF":
        missing = [k for k in KEYS if c is None or c.get(k) in (None, "")]
        if missing:
            raise ValueError("Cross-WLF coefficients missing: " + ", ".join(missing))
        cw = cls(**{k: float(c[k]) for k in KEYS})
        if not 0.0 < cw.n < 1.0 or cw.tau_star <= 0 or cw.D1 <= 0:
            raise ValueError("Cross-WLF: need 0 < n < 1, tau_star > 0 and D1 > 0.")
        return cw

    def eta0(self, T_C: float) -> float:
        """Zero-shear viscosity [Pa.s] at T_C [deg C]."""
        dT = T_C + KELVIN - self.D2
        if self.A2 + dT <= 0:
            raise ValueError("Cross-WLF: temperature is below the range of the WLF constants (T <= D2 - A2).")
        return self.D1 * math.exp(-self.A1 * dT / (self.A2 + dT))

    def eta(self, gdot, T_C: float):
        """Viscosity [Pa.s] at shear rate gdot [1/s] and temperature T_C [deg C]."""
        e0 = self.eta0(T_C)
        return e0 / (1.0 + (e0 * np.asarray(gdot, float) / self.tau_star) ** (1.0 - self.n))

    def power_law(self, T_C: float, gdot_lo: float = 1.0e2, gdot_hi: float = 1.0e4):
        """(m, n) of the power law eta = m * gdot^(n-1) fitted to the curve between gdot_lo and gdot_hi
        (least squares in log-log). The window should cover the wall shear rates of the runners and gates."""
        g = np.logspace(math.log10(gdot_lo), math.log10(gdot_hi), 60)
        slope, icpt = np.polyfit(np.log(g), np.log(self.eta(g, T_C)), 1)
        return float(math.exp(icpt)), float(slope + 1.0)

    def power_law_limit(self, T_C: float):
        """(m, n) of the high-shear asymptote: m = eta0^n * tau_star^(1-n)."""
        return self.eta0(T_C) ** self.n * self.tau_star ** (1.0 - self.n), self.n


class _CrossFluid:
    """The small interface runnernet.Rheo needs: log-stress range u0..u1, wall shear rate gdot_wall(tau) and
    slit fluidity psi(tau_w) = (3 / tau_w^3) * integral_0^tau_w tau * gdot(tau) dtau  (= 1/eta for a Newtonian
    fluid). All at one temperature."""

    def __init__(self, cw: CrossWLF, T_C: float, n_tab: int = 4000):
        self.eta0, self.ts, self.n = cw.eta0(T_C), cw.tau_star, cw.n
        x = np.logspace(-6.0, min(4.0 / cw.n, 60.0), n_tab)        # x = eta0 * gdot / tau_star
        tau = self.ts * x / (1.0 + x ** (1.0 - cw.n))              # monotonic in x
        self._ltau, self._lgd = np.log(tau), np.log(x * self.ts / self.eta0)
        gd = np.exp(self._lgd)
        f = tau * tau * gd                                         # integrand of int tau*gdot dtau in d(ln tau)
        integ = tau[0] ** 3 / (3.0 * self.eta0) + np.concatenate(
            [[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(self._ltau))])
        self._lpsi = np.log(3.0 * integ / tau ** 3)
        self.u0, self.u1 = float(np.log(self.ts * 1e-3)), float(np.log(self.ts * 1e3))

    def gdot_wall(self, tau, _p=None):
        return np.exp(np.interp(np.log(np.asarray(tau, float)), self._ltau, self._lgd))

    def fluidity(self, tau, _p=None):
        return np.exp(np.interp(np.log(np.asarray(tau, float)), self._ltau, self._lpsi))


class CrossRheo(R.Rheo):
    slit_gates = True          # rectangular gates and the cavity strip use the wide-slit solution, as in the lecture

    def at(self, T_C):
        """Same material at another temperature [deg C], cached per degree (thermal model: temperature per segment)."""
        cw = getattr(self, "cross", None)
        if cw is None:
            return self
        key = int(round(float(T_C)))
        if key == int(round(self.T_C)):
            return self
        cache = self.__dict__.setdefault("_at_T", {})
        if key not in cache:
            cache[key] = cross_rheo(cw, float(key))
        return cache[key]


def cross_rheo(cw: CrossWLF, T_C: float) -> CrossRheo:
    """Rheology object for the network solver: Cross fluid at temperature T_C [deg C]."""
    rh = CrossRheo(_CrossFluid(cw, T_C))
    rh.cross, rh.T_C = cw, T_C
    return rh
