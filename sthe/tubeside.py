"""Tube-side heat transfer and pressure drop."""
from __future__ import annotations

import math
from dataclasses import dataclass


def f_darcy_smooth(Re: float) -> float:
    if Re < 2300:
        return 64 / Re
    return (0.790 * math.log(Re) - 1.64) ** -2          # Petukhov (3e3 < Re < 5e6)


def nu_gnielinski(Re: float, Pr: float) -> float:
    f = f_darcy_smooth(max(Re, 3000))
    return (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * (f / 8) ** 0.5 * (Pr ** (2 / 3) - 1))


def nu_tube(Re: float, Pr: float, L_over_D: float = 300.0) -> float:
    """Gnielinski for Re >= 1e4, Hausen/Sieder-Tate developing laminar for Re <= 2300,
    linear blend in the transition region."""
    lam = max(3.66, 1.86 * (Re * Pr / L_over_D) ** (1 / 3))
    if Re <= 2300:
        return lam
    turb = nu_gnielinski(max(Re, 1e4), Pr) if Re >= 1e4 else None
    if Re >= 1e4:
        return turb
    t = (Re - 2300) / (1e4 - 2300)
    return (1 - t) * lam + t * nu_gnielinski(1e4, Pr)


@dataclass
class TubeResult:
    V: float
    Re: float
    Pr: float
    Nu: float
    h: float
    f: float
    dP_friction: float
    dP_returns: float
    dP_nozzles: float

    @property
    def dP(self):
        return self.dP_friction + self.dP_returns + self.dP_nozzles


def tube_side(m, rho, cp, mu, k, di, N_tubes, passes, L, mu_w=None, d_noz=None) -> TubeResult:
    """One shell. Returns h_i (based on di) and the pressure drop for that shell.

    Pressure drop (Serth & Lestina 2014, eq. 5.x, converted to SI):
      friction  = f (np L / di) (rho V^2 / 2) / phi
      returns   = (2 np - 1.5) (rho V^2 / 2)                 [turbulent, plain tubes]
      nozzles   = 1.5 (rho Vn^2 / 2)  per shell              [turbulent]
    """
    mu_w = mu if mu_w is None else mu_w
    phi = (mu / mu_w) ** 0.14
    A_pass = N_tubes / passes * math.pi * di ** 2 / 4
    V = m / (rho * A_pass)
    Re = rho * V * di / mu
    Pr = cp * mu / k
    Nu = nu_tube(Re, Pr, L / di) * phi
    h = Nu * k / di
    f = f_darcy_smooth(Re)
    q = rho * V ** 2 / 2
    dpf = f * passes * L / di * q / phi
    alpha_r = (2 * passes - 1.5) if Re >= 2300 else 3.25 * passes - 1.5
    dpr = alpha_r * q
    dpn = 0.0
    if d_noz:
        Vn = m / rho / (math.pi * d_noz ** 2 / 4)
        dpn = 1.5 * rho * Vn ** 2 / 2
    return TubeResult(V, Re, Pr, Nu, h, f, dpf, dpr, dpn)
