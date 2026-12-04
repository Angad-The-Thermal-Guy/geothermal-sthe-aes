"""Shell-side heat transfer and pressure drop: Bell-Delaware method.

Ideal tube-bank j and f factors and correction factors after Taborek
(Heat Exchanger Design Handbook 3.3.2), as tabulated in Serth & Lestina (2014), ch. 6.
Kern's method is included as a sanity check only.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .geometry import Bundle, BDGeom

# (Re_lower, a1, a2, b1, b2) per layout; a3, a4, b3, b4 per layout
_COEF = {
    30: dict(a3=1.450, a4=0.519, b3=7.00, b4=0.500, rows=[
        (1e4, 0.321, -0.388, 0.372, -0.123),
        (1e3, 0.321, -0.388, 0.486, -0.152),
        (1e2, 0.593, -0.477, 4.570, -0.476),
        (1e1, 1.360, -0.657, 45.10, -0.973),
        (0.0, 1.400, -0.667, 48.00, -1.000)]),
    45: dict(a3=1.930, a4=0.500, b3=6.59, b4=0.520, rows=[
        (1e4, 0.370, -0.396, 0.303, -0.126),
        (1e3, 0.370, -0.396, 0.333, -0.136),
        (1e2, 0.730, -0.500, 3.500, -0.476),
        (1e1, 0.498, -0.656, 26.20, -0.913),
        (0.0, 1.550, -0.667, 32.00, -1.000)]),
    90: dict(a3=1.187, a4=0.370, b3=6.30, b4=0.378, rows=[
        (1e4, 0.370, -0.395, 0.391, -0.148),
        (1e3, 0.107, -0.266, 0.0815, 0.022),
        (1e2, 0.408, -0.460, 6.0900, -0.602),
        (1e1, 0.900, -0.631, 32.10, -0.963),
        (0.0, 0.970, -0.667, 35.00, -1.000)]),
}


def ideal_jf(Re: float, layout: int, Pt_do: float):
    c = _COEF[layout]
    for lo, a1, a2, b1, b2 in c["rows"]:
        if Re >= lo:
            break
    a = c["a3"] / (1 + 0.14 * Re ** c["a4"])
    b = c["b3"] / (1 + 0.14 * Re ** c["b4"])
    j = a1 * (1.33 / Pt_do) ** a * Re ** a2
    f = b1 * (1.33 / Pt_do) ** b * Re ** b2
    return j, f


@dataclass
class ShellResult:
    Re: float
    G: float
    v_cross: float
    j: float
    f: float
    h_ideal: float
    Jc: float
    Jl: float
    Jb: float
    Js: float
    Jr: float
    h: float
    dP_cross: float
    dP_window: float
    dP_ends: float
    dP_nozzles: float
    Rl: float
    Rb: float
    Rs: float
    stream_fractions: dict

    @property
    def J_total(self):
        return self.Jc * self.Jl * self.Jb * self.Js * self.Jr

    @property
    def dP(self):
        return self.dP_cross + self.dP_window + self.dP_ends + self.dP_nozzles


def bell_delaware(b: Bundle, g: BDGeom, m: float, rho, cp, mu, k, mu_w=None,
                  d_noz_in=None, d_noz_out=None) -> ShellResult:
    """Rate one shell (one shell pass, TEMA E) with segmental baffles."""
    mu_w = mu if mu_w is None else mu_w
    phi = (mu / mu_w) ** 0.14
    Pr = cp * mu / k
    G = m / g.Sm
    Re = b.do * G / mu
    j, f = ideal_jf(Re, b.layout, b.Pt / b.do)
    h_ideal = j * cp * G * Pr ** (-2 / 3) * phi

    # window correction
    Jc = 0.55 + 0.72 * g.Fc
    # leakage
    rs = g.Ssb / (g.Ssb + g.Stb)
    rlm = (g.Ssb + g.Stb) / g.Sm
    Jl = 0.44 * (1 - rs) + (1 - 0.44 * (1 - rs)) * math.exp(-2.2 * rlm)
    # bypass
    Fsbp = g.Sb / g.Sm
    rss = g.Nss / g.Nc
    Cbh = 1.25 if Re < 100 else 1.35
    Jb = 1.0 if rss >= 0.5 else math.exp(-Cbh * Fsbp * (1 - (2 * rss) ** (1 / 3)))
    # unequal end spacing
    n = 0.6 if Re >= 100 else 1 / 3
    Lr_i, Lr_o = g.Lbi / g.Lbc, g.Lbo / g.Lbc
    Js = (g.Nb - 1 + Lr_i ** (1 - n) + Lr_o ** (1 - n)) / (g.Nb - 1 + Lr_i + Lr_o)
    # adverse temperature gradient (laminar only)
    Nc_total = (g.Nc + g.Ntcw) * (g.Nb + 1)
    if Re >= 100:
        Jr = 1.0
    else:
        Jr_star = (10 / Nc_total) ** 0.18
        Jr = Jr_star if Re <= 20 else Jr_star + (20 - Re) / 80 * (Jr_star - 1)
    h = h_ideal * Jc * Jl * Jb * Js * Jr

    # pressure drop
    dPbi = 2 * f * g.Nc * G ** 2 / rho / phi
    p = -0.15 * (1 + rs) + 0.8
    Rl = math.exp(-1.33 * (1 + rs) * rlm ** p)
    Cbp = 4.5 if Re < 100 else 3.7
    Rb = 1.0 if rss >= 0.5 else math.exp(-Cbp * Fsbp * (1 - (2 * rss) ** (1 / 3)))
    nn = 0.2 if Re >= 100 else 1.0
    Rs = 0.5 * ((1 / Lr_o) ** (2 - nn) + (1 / Lr_i) ** (2 - nn))
    if Re >= 100:
        dPwi = (2 + 0.6 * g.Ntcw) * m ** 2 / (2 * rho * g.Sm * g.Sw)
    else:
        dPwi = (26 * mu * m / (rho * (g.Sm * g.Sw) ** 0.5)
                * (g.Ntcw / (b.Pt - b.do) + g.Lbc / g.Dw ** 2)
                + m ** 2 / (rho * g.Sm * g.Sw))
    dP_cross = (g.Nb - 1) * dPbi * Rb * Rl
    dP_window = g.Nb * dPwi * Rl
    dP_ends = 2 * dPbi * (1 + g.Ntcw / g.Nc) * Rb * Rs
    dP_noz = 0.0
    if d_noz_in:
        v = m / rho / (math.pi * d_noz_in ** 2 / 4)
        dP_noz += 1.0 * rho * v ** 2 / 2
    if d_noz_out:
        v = m / rho / (math.pi * d_noz_out ** 2 / 4)
        dP_noz += 0.5 * rho * v ** 2 / 2

    # approximate stream fractions from the flow areas (open-area split, for comparison only)
    S_tot = g.Sm * (1 - Fsbp) + g.Sb * Rb ** 0.5 + g.Stb + g.Ssb
    sf = dict(B=g.Sm * (1 - Fsbp) / S_tot, C=g.Sb * Rb ** 0.5 / S_tot,
              A=g.Stb / S_tot, E=g.Ssb / S_tot)
    return ShellResult(Re, G, G / rho, j, f, h_ideal, Jc, Jl, Jb, Js, Jr, h,
                       dP_cross, dP_window, dP_ends, dP_noz, Rl, Rb, Rs, sf)


def kern_h(b: Bundle, Lbc: float, m: float, rho, cp, mu, k):
    """Kern's method (Serth & Lestina eq. 3.20) - sanity check."""
    As = b.Ds * (b.Pt - b.do) * Lbc / b.Pt
    G = m / As
    if b.layout == 90:
        De = 4 * (b.Pt ** 2 - math.pi * b.do ** 2 / 4) / (math.pi * b.do)
    else:
        De = 4 * (0.43 * b.Pt ** 2 - 0.5 * math.pi * b.do ** 2 / 4) / (0.5 * math.pi * b.do)
    Re = De * G / mu
    Pr = cp * mu / k
    h = 0.36 * k / De * Re ** 0.55 * Pr ** (1 / 3)
    return h, Re
