"""Mechanical screening and weight / cost estimates.

These are preliminary checks (the course brief did not require mechanical design):
ASME VIII-1 UG-27 shell thickness, a TEMA RCB-7 style tubesheet bending screen,
TEMA RCB-4.52 maximum unsupported span, TEMA RCB-4.6 nozzle rho-v^2,
a simplified TEMA Section 6 vibration screen and the differential thermal expansion
that motivates the floating head. Weight is built up component by component.
"""
from __future__ import annotations

import math

RHO_SS = 7930.0   # 304 SS, kg/m3
RHO_CS = 7850.0   # carbon steel
E_SS = 193e9      # Pa
ALPHA_SS = 17.3e-6   # 1/K, 20-100 C
ALPHA_CS = 11.7e-6
S_CS = 138e6      # SA-516-70 allowable (20 ksi), Pa
S_SS = 138e6      # SA-240-304 allowable (20 ksi) at <= 100 C, Pa


def tema_min_shell_thk(Ds):
    """TEMA class C minimum shell thickness, carbon steel (m)."""
    if Ds <= 0.305:
        return 6.35e-3
    if Ds <= 0.737:
        return 7.94e-3
    if Ds <= 0.991:
        return 9.53e-3
    return 11.1e-3


def ug27_shell(P, Ds, CA=1.587e-3, S=S_CS, E=0.85):
    R = Ds / 2 + CA
    t_c = P * R / (S * E - 0.6 * P)
    t_l = P * R / (2 * S * E + 0.4 * P)
    return max(t_c, t_l) + CA, t_c, t_l


def shell_thk(Ds, P=517.11e3):
    return max(tema_min_shell_thk(Ds), ug27_shell(P, Ds)[0])


def tubesheet_screen(Ds, do, Pt, layout, P=517.11e3, S=S_SS, F=1.25):
    """TEMA RCB-7.132 bending form T = F G/3 sqrt(P/(eta S)), G ~ shell ID (screening)."""
    eta = 1 - (0.907 if layout in (30, 60) else 0.785) / (Pt / do) ** 2
    return F * Ds / 3 * math.sqrt(P / (eta * S))


def tema_max_span(do):
    """TEMA RCB-4.52 max unsupported straight span, steel tubes (m)."""
    table = {0.01905: 1.524, 0.0254: 1.880, 0.03175: 2.235}
    return table.get(round(do, 5), 1.524)


def segment_area(D, cut):
    th = 2 * math.acos(1 - 2 * cut)
    return D ** 2 / 8 * (th - math.sin(th))


def weight_per_shell(des, P=517.11e3):
    """Dry weight build-up (kg) for one AES shell. Calibrated against HTRI v1 (1517 kg dry)."""
    Ds, do, di, N, L = des.Ds, des.do, des.di, des.N, des.L
    t_sh = getattr(des, "t_shell", None) or shell_thk(Ds, P)
    D_fl = 1.2 * Ds + 0.051                 # flange / tubesheet OD (600 mm at 18 in)
    t_fl = max(0.0875 * Ds, 0.025)          # flange thickness (40 mm at 18 in)
    holes = N * math.pi * (do + 0.2e-3) ** 2 / 4
    w = {}
    w["tubes"] = N * math.pi / 4 * (do ** 2 - di ** 2) * L * RHO_SS
    w["tubesheets"] = (math.pi / 4 * D_fl ** 2 - holes + math.pi / 4 * (des.Dotl + 0.026) ** 2 - holes) \
        * des.t_ts * RHO_SS
    baffle = math.pi * Ds ** 2 / 4 - segment_area(Ds, des.Bc) - N * (1 - 0.0) * math.pi * (do + des.Ltb) ** 2 / 4 * (1 - des.Bc)
    w["baffles"] = des.Nb * max(baffle, 0) * des.t_baffle * RHO_CS
    w["tie_rods"] = des.n_tie_rods * math.pi / 4 * des.d_tie_rod ** 2 * L * RHO_CS * 1.3   # incl. spacers
    w["shell"] = math.pi * (Ds + t_sh) * t_sh * L * RHO_CS
    ring = math.pi / 4 * (D_fl ** 2 - Ds ** 2) * t_fl * RHO_CS
    w["flanges"] = 4 * ring
    L_ch = max(0.3, 0.8 * Ds)
    w["channel_and_cover"] = math.pi * (Ds + t_sh) * t_sh * L_ch * RHO_CS + \
        math.pi / 4 * D_fl ** 2 * max(0.044 * Ds + 0.0, 0.02) * RHO_CS + \
        (des.passes // 2) * Ds * L_ch * 9.525e-3 * RHO_CS
    w["shell_cover_and_floating_head"] = (math.pi * (Ds + t_sh) * t_sh * 0.5 * Ds +
                                          1.3 * math.pi / 4 * Ds ** 2 * t_sh +
                                          1.3 * math.pi / 4 * des.Dotl ** 2 * t_sh +
                                          math.pi / 4 * ((des.Dotl + 0.08) ** 2 - des.Dotl ** 2) * 0.04) * RHO_CS
    w["nozzles_saddles"] = 60 + 120 * Ds / 0.4572
    w["bundle"] = w["tubes"] + w["tubesheets"] + w["baffles"] + w["tie_rods"] + \
        (math.pi / 4 * des.Dotl ** 2 * t_sh * 1.3 + math.pi / 4 * ((des.Dotl + 0.08) ** 2 - des.Dotl ** 2) * 0.04) * RHO_CS
    w["dry"] = sum(v for k, v in w.items() if k not in ("bundle",))
    return w


def cost_index(area_per_shell, n_shells):
    """Purchased-cost index, Hall et al. (1990) as used by Caputo et al. (2008):
    C = 8000 + 259.2 A^0.91 per shell (carbon steel basis, relative use only)."""
    return n_shells * (8000 + 259.2 * area_per_shell ** 0.91)


def nozzle_rho_v2(m, rho, d):
    v = m / rho / (math.pi * d ** 2 / 4)
    return rho * v ** 2, v


def vibration_screen(des, rho_shell, v_cross, rho_tube_fluid, delta=0.03, K=3.3, St=0.25):
    """Simplified TEMA Section 6 screen for the longest spans (window tubes 2*Lbc, end span Lbi+Lbc)."""
    do, di = des.do, des.di
    I = math.pi / 64 * (do ** 4 - di ** 4)
    p = des.Pt / do
    if des.layout == 90:
        De_do = (1.07 + 0.56 * p) * p
    else:
        De_do = (0.96 + 0.5 * p) * p
    Cm = (De_do ** 2 + 1) / (De_do ** 2 - 1)
    m = RHO_SS * math.pi / 4 * (do ** 2 - di ** 2) + rho_tube_fluid * math.pi / 4 * di ** 2 + \
        Cm * rho_shell * math.pi / 4 * do ** 2
    out = {}
    for label, l in (("window_span", 2 * des.Lbc), ("end_span", max(des.Lbi, des.Lbo) + des.Lbc)):
        fn = (math.pi / 2) * math.sqrt(E_SS * I / (m * l ** 4))          # pinned-pinned
        Vcrit = K * fn * do * math.sqrt(m * delta / (rho_shell * do ** 2))  # Connors
        fvs = St * v_cross / do
        out[label] = dict(span_m=l, f_n_Hz=fn, V_crit_m_s=Vcrit, V_cross_m_s=v_cross,
                          V_ratio=v_cross / Vcrit, f_vortex_Hz=fvs, f_ratio=fvs / fn)
    out["added_mass_coeff"] = Cm
    out["mass_per_length_kg_m"] = m
    return out


def differential_expansion(L, T_tube, T_shell, T_ref=20.0):
    dL = L * (ALPHA_SS * (T_tube - T_ref) - ALPHA_CS * (T_shell - T_ref))
    stress_if_fixed = abs(dL / L) * E_SS
    return dL, stress_if_fixed
