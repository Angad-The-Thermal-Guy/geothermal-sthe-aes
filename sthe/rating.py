"""Thermal-hydraulic rating of an N-shell-in-series AES exchanger (brine tube side, water shell side)."""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict, field

import yaml
from scipy.optimize import brentq

from . import props as P
from .geometry import make_bundle, bell_geometry, baffle_layout, Bundle
from .shellside import bell_delaware, kern_h
from .tubeside import tube_side
from .thermal import lmtd_counterflow, RP, F_n_shells, eps_E_shell


@dataclass
class Design:
    name: str
    n_shells: int
    do: float
    wall: float
    L: float
    layout: int
    Pt: float
    passes: int
    Ds: float
    Bc: float
    Lbc: float
    t_ts: float = 0.01905
    Dotl: float | None = None
    lane: float = 12.7e-3
    Lbi: float | None = None
    Lbo: float | None = None
    Nb: int | None = None
    Lsb: float | None = None
    Ltb: float = 0.397e-3
    Nss: int | None = None
    k_wall: float = 16.2
    d_noz_shell: float = 0.19368
    d_noz_tube: float = 0.14633
    m_hot: float | None = None
    t_baffle: float = 6.35e-3
    t_shell: float | None = None
    n_tie_rods: int = 6
    d_tie_rod: float = 9.525e-3
    bundle: Bundle | None = field(default=None, repr=False)

    def build(self):
        self.bundle = make_bundle(self.Ds, self.do, self.wall, self.Pt, self.layout,
                                  self.passes, self.Dotl, self.lane)
        if self.Dotl is None:
            self.Dotl = self.bundle.Dotl
        if self.Lsb is None:
            self.Lsb = (3.1 + 0.004 * self.Ds * 1e3) * 1e-3        # HEDH / TEMA practice
        if self.Nb is None:
            self.Nb, self.Lbi, self.Lbo = baffle_layout(self.L, self.t_ts, self.Lbc,
                                                        self.d_noz_shell + 0.15)
        if self.Nss is None:
            Nc = self.Ds * (1 - 2 * self.Bc) / self.bundle.Pp
            self.Nss = max(1, round(Nc / 6))
        return self

    @property
    def N(self):
        return self.bundle.N

    @property
    def di(self):
        return self.do - 2 * self.wall

    @property
    def L_eff(self):
        return self.L - 2 * self.t_ts

    @property
    def area(self):
        return self.n_shells * self.N * math.pi * self.do * self.L_eff

    def bd_geom(self):
        return bell_geometry(self.bundle, self.Bc, self.Lbc, self.Lbi, self.Lbo, self.Nb,
                             self.Lsb, self.Ltb, self.Nss)


def design_from_yaml(path) -> Design:
    d = yaml.safe_load(open(path))
    t, s, bf = d["tube"], d["shell"], d["baffles"]
    des = Design(
        name=d["name"], n_shells=d["n_shells_series"], do=t["od_mm"] / 1e3, wall=t["wall_mm"] / 1e3,
        L=t["length_m"], layout=t["layout_deg"], Pt=t["pitch_mm"] / 1e3, passes=t["passes"],
        Ds=s["id_mm"] / 1e3, Bc=bf["cut_pct"] / 100, Lbc=bf["spacing_central_mm"] / 1e3,
        t_ts=t.get("tubesheet_mm", 19.05) / 1e3, Dotl=s.get("otl_mm", None) and s["otl_mm"] / 1e3,
        lane=d.get("pass_lane_mm", 12.7) / 1e3,
        Lbi=bf.get("spacing_inlet_mm") and bf["spacing_inlet_mm"] / 1e3,
        Lbo=bf.get("spacing_outlet_mm") and bf["spacing_outlet_mm"] / 1e3,
        Nb=bf.get("count_per_shell"), Lsb=bf.get("shell_baffle_clearance_mm") and bf["shell_baffle_clearance_mm"] / 1e3,
        Ltb=(bf.get("tube_hole_dia_mm", t["od_mm"] + 0.397) - t["od_mm"]) / 1e3,
        Nss=d.get("seal_strip_pairs"), k_wall=t.get("k_wall_W_mK", 16.2),
        d_noz_shell=d["nozzles"]["shell_in_id_mm"] / 1e3, d_noz_tube=d["nozzles"]["tube_in_id_mm"] / 1e3,
        m_hot=d.get("hot_flow_kg_s"), t_baffle=bf.get("thickness_mm", 6.35) / 1e3,
        t_shell=(s["od_mm"] - s["id_mm"]) / 2e3 if "od_mm" in s else None,
        n_tie_rods=d.get("tie_rods", {}).get("count", 6),
        d_tie_rod=d.get("tie_rods", {}).get("dia_mm", 9.525) / 1e3,
    )
    return des.build()


def _overall(do, di, kw, hi, ho, Rfi, Rfo):
    R = dict(shell_film=1 / ho, shell_fouling=Rfo,
             wall=do * math.log(do / di) / (2 * kw),
             tube_fouling=Rfi * do / di, tube_film=do / (di * hi))
    Rt = sum(R.values())
    Uc = 1 / (Rt - Rfo - Rfi * do / di)
    return 1 / Rt, Uc, R


def rate(des: Design, spec: dict, mode: str = "constant") -> dict:
    """Rate a design.

    mode = "htri_as_entered" : constant properties with the 1000x-low viscosities HTRI used
           "constant"        : constant properties as specified (water at 30 C)
    Returns a flat dict of results (SI, kPa for pressures).
    """
    h, c = spec["hot"], spec["cold"]
    brine = P.brine(spec)
    water = P.water_constant(spec)
    if mode == "htri_as_entered":
        brine = P.Props(brine.rho, brine.cp, brine.mu / 1000, brine.k)
        water = P.Props(water.rho, water.cp, water.mu / 1000, water.k)
    m_c = c["m_kg_s"]
    Q = m_c * water.cp * (c["T_out_C"] - c["T_in_C"])
    m_h = des.m_hot or Q / (brine.cp * (h["T_in_C"] - h["T_out_C"]))
    if des.m_hot:  # HTRI used 8.6 kg/s with fixed temperatures -> duty follows the brine side
        Q_rate = m_h * brine.cp * (h["T_in_C"] - h["T_out_C"])
    else:
        Q_rate = Q

    b = des.bundle
    g = des.bd_geom()
    ts = tube_side(m_h, brine.rho, brine.cp, brine.mu, brine.k, des.di, des.N, des.passes,
                   des.L, d_noz=des.d_noz_tube)
    ss = bell_delaware(b, g, m_c, water.rho, water.cp, water.mu, water.k,
                       d_noz_in=des.d_noz_shell, d_noz_out=des.d_noz_shell)
    U, Uc, R = _overall(des.do, des.di, des.k_wall, ts.h, ss.h,
                        h["fouling_m2K_W"], c["fouling_m2K_W"])
    lm = lmtd_counterflow(h["T_in_C"], h["T_out_C"], c["T_in_C"], c["T_out_C"])
    Rr, Pp = RP(h["T_in_C"], h["T_out_C"], c["T_in_C"], c["T_out_C"])
    F = F_n_shells(Pp, Rr, des.n_shells)
    A = des.area
    U_req = Q_rate / (A * F * lm)
    Rt = sum(R.values())
    kern, _ = kern_h(b, des.Lbc, m_c, water.rho, water.cp, water.mu, water.k)
    return dict(
        mode=mode, name=des.name, n_shells=des.n_shells, N_tubes=des.N, Ds_mm=des.Ds * 1e3,
        L_m=des.L, do_mm=des.do * 1e3, passes=des.passes, layout=des.layout, Pt_mm=des.Pt * 1e3,
        Bc=des.Bc, Lbc_mm=des.Lbc * 1e3, Nb=des.Nb, Lbi_mm=des.Lbi * 1e3, Lbo_mm=des.Lbo * 1e3, Nss=des.Nss,
        Q_kW=Q_rate / 1e3, m_hot=m_h, LMTD=lm, F=F, EMTD=F * lm, area_m2=A,
        U=U, U_clean=Uc, U_req=U_req, overdesign_pct=(U / U_req - 1) * 100,
        h_tube=ts.h, h_shell=ss.h, h_shell_ideal=ss.h_ideal, h_shell_kern=kern,
        Jc=ss.Jc, Jl=ss.Jl, Jb=ss.Jb, Js=ss.Js, Jr=ss.Jr, J_total=ss.J_total,
        Re_tube=ts.Re, Pr_tube=ts.Pr, Re_shell=ss.Re, v_tube=ts.V, v_cross=ss.v_cross,
        dP_tube_kPa=des.n_shells * ts.dP / 1e3, dP_tube_friction_kPa=des.n_shells * ts.dP_friction / 1e3,
        dP_tube_returns_kPa=des.n_shells * ts.dP_returns / 1e3, dP_tube_nozzles_kPa=des.n_shells * ts.dP_nozzles / 1e3,
        dP_shell_kPa=des.n_shells * ss.dP / 1e3, dP_shell_cross_kPa=des.n_shells * ss.dP_cross / 1e3,
        dP_shell_window_kPa=des.n_shells * ss.dP_window / 1e3, dP_shell_ends_kPa=des.n_shells * ss.dP_ends / 1e3,
        dP_shell_nozzles_kPa=des.n_shells * ss.dP_nozzles / 1e3,
        **{f"R_{k}_pct": v / Rt * 100 for k, v in R.items()},
        **{f"R_{k}": v for k, v in R.items()},
    )


def rate_T_dependent(des: Design, spec: dict, max_iter: int = 30) -> dict:
    """Shell-by-shell rating with IAPWS water properties at each shell's mean temperature,
    wall-viscosity correction on the water side, and epsilon-NTU (TEMA E) per shell.

    Returns the delivered duty with the actual area and the overdesign defined as the
    area margin: A_actual / A_needed - 1 (same definition HTRI uses for 'overdesign')."""
    h, c = spec["hot"], spec["cold"]
    brine = P.brine(spec)
    m_c = c["m_kg_s"]
    hw = lambda T: P.PropsSI("H", "T", T + 273.15, "P", 345e3, "Water")
    Q_req = m_c * (hw(c["T_out_C"]) - hw(c["T_in_C"]))
    m_h = Q_req / (brine.cp * (h["T_in_C"] - h["T_out_C"]))
    b, g = des.bundle, des.bd_geom()
    ts = tube_side(m_h, brine.rho, brine.cp, brine.mu, brine.k, des.di, des.N, des.passes,
                   des.L, d_noz=des.d_noz_tube)
    A_shell = des.N * math.pi * des.do * des.L_eff
    Ns = des.n_shells

    def shell_U(Tc_mean, Th_mean):
        w = P.water_T(Tc_mean)
        # wall temperature estimate from the resistance split
        mu_w = w.mu
        for _ in range(3):
            ss = bell_delaware(b, g, m_c, w.rho, w.cp, w.mu, w.k, mu_w=mu_w,
                               d_noz_in=des.d_noz_shell, d_noz_out=des.d_noz_shell)
            U, Uc, R = _overall(des.do, des.di, des.k_wall, ts.h, ss.h,
                                h["fouling_m2K_W"], c["fouling_m2K_W"])
            Rt = sum(R.values())
            Tw = Tc_mean + (Th_mean - Tc_mean) * (R["shell_film"]) / Rt
            mu_w = P.water_T(Tw).mu
        return U, w, ss, R

    def simulate(area_scale, temps):
        """temps: list of (Tc_mean, Th_mean) per shell from the previous iteration.
        Shell 1 = hot end (brine in, water out). Returns Tc_out and per-shell data."""
        Us = [shell_U(*temps[i]) for i in range(Ns)]
        C_h = m_h * brine.cp

        def march(Tc_out_unit):
            # Counterflow between shells: brine 1 -> Ns, water Ns -> 1.
            # Given the water outlet of shell 1, march along the brine direction. In each shell
            # Tc_out = Tc_in + a (Th_in - Tc_in), a = eps Cmin / C_c  =>  Tc_in is explicit.
            Th = h["T_in_C"]
            Tc_o = Tc_out_unit
            rec = []
            for i in range(Ns):
                U, w, ss, R = Us[i]
                C_c = m_c * w.cp
                Cmin, Cmax = min(C_h, C_c), max(C_h, C_c)
                NTU = U * A_shell * area_scale / Cmin
                eps = eps_E_shell(NTU, Cmin / Cmax)
                a = eps * Cmin / C_c
                Tc_i = (Tc_o - a * Th) / (1 - a)
                q = C_c * (Tc_o - Tc_i)
                Th_out = Th - q / C_h
                rec.append((Th, Th_out, Tc_i, Tc_o, q))
                Th, Tc_o = Th_out, Tc_i
            return Tc_o, rec          # water inlet of the last shell

        # find water outlet (into shell 1 outlet) such that last-shell inlet = spec T_in
        f = lambda Tout: march(Tout)[0] - c["T_in_C"]
        Tout = brentq(f, c["T_in_C"] + 1e-6, h["T_in_C"] - 1e-6)
        return Tout, march(Tout)[1], Us

    # initial temperature guesses: linear split
    temps = []
    for i in range(Ns):
        fr0, fr1 = i / Ns, (i + 1) / Ns
        Tc = c["T_out_C"] - (c["T_out_C"] - c["T_in_C"]) * (fr0 + fr1) / 2
        Th = h["T_in_C"] - (h["T_in_C"] - h["T_out_C"]) * (fr0 + fr1) / 2
        temps.append((Tc, Th))

    def solve(scale):
        nonlocal temps
        for _ in range(max_iter):
            Tout, rec, Us = simulate(scale, temps)
            new = [((r[2] + r[3]) / 2, (r[0] + r[1]) / 2) for r in rec]
            if max(abs(a[0] - b_[0]) + abs(a[1] - b_[1]) for a, b_ in zip(new, temps)) < 1e-4:
                temps = new
                break
            temps = new
        return Tout, rec, Us

    Tout, rec, Us = solve(1.0)
    Q_del = sum(r[4] for r in rec)
    # area needed: scale so that water outlet = spec
    scale = brentq(lambda s: solve(s)[0] - c["T_out_C"], 0.2, 5.0)
    out = dict(mode="T_dependent", Q_req_kW=Q_req / 1e3, Q_delivered_kW=Q_del / 1e3, m_hot=m_h,
               Tc_out_delivered=Tout, area_needed_scale=scale, overdesign_pct=(1 / scale - 1) * 100,
               shells=[])
    Tout, rec, Us = solve(1.0)
    out["Q_delivered_kW"] = sum(r[4] for r in rec) / 1e3
    out["Tc_out_delivered"] = Tout
    for i, (r, u) in enumerate(zip(rec, Us)):
        U, w, ss, R = u
        out["shells"].append(dict(shell=i + 1, Th_in=r[0], Th_out=r[1], Tc_in=r[2], Tc_out=r[3],
                                  Q_kW=r[4] / 1e3, U=U, h_shell=ss.h, Re_shell=ss.Re,
                                  mu_water_mPas=w.mu * 1e3, dP_shell_kPa=ss.dP / 1e3))
    out["dP_shell_kPa"] = sum(s["dP_shell_kPa"] for s in out["shells"])
    out["dP_tube_kPa"] = Ns * ts.dP / 1e3
    out["h_tube"] = ts.h
    return out
