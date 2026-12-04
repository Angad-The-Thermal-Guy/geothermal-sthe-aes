"""Full analysis pipeline: HTRI reproduction, corrected v1, v2 rating, mechanical screens,
sensitivity and independent cross-checks. Writes results/*.json used by the README, the
figures and the tests.

    python scripts/run_analysis.py
"""
import copy
import json
import math
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sthe.rating import design_from_yaml, rate, rate_T_dependent       # noqa: E402
from sthe.geometry import tubes_per_pass                                # noqa: E402
from sthe import mechanical as M                                        # noqa: E402

OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
SPEC = yaml.safe_load(open(ROOT / "params/spec.yaml"))
V1Y = yaml.safe_load(open(ROOT / "params/v1_htri_as_submitted.yaml"))


def dump(name, obj):
    json.dump(obj, open(OUT / name, "w"), indent=2, default=float)


def mech(des, r):
    P = 517.11e3
    w = M.weight_per_shell(des, P)
    rv2_s, v_s = M.nozzle_rho_v2(10.0, 996.0, des.d_noz_shell)
    rv2_t, v_t = M.nozzle_rho_v2(r["m_hot"], 1025.0, des.d_noz_tube)
    span = max(2 * des.Lbc, max(des.Lbi, des.Lbo) + des.Lbc)
    t_req, t_c, t_l = M.ug27_shell(P, des.Ds)
    dL_up, s_up = M.differential_expansion(des.L, 80.0, 10.0)
    dL_op, s_op = M.differential_expansion(des.L, 45.0, 30.0)
    return dict(
        weight_per_shell=w, weight_total_dry_kg=des.n_shells * w["dry"],
        cost_index=M.cost_index(r["area_m2"] / des.n_shells, des.n_shells),
        shell_thk_required_mm=t_req * 1e3, shell_thk_tema_min_mm=M.tema_min_shell_thk(des.Ds) * 1e3,
        tubesheet_screen_mm=M.tubesheet_screen(des.Ds, des.do, des.Pt, des.layout) * 1e3,
        tubesheet_actual_mm=des.t_ts * 1e3, tubesheet_tema_min_mm=des.do * 1e3,
        unsupported_span_m=span, tema_max_span_m=M.tema_max_span(des.do),
        nozzle_shell_rho_v2=rv2_s, nozzle_shell_v=v_s, nozzle_tube_rho_v2=rv2_t, nozzle_tube_v=v_t,
        tema_impingement_limit=2232.0,
        vibration=M.vibration_screen(des, 996.0, r["v_cross"], 1025.0),
        expansion_upset_mm=dL_up * 1e3, expansion_upset_stress_if_fixed_MPa=s_up / 1e6,
        expansion_normal_mm=dL_op * 1e3, expansion_normal_stress_if_fixed_MPa=s_op / 1e6,
        pump_power_W=(r["m_hot"] / 1025 * r["dP_tube_kPa"] + 10 / 996 * r["dP_shell_kPa"]) * 1e3 / 0.75,
    )


def geometry_summary(des):
    return dict(N_tubes_per_shell=des.N, tubes_per_pass=tubes_per_pass(des.bundle), Dotl_mm=des.Dotl * 1e3,
                Lbb_mm=(des.Ds - des.Dotl) * 1e3, Nb=des.Nb, Lbi_mm=des.Lbi * 1e3, Lbo_mm=des.Lbo * 1e3,
                Nss=des.Nss, area_m2=des.area, L_eff_m=des.L_eff, Ds_mm=des.Ds * 1e3, Pt_mm=des.Pt * 1e3,
                layout=des.layout, passes=des.passes, Bc=des.Bc, Lbc_mm=des.Lbc * 1e3, L_m=des.L)


def ht_crosscheck(des, r):
    """Compare our J factors with Caleb Bell's `ht` library implementations."""
    import ht
    g = des.bd_geom()
    out = {}
    out["Jc"] = (r["Jc"], ht.baffle_correction_Bell(g.Fc, method="HEDH"))
    out["Jl"] = (r["Jl"], ht.baffle_leakage_Bell(g.Ssb, g.Stb, g.Sm, method="HEDH"))
    out["Jb"] = (r["Jb"], ht.bundle_bypassing_Bell(g.Sb / g.Sm, g.Nss, g.Nc, laminar=False, method="HEDH"))
    out["Js"] = (r["Js"], ht.unequal_baffle_spacing_Bell(g.Nb, g.Lbc, g.Lbi, g.Lbo))
    return {k: dict(this_code=a, ht_library=b, diff_pct=(a / b - 1) * 100) for k, (a, b) in out.items()}


def main():
    # ---------------- v1 : reproduce HTRI ----------------
    v1 = design_from_yaml(ROOT / "params/v1_htri_as_submitted.yaml")
    r_as = rate(v1, SPEC, "htri_as_entered")
    H = V1Y["htri_results"]
    pairs = [("Effective area (m2)", H["area_eff_m2"], r_as["area_m2"]),
             ("EMTD (C)", H["EMTD_C"], r_as["EMTD"]),
             ("Tube velocity (m/s)", sum(H["v_tube_m_s"]) / 2, r_as["v_tube"]),
             ("Crossflow velocity, max (m/s)", H["v_crossflow_m_s"][1], r_as["v_cross"]),
             ("Required U (W/m2K)", H["U_required_W_m2K"], r_as["U_req"]),
             ("Actual U (W/m2K)", H["U_actual_W_m2K"], r_as["U"]),
             ("Overdesign (%)", H["overdesign_pct"], r_as["overdesign_pct"]),
             ("Shell-side dP (kPa)", H["dP_shell_kPa"], r_as["dP_shell_kPa"]),
             ("Tube-side dP (kPa)", H["dP_tube_kPa"], r_as["dP_tube_kPa"]),
             ("Shell h (W/m2K)", H["h_shell_W_m2K"], r_as["h_shell"]),
             ("Tube h (W/m2K)", H["h_tube_W_m2K"], r_as["h_tube"]),
             ("Fouling share of 1/U (%)", H["resistance_pct"]["fouling"],
              r_as["R_tube_fouling_pct"] + r_as["R_shell_fouling_pct"]),
             ("Bundle weight per shell (kg)", H["weights_kg_per_shell"]["bundle"], M.weight_per_shell(v1)["bundle"]),
             ("Dry weight per shell (kg)", H["weights_kg_per_shell"]["dry"], M.weight_per_shell(v1)["dry"])]
    repro = [dict(quantity=q, htri=a, this_code=b, diff_pct=(b / a - 1) * 100) for q, a, b in pairs]
    dump("v1_reproduction.json", dict(geometry=geometry_summary(v1), table=repro, rating=r_as))

    # ---------------- v1 : corrected properties ----------------
    r1c = rate(v1, SPEC, "constant")
    r1t = rate_T_dependent(v1, SPEC)
    dump("v1_corrected.json", dict(constant=r1c, T_dependent=r1t, mechanical=mech(v1, r1c)))

    # ---------------- v2 ----------------
    v2 = design_from_yaml(ROOT / "params/v2_verified.yaml")
    r2c = rate(v2, SPEC, "constant")
    r2t = rate_T_dependent(v2, SPEC)
    m2 = mech(v2, r2c)
    # tube velocity per pass (unequal pass counts)
    tpp = tubes_per_pass(v2.bundle)
    A1 = math.pi * v2.di ** 2 / 4
    v_pass = [r2c["m_hot"] / 1025.0 / (n * A1) for n in tpp]
    dump("v2_rating.json", dict(geometry=geometry_summary(v2), constant=r2c, T_dependent=r2t,
                                mechanical=m2, v_tube_per_pass=v_pass,
                                ht_crosscheck=ht_crosscheck(v2, r2c)))

    # ---------------- v1 vs v2 comparison ----------------
    m1 = mech(v1, r1c)
    comp = []
    def row(q, a, b, unit=""):
        comp.append(dict(quantity=q, unit=unit, v1_corrected=a, v2=b))
    row("Shells in series", 2, 2)
    row("Shell ID", v1.Ds * 1e3, v2.Ds * 1e3, "mm")
    row("Tubes per shell", v1.N, v2.N)
    row("Tube length", v1.L, v2.L, "m")
    row("Layout / pitch", f"90 deg / {v1.Pt*1e3:.3f} mm", f"30 deg / {v2.Pt*1e3:.3f} mm")
    row("Baffle cut / central spacing", f"{v1.Bc*100:.0f} % / {v1.Lbc*1e3:.0f} mm", f"{v2.Bc*100:.0f} % / {v2.Lbc*1e3:.0f} mm")
    row("Effective area", r1c["area_m2"], r2c["area_m2"], "m2")
    row("h tube", r1c["h_tube"], r2c["h_tube"], "W/m2K")
    row("h shell (Bell-Delaware)", r1c["h_shell"], r2c["h_shell"], "W/m2K")
    row("U service", r1c["U"], r2c["U"], "W/m2K")
    row("U required", r1c["U_req"], r2c["U_req"], "W/m2K")
    row("Overdesign (constant props)", r1c["overdesign_pct"], r2c["overdesign_pct"], "%")
    row("Overdesign (IAPWS, shell by shell)", r1t["overdesign_pct"], r2t["overdesign_pct"], "%")
    row("Water outlet with actual area", r1t["Tc_out_delivered"], r2t["Tc_out_delivered"], "C")
    row("Tube-side dP (limit 150)", r1c["dP_tube_kPa"], r2c["dP_tube_kPa"], "kPa")
    row("Shell-side dP (limit 50)", r1c["dP_shell_kPa"], r2c["dP_shell_kPa"], "kPa")
    row("Tube velocity (mean)", r1c["v_tube"], r2c["v_tube"], "m/s")
    row("Dry weight, both shells", m1["weight_total_dry_kg"], m2["weight_total_dry_kg"], "kg")
    row("Cost index (Hall)", m1["cost_index"], m2["cost_index"], "-")
    row("Pumping power", m1["pump_power_W"], m2["pump_power_W"], "W")
    dump("comparison.json", comp)

    # ---------------- sensitivity (v2) ----------------
    base = r2c["overdesign_pct"]
    sens = []
    def perturb(label, fn):
        s = copy.deepcopy(SPEC)
        d = design_from_yaml(ROOT / "params/v2_verified.yaml")
        hscale = fn(s, d) or {}
        rr = rate(d, s, "constant")
        if hscale:
            # scale a film coefficient and recompute U
            ht_, hs_ = rr["h_tube"] * hscale.get("tube", 1), rr["h_shell"] * hscale.get("shell", 1)
            Rt = (1 / hs_ + s["cold"]["fouling_m2K_W"] + rr["R_wall"] + rr["R_tube_fouling"] +
                  d.do / (d.di * ht_))
            od = (1 / Rt / rr["U_req"] - 1) * 100
        else:
            od = rr["overdesign_pct"]
        sens.append(dict(case=label, overdesign_pct=od, delta=od - base,
                         dP_tube_kPa=rr["dP_tube_kPa"], dP_shell_kPa=rr["dP_shell_kPa"]))
    for f, lab in ((0.8, "-20 %"), (1.2, "+20 %")):
        perturb(f"Brine fouling {lab}", lambda s, d, f=f: s["hot"].__setitem__("fouling_m2K_W", 0.0005 * f))
        perturb(f"Water fouling {lab}", lambda s, d, f=f: s["cold"].__setitem__("fouling_m2K_W", 0.0002 * f))
        perturb(f"Shell h (correlation) {lab}", lambda s, d, f=f: {"shell": f})
        perturb(f"Tube h (correlation) {lab}", lambda s, d, f=f: {"tube": f})
        perturb(f"Brine viscosity {lab}", lambda s, d, f=f: s["hot"].__setitem__("mu_Pa_s", 0.002 * f))
    for f, lab in ((0.9, "-10 %"), (1.1, "+10 %")):
        perturb(f"Water flow and duty {lab}", lambda s, d, f=f: s["cold"].__setitem__("m_kg_s", 10 * f))
    dump("v2_sensitivity.json", dict(base_overdesign_pct=base, cases=sens))
    print(json.dumps({"v1_corrected_overdesign": r1c["overdesign_pct"], "v2_overdesign": r2c["overdesign_pct"],
                      "v2_T_dep": r2t["overdesign_pct"]}, indent=1))


if __name__ == "__main__":
    main()
