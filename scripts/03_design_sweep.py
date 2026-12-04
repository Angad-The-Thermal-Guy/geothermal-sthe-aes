"""Design-space sweep for v2: minimise exchanger weight (and cost) subject to the brief.

Constant fluid properties (correct viscosities) are used for speed; the selected design is
re-rated shell by shell with IAPWS water properties in 04_rate_v2.py.
"""
import itertools
import json
import math
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sthe.rating import Design, rate                     # noqa: E402
from sthe.geometry import make_bundle                     # noqa: E402
from sthe.mechanical import (weight_per_shell, cost_index, tema_max_span,   # noqa: E402
                             vibration_screen, nozzle_rho_v2)

SPEC = yaml.safe_load(open(ROOT / "params/spec.yaml"))

GRID = dict(
    n_shells=[2, 3],
    tube=[(0.01905, 0.001651), (0.0254, 0.001651)],
    layout=[90, 30],
    pitch_ratio=[1.25, 4 / 3, 1.5],
    Ds=[0.3048, 0.3366, 0.3874, 0.4382, 0.4572, 0.4890, 0.5398, 0.5906, 0.6350, 0.6858, 0.7366],
    L=[2.438, 3.048, 3.658, 4.267, 4.877, 5.486, 6.096],
    passes=[2, 4, 6],
    Bc=[0.20, 0.25, 0.30, 0.35],
    Lbc_ratio=[0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0],
)


def evaluate(args):
    (ns, (do, wall), lay, pr, Ds, passes) = args
    rows = []
    bundle = make_bundle(Ds, do, wall, pr * do, lay, passes)
    if bundle.N < 10:
        return rows
    for L, Bc, lr in itertools.product(GRID["L"], GRID["Bc"], GRID["Lbc_ratio"]):
        Lbc = max(lr * Ds, 0.0508)
        des = Design(name="sweep", n_shells=ns, do=do, wall=wall, L=L, layout=lay, Pt=pr * do,
                     passes=passes, Ds=Ds, Bc=Bc, Lbc=Lbc, t_shell=0.009525)   # NPS STD pipe wall
        des.bundle = bundle
        des.Dotl = bundle.Dotl
        try:
            # reuse bundle: replicate Design.build without regenerating the layout
            des.Lsb = (3.1 + 0.004 * Ds * 1e3) * 1e-3
            from sthe.geometry import baffle_layout
            des.Nb, des.Lbi, des.Lbo = baffle_layout(L, des.t_ts, Lbc, des.d_noz_shell + 0.15)
            Nc = Ds * (1 - 2 * Bc) / bundle.Pp
            des.Nss = max(1, round(Nc / 6))
            if des.Nb < 2:
                continue
            r = rate(des, SPEC, "constant")
        except (ValueError, ZeroDivisionError):
            continue
        span_max = tema_max_span(do)
        spans = max(2 * Lbc, max(des.Lbi, des.Lbo) + Lbc)
        vib = vibration_screen(des, 996.0, r["v_cross"], 1025.0)
        vr = max(vib["window_span"]["V_ratio"], vib["end_span"]["V_ratio"])
        fr = max(vib["window_span"]["f_ratio"], vib["end_span"]["f_ratio"])
        w = weight_per_shell(des)
        feas = (r["overdesign_pct"] >= SPEC["constraints"]["overdesign_min_pct"]
                and r["dP_tube_kPa"] <= SPEC["hot"]["dP_allow_kPa"]
                and r["dP_shell_kPa"] <= SPEC["cold"]["dP_allow_kPa"]
                and 1.0 <= r["v_tube"] <= 3.0
                and spans <= span_max and r["Re_shell"] >= 100 and vr < 0.5 and fr < 0.5
                and r["F"] >= 0.75)
        rows.append(dict(
            n_shells=ns, do_mm=do * 1e3, layout=lay, pitch_ratio=round(pr, 3), Pt_mm=pr * do * 1e3,
            Ds_mm=Ds * 1e3, L_m=L, passes=passes, Bc=Bc, Lbc_mm=Lbc * 1e3, Nb=des.Nb,
            Lend_mm=des.Lbi * 1e3, N_tubes=bundle.N, Nss=des.Nss, area_m2=r["area_m2"],
            U=r["U"], U_req=r["U_req"], overdesign_pct=r["overdesign_pct"], h_tube=r["h_tube"],
            h_shell=r["h_shell"], v_tube=r["v_tube"], v_cross=r["v_cross"], Re_shell=r["Re_shell"],
            dP_tube_kPa=r["dP_tube_kPa"], dP_shell_kPa=r["dP_shell_kPa"], F=r["F"],
            span_max_m=spans, vib_V_ratio=vr, vib_f_ratio=fr,
            weight_kg=ns * w["dry"], weight_per_shell_kg=w["dry"],
            cost_index=cost_index(r["area_m2"] / ns, ns),
            pump_W=(8.574 / 1025 * r["dP_tube_kPa"] + 10 / 996 * r["dP_shell_kPa"]) * 1e3 / 0.75,
            feasible=feas))
    return rows


def main():
    t0 = time.time()
    jobs = list(itertools.product(GRID["n_shells"], GRID["tube"], GRID["layout"],
                                  GRID["pitch_ratio"], GRID["Ds"], GRID["passes"]))
    with Pool() as p:
        res = p.map(evaluate, jobs, chunksize=4)
    df = pd.DataFrame([r for rr in res for r in rr])
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    df.to_csv(out / "sweep_all.csv.gz", index=False, float_format="%.5g")
    feas = df[df.feasible].sort_values(["weight_kg", "cost_index"])
    feas.head(200).to_csv(out / "sweep_feasible_top200.csv", index=False, float_format="%.5g")
    summary = dict(
        cases=len(df), feasible=int(df.feasible.sum()), seconds=round(time.time() - t0, 1),
        grid={k: (v if k != "tube" else [list(t) for t in v]) for k, v in GRID.items()},
        best_overall=feas.iloc[0].to_dict(),
        best_square_layout=feas[feas.layout == 90].iloc[0].to_dict(),
        best_3_shells=feas[feas.n_shells == 3].iloc[0].to_dict() if (feas.n_shells == 3).any() else None,
    )
    json.dump(summary, open(out / "sweep_summary.json", "w"), indent=2, default=float)
    print(json.dumps({k: summary[k] for k in ("cases", "feasible", "seconds")}))
    cols = ["n_shells", "do_mm", "layout", "pitch_ratio", "Ds_mm", "L_m", "passes", "Bc", "Lbc_mm",
            "N_tubes", "area_m2", "overdesign_pct", "dP_tube_kPa", "dP_shell_kPa", "v_tube",
            "weight_kg", "cost_index"]
    print(feas[cols].head(25).to_string())
    print(feas[feas.layout == 90][cols].head(10).to_string())


if __name__ == "__main__":
    main()
