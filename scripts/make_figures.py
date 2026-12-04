"""Static figures for the README (matplotlib) and interactive versions for the Pages site (Plotly).

    python scripts/make_figures.py
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt            # noqa: E402
import numpy as np                         # noqa: E402
import pandas as pd                        # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
SITE = ROOT / "docs/assets"
SITE.mkdir(parents=True, exist_ok=True)

# reference palette (dataviz skill): categorical slots in fixed order + chrome
S = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID, AXIS, GOOD, CRIT = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#0aac23", "#dc3c3d"
WATER, BRINE, CONTEXT = S[0], S[7], "#b9b9b9"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 11.5, "axes.titleweight": "bold",
    "axes.titlecolor": INK, "axes.titlelocation": "left", "legend.frameon": False, "figure.dpi": 150,
    "savefig.bbox": "tight", "axes.axisbelow": True, "savefig.pad_inches": 0.15, "lines.linewidth": 2,
})

R = lambda n: json.load(open(ROOT / "results" / n))


def fig_iterations():
    df = pd.read_csv(ROOT / "params/htri_iterations.csv")
    df = df[df.U_actual.notna()].reset_index(drop=True)
    x = np.arange(len(df))
    fig, ax = plt.subplots(figsize=(8.2, 3.6))
    ax.plot(x, df.U_actual, color=S[0], marker="o", ms=6, label="Actual U reported by HTRI")
    ax.plot(x, df.U_required, color=S[1], marker="o", ms=6, label="Required U")
    ax.set_xticks(x, [("Base" if r == "base" else f"Run {r}") for r in df.run], rotation=0, fontsize=8.5)
    ax.set_ylabel("U (W/m²K)")
    ax.set_ylim(0, 1200)
    ax.set_title("HTRI runs: actual U barely moved while the area shrank 7x")
    ax.annotate("Actual U stays within 900-1047 W/m²K\nfrom a 1000 mm to a 457 mm shell:\n"
                "film resistances were ~0 (viscosity 1000x low)",
                xy=(4, 1026), xytext=(5.3, 330), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.legend(loc="lower left", fontsize=8.5)
    fig.savefig(FIG / "htri_iterations.png")
    plt.close(fig)


def fig_resistances():
    rep = R("v1_reproduction.json")["rating"]
    v1c = R("v1_corrected.json")["constant"]
    v2 = R("v2_rating.json")["constant"]
    cases = [("v1, HTRI's inputs\n(viscosity 1000x low)", rep), ("v1 with correct\nviscosity", v1c), ("v2 (this repo)", v2)]
    comps = [("tube_film", "Tube film (brine)"), ("tube_fouling", "Brine fouling"), ("wall", "Tube wall"),
             ("shell_fouling", "Water fouling"), ("shell_film", "Shell film (water)")]
    fig, ax = plt.subplots(figsize=(8.2, 3.2))
    for i, (lab, r) in enumerate(cases):
        left = 0
        for j, (k, name) in enumerate(comps):
            v = r[f"R_{k}"] * 1e4
            ax.barh(i, v, left=left, color=S[j], height=0.55, edgecolor="white", linewidth=2,
                    label=name if i == 0 else None)
            left += v
        ax.text(left + 0.2, i, f"1/U = {left:.1f}  ->  U = {1e4/left:.0f} W/m²K", va="center", fontsize=8.5, color=INK)
    ax.set_yticks(range(3), [c[0] for c in cases], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Thermal resistance, outside-area basis (10⁻⁴ m²K/W)")
    ax.set_xlim(0, 24)
    ax.grid(axis="y", visible=False)
    ax.set_title("Where the resistance really is")
    ax.legend(ncol=5, loc="upper center", bbox_to_anchor=(0.45, -0.25), fontsize=8)
    fig.savefig(FIG / "resistance_breakdown.png")
    plt.close(fig)


def fig_sweep():
    df = pd.read_csv(ROOT / "results/sweep_all.csv.gz")
    df = df[(df.overdesign_pct > -60) & (df.overdesign_pct < 120)]
    v2 = R("v2_rating.json")
    v1 = R("v1_corrected.json")
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    inf = df[~df.feasible].sample(min(20000, (~df.feasible).sum()), random_state=1)
    ax.scatter(inf.weight_kg, inf.overdesign_pct, s=3, color=CONTEXT, alpha=0.35, lw=0,
               label="Violates a constraint (sample)")
    f = df[df.feasible]
    ax.scatter(f.weight_kg, f.overdesign_pct, s=8, color=S[0], alpha=0.7, lw=0, label=f"Feasible ({len(f):,})")
    ax.axhline(5, color=INK2, lw=1, ls="--")
    ax.text(9200, 6.5, "5 % minimum overdesign", fontsize=8, color=INK2, ha="right")
    w2 = v2["mechanical"]["weight_total_dry_kg"]
    ax.scatter([w2], [v2["constant"]["overdesign_pct"]], s=90, color=S[1], edgecolor="white", lw=2, zorder=5, label="v2 (selected)")
    w1 = v1["mechanical"]["weight_total_dry_kg"]
    ax.scatter([w1], [v1["constant"]["overdesign_pct"]], s=90, color=S[7], marker="X", edgecolor="white", lw=1.5, zorder=5,
               label="v1 geometry, correct viscosity")
    ax.annotate("v2: 4,029 kg, +7.0 %", (w2, v2["constant"]["overdesign_pct"]), xytext=(w2 + 900, 40), fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.annotate("v1: -33 % (undersized)", (w1, v1["constant"]["overdesign_pct"]), xytext=(w1 + 900, -45), fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.set_xlim(1500, 9500)
    ax.set_xlabel("Dry weight, all shells (kg)")
    ax.set_ylabel("Overdesign (%)")
    ax.set_title("Design sweep: 155,232 geometries rated with the corrected properties")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=4, fontsize=8, markerscale=1.5)
    fig.savefig(FIG / "design_sweep.png")
    plt.close(fig)


def fig_sensitivity():
    s = R("v2_sensitivity.json")
    base = s["base_overdesign_pct"]
    cases = {}
    for c in s["cases"]:
        name, lvl, _ = c["case"].rsplit(" ", 2)
        cases.setdefault(name, {})[lvl] = c["overdesign_pct"]
    names = sorted(cases, key=lambda n: -max(abs(v - base) for v in cases[n].values()))
    fig, ax = plt.subplots(figsize=(8.2, 3.6))
    for i, n in enumerate(names):
        for lvl, v in cases[n].items():
            col = S[0] if lvl.startswith("-") else S[1]
            ax.barh(i, v - base, left=base, color=col, height=0.55, edgecolor="white", linewidth=1.5)
    ax.axvline(base, color=INK, lw=1)
    ax.axvline(5, color=INK2, lw=1, ls="--")
    ax.axvline(0, color=CRIT, lw=1, ls=":")
    ax.text(5.15, len(names) - 0.45, "5 % target", fontsize=8, color=INK2)
    ax.text(0.15, len(names) - 0.45, "duty not met", fontsize=8, color=CRIT)
    ax.set_yticks(range(len(names)), names, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel(f"v2 overdesign (%)  (base {base:.1f} %)")
    ax.grid(axis="y", visible=False)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=S[0], label="Input lowered (-20 % / -10 % flow)"),
                       Patch(color=S[1], label="Input raised (+20 % / +10 % flow)")], loc="lower right", fontsize=8)
    ax.set_title("Sensitivity of the v2 margin")
    fig.savefig(FIG / "sensitivity.png")
    plt.close(fig)


def fig_temperatures():
    t = R("v2_rating.json")["T_dependent"]["shells"]
    a = R("v1_corrected.json")["T_dependent"]["shells"]
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.4), sharey=True)
    for ax, sh, title in ((axs[0], a, "v1 geometry, correct properties"), (axs[1], t, "v2")):
        q = np.cumsum([0] + [s["Q_kW"] for s in sh])            # along the brine path
        Th = [sh[0]["Th_in"]] + [s["Th_out"] for s in sh]
        Tc = [sh[0]["Tc_out"]] + [s["Tc_in"] for s in sh]
        ax.plot(q, Th, color=BRINE, marker="o", ms=6, label="Brine (tube side)")
        ax.plot(q, Tc, color=WATER, marker="o", ms=6, label="Water (shell side)")
        ax.axhline(50, color=INK2, lw=1, ls="--")
        ax.text(q[-1], 51, "50 °C required", fontsize=8, color=INK2, ha="right")
        ax.text(q[0] + 0.03 * q[-1], Tc[0] - 7, f"water out {Tc[0]:.1f} °C", fontsize=8.5, color=INK, ha="left")
        ax.axvline(q[1], color=AXIS, lw=1)
        ax.text(q[1] / 2, 12, "shell 1", ha="center", fontsize=8, color=INK2)
        ax.text((q[1] + q[2]) / 2, 12, "shell 2", ha="center", fontsize=8, color=INK2)
        ax.set_xlabel("Cumulative duty along the brine path (kW)")
        ax.set_title(title, fontsize=10)
    axs[0].set_ylabel("Temperature (°C)")
    axs[0].legend(loc="upper right", fontsize=8)
    fig.text(0.01, -0.02, "Markers are shell inlets/outlets from the ε-NTU solution; lines only connect them.",
             fontsize=8, color=INK2)
    fig.suptitle("Shell-by-shell rating (IAPWS water properties, ε-NTU per TEMA E shell)",
                 x=0.01, ha="left", fontsize=11.5, fontweight="bold", color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "temperature_profiles.png")
    plt.close(fig)


def fig_dp():
    rep = R("v1_reproduction.json")["rating"]
    v1c = R("v1_corrected.json")["constant"]
    v2 = R("v2_rating.json")["constant"]
    labels = ["v1 (HTRI output)", "v1 corrected", "v2"]
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.0))
    for ax, key, lim, title in ((axs[0], "dP_tube_kPa", 150, "Tube side (brine)"),
                                (axs[1], "dP_shell_kPa", 50, "Shell side (water)")):
        vals = [129.59 if key == "dP_tube_kPa" else 4.024, v1c[key], v2[key]]
        cols = [CONTEXT, S[7] if v1c[key] > lim else S[0], S[0]]
        b = ax.bar(labels, vals, color=cols, width=0.55, edgecolor="white", linewidth=2)
        ax.axhline(lim, color=INK, lw=1, ls="--")
        ax.text(2.35, lim * 1.02, f"limit {lim} kPa", fontsize=8, color=INK2, ha="right", va="bottom")
        for r, v in zip(b, vals):
            ax.text(r.get_x() + r.get_width() / 2, v + lim * 0.02, f"{v:.1f}" + ("  over limit" if v > lim else ""),
                    ha="center", fontsize=8.5, color=INK)
        ax.set_ylim(0, max(max(vals), lim) * 1.25)
        ax.set_ylabel("Pressure drop (kPa)")
        ax.set_title(title, fontsize=10)
        ax.grid(axis="x", visible=False)
        ax.tick_params(axis="x", labelsize=8.5)
    fig.suptitle("Pressure drop against the brief's limits", x=0.01, ha="left", fontsize=11.5, fontweight="bold", color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "pressure_drop.png")
    plt.close(fig)


def plotly_site():
    """Interactive charts for the GitHub Pages companion site."""
    import plotly.graph_objects as go
    df = pd.read_csv(ROOT / "results/sweep_all.csv.gz")
    f = df[df.feasible]
    inf = df[~df.feasible]
    inf = inf[(inf.overdesign_pct > -60) & (inf.overdesign_pct < 120)].sample(8000, random_state=2)
    hov = ("%{customdata[0]} shells · Ds %{customdata[1]:.0f} mm · L %{customdata[2]} m · %{customdata[3]} passes"
           "<br>%{customdata[4]}° · P/D %{customdata[5]} · cut %{customdata[6]} · B %{customdata[7]:.0f} mm"
           "<br>tubes/shell %{customdata[8]} · area %{customdata[9]:.1f} m²"
           "<br>ΔP tube %{customdata[10]:.1f} kPa · ΔP shell %{customdata[11]:.1f} kPa"
           "<br>weight %{x:.0f} kg · overdesign %{y:.1f} %<extra></extra>")
    cd = lambda d: d[["n_shells", "Ds_mm", "L_m", "passes", "layout", "pitch_ratio", "Bc", "Lbc_mm", "N_tubes",
                      "area_m2", "dP_tube_kPa", "dP_shell_kPa"]].values
    fig = go.Figure()
    fig.add_trace(go.Scattergl(x=inf.weight_kg, y=inf.overdesign_pct, mode="markers", name="Violates a constraint",
                               marker=dict(size=3, color=CONTEXT, opacity=0.4), customdata=cd(inf), hovertemplate=hov))
    fig.add_trace(go.Scattergl(x=f.weight_kg, y=f.overdesign_pct, mode="markers", name="Feasible",
                               marker=dict(size=5, color=S[0], opacity=0.75), customdata=cd(f), hovertemplate=hov))
    v2 = R("v2_rating.json")
    fig.add_trace(go.Scatter(x=[v2["mechanical"]["weight_total_dry_kg"]], y=[v2["constant"]["overdesign_pct"]],
                             mode="markers", name="v2 (selected)", marker=dict(size=14, color=S[1], line=dict(color="white", width=2))))
    fig.add_hline(y=5, line=dict(color=INK2, dash="dash", width=1))
    fig.update_layout(template="simple_white", height=520, margin=dict(l=60, r=20, t=40, b=50),
                      xaxis_title="Dry weight, all shells (kg)", yaxis_title="Overdesign (%)",
                      xaxis_range=[1500, 9500], yaxis_range=[-60, 120],
                      legend=dict(orientation="h", y=1.08), font=dict(family="system-ui, Segoe UI, sans-serif"))
    fig.write_json(SITE / "sweep.json")


def fig_layout():
    """Tubesheet layout of v2 (shell 1, looking from the channel towards the floating head)."""
    sys.path.insert(0, str(ROOT / "cad"))
    from sthe.rating import design_from_yaml
    from build_sthe import MECH, lane_centres
    from matplotlib.patches import Circle, Rectangle
    d = design_from_yaml(ROOT / "params/v2_verified.yaml")
    xy = d.bundle.xy * 1e3
    pid = d.bundle.pass_id
    Ds, do = d.Ds * 1e3, d.do * 1e3
    Ri = Ds / 2
    fig, ax = plt.subplots(figsize=(7.6, 7.6))
    ax.grid(False)
    ax.set_aspect("equal")
    ax.add_patch(Circle((0, 0), Ri + MECH["t_shell"], fc="#eef0f2", ec=AXIS, lw=1))
    ax.add_patch(Circle((0, 0), Ri, fc="white", ec=INK2, lw=1.2))
    ax.add_patch(Circle((0, 0), (Ds - d.Lsb * 1e3) / 2, fc="none", ec=INK2, lw=0.8, ls=(0, (6, 3))))
    ax.add_patch(Circle((0, 0), d.Dotl * 1e3 / 2, fc="none", ec=INK2, lw=0.8, ls=(0, (2, 2))))
    for k in range(1, 7):
        m = pid == k
        for x, y in xy[m]:
            ax.add_patch(Circle((x, y), do / 2, fc=S[k - 1], ec="white", lw=0.6))
        cx, cy = xy[m].mean(axis=0)
        ax.text(cx, cy, str(k), ha="center", va="center", fontsize=15, fontweight="bold", color="white",
                bbox=dict(boxstyle="circle,pad=0.25", fc=INK, ec="none", alpha=0.75))
    lanes = lane_centres(xy[:, 1], d.bundle.Pp * 1e3)
    zl, zu = min(lanes), max(lanes)
    tp = MECH["pp_t"]
    # channel partitions (solid), floating-head partitions (dashed)
    ax.add_patch(Rectangle((-tp / 2, -Ri), tp, Ds, fc=INK, ec="none", alpha=0.85))
    ax.add_patch(Rectangle((-Ri, zu - tp / 2), Ri, tp, fc=INK, ec="none", alpha=0.85))
    ax.add_patch(Rectangle((0, zl - tp / 2), Ri, tp, fc=INK, ec="none", alpha=0.85))
    for z in (zl, zu):
        ax.plot([-Ri, Ri], [z, z], color=CRIT, lw=1.2, ls=(0, (5, 3)))
    cut = Ri - d.Bc * Ds
    for z in (cut, -cut):
        ax.plot([-Ri, Ri], [z, z], color=S[1], lw=1.2, ls=(0, (1, 2)))
    for zr in MECH["tie_rod_z"]:
        yr = (MECH["tie_rod_r"] ** 2 - zr ** 2) ** 0.5
        for s in (1, -1):
            ax.add_patch(Circle((s * yr, zr), 9.525 / 2, fc=INK, ec="white", lw=0.5))
    for zs in MECH["strip_z"]:
        for s in (1, -1):
            a, b = sorted((s * MECH["strip_r"][0], s * MECH["strip_r"][1]))
            ax.add_patch(Rectangle((a, zs - MECH["strip_h"] / 2), b - a, MECH["strip_h"], fc=S[6], ec="none"))
    ax.plot([], [], color=INK, lw=5, label="Channel pass partitions (9.5 mm)")
    ax.plot([], [], color=CRIT, lw=1.2, ls=(0, (5, 3)), label="Floating-head partitions")
    ax.plot([], [], color=S[1], lw=1.2, ls=(0, (1, 2)), label="Baffle cut lines (25 %)")
    ax.plot([], [], color=INK2, lw=0.8, ls=(0, (2, 2)), label=f"OTL Ø{d.Dotl*1e3:.1f} mm")
    ax.plot([], [], color=INK2, lw=0.8, ls=(0, (6, 3)), label=f"Baffle Ø{Ds - d.Lsb*1e3:.1f} mm")
    ax.scatter([], [], s=40, color=INK, label="Tie rods (6 × Ø9.5)")
    ax.scatter([], [], s=40, marker="s", color=S[6], label="Sealing strips (2 pairs)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=8.5)
    lim = Ri + 20
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    counts = np.bincount(pid)[1:]
    ax.set_title(f"v2 tube layout: {d.N} tubes/shell, 30°, P = {d.Pt*1e3:.3f} mm (15/16 in), "
                 f"6 passes {'/'.join(map(str, counts))}", fontsize=10.5)
    fig.savefig(FIG / "tube_layout.png")
    plt.close(fig)


if __name__ == "__main__":
    fig_layout()
    fig_iterations()
    fig_resistances()
    fig_sweep()
    fig_sensitivity()
    fig_temperatures()
    fig_dp()
    plotly_site()
    print("figures written")
