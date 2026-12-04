"""Generate the CFD fluid domains (STEP, mm) and cfd/inputs.json from the v2 design.

    python cfd/geometry/make_cfd_geometry.py
"""
import json
import math
import sys
from pathlib import Path

import cadquery as cq
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cad"))
from sthe.rating import design_from_yaml          # noqa: E402
from sthe import props as P                       # noqa: E402
from build_sthe import MECH, cyl_x, box, lane_centres, cyl_z   # noqa: E402

OUT = Path(__file__).resolve().parent
des = design_from_yaml(ROOT / "params/v2_verified.yaml")
res = json.load(open(ROOT / "results/v2_rating.json"))
c = res["constant"]

do, di = des.do * 1e3, des.di * 1e3
Pt = des.Pt * 1e3
Ds = des.Ds * 1e3
Ri = Ds / 2


def save(shape, name):
    cq.exporters.export(cq.Workplane().add(shape), str(OUT / name))
    print(name)


# ---------------- A: 5 deg wedge of one tube, 100 Di long -----------------------------------
L_A = 100 * di
wedge = (cq.Workplane("XY").moveTo(0, 0).lineTo(L_A, 0).lineTo(L_A, di / 2).lineTo(0, di / 2).close()
         .revolve(5, (0, 0, 0), (1, 0, 0)))
save(wedge.val(), "A_tube_wedge.step")

# ---------------- B: periodic staggered bank slab --------------------------------------------
# flow in +Y; rows perpendicular to the flow, transverse pitch Pt (X), row pitch sL = 0.866 Pt (Y)
sL = Pt * math.sqrt(3) / 2
W, H, T = Pt, 2 * sL, 2.0
slab = cq.Solid.makeBox(W, H, T, cq.Vector(-W / 2, 0, 0))
tubes = []
for (x, y) in [(-W / 2, 0), (W / 2, 0), (0, sL), (-W / 2, 2 * sL), (W / 2, 2 * sL)]:
    tubes.append(cq.Solid.makeCylinder(do / 2, T + 2, cq.Vector(x, y, -1), cq.Vector(0, 0, 1)))
bank = slab.cut(cq.Compound.makeCompound(tubes))
save(bank, "B_tube_bank_periodic.step")

# ---------------- C: half shell segment (Y <= 0), tubesheet to 4th baffle --------------------
x_end = des.t_ts * 1e3 + des.Lbi * 1e3 + 3 * des.Lbc * 1e3 + des.Lbc * 1e3 / 2
x0 = des.t_ts * 1e3
half = box(x0, x_end, -Ri - 5, 0, -Ri - 5, Ri + 5)
shell_in = cyl_x(Ri, x0, x_end).intersect(half)
Dotl = des.Dotl * 1e3
bundle = cyl_x(Dotl / 2, x0, x_end).intersect(half)
annulus = shell_in.cut(bundle)
# shell-2 front nozzle (water outlet, top) as part of the annulus/clear fluid
x_noz = (x0 + x0 + des.Lbi * 1e3) / 2
r_noz = MECH["shell_noz"]["id"] / 2
noz = cyl_z(r_noz, 0, Ri + 300, x_noz, 0).intersect(box(x_noz - r_noz - 1, x_noz + r_noz + 1, -r_noz - 1, 0, 0, Ri + 301))
noz = noz.cut(cyl_x(Ri, x0, x_end))
cq.exporters.export(cq.Workplane().add(cq.Compound.makeCompound([bundle, annulus.fuse(noz).clean()])),
                    str(OUT / "C_shell_segment_half.step"))
print("C_shell_segment_half.step")
# baffle sheets (zero thickness) with a radial gap of Lsb/2 to the shell, alternate cuts
faces = []
cut_h = des.Bc * Ds
Rb = (Ds - des.Lsb * 1e3) / 2
for k in range(4):
    x = x0 + des.Lbi * 1e3 + k * des.Lbc * 1e3
    window_top = (k % 2 == 1)          # shell 2: first baffle window at the bottom
    disc = cq.Workplane("YZ", origin=(x, 0, 0)).circle(Rb).extrude(0.01).val()
    keep = box(x - 1, x + 1, -Rb - 1, 0, (-Rb - 1) if window_top else (-Ri + cut_h),
               (Ri - cut_h) if window_top else (Rb + 1))
    sheet = disc.intersect(keep)
    faces.append(sheet)
cq.exporters.export(cq.Workplane().add(cq.Compound.makeCompound(faces)), str(OUT / "C_baffles_half.step"))
print("C_baffles_half.step (10 um thick plates: import as baffle surfaces)")

# ---------------- E: pass-1 channel compartment of shell 1 + 32 tube stubs ------------------
xy = des.bundle.xy * 1e3
lanes = lane_centres(xy[:, 1], des.bundle.Pp * 1e3)
z_up = max(lanes)
tp = MECH["pp_t"]
x_ch0 = -(MECH["fl_t"] + MECH["ch_len"] + MECH["fl_t"])
comp = cyl_x(Ri, x_ch0, 0).intersect(box(x_ch0, 0, -Ri, -tp / 2, z_up + tp / 2, Ri))
x_tn = -MECH["fl_t"] - MECH["ch_len"] / 2
r_n = MECH["tube_noz"]["id"] / 2
nz = cyl_z(r_n, 0, MECH["noz_reach"], x_tn, -MECH["tube_noz_offset"]).cut(cyl_x(Ri, x_ch0, 0))
p1 = [(y, z) for (y, z), pid in zip(xy, des.bundle.pass_id) if pid == 1]
stubs = [cyl_x(di / 2, -0.01, 10 * di, y, z) for y, z in p1]
E = comp.fuse(nz).fuse(*stubs).clean()
save(E, "E_channel_pass1.step")

# ---------------- inputs.json ------------------------------------------------------------------
Ts = np.linspace(10, 50, 9)
water = [dict(T_C=float(t), **{k: getattr(P.water_T(t), k) for k in ("rho", "cp", "mu", "k")}) for t in Ts]
inputs = dict(
    units="SI (geometry files in mm)",
    brine=dict(rho=1025.0, cp=3900.0, mu=0.002, k=0.6, T_in_C=80.0),
    water_table=water,
    tube=dict(Di_m=des.di, Do_m=des.do, m_total_kg_s=c["m_hot"], v_mean=c["v_tube"],
              v_pass=res["v_tube_per_pass"], Re=c["Re_tube"], h_engine=c["h_tube"], f_petukhov=(0.790 * math.log(c["Re_tube"]) - 1.64) ** -2,
              wall_heat_flux_W_m2=-c["Q_kW"] * 1e3 / (des.area * des.di / des.do)),
    bank=dict(Pt_m=des.Pt, do_m=des.do, layout_deg=30, sL_m=sL / 1e3, G_kg_m2s=10 / des.bd_geom().Sm,
              Re=c["Re_shell"], j_ideal=0.009349, f_ideal=0.1251, h_ideal_engine=c["h_shell_ideal"], T_wall_C=40.0),
    shell=dict(m_half_kg_s=5.0, T_in_C=10.0, porosity=1 - math.pi / 4 * do ** 2 / (Pt ** 2 * math.sin(math.pi / 3)),
               a_v_m2_m3=math.pi * des.do / (des.Pt ** 2 * math.sin(math.pi / 3)),
               C2_cross_per_m=2 * (2 * 0.1251 / (sL / 1e3)) * (Pt / (Pt - do)) ** 2,
               C2_axial_per_m=None, J=dict(Jc=c["Jc"], Jl=c["Jl"], Jb=c["Jb"], Js=c["Js"])),
    channel=dict(m_kg_s=c["m_hot"], T_in_C=80.0, tubes_in_pass1=len(p1)),
)
eps = inputs["shell"]["porosity"]
Dh = 4 * eps / inputs["shell"]["a_v_m2_m3"]
inputs["shell"]["Dh_axial_m"] = Dh
inputs["shell"]["C2_axial_per_m"] = 0.03 / (Dh * eps ** 2)
json.dump(inputs, open(ROOT / "cfd/inputs.json", "w"), indent=2)
print("inputs.json")
