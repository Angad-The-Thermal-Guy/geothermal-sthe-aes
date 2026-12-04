"""Parametric CAD of the two-shell TEMA AES exchanger, built from params/*.yaml with CadQuery.

    python cad/build_sthe.py --design params/v2_verified.yaml --out cad/out

Every dimension that matters for the thermal rating (tube count and positions, pitch, layout,
pass lanes, OTL, baffle cut / spacing / count / clearances, tube length, tubesheets) comes from
the same `sthe` objects the rating engine uses, so CAD and calculation cannot drift apart.
Mechanical sizes not in the rating (flanges, covers, saddles, studs) follow TEMA / ASME B16.5
practice for an 18 in, class 150 (517 kPa) exchanger and are listed in MECH below.

Frame: X = exchanger axis (stationary tubesheet front face at X = 0), Y = horizontal, Z = up.
Shell 1 (hot end) sits on top of shell 2; both are counter-current in series:
  water : enters shell 2 rear-bottom -> leaves shell 2 front-top -> shell 1 front-bottom -> leaves shell 1 rear-top
  brine : enters shell 1 channel top -> 6 passes -> channel bottom -> shell 2 channel top -> 6 passes -> out bottom
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import cadquery as cq
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sthe.rating import design_from_yaml          # noqa: E402

# ----------------------------------------------------------------------------- mechanical sizes (mm)
MECH = dict(
    t_shell=9.525,          # NPS 18 STD pipe (TEMA C min 7.94, UG-27 needs 2.6 incl. CA)
    fl_od=580.0, fl_t=38.0, bolt_bc=535.0, bolt_d=22.0, bolt_hole=25.0, n_bolts=20,
    nut_af=36.0, nut_t=22.0,
    ch_len=300.0,           # channel barrel length between flanges
    cover_t=25.0,           # flat channel cover (UG-34 screen ~ 17 mm + CA)
    pp_t=9.525,             # pass-partition plate (TEMA CS minimum for < 24 in)
    noz_reach=400.0,        # axis to nozzle flange face (= half the shell axis spacing)
    shell_noz=dict(od=219.1, id=193.68, fl_od=343.0, fl_t=29.0),   # NPS 8 sch 80, class 150
    tube_noz=dict(od=168.3, id=146.33, fl_od=279.0, fl_t=25.0),    # NPS 6 sch 80, class 150
    tube_noz_offset=100.0,  # hillside offset of channel nozzles from the vertical partition
    ft_rim=7.0,             # floating tubesheet rim outside the tube field (gasket seat)
    split_ring_t=38.0, fh_od_gap=2.0, fh_flange_t=38.0, fh_head_t=8.0,
    fh_bolt_d=8.0, fh_bolt_hole=9.0, fh_n_bolts=24, fh_head_d=13.0, fh_cbore_d=14.0, fh_cbore_depth=9.0,
    fh_thread_skip=8.0,     # M8 socket-head cap screws, 30 mm thread engagement in the split ring
    rear_flange_gap=36.0,   # floating-head flange to shell rear flange
    shell_cover_len=250.0,
    tie_rod_r=205.0, tie_rod_z=(0.0, 60.0, -60.0), sleeve_od=19.05,
    strip_z=(30.0, -30.0), strip_h=9.5, strip_r=(199.0, 211.0),
    saddle_x=(0.2, 0.8), saddle_w=200.0, saddle_web=16.0, saddle_base=25.0, saddle_half_y=230.0,
    axis_low=600.0, axis_spacing=800.0,
)


# ----------------------------------------------------------------------------- primitives
X = cq.Vector(1, 0, 0)
Z = cq.Vector(0, 0, 1)


def cyl_x(r, x0, x1, y=0.0, z=0.0):
    return cq.Solid.makeCylinder(r, x1 - x0, cq.Vector(x0, y, z), X)


def ring_x(ro, ri, x0, x1, y=0.0, z=0.0):
    return cyl_x(ro, x0, x1, y, z).cut(cyl_x(ri, x0, x1, y, z))


def cyl_z(r, z0, z1, x=0.0, y=0.0):
    return cq.Solid.makeCylinder(r, z1 - z0, cq.Vector(x, y, z0), Z)


def box(x0, x1, y0, y1, z0, z1):
    return cq.Solid.makeBox(x1 - x0, y1 - y0, z1 - z0, cq.Vector(x0, y0, z0))


def compound(solids):
    return cq.Compound.makeCompound(list(solids))


def bolt_points(n, r, phase=0.5):
    return [(r * math.cos(2 * math.pi * (i + phase) / n), r * math.sin(2 * math.pi * (i + phase) / n))
            for i in range(n)]


def holes_x(solid, pts_yz, d, x0, x1):
    return solid.cut(compound(cyl_x(d / 2, x0 - 1, x1 + 1, y, z) for y, z in pts_yz))


def hex_nut_x(af, t, x0, y, z):
    sk = cq.Workplane("YZ", origin=(x0, y, z)).polygon(6, af / math.cos(math.pi / 6)).extrude(t)
    return sk.val()


def stud(d, x0, x1, y, z, af, t):
    s = cyl_x(d / 2, x0 - t, x1 + t, y, z)
    s = s.fuse(hex_nut_x(af, t, x0 - t, y, z)).fuse(hex_nut_x(af, t, x1, y, z))
    return s.clean()


def ellipsoidal_head(ri, t, x0):
    """2:1 ellipsoidal head, inner radius ri, starting at x0, bulging to +X."""
    m_o = cq.Matrix([[0.5, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    outer = cq.Solid.makeSphere(ri + t, angleDegrees1=-90, angleDegrees2=90).transformGeometry(m_o)
    inner = cq.Solid.makeSphere(ri, angleDegrees1=-90, angleDegrees2=90).transformGeometry(m_o)
    head = outer.cut(inner).intersect(box(0, ri, -ri - t, ri + t, -ri - t, ri + t))
    return head.translate(cq.Vector(x0, 0, 0))


def nozzle_z(spec, x, y, z_axis, up, reach):
    """Vertical nozzle (pipe + weld-neck flange) at (x, y), pointing up (+1) or down (-1).
    Returns (outer solid from the axis to the flange face, bore solid)."""
    r_o, r_i = spec["od"] / 2, spec["id"] / 2
    z_face = z_axis + up * reach
    z_fl = z_face - up * spec["fl_t"]
    lo, hi = sorted((z_axis, z_fl))
    pipe = cyl_z(r_o, lo, hi, x, y)
    flo, fhi = sorted((z_fl, z_face))
    fl = cyl_z(spec["fl_od"] / 2, flo, fhi, x, y)
    blo, bhi = sorted((z_axis, z_face))
    bore = cyl_z(r_i, blo - 1, bhi + 1, x, y) if up < 0 else cyl_z(r_i, blo, bhi + 1, x, y)
    return pipe.fuse(fl), bore


# ----------------------------------------------------------------------------- the exchanger
def lane_centres(yrows, Pp):
    ys = sorted(set(round(v, 6) for v in yrows))
    out = []
    for a, b in zip(ys[:-1], ys[1:]):
        if b - a > 1.2 * Pp:
            out.append((a + b) / 2)
    return out


def build_shell(des, tag, z_axis, top_shell: bool, mech=MECH):
    """One AES shell with its bundle. Returns list of (name, solid, colour)."""
    M = mech
    parts = []
    Ds = des.Ds * 1e3
    Ri = Ds / 2
    Ro = Ri + M["t_shell"]
    do = des.do * 1e3
    di = des.di * 1e3
    L = des.L * 1e3
    tts = des.t_ts * 1e3
    xy = des.bundle.xy * 1e3                       # (y, z) in the tubesheet plane
    Pp = des.bundle.Pp * 1e3
    lanes = lane_centres(xy[:, 1], Pp)            # z of horizontal lanes (6 passes -> 2)
    assert len(lanes) == 2, lanes
    z_lo, z_up = min(lanes), max(lanes)
    zc = lambda z: z + z_axis
    pts = [(y, zc(z)) for y, z in xy]
    fl_od, fl_t = M["fl_od"], M["fl_t"]
    bolt_pts = [(y, zc(z)) for y, z in bolt_points(M["n_bolts"], M["bolt_bc"] / 2)]

    # --- channel (TEMA A) + tube-side nozzles --------------------------------------------
    x_ch0 = -(fl_t + M["ch_len"] + fl_t)          # cover-side face of the cover flange
    ch = ring_x(Ro, Ri, -fl_t - M["ch_len"], -fl_t, 0, z_axis)
    ch = ch.fuse(ring_x(fl_od / 2, Ri, -fl_t, 0, 0, z_axis))
    ch = ch.fuse(ring_x(fl_od / 2, Ri, x_ch0, x_ch0 + fl_t, 0, z_axis))
    x_tn = -fl_t - M["ch_len"] / 2
    off = M["tube_noz_offset"]
    # shell 1: in = top at -Y, out = bottom at +Y ; shell 2 mirrored: in = top at +Y, out = bottom at -Y
    y_in, y_out = (-off, off) if top_shell else (off, -off)
    bores = []
    for y, up in ((y_in, +1), (y_out, -1)):
        o, b = nozzle_z(M["tube_noz"], x_tn, y, z_axis, up, M["noz_reach"])
        ch = ch.fuse(o)
        bores.append(b)
    ch = ch.cut(cyl_x(Ri, x_ch0 - 1, 1, 0, z_axis)).cut(compound(bores))
    ch = holes_x(ch, bolt_pts, M["bolt_hole"], -fl_t, 0)
    ch = holes_x(ch, bolt_pts, M["bolt_hole"], x_ch0, x_ch0 + fl_t)
    parts.append((f"{tag}_Channel", ch.clean(), "steel"))

    cover = holes_x(cyl_x(fl_od / 2, x_ch0 - M["cover_t"], x_ch0, 0, z_axis), bolt_pts,
                    M["bolt_hole"], x_ch0 - M["cover_t"], x_ch0)
    parts.append((f"{tag}_ChannelCover", cover, "steel"))

    # channel pass partitions: vertical full height + one horizontal plate on each side
    tp = M["pp_t"]
    inside = cyl_x(Ri, x_ch0, 0, 0, z_axis)
    pp = box(x_ch0, 0, -tp / 2, tp / 2, zc(-Ri), zc(Ri))
    # shell 1: pass1 = top-left (-Y). Channel compartments: [1] | [2,3] | [4,5] | [6]
    left_z, right_z = (z_up, z_lo) if top_shell else (z_lo, z_up)
    sgn = -1 if top_shell else 1
    pp = pp.fuse(box(x_ch0, 0, min(0, sgn * Ri), max(0, sgn * Ri), zc(left_z - tp / 2), zc(left_z + tp / 2)))
    pp = pp.fuse(box(x_ch0, 0, min(0, -sgn * Ri), max(0, -sgn * Ri), zc(right_z - tp / 2), zc(right_z + tp / 2)))
    pp = pp.intersect(inside).clean()
    parts.append((f"{tag}_ChannelPassPartitions", pp, "steel_dark"))

    # --- stationary tubesheet -----------------------------------------------------------
    ts = cyl_x(fl_od / 2, 0, tts, 0, z_axis)
    ts = holes_x(ts, pts, do, 0, tts)
    ts = holes_x(ts, bolt_pts, M["bolt_hole"], 0, tts)
    parts.append((f"{tag}_StationaryTubesheet", ts, "ss"))

    # --- tubes ----------------------------------------------------------------------------
    tubes = [ring_x(do / 2, di / 2, 0, L, y, z) for y, z in pts]
    for i, t in enumerate(tubes):
        parts.append((f"{tag}_Tube_{i+1:03d}", t, "ss_tube"))

    # --- shell + shell nozzles ------------------------------------------------------------
    x_s0 = tts + fl_t                               # shell barrel start (after front flange)
    x_fh = L + M["fh_flange_t"]                     # end of floating-head flange
    x_rear = x_fh + M["rear_flange_gap"]           # shell rear flange face (inner side)
    sh = ring_x(Ro, Ri, x_s0, x_rear, 0, z_axis)
    sh = sh.fuse(ring_x(fl_od / 2, Ri, tts, x_s0, 0, z_axis))
    sh = sh.fuse(ring_x(fl_od / 2, Ri, x_rear, x_rear + fl_t, 0, z_axis))
    x_b0 = tts + des.Lbi * 1e3
    xb = [x_b0 + k * des.Lbc * 1e3 for k in range(des.Nb)]
    x_noz_front = (tts + xb[0]) / 2
    x_noz_rear = (xb[-1] + (L - tts)) / 2
    # water: shell 2 in rear-bottom, out front-top ; shell 1 in front-bottom, out rear-top
    noz = [(x_noz_front, +1), (x_noz_rear, -1)] if not top_shell else [(x_noz_front, -1), (x_noz_rear, +1)]
    bores = []
    for x, up in noz:
        o, b = nozzle_z(M["shell_noz"], x, 0.0, z_axis, up, M["noz_reach"])
        sh = sh.fuse(o)
        bores.append(b)
    sh = sh.cut(cyl_x(Ri, tts - 1, x_rear + fl_t + 1, 0, z_axis)).cut(compound(bores))
    sh = holes_x(sh, bolt_pts, M["bolt_hole"], tts, x_s0)
    sh = holes_x(sh, bolt_pts, M["bolt_hole"], x_rear, x_rear + fl_t)
    parts.append((f"{tag}_Shell", sh.clean(), "steel"))

    # --- baffles (single segmental, alternating horizontal cuts) -------------------------
    Db = Ds - des.Lsb * 1e3
    cut_h = des.Bc * Ds
    tb = des.t_baffle * 1e3
    hole = do + des.Ltb * 1e3
    tr_pts = []
    for zr in M["tie_rod_z"]:
        yr = math.sqrt(M["tie_rod_r"] ** 2 - zr ** 2)
        tr_pts += [(yr, zc(zr)), (-yr, zc(zr))]
    strips = []
    for zs in M["strip_z"]:
        for s in (+1, -1):
            y0, y1 = sorted((s * M["strip_r"][0], s * M["strip_r"][1]))
            strips.append(box(xb[0] - tb / 2, xb[-1] + tb / 2, y0, y1,
                              zc(zs - M["strip_h"] / 2), zc(zs + M["strip_h"] / 2)))
    strip_c = compound(strips)
    first_top = top_shell        # shell 1: first baffle window at top (inlet at bottom)
    for k, x in enumerate(xb):
        disc = cyl_x(Db / 2, x - tb / 2, x + tb / 2, 0, z_axis)
        window_top = (k % 2 == 0) == first_top
        if window_top:
            win = box(x - tb, x + tb, -Db, Db, zc(Ri - cut_h), zc(Ri + 50))
        else:
            win = box(x - tb, x + tb, -Db, Db, zc(-Ri - 50), zc(-Ri + cut_h))
        bf = disc.cut(win)
        bf = holes_x(bf, pts, hole, x - tb / 2, x + tb / 2)
        bf = holes_x(bf, tr_pts, 10.3, x - tb / 2, x + tb / 2)
        bf = bf.cut(strip_c)
        parts.append((f"{tag}_Baffle_{k+1:02d}", bf.clean(), "steel_baffle"))

    # --- tie rods with spacer sleeves -----------------------------------------------------
    stations = [tts] + [v for x in xb for v in (x - tb / 2, x + tb / 2)]
    for i, (y, z) in enumerate(tr_pts):
        rod = cyl_x(9.525 / 2, tts, xb[-1] + tb / 2, y, z)
        for a, b in zip(stations[0::2], stations[1::2]):
            rod = rod.fuse(ring_x(M["sleeve_od"] / 2, 9.525 / 2, a, b, y, z))
        parts.append((f"{tag}_TieRod_{i+1}", rod.clean(), "steel_dark"))
    for i, s in enumerate(strips):
        parts.append((f"{tag}_SealingStrip_{i+1}", s, "steel_dark"))

    # --- floating head (TEMA S): floating tubesheet, split backing ring, cover ------------
    # Radial stack between the outer tubes and the shell wall (~22 mm for an S head):
    # tube field -> gasket seat on the floating tubesheet -> M8 cap screws (recessed in
    # counterbores of the cover flange, threaded into the split ring) -> 2 mm to the shell.
    r_tube_max = float(np.max(np.hypot(xy[:, 0], xy[:, 1]))) + do / 2
    ft_r = r_tube_max + M["ft_rim"]
    fh_r = Ri - M["fh_od_gap"]
    fh_ri = r_tube_max + 1.5                       # cover bore clears every tube end
    ring_ri = (r_tube_max + ft_r) / 2 + 0.5        # split ring bears on the tubesheet rim
    fh_bc = ft_r + M["fh_bolt_hole"] / 2 + 0.5
    fh_bolt_pts = [(y, zc(z)) for y, z in bolt_points(M["fh_n_bolts"], fh_bc)]
    ft = cyl_x(ft_r, L - tts, L, 0, z_axis)
    ft = holes_x(ft, pts, do, L - tts, L)
    parts.append((f"{tag}_FloatingTubesheet", ft, "ss"))
    x_sr0 = L - tts - M["split_ring_t"]
    for half, (z0, z1) in (("A", (0.5, fh_r + 1)), ("B", (-fh_r - 1, -0.5))):
        sr = ring_x(fh_r, ring_ri, x_sr0, L - tts, 0, z_axis).intersect(
            box(x_sr0 - 1, L, -fh_r - 1, fh_r + 1, zc(z0), zc(z1)))
        sr = sr.cut(compound(cyl_x(M["fh_bolt_d"] / 2, x_sr0 + M["fh_thread_skip"], L - tts + 1, y, z)
                             for y, z in fh_bolt_pts))      # blind tapped holes
        parts.append((f"{tag}_SplitBackingRing_{half}", sr.clean(), "steel"))
    fhf = ring_x(fh_r, fh_ri, L, x_fh, 0, z_axis)
    fhf = holes_x(fhf, fh_bolt_pts, M["fh_bolt_hole"], L, x_fh)
    fhf = fhf.cut(compound(cyl_x(M["fh_cbore_d"] / 2, x_fh - M["fh_cbore_depth"], x_fh + 1, y, z)
                           for y, z in fh_bolt_pts))
    head = ellipsoidal_head(fh_ri, M["fh_head_t"], x_fh).translate(cq.Vector(0, 0, z_axis))
    parts.append((f"{tag}_FloatingHeadCover", fhf.fuse(head).clean(), "steel"))
    m_in = cq.Matrix([[0.5, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    cav = cq.Solid.makeSphere(fh_ri, angleDegrees1=-90, angleDegrees2=90).transformGeometry(m_in) \
        .intersect(box(0, fh_ri, -fh_ri, fh_ri, -fh_ri, fh_ri)).translate(cq.Vector(x_fh, 0, z_axis))
    fh_cavity = cyl_x(fh_ri, L, x_fh, 0, z_axis).fuse(cav)
    fpp = compound([box(L, x_fh + fh_ri, -fh_ri, fh_ri, zc(z - tp / 2), zc(z + tp / 2)) for z in (z_lo, z_up)])
    parts.append((f"{tag}_FloatingHeadPassPartitions", fpp.intersect(fh_cavity).clean(), "steel_dark"))
    for i, (y, z) in enumerate(fh_bolt_pts):
        head_x0 = x_fh - M["fh_cbore_depth"] + 1.0
        sc = cyl_x(M["fh_bolt_d"] / 2, x_sr0 + M["fh_thread_skip"], head_x0, y, z)
        sc = sc.fuse(cyl_x(M["fh_head_d"] / 2, head_x0, x_fh - 1.0, y, z)).clean()
        parts.append((f"{tag}_FH_CapScrew_{i+1:02d}", sc, "bolt"))

    # --- shell cover (TEMA S) ------------------------------------------------------------
    x_sc0 = x_rear + fl_t
    scv = ring_x(fl_od / 2, Ri, x_sc0, x_sc0 + fl_t, 0, z_axis)
    scv = scv.fuse(ring_x(Ro, Ri, x_sc0 + fl_t, x_sc0 + fl_t + M["shell_cover_len"], 0, z_axis))
    scv = scv.fuse(ellipsoidal_head(Ri, M["t_shell"], x_sc0 + fl_t + M["shell_cover_len"])
                   .translate(cq.Vector(0, 0, z_axis)))
    scv = holes_x(scv, bolt_pts, M["bolt_hole"], x_sc0, x_sc0 + fl_t)
    parts.append((f"{tag}_ShellCover", scv.clean(), "steel"))

    # --- main flange studs ------------------------------------------------------------------
    joints = [("ChannelCover", x_ch0 - M["cover_t"], x_ch0 + fl_t),
              ("FrontGirth", -fl_t, x_s0),
              ("RearGirth", x_rear, x_sc0 + fl_t)]
    for jn, a, b in joints:
        for i, (y, z) in enumerate(bolt_pts):
            parts.append((f"{tag}_{jn}_Stud_{i+1:02d}", stud(M["bolt_d"], a, b, y, z, M["nut_af"], M["nut_t"]), "bolt"))
    info = dict(x_baffles=xb, x_noz_front=x_noz_front, x_noz_rear=x_noz_rear, x_tube_noz=x_tn,
                x_end=x_sc0 + fl_t + M["shell_cover_len"] + Ri / 2 + M["t_shell"] / 2, x_front=x_ch0 - M["cover_t"],
                z_axis=z_axis, lanes=[z_lo, z_up], Ro=Ro, Ri=Ri, tie_rods=tr_pts)
    return parts, info


def build_supports(des, info_low, info_up, mech=MECH):
    M = mech
    parts = []
    L = des.L * 1e3
    Ro = info_low["Ro"]
    z0, z1 = info_low["z_axis"], info_up["z_axis"]
    for i, f in enumerate(M["saddle_x"]):
        xc = f * L
        w = M["saddle_w"]
        base = box(xc - w / 2, xc + w / 2, -M["saddle_half_y"] - 30, M["saddle_half_y"] + 30, 0, M["saddle_base"])
        web = box(xc - M["saddle_web"] / 2, xc + M["saddle_web"] / 2, -M["saddle_half_y"], M["saddle_half_y"],
                  M["saddle_base"], z0)
        ribs = [box(xc + s * (w / 2 - M["saddle_web"]) - M["saddle_web"] / 2,
                    xc + s * (w / 2 - M["saddle_web"]) + M["saddle_web"] / 2,
                    -M["saddle_half_y"], M["saddle_half_y"], M["saddle_base"], z0) for s in (-1, 1)]
        wear = box(xc - w / 2, xc + w / 2, -M["saddle_half_y"], M["saddle_half_y"], z0 - Ro - 12, z0)
        s = base.fuse(web).fuse(*ribs).fuse(wear).cut(cyl_x(Ro, xc - w, xc + w, 0, z0)).clean()
        parts.append((f"Saddle_{i+1}", s, "support"))
        st = box(xc - w / 2, xc + w / 2, -M["saddle_half_y"] + 40, M["saddle_half_y"] - 40, z0, z1)
        st = st.cut(cyl_x(Ro, xc - w, xc + w, 0, z0)).cut(cyl_x(Ro, xc - w, xc + w, 0, z1))
        st = st.cut(box(xc - w / 2 + 16, xc + w / 2 - 16, -M["saddle_half_y"], M["saddle_half_y"],
                        z0 + Ro + 20, z1 - Ro - 20)).clean()
        parts.append((f"StackingSupport_{i+1}", st, "support"))
    return parts


COLORS = {
    "steel": (0.62, 0.64, 0.67), "steel_dark": (0.40, 0.42, 0.45), "steel_baffle": (0.80, 0.55, 0.25),
    "ss": (0.82, 0.84, 0.86), "ss_tube": (0.86, 0.80, 0.62), "bolt": (0.25, 0.25, 0.27),
    "support": (0.20, 0.36, 0.55),
}


def build(design_yaml, mech=MECH):
    des = design_from_yaml(design_yaml)
    z_low = mech["axis_low"]
    z_up = z_low + mech["axis_spacing"]
    p1, i1 = build_shell(des, "S1", z_up, top_shell=True, mech=mech)
    p2, i2 = build_shell(des, "S2", z_low, top_shell=False, mech=mech)
    sup = build_supports(des, i2, i1, mech=mech)
    return des, p1 + p2 + sup, dict(S1=i1, S2=i2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", default=str(ROOT / "params/v2_verified.yaml"))
    ap.add_argument("--out", default=str(ROOT / "cad/out"))
    ap.add_argument("--name", default="STHE_Geothermal_AES_v2")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    des, parts, info = build(a.design)
    asm = cq.Assembly(name=a.name)
    for name, solid, col in parts:
        asm.add(solid, name=name, color=cq.Color(*COLORS[col]))
    asm.save(str(out / f"{a.name}.step"), exportType="STEP")
    manifest = [dict(name=n, colour=c, volume_mm3=s.Volume(),
                     bbox=[s.BoundingBox().xmin, s.BoundingBox().ymin, s.BoundingBox().zmin,
                           s.BoundingBox().xmax, s.BoundingBox().ymax, s.BoundingBox().zmax]) for n, s, c in parts]
    json.dump(dict(design=a.design, n_bodies=len(parts), mech=MECH, info=info, bodies=manifest),
              open(out / f"{a.name}_manifest.json", "w"), indent=1, default=float)
    print(f"{len(parts)} bodies -> {out}")
    return des, parts, info


if __name__ == "__main__":
    main()
