"""Renders, turntable GIF, web GLB and preview STL from cad/out/mesh_v2.npz.

    python scripts/render.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pyvista as pv

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cad"))
OUT = ROOT / "figures/renders"
OUT.mkdir(parents=True, exist_ok=True)
pv.OFF_SCREEN = True

D = np.load(ROOT / "cad/out/mesh_v2.npz", allow_pickle=True)
V, F, B, NAMES, COLS = D["V"], D["F"], D["B"], list(D["names"]), list(D["colors"])
COLOR = {"steel": "#9ea3a8", "steel_dark": "#5f656b", "steel_baffle": "#c98a3c", "ss": "#d3d6da",
         "ss_tube": "#dccb9a", "bolt": "#3a3b3e", "support": "#2f5d8a"}
MAN = json.load(open(ROOT / "cad/out/STHE_Geothermal_AES_v2_manifest.json"))
INFO = MAN["info"]


def body_mesh(k):
    m = B == k
    f = F[m]
    u, inv = np.unique(f, return_inverse=True)
    faces = np.hstack([np.full((len(f), 1), 3), inv.reshape(-1, 3)]).ravel()
    return pv.PolyData(V[u].astype(float), faces)


_cache = {}


def group_mesh(pred, offset=(0, 0, 0)):
    """Merge bodies selected by pred(name) into one mesh per colour."""
    out = {}
    for k, n in enumerate(NAMES):
        if not pred(n):
            continue
        if k not in _cache:
            _cache[k] = body_mesh(k)
        m = _cache[k]
        if offset != (0, 0, 0):
            m = m.translate(offset, inplace=False)
        out.setdefault(COLS[k], []).append(m)
    return {c: pv.merge(ms) for c, ms in out.items()}


def kind(n):
    p = n.split("_")
    return p[1] if p[0] in ("S1", "S2") else p[0]


def plotter(w=1800, h=1000):
    p = pv.Plotter(off_screen=True, window_size=(w, h), lighting="three lights")
    p.set_background("white")
    p.enable_anti_aliasing("ssaa")
    return p


def add(p, groups, opacity=1.0, smooth=True):
    for c, m in groups.items():
        p.add_mesh(m, color=COLOR[c], smooth_shading=smooth, specular=0.35, specular_power=20,
                   ambient=0.18, diffuse=0.8, opacity=opacity)


def cam(p, focal, direction, dist, up=(0, 0, 1), parallel=False, scale=None, fit=None):
    d = np.array(direction, float)
    d /= np.linalg.norm(d)
    p.camera.focal_point = focal
    p.camera.position = tuple(np.array(focal) + d * dist)
    p.camera.up = up
    if fit:
        p.reset_camera()
        p.camera.zoom(fit)
    if parallel:
        p.enable_parallel_projection()
        if scale:
            p.camera.parallel_scale = scale


ALL = lambda n: True
FOCAL = (2800, 0, 1000)


def hero():
    p = plotter()
    add(p, group_mesh(ALL))
    cam(p, FOCAL, (-0.85, -1.25, 0.62), 9000, fit=1.72)
    p.screenshot(OUT / "hero_iso.png")
    p.close()
    p = plotter()
    add(p, group_mesh(ALL))
    cam(p, FOCAL, (1.0, -1.1, 0.55), 9000, fit=1.72)
    p.screenshot(OUT / "rear_iso.png")
    p.close()


SHELLISH = ("Shell", "ShellCover", "Channel", "ChannelCover", "FloatingHeadCover", "Saddle", "StackingSupport",
            "SplitBackingRing")


def cutaway():
    """Half-section (y > 0 removed for the pressure envelope) showing the bundle."""
    p = plotter()
    for c, m in group_mesh(lambda n: kind(n) in SHELLISH).items():
        p.add_mesh(m.clip(normal=(0, 1, 0), origin=(0, 0, 0), invert=True), color=COLOR[c], smooth_shading=True,
                   specular=0.3, ambient=0.2)
    add(p, group_mesh(lambda n: kind(n) not in SHELLISH and "Stud" not in n and "CapScrew" not in n))
    cam(p, (2500, 0, 1000), (-0.55, 1.35, 0.55), 8200, fit=1.68)
    p.screenshot(OUT / "cutaway.png")
    p.close()


def exploded():
    """Shell 1 exploded along the axis / lifted shell."""
    p = plotter()
    groups = [
        (lambda n: n.startswith("S1_") and kind(n) == "ChannelCover", (-1300, 0, 0)),
        (lambda n: n.startswith("S1_") and "ChannelCover_Stud" in n, (-1300, 0, 0)),
        (lambda n: n.startswith("S1_") and kind(n) in ("Channel", "ChannelPassPartitions"), (-700, 0, 0)),
        (lambda n: n.startswith("S1_") and "FrontGirth_Stud" in n, (-700, 0, 0)),
        (lambda n: n.startswith("S1_") and kind(n) in ("Shell",), (0, 0, 900)),
        (lambda n: n.startswith("S1_") and kind(n) in ("FloatingHeadCover", "FloatingHeadPassPartitions") , (600, 0, 0)),
        (lambda n: n.startswith("S1_") and "CapScrew" in n, (600, 0, 0)),
        (lambda n: n.startswith("S1_") and (kind(n) == "ShellCover" or "RearGirth_Stud" in n), (1300, 0, 900)),
        (lambda n: n.startswith("S1_") and kind(n) in ("Tube", "Baffle", "TieRod", "SealingStrip", "StationaryTubesheet",
                                                        "FloatingTubesheet", "SplitBackingRing"), (0, 0, 0)),
    ]
    for pred, off in groups:
        add(p, group_mesh(pred, offset=(off[0], off[1], off[2] - INFO["S1"]["z_axis"])))
    cam(p, (2500, 0, 300), (-0.7, -1.3, 0.75), 9800, fit=1.8)
    p.screenshot(OUT / "exploded_shell1.png")
    p.close()


def channel_view():
    p = plotter(1400, 1000)
    sel = lambda n: n.startswith("S1_") and kind(n) not in ("ChannelCover",) and "ChannelCover_Stud" not in n \
        and kind(n) not in ("Saddle", "StackingSupport")
    add(p, group_mesh(sel))
    z = INFO["S1"]["z_axis"]
    cam(p, (250, 120, z + 60), (-1.0, -0.38, 0.30), 2600)
    p.screenshot(OUT / "channel_partitions.png")
    p.close()


def floating_head():
    p = plotter(1600, 1000)
    z = INFO["S1"]["z_axis"]
    sel = lambda n: n.startswith("S1_")
    for c, m in group_mesh(sel).items():
        m = m.clip_box(bounds=(4800, 6300, -400, 400, z - 450, z + 450), invert=False)
        m = m.clip(normal=(0, 1, 0), origin=(0, 0, 0), invert=True)
        if m.n_points:
            p.add_mesh(m, color=COLOR[c], smooth_shading=True, specular=0.3, ambient=0.22)
    cam(p, (5550, 0, z), (0.35, 1.0, 0.25), 1700)
    p.screenshot(OUT / "floating_head_section.png")
    p.close()


def bundle():
    p = plotter()
    sel = lambda n: n.startswith("S2_") and kind(n) in ("Tube", "Baffle", "TieRod", "SealingStrip", "StationaryTubesheet",
                                                        "FloatingTubesheet", "SplitBackingRing")
    add(p, group_mesh(sel, offset=(0, 0, -INFO["S2"]["z_axis"])))
    cam(p, (2700, 0, 0), (-0.75, -1.0, 0.45), 3300, fit=1.75)
    p.screenshot(OUT / "tube_bundle.png")
    p.close()


def flow_paths():
    """Side elevation with the counter-current series flow paths."""
    p = plotter(2000, 900)
    add(p, group_mesh(ALL), opacity=0.33)
    z1, z2 = INFO["S1"]["z_axis"], INFO["S2"]["z_axis"]
    xf, xr, xt = INFO["S1"]["x_noz_front"], INFO["S1"]["x_noz_rear"], INFO["S1"]["x_tube_noz"]
    y = -330
    water = [(xr, y, z2 - 520), (xr, y, z2), (xf, y, z2), (xf, y, z1), (xr, y, z1), (xr, y, z1 + 520)]
    brine = [(xt, y, z1 + 520), (xt, y, z1 + 110)]
    for zz, zc in ((z1, None), (z2, None)):
        lanes = [110, 55, 0, -55, -110]
        pts = []
        for i in range(6):
            zz_i = zz + 110 - i * 44
            a, b = (60, 5550) if i % 2 == 0 else (5550, 60)
            pts += [(a, y, zz_i), (b, y, zz_i)]
        if zz == z1:
            brine += pts + [(xt, y, z1 - 110), (xt, y, z2 + 110)]
        else:
            brine += pts + [(xt, y, z2 - 110), (xt, y, z2 - 520)]
    for path, col, w in ((water, "#257de0", 26), (brine, "#ec4647", 20)):
        line = pv.lines_from_points(np.array(path, float))
        p.add_mesh(line.tube(radius=w / 2), color=col, smooth_shading=True)
        for a, b in zip(path[:-1], path[1:]):
            a, b = np.array(a, float), np.array(b, float)
            if np.linalg.norm(b - a) > 300:
                mid = (a + b) / 2
                d = (b - a) / np.linalg.norm(b - a)
                p.add_mesh(pv.Cone(center=mid, direction=d, height=110, radius=45, resolution=24), color=col)
    p.add_point_labels([(xr, y - 50, z2 - 560), (xr, y - 50, z1 + 560), (xt, y - 50, z1 + 560), (xt, y - 50, z2 - 560)],
                       ["Water in 10 °C", "Water out 50 °C", "Brine in 80 °C", "Brine out 30 °C"],
                       font_size=26, point_size=1, shape_opacity=0.0, text_color="#191919", always_visible=True,
                       show_points=False)
    cam(p, (2850, 0, 1000), (0, -1, 0), 9000, parallel=True, scale=1560)
    p.screenshot(OUT / "flow_paths.png")
    p.close()


def turntable(frames=48):
    import imageio.v2 as imageio
    p = plotter(960, 540)
    add(p, group_mesh(ALL))
    imgs = []
    for i in range(frames):
        a = 2 * math.pi * i / frames
        cam(p, FOCAL, (math.cos(a + 3.6), math.sin(a + 3.6), 0.55), 7600)
        p.render()
        imgs.append(p.screenshot(return_img=True))
    p.close()
    imageio.mimsave(OUT / "turntable.gif", imgs, duration=0.09, loop=0)


def web_assets():
    """Decimated GLB (component groups) for the Pages viewer + preview STL for GitHub's viewer."""
    import trimesh
    scene = trimesh.Scene()
    kinds = sorted(set(kind(n) for n in NAMES))
    total = 0
    for kd in kinds:
        g = group_mesh(lambda n, kd=kd: kind(n) == kd)
        for c, m in g.items():
            m = m.triangulate()
            target = 0.8 if m.n_cells > 20000 else 0.5 if m.n_cells > 4000 else 0.0
            if target:
                m = m.decimate_pro(target, preserve_topology=True)
            fa = m.faces.reshape(-1, 4)[:, 1:]
            vv = m.points / 1000.0
            vv = vv[:, [0, 2, 1]] * np.array([1, 1, -1])
            tm = trimesh.Trimesh(vv, fa, process=False)
            rgb = np.array([int(COLOR[c][i:i + 2], 16) for i in (1, 3, 5)], np.uint8)
            tm.visual = trimesh.visual.ColorVisuals(tm, face_colors=np.tile(np.r_[rgb, 255], (len(fa), 1)))
            scene.add_geometry(tm, node_name=f"{kd}", geom_name=f"{kd}_{c}")
            total += len(fa)
    scene.export(ROOT / "docs/assets/sthe_v2.glb")
    # one shell for GitHub's STL viewer
    g = group_mesh(lambda n: n.startswith("S1_") and "Stud" not in n and "CapScrew" not in n)
    m = pv.merge(list(g.values())).triangulate().decimate(0.9)
    m.save(ROOT / "cad/STHE_v2_shell1_preview.stl", binary=True)
    return total, m.n_cells


if __name__ == "__main__":
    which = sys.argv[1:] or ["hero", "cutaway", "exploded", "channel_view", "floating_head", "bundle",
                             "flow_paths", "turntable", "web_assets"]
    for w in which:
        r = globals()[w]()
        print(w, r if r else "")
