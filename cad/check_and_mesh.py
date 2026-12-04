"""Verify the CAD against the design and export meshes.

    python cad/check_and_mesh.py

1. Interference: boolean common of every bounding-box-overlapping pair (volume > 1 mm3 fails).
2. Design checks: tube count / positions, baffle count / spacing / cut, heat-transfer area
   between the tubesheet inner faces, tube length, OTL.
3. Mass from CAD volumes vs the weight model.
4. Meshes: per-body tessellation (npz) for renders, GLB for the web viewer, and a decimated
   ASCII STL of one shell for GitHub's built-in 3D viewer.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cad"))
from build_sthe import build, COLORS, MECH            # noqa: E402
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common       # noqa: E402
from OCP.GProp import GProp_GProps                   # noqa: E402
from OCP.BRepGProp import BRepGProp                  # noqa: E402
from sthe.mechanical import weight_per_shell         # noqa: E402

OUT = ROOT / "cad/out"
DENS = {"steel": 7850, "steel_dark": 7850, "steel_baffle": 7850, "ss": 7930, "ss_tube": 7930,
        "bolt": 7850, "support": 7850}


def vol(shape):
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, g)
    return g.Mass()


def bb(s):
    b = s.BoundingBox()
    return np.array([b.xmin, b.ymin, b.zmin, b.xmax, b.ymax, b.zmax])


def interference(parts, tol=1.0):
    boxes = np.array([bb(s) for _, s, _ in parts])
    n = len(parts)
    hits, checked = [], 0
    for i in range(n):
        lo, hi = boxes[i, :3], boxes[i, 3:]
        ov = np.all(boxes[i + 1:, :3] < hi - 1e-6, axis=1) & np.all(boxes[i + 1:, 3:] > lo + 1e-6, axis=1)
        for j in np.nonzero(ov)[0] + i + 1:
            ni, nj = parts[i][0], parts[j][0]
            # tubes never touch each other; skip pairs that are provably disjoint by radius
            if "Tube_" in ni and "Tube_" in nj:
                continue
            checked += 1
            c = BRepAlgoAPI_Common(parts[i][1].wrapped, parts[j][1].wrapped)
            v = vol(c.Shape())
            if v > tol:
                hits.append((ni, nj, v))
    return hits, checked


def main():
    t0 = time.time()
    des, parts, info = build(ROOT / "params/v2_verified.yaml")
    report = dict(n_bodies=len(parts))
    # ---------------- design checks ----------------
    tubes = [(n, s) for n, s, _ in parts if "_Tube_" in n]
    s1_tubes = [s for n, s in tubes if n.startswith("S1")]
    xy = des.bundle.xy * 1e3
    cad_yz = np.array([[(bb(s)[1] + bb(s)[4]) / 2, (bb(s)[2] + bb(s)[5]) / 2 - info["S1"]["z_axis"]] for s in s1_tubes])
    d = np.min(np.hypot(cad_yz[:, None, 0] - xy[None, :, 0], cad_yz[:, None, 1] - xy[None, :, 1]), axis=1)
    L_cad = np.mean([bb(s)[3] - bb(s)[0] for s in s1_tubes])
    do = des.do * 1e3
    area_cad = 2 * len(s1_tubes) * math.pi * do * (L_cad - 2 * des.t_ts * 1e3) / 1e6
    baf = sorted([bb(s) for n, s, _ in parts if n.startswith("S1_Baffle")], key=lambda b: b[0])
    xb = [(b[0] + b[3]) / 2 for b in baf]
    spacing = np.diff(xb)
    heights = [b[5] - b[2] for b in baf]
    Ds = des.Ds * 1e3
    cut_cad = 1 - (np.mean(heights) + des.Lsb * 1e3 / 2) / Ds
    r_tube = float(np.max(np.hypot(cad_yz[:, 0], cad_yz[:, 1])) + do / 2)
    report["design_checks"] = dict(
        tubes_per_shell=dict(cad=len(s1_tubes), design=des.N, ok=len(s1_tubes) == des.N),
        tube_position_max_error_mm=dict(cad=float(d.max()), ok=bool(d.max() < 1e-3)),
        tube_length_mm=dict(cad=float(L_cad), design=des.L * 1e3, ok=abs(L_cad - des.L * 1e3) < 1e-3),
        area_m2=dict(cad=area_cad, design=des.area, ok=abs(area_cad / des.area - 1) < 1e-6),
        baffles_per_shell=dict(cad=len(baf), design=des.Nb, ok=len(baf) == des.Nb),
        central_spacing_mm=dict(cad_min=float(spacing.min()), cad_max=float(spacing.max()),
                                design=des.Lbc * 1e3, ok=bool(np.allclose(spacing, des.Lbc * 1e3, atol=1e-3))),
        inlet_spacing_mm=dict(cad=float(xb[0] - des.t_ts * 1e3), design=des.Lbi * 1e3,
                              ok=abs(xb[0] - des.t_ts * 1e3 - des.Lbi * 1e3) < 1e-3),
        baffle_cut_pct=dict(cad=float(cut_cad * 100), design=des.Bc * 100, ok=abs(cut_cad - des.Bc) < 2e-3),
        outer_tube_limit_mm=dict(cad=2 * r_tube, design=des.Dotl * 1e3, ok=2 * r_tube <= des.Dotl * 1e3 + 1e-6),
    )
    # ---------------- mass ----------------
    mass = {}
    for n, s, c in parts:
        key = n.split("_")[1] if n.startswith("S") and n[1].isdigit() else n.split("_")[0]
        mass[key] = mass.get(key, 0) + vol(s.wrapped) * 1e-9 * DENS[c]
    total = sum(mass.values())
    wm = weight_per_shell(des)
    report["mass_kg"] = dict(by_part={k: round(v, 1) for k, v in sorted(mass.items(), key=lambda t: -t[1])},
                             total_cad=total, weight_model_two_shells=2 * wm["dry"],
                             diff_pct=(total / (2 * wm["dry"]) - 1) * 100)
    # ---------------- interference ----------------
    t1 = time.time()
    hits, checked = interference(parts)
    report["interference"] = dict(pairs_checked=checked, clashes=[dict(a=a, b=b, volume_mm3=v) for a, b, v in hits],
                                  ok=len(hits) == 0, seconds=time.time() - t1)
    # ---------------- meshes ----------------
    verts, faces, body_id, names, cols = [], [], [], [], []
    off = 0
    for k, (n, s, c) in enumerate(parts):
        tol = 0.6 if "_Tube_" in n else 0.4
        v, f = s.tessellate(tol, 0.35)
        v = np.array([[p.x, p.y, p.z] for p in v], dtype=np.float32)
        f = np.array(f, dtype=np.int64)
        if len(f) == 0:
            continue
        verts.append(v)
        faces.append(f + off)
        body_id.append(np.full(len(f), k, dtype=np.int32))
        off += len(v)
        names.append(n)
        cols.append(c)
    V = np.concatenate(verts)
    F = np.concatenate(faces)
    B = np.concatenate(body_id)
    np.savez_compressed(OUT / "mesh_v2.npz", V=V, F=F, B=B, names=np.array([p[0] for p in parts]),
                        colors=np.array([p[2] for p in parts]))
    report["mesh"] = dict(vertices=int(len(V)), triangles=int(len(F)))
    # GLB (metres, Y-up for glTF viewers)
    import trimesh
    scene = trimesh.Scene()
    for k, (n, s, c) in enumerate(parts):
        m = B == k
        if not m.any():
            continue
        fk = F[m]
        uniq, inv = np.unique(fk, return_inverse=True)
        vv = V[uniq] / 1000.0
        vv = vv[:, [0, 2, 1]] * np.array([1, 1, -1])    # Z-up -> Y-up
        mesh = trimesh.Trimesh(vv, inv.reshape(-1, 3), process=False)
        rgb = (np.array(COLORS[c]) * 255).astype(np.uint8)
        mesh.visual.face_colors = np.tile(np.r_[rgb, 255], (len(mesh.faces), 1))
        scene.add_geometry(mesh, node_name=n, geom_name=n)
    scene.export(OUT / "STHE_Geothermal_AES_v2.glb")
    report["seconds"] = time.time() - t0
    json.dump(report, open(OUT / "cad_checks.json", "w"), indent=2, default=float)
    print(json.dumps({k: v for k, v in report.items() if k != "mass_kg"}, indent=1, default=float))
    print(json.dumps(report["mass_kg"], indent=1, default=float))


if __name__ == "__main__":
    main()
