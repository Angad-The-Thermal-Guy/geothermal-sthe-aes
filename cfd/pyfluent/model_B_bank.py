"""Model B - ideal staggered tube bank (30 deg, P/D = 1.25), streamwise periodic slab.

Mesh (Fluent Meshing, from cfd/geometry/B_tube_bank_periodic.step, mm):
  zones: periodic-in / periodic-out (y = 0 and y = 2 sL, made a translational periodic pair),
  side-left / side-right (x = +-Pt/2, symmetry), front / back (z faces, symmetry), tubes (walls).
  20 inflation layers, first cell 10 um, quad-dominant 2-D pattern swept one cell deep.

    python cfd/pyfluent/model_B_bank.py --mesh cfd/meshes/B_bank_medium.msh.h5

Outputs cfd/results/B_bank.csv: Re, j_cfd, f_cfd vs Taborek j_ideal, f_ideal (HEDH 3.3.2).
"""
import argparse
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from sthe.shellside import ideal_jf          # noqa: E402
from common import (INPUTS, launch, setv, common_physics, constant_fluid, set_zone_material, iterate,  # noqa: E402
                    residual_criteria, flux_report, compute, periodic_pressure_gradient)

K = INPUTS["bank"]
W30 = [r for r in INPUTS["water_table"] if abs(r["T_C"] - 30) < 1e-6][0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--Re", type=float, nargs="*", default=[2000, 4000, 6000, 9204, 13000, 20000])
    ap.add_argument("--iters", type=int, default=4000)
    a = ap.parse_args()

    rho, cp, mu, k = W30["rho"], W30["cp"], W30["mu"], W30["k"]
    do, Pt, sL = K["do_m"], K["Pt_m"], K["sL_m"]
    depth = 0.002                                    # slab thickness in z (m)
    A_min = (Pt - do) * depth                        # minimum (gap) area per transverse pitch
    solver = launch(dimension=3)
    s = solver.settings
    s.file.read_mesh(file_name=a.mesh)
    common_physics(solver)
    mat = constant_fluid(solver, "water30", rho, cp, k, mu)
    for z in s.setup.cell_zone_conditions.fluid.get_object_names():
        set_zone_material(solver, z, mat)
    residual_criteria(solver)
    setv(s.setup.boundary_conditions.wall["tubes"], ["thermal.thermal_condition"], "Temperature")
    setv(s.setup.boundary_conditions.wall["tubes"], ["thermal.temperature", "thermal.t"], K["T_wall_C"] + 273.15)

    out = ROOT / "cfd/results"
    out.mkdir(exist_ok=True)
    rows = []
    for Re in a.Re:
        G = Re * mu / do
        m_dot = G * A_min
        per = s.setup.periodic_conditions
        setv(per, ["option", "periodic_option"], "Specify Mass Flow")
        setv(per, ["mass_flow_rate"], m_dot)
        setv(per, ["flow_direction"], [0, 1, 0])
        setv(per, ["upstream_temperature", "bulk_temperature"], 30 + 273.15)
        iterate(solver, a.iters)
        flux_report(solver, "tube-heat", "flux-heattransfer", ["tubes"])
        q_wall = compute(solver, "tube-heat")                 # W through the tubes in the cell
        dp = abs(periodic_pressure_gradient(solver)) * 2 * sL  # Pa across two rows
        A_wall = math.pi * do * depth * 2                 # two full tube perimeters inside the cell
        # periodic heat transfer: bulk temperature fixed at 30 C upstream; use the log-mean
        # of (Tw - Tb) across the cell, which reduces to (Tw - Tb) for the small rise here
        h = abs(q_wall) / (A_wall * (K["T_wall_C"] - 30))
        j = h / (cp * G) * (cp * mu / k) ** (2 / 3)
        f = dp / (2 * 2 * G ** 2 / rho)                    # two rows in the periodic cell
        j_t, f_t = ideal_jf(Re, 30, Pt / do)
        rows.append(dict(Re=Re, G=G, h_cfd=h, j_cfd=j, j_taborek=j_t, f_cfd=f, f_taborek=f_t,
                         j_err_pct=(j / j_t - 1) * 100, f_err_pct=(f / f_t - 1) * 100))
        print(rows[-1])
        s.file.write_case_data(file_name=str(out / f"B_bank_Re{int(Re)}.cas.h5"))
    with open(out / "B_bank.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    solver.exit()


if __name__ == "__main__":
    main()
