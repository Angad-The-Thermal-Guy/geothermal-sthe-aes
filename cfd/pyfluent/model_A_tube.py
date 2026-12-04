"""Model A - single brine tube, 2-D axisymmetric, wall-resolved SST k-omega.

Mesh (Fluent Meshing 2-D workflow, from cfd/geometry/A_tube_axisym_2d.step, mm):
  zones: inlet (x=0), outlet (x=L), wall (r=Di/2), axis (r=0); 60 radial x 1575 axial quads,
  first cell 25 um, growth 1.12 -> save as cfd/meshes/A_tube_{coarse,medium,fine}.msh.h5

    python cfd/pyfluent/model_A_tube.py --mesh cfd/meshes/A_tube_medium.msh.h5

Outputs cfd/results/A_tube.csv: Re, Nu_cfd, Nu_gnielinski, f_cfd, f_petukhov.
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

from common import INPUTS, launch, setv, common_physics, brine, set_zone_material, iterate, residual_criteria

T = INPUTS["tube"]
B = INPUTS["brine"]


def nu_gnielinski(Re, Pr):
    f = (0.790 * math.log(Re) - 1.64) ** -2
    return (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * (f / 8) ** 0.5 * (Pr ** (2 / 3) - 1)), f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--velocities", type=float, nargs="*", default=[0.62, 0.95, 1.130, 1.263, 1.342, 1.9, 2.5])
    ap.add_argument("--iters", type=int, default=3000)
    a = ap.parse_args()

    solver = launch(dimension=2)
    s = solver.settings
    s.file.read_mesh(file_name=a.mesh)
    s.setup.general.solver.two_dim_space = "axisymmetric"
    common_physics(solver)
    mat = brine(solver)
    for z in s.setup.cell_zone_conditions.fluid.get_object_names():
        set_zone_material(solver, z, mat)
    residual_criteria(solver)
    bc = s.setup.boundary_conditions
    q = T["wall_heat_flux_W_m2"]
    w = bc.wall["wall"]
    setv(w, ["thermal.thermal_condition", "thermal.thermal_bc"], "Heat Flux")
    setv(w, ["thermal.heat_flux"], q)

    Di, rho, mu, cp, k = T["Di_m"], B["rho"], B["mu"], B["cp"], B["k"]
    Pr = cp * mu / k
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(exist_ok=True)
    rows = []
    for V in a.velocities:
        inlet = bc.velocity_inlet["inlet"]
        setv(inlet, ["momentum.velocity_magnitude", "momentum.velocity", "vmag"], V)
        setv(inlet, ["thermal.temperature", "thermal.t"], B["T_in_C"] + 273.15)
        setv(inlet, ["turbulence.turbulent_intensity"], 0.05)
        setv(inlet, ["turbulence.hydraulic_diameter"], Di)
        setv(bc.pressure_outlet["outlet"], ["momentum.gauge_pressure", "gauge_pressure"], 0.0)
        iterate(solver, a.iters)

        fd = solver.fields.field_data
        Tw = np.asarray(fd.get_scalar_field_data(field_name="temperature", surfaces=["wall"])["wall"])
        pw = np.asarray(fd.get_scalar_field_data(field_name="pressure", surfaces=["wall"])["wall"])
        xyz = np.asarray(fd.get_surface_data(surfaces=["wall"], data_types=["centroid"])["wall"].centroid)
        x = xyz[:, 0]
        L = x.max()
        m_dot = rho * V * math.pi * Di ** 2 / 4
        Tb = (B["T_in_C"] + 273.15) + q * math.pi * Di * x / (m_dot * cp)     # exact for constant q''
        h = q / (Tw - Tb)
        fdz = x > 0.6 * L                                                   # fully developed zone
        Nu = float(np.mean(h[fdz]) * Di / k)
        slope = np.polyfit(x[fdz], pw[fdz], 1)[0]
        f = float(-slope * Di / (rho * V ** 2 / 2))
        Re = rho * V * Di / mu
        Nu_g, f_p = nu_gnielinski(Re, Pr)
        rows.append(dict(V=V, Re=Re, Nu_cfd=Nu, Nu_gnielinski=Nu_g, h_cfd=Nu * k / Di,
                         f_cfd=f, f_petukhov=f_p, Nu_err_pct=(Nu / Nu_g - 1) * 100, f_err_pct=(f / f_p - 1) * 100))
        print(rows[-1])
        s.file.write_case_data(file_name=str(out / f"A_tube_V{V:.3f}.cas.h5"))
    with open(out / "A_tube.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    solver.exit()


if __name__ == "__main__":
    main()
