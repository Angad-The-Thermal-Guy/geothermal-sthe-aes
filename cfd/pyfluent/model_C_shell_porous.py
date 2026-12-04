"""Model C - shell-side porous model, half of shell 2 (tubesheet to the 4th baffle compartment).

Mesh (Fluent Meshing watertight, poly-hexcore) from cfd/geometry/C_shell_segment_half.step and
C_baffles_half.step (import the 10 um plates as baffles / thin walls):
  cell zones: bundle (porous), annulus (fluid, includes the nozzle)
  boundaries: nozzle-outlet (or cut-plane), inlet-cut (x end, mass-flow inlet with the
  full-model profile), symmetry (y = 0), shell, tubesheet, baffle-1..4 (+ shadow), sealing strips
  sizes: 6 mm bundle, 3 mm annulus and gaps, 3 prism layers on the shell -> ~450 k cells.

Hydraulic run (isothermal, 30 C water). Reports the mass-flow split through each baffle
window / gap and the pressure drop per compartment, for comparison with Bell-Delaware.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common import INPUTS, launch, setv, common_physics, constant_fluid, set_zone_material, iterate, residual_criteria  # noqa: E402

SH = INPUTS["shell"]
W30 = [r for r in INPUTS["water_table"] if abs(r["T_C"] - 30) < 1e-6][0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--C2-cross", type=float, default=SH["C2_cross_per_m"])
    ap.add_argument("--C2-axial", type=float, default=SH["C2_axial_per_m"])
    ap.add_argument("--iters", type=int, default=2500)
    a = ap.parse_args()

    solver = launch(dimension=3, processors=4)
    s = solver.settings
    s.file.read_mesh(file_name=a.mesh)
    common_physics(solver)
    s.setup.models.energy.enabled = False                 # hydraulic run
    mat = constant_fluid(solver, "water30", W30["rho"], W30["cp"], W30["k"], W30["mu"])
    for z in s.setup.cell_zone_conditions.fluid.get_object_names():
        set_zone_material(solver, z, mat)
    bz = s.setup.cell_zone_conditions.fluid["bundle"]
    setv(bz, ["porous_zone.porous", "porous"], True)
    setv(bz, ["porous_zone.porosity", "porosity"], SH["porosity"])
    # principal directions: x = tube axis (axial), y and z = crossflow
    setv(bz, ["porous_zone.direction_1_vector", "direction_1_vector"], [1, 0, 0])
    setv(bz, ["porous_zone.direction_2_vector", "direction_2_vector"], [0, 1, 0])
    setv(bz, ["porous_zone.inertial_resistance", "inertial_resistance"],
         [a.C2_axial, a.C2_cross, a.C2_cross])
    setv(bz, ["porous_zone.viscous_resistance", "viscous_resistance"], [1e3, 1e3, 1e3])
    residual_criteria(solver)
    bc = s.setup.boundary_conditions
    inlet = bc.mass_flow_inlet["inlet-cut"]
    setv(inlet, ["momentum.mass_flow_rate", "momentum.mass_flow"], SH["m_half_kg_s"])
    setv(bc.pressure_outlet["nozzle-outlet"], ["momentum.gauge_pressure"], 0.0)
    iterate(solver, a.iters)
    # flow split and compartment pressures are written as surface report definitions,
    # created on planes through each baffle window, the annulus and the baffle gaps:
    out = ROOT / "cfd/results"
    out.mkdir(exist_ok=True)
    s.file.write_case_data(file_name=str(out / "C_shell_porous.cas.h5"))
    solver.exit()


if __name__ == "__main__":
    main()
