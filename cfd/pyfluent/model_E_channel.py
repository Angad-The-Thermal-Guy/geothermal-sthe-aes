"""Model E - pass-1 channel compartment of shell 1 with 32 tube stubs (maldistribution).

Mesh (Fluent Meshing watertight, poly-hexcore) from cfd/geometry/E_channel_pass1.step:
  boundaries: nozzle-inlet, tube-01..tube-32 outlets (stub ends), walls
  ~300 k cells.
Each tube outlet is a pressure outlet behind a porous jump that reproduces the remaining
single-pass resistance of the tube, so the flow split responds like the real bundle.
"""
import argparse
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common import (INPUTS, launch, setv, common_physics, brine, set_zone_material, iterate,  # noqa: E402
                    residual_criteria, flux_report, compute)

T = INPUTS["tube"]
B = INPUTS["brine"]
C = INPUTS["channel"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--iters", type=int, default=2000)
    a = ap.parse_args()
    solver = launch(dimension=3)
    s = solver.settings
    s.file.read_mesh(file_name=a.mesh)
    common_physics(solver)
    s.setup.models.energy.enabled = False
    mat = brine(solver)
    for z in s.setup.cell_zone_conditions.fluid.get_object_names():
        set_zone_material(solver, z, mat)
    residual_criteria(solver)
    bc = s.setup.boundary_conditions
    setv(bc.mass_flow_inlet["nozzle-inlet"], ["momentum.mass_flow_rate"], C["m_kg_s"])   # all brine enters pass 1
    # remaining resistance of one pass of tube (friction over L) as a porous jump at each stub end
    Di, V = T["Di_m"], T["v_pass"][0]
    f = T["f_petukhov"]
    dp_pass = f * 5.486 / Di * B["rho"] * V ** 2 / 2
    C2_jump = dp_pass / (B["rho"] * V ** 2 / 2)          # porous-jump inertial term per unit thickness
    out_names = [n for n in bc.pressure_outlet.get_object_names() if n.startswith("tube")]
    for n in out_names:
        setv(bc.pressure_outlet[n], ["momentum.gauge_pressure"], 0.0)
    for n in bc.porous_jump.get_object_names() if hasattr(bc, "porous_jump") else []:
        setv(bc.porous_jump[n], ["thickness"], 0.001)
        setv(bc.porous_jump[n], ["c2"], C2_jump / 0.001)
    iterate(solver, a.iters)
    flows = {}
    for n in out_names:
        flux_report(solver, f"mf-{n}", "flux-massflow", [n])
        flows[n] = abs(compute(solver, f"mf-{n}"))
    mean = sum(flows.values()) / len(flows)
    print("maldistribution (max-min)/mean = %.2f %%" % ((max(flows.values()) - min(flows.values())) / mean * 100))
    out = ROOT / "cfd/results"
    out.mkdir(exist_ok=True)
    s.file.write_case_data(file_name=str(out / "E_channel.cas.h5"))
    with open(out / "E_channel_tubeflows.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["tube", "mass_flow_kg_s"])
        for n, v in flows.items():
            wr.writerow([n, v])
    solver.exit()


if __name__ == "__main__":
    main()
