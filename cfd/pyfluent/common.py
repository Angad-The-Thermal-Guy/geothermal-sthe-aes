"""Shared PyFluent helpers (Ansys Fluent 2025 R2, ansys-fluent-core >= 0.30).

Not executed in this repository's CI (no Fluent licence there). Settings-API attribute names
have changed between Fluent releases, so `setv` tries the known spellings and reports which
one worked. If a run stops with "no attribute matched", check the name in the Fluent console
with `solver.settings.<path>.child_names` and add it to the list.
"""
from __future__ import annotations

import json
from pathlib import Path

import ansys.fluent.core as pyfluent

HERE = Path(__file__).resolve().parent
INPUTS = json.load(open(HERE.parent / "inputs.json"))


def launch(dimension=3, processors=4):
    return pyfluent.launch_fluent(
        product_version=pyfluent.FluentVersion.v252,
        mode="solver", precision="double", dimension=dimension,
        processor_count=processors, ui_mode="no_gui_or_graphics",
    )


def setv(obj, names, value):
    """Set the first existing attribute in `names` (dot paths allowed) on a settings object."""
    for n in names:
        o = obj
        try:
            for part in n.split("."):
                o = getattr(o, part)
            if hasattr(o, "value"):
                o.value = value
            else:
                o.set_state(value)
            return n
        except AttributeError:
            continue
    raise AttributeError(f"no attribute matched {names} on {obj}")


def common_physics(solver):
    s = solver.settings
    s.setup.general.solver.type = "pressure-based"
    s.setup.models.energy.enabled = True
    s.setup.models.viscous.model = "k-omega"
    s.setup.models.viscous.k_omega_model = "sst"
    s.solution.methods.p_v_coupling.flow_scheme = "Coupled"
    for eq in ("flow", "k", "omega", "temperature", "mom", "energy"):
        try:
            s.solution.methods.spatial_discretization.discretization_scheme[eq] = "second-order-upwind"
        except Exception:
            pass
    try:
        s.solution.methods.warped_face_gradient_correction.enable = True
    except Exception:
        pass


def brine(solver, name="brine"):
    b = INPUTS["brine"]
    return constant_fluid(solver, name, b["rho"], b["cp"], b["k"], b["mu"])


def constant_fluid(solver, name, rho, cp, k, mu):
    fl = solver.settings.setup.materials.fluid
    if name not in fl.get_object_names():
        fl.create(name)
    m = fl[name]
    m.density.option = "constant"
    m.density.value = rho
    m.specific_heat.option = "constant"
    m.specific_heat.value = cp
    m.thermal_conductivity.option = "constant"
    m.thermal_conductivity.value = k
    m.viscosity.option = "constant"
    m.viscosity.value = mu
    return name


def water_piecewise(solver, name="water-iapws"):
    """Piecewise-linear water properties 10-50 C from cfd/inputs.json (IAPWS-95)."""
    tab = INPUTS["water_table"]
    fl = solver.settings.setup.materials.fluid
    if name not in fl.get_object_names():
        fl.create(name)
    m = fl[name]
    for prop, key in (("density", "rho"), ("specific_heat", "cp"),
                      ("thermal_conductivity", "k"), ("viscosity", "mu")):
        p = getattr(m, prop)
        p.option = "piecewise-linear"
        p.piecewise_linear.data_points = [[r["T_C"] + 273.15, r[key]] for r in tab]
    return name


def set_zone_material(solver, zone, material):
    cz = solver.settings.setup.cell_zone_conditions.fluid[zone]
    setv(cz, ["general.material", "material"], material)


def iterate(solver, n):
    s = solver.settings.solution
    s.initialization.hybrid_initialize()
    s.run_calculation.iterate(iter_count=n)


def residual_criteria(solver, flow=1e-5, energy=1e-7):
    eqs = solver.settings.solution.monitor.residual.equations
    for k in eqs.get_object_names():
        eqs[k].absolute_criteria = energy if k == "energy" else flow


def gci(f1, f2, f3, r=1.3):
    """Celik et al. (2008) GCI for three meshes (1 = fine). Returns (p, GCI_fine %)."""
    import math
    e32, e21 = f3 - f2, f2 - f1
    s = 1 if e32 / e21 > 0 else -1
    p = abs(math.log(abs(e32 / e21))) / math.log(r)
    for _ in range(50):
        q = math.log((r ** p - s) / (r ** p - s))
        p = abs(math.log(abs(e32 / e21)) + q) / math.log(r)
    ea = abs((f1 - f2) / f1)
    return p, 1.25 * ea / (r ** p - 1) * 100


def surface_report(solver, name, report_type, surfaces):
    """e.g. report_type = 'surface-massflowrate', 'surface-areaavg' (field set separately)."""
    rd = solver.settings.solution.report_definitions.surface
    if name not in rd.get_object_names():
        rd.create(name)
    rd[name].report_type = report_type
    setv(rd[name], ["surface_names", "surfaces"], surfaces)
    return name


def flux_report(solver, name, report_type, boundaries):
    """e.g. report_type = 'flux-heattransfer' or 'flux-massflow'."""
    rd = solver.settings.solution.report_definitions.flux
    if name not in rd.get_object_names():
        rd.create(name)
    rd[name].report_type = report_type
    setv(rd[name], ["boundaries", "zone_names"], boundaries)
    return name


def compute(solver, name):
    r = solver.settings.solution.report_definitions.compute(report_defs=[name])
    v = r[0][name] if isinstance(r, list) else r[name]
    return float(v[0] if isinstance(v, (list, tuple)) else v)


def periodic_pressure_gradient(solver):
    """Pressure gradient that Fluent solves for with a specified periodic mass flow (Pa/m)."""
    pc = solver.settings.setup.periodic_conditions
    for path in ("massflow_rate_specification.pressure_gradient", "pressure_gradient",
                 "pressure_gradient_specification.pressure_gradient"):
        o = pc
        try:
            for part in path.split("."):
                o = getattr(o, part)
            return float(o() if callable(o) else o.value)
        except Exception:
            continue
    raise RuntimeError("Read the periodic pressure gradient from the console "
                       "(Fluent prints it each iteration with a specified mass flow).")
