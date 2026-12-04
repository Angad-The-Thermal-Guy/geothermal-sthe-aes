# CFD plan: Ansys Fluent 2025 R2

**Status:** planned. The geometry generators and PyFluent scripts are in this folder; the runs are pending (compute-limited). This document is the full specification, so the runs can be reproduced exactly when the compute is available.

**Design under study:** v2 (`params/v2_verified.yaml`). Every boundary value below comes from `results/v2_rating.json` and is written to `cfd/inputs.json` by `cfd/geometry/make_cfd_geometry.py`.

---

## 1. Why not simulate the whole exchanger?

A body-fitted model of one shell has these dimensions:

- 204 tubes × 5.45 m
- 22 baffles with 0.2 mm tube-hole and 2.4 mm shell clearances
- A first-cell height of about 25 µm for y⁺ ≈ 1

That needs on the order of 10⁸–10⁹ cells. The Fluent Student licence is capped at **512 k cells/nodes**, and a laptop cannot run 10⁸ cells anyway.

The plan is therefore a **ladder of reduced models**. Each rung answers one engineering question, and each is validated against a correlation the 1-D design already uses:

| Rung | Model | Question it answers | Validated against | Cells |
|---|---|---|---|---|
| A | One tube, 2-D axisymmetric (wedge), conjugate-free | Is h_i = 3,876 W/m²K and Darcy f = 0.031 right at Re ≈ 10⁴, Pr = 13? | Gnielinski, Petukhov, Dittus–Boelter | ~90 k |
| B | Ideal staggered tube bank, 30°, P/D = 1.25, streamwise periodic | Ideal-bank j and f at Re_s = 9,200 (Bell–Delaware's h_ideal = 4,875 W/m²K) | Taborek j/f (HEDH), Zukauskas | ~200–350 k |
| C | Shell-side porous-media model, half shell (symmetry), first 4 baffle compartments + inlet nozzle | Flow distribution, dead zones, bypass/leakage split, entrance ΔP and ρv² | Bell–Delaware J_c, J_l, J_b and ΔP components | ~450 k (Student); 2–3 M full length |
| E | Channel compartment + 32 tube inlets (pass 1) | Tube-to-tube maldistribution from the hillside inlet nozzle | Uniform-flow assumption in the 1-D rating | ~300 k |
| D (stretch) | Full shell, thermal, porous with a distributed heat sink (dual-stream) | Shell-by-shell duty and outlet temperatures | ε-NTU shell-by-shell rating (`rate_T_dependent`) | 2–3 M (research licence) |

The idea is to calibrate at the small scale (A, B), then use those results to close the large-scale model (C, D). Industrial heat-exchanger CFD is done the same way: no one meshes every tube of a production exchanger.

---

## 2. Common settings (all models)

| Item | Setting | Reason |
|---|---|---|
| Solver | Pressure-based, coupled, steady, **double precision** | Small ΔT and long thin domains |
| Turbulence | k-ω SST, production limiter on, curvature correction off | Wall-resolved heat transfer at Re ≈ 10⁴ |
| Wall treatment | y⁺ ≈ 1 for A/B (resolved); y⁺ 30–100 with enhanced wall functions for C/E | Cell budget |
| Discretisation | Second-order upwind (momentum, k, ω, energy); second-order pressure; warped-face gradient correction | Accuracy |
| Brine (tube side) | ρ = 1025 kg/m³, c_p = 3900 J/kg·K, μ = 0.002 Pa·s, k = 0.6 W/m·K (constant, from the brief) | |
| Water (shell side) | Piecewise-linear μ(T), c_p(T), k(T), ρ(T) from IAPWS-95 at 10–50 °C (`cfd/inputs.json`), constant 30 °C values for B | Viscosity falls 2.4× over the range |
| Convergence | Scaled residuals < 10⁻⁵ (energy < 10⁻⁷), **and** monitored ΔP, h and outlet T flat to < 0.1 % over 300 iterations, **and** mass and energy imbalance < 0.1 % | Residuals alone are not enough |
| Mesh independence | Three meshes, refinement ratio r ≈ 1.3, Grid Convergence Index (Celik et al., 2008) on h and ΔP; GCI_fine < 3 % | |
| Automation | PyFluent (`ansys-fluent-core`), scripts in `cfd/pyfluent/` | Repeatable, parameter-driven |

---

## 3. Model A: single tube (tube side)

**Geometry** (`cfd/geometry/A_tube_axisym_2d.step` for 2-D axisymmetric, the default; `A_tube_wedge.step` for a 3-D 5° wedge):
- One tube, D_i = 15.748 mm
- Length 100 D_i = 1.575 m, so roughly the last 60 % of the length is fully developed

**Mesh:**
- Swept hex: 60 radial × 1,575 axial cells (≈ 95 k)
- First cell 25 µm, from u_τ = V√(f/8) = 1.263 × √(0.031/8) ≈ 0.079 m/s and ν = 1.95 × 10⁻⁶ m²/s, giving y⁺ ≈ 1
- Growth 1.12

**Boundary conditions:**

| Boundary | Type | Value |
|---|---|---|
| inlet | velocity-inlet | 1.263 m/s (mean). Repeat at 1.130 and 1.342 m/s, the min/max pass velocities. 80 °C; turbulence intensity 5 %, D_h = 15.748 mm |
| outlet | pressure-outlet | 0 Pa(g) |
| wall | no-slip, heat flux | −15,200 W/m² (= Q / A_i = 1.672 MW / 110 m², cooling the brine) |
| wedge faces | symmetry | Or rotational periodic |

**Post-processing:**
- Over the fully developed zone (x > 60 D_i): local h = q″ / (T_w − T_bulk), Nu = h D_i / k, Darcy f = (−dp/dx) D_i / (ρV²/2).
- Compare against the engine: h = 3,876 W/m²K (Gnielinski), f = 0.0311 (Petukhov).
- Acceptance: within ±10 % for Nu and ±5 % for f.
- Re sweep 5,000–20,000 (five points) gives a CFD Nu–Re curve to overlay on the correlations.

---

## 4. Model B: ideal tube bank (shell side)

**Geometry** (`cfd/geometry/B_tube_bank_periodic.step`):
- 30° staggered bank, P_t = 23.8125 mm, d_o = 19.05 mm
- One transverse pitch wide (two half-tubes at the side symmetry planes)
- Two longitudinal row pitches long (2 × 0.866 P_t = 41.24 mm), translational periodic in the flow direction
- Extruded 2 mm in the tube-axis direction with symmetry on both faces (a 2-D-equivalent slab)

**Mesh:**
- 2-D quad-dominant layout, 20 inflation layers, first cell 10 µm (y⁺ ≈ 1 at gap velocity)
- Swept across the slab one cell deep
- About 120 k cells at baseline; fine mesh about 300 k

**Physics:**
- Streamwise periodic flow with a specified mass flow. Mass flux G = m / S_m = 10 / 0.02587 = 386.5 kg/m²s, giving crossflow velocity 0.388 m/s at the reference area.
- Periodic heat transfer with a constant tube-wall temperature of 40 °C. Water at 30 °C constant properties for the comparison against the correlation.

**Post-processing:**
- j = h / (c_p G) · Pr^(2/3) and f = ΔP_row / (2 N G² / ρ)
- Compare with the Taborek ideal-bank values the engine uses at Re = 9,204: **j_i = 0.00935, f_i = 0.125**
- Re sweep 2,000–20,000 gives curves like HEDH Fig. 3.3.5
- Acceptance: within ±15 % (the scatter band of the correlation itself)

---

## 5. Model C: shell-side porous model

**Domain** (`cfd/geometry/C_shell_segment_half.step`):
- Half of shell 2 (symmetry plane Y = 0; the nozzles and horizontal baffle cuts are all on that plane)
- From the stationary tubesheet to the 4th baffle compartment (about 1.3 m) at Student scale; the full 5.45 m at research scale
- Bodies:
  - `bundle`: a cylinder at the OTL, Ø395.3 mm (porous zone)
  - `annulus`: from the OTL to the shell ID, Ø438.15 mm (clear fluid, the C-stream path)
  - `nozzle`: the water outlet nozzle on the shell-2 front end
  - Baffles as zero-thickness internal walls, each with a 2.43 mm radial annular gap to the shell (E stream) left open
  - 2 sealing-strip pairs as thin walls in the annulus

**Porous-zone closure (from model B, or from correlations until B is run):**

| Quantity | Value | Basis |
|---|---|---|
| Porosity | ε = 1 − (π/4) d_o² / (P_t² sin 60°) = **0.420** | Triangular cell |
| Inertial resistance, crossflow (Y, Z) | Taborek: ΔP per row = 2 f_i G²/ρ with G at the minimum (gap) area. Row depth s_L = 0.866 P_t = 20.62 mm, gap velocity = superficial × P_t/(P_t − d_o) = 5.0 × superficial. Fluent superficial form ΔP/L = C₂ ρ v_s²/2 gives **C₂ = 2 (2 f_i / s_L)(P_t/(P_t − d_o))² = 606 m⁻¹** at f_i = 0.125. Replace with B's fitted value | Taborek ideal f |
| Inertial resistance, axial (X) | Parallel flow along the tubes: D_h = 4ε / a_v = 13.8 mm, pore velocity = v_s/ε, f ≈ 0.03 → **C₂,x = f / (D_h ε²) ≈ 12 m⁻¹** | Smooth-channel friction |
| Viscous resistance | 1/α small (turbulent regime); fitted from B's ΔP–G curve, two-term Forchheimer | |
| Tube-to-baffle leakage (A stream) | Porous-jump on the bundle part of each baffle. Open area S_tb = 2.08 × 10⁻³ m² per full baffle → orifice K = 1/(C_d² σ²) with C_d = 0.6 | Bell–Delaware leakage area |
| Area density for heat transfer (D only) | a_v = π d_o / (P_t² sin 60°) = **121.9 m²/m³** | |

**Boundary conditions:**

| Boundary | Type | Value |
|---|---|---|
| Inlet | mass-flow-inlet on the cut plane after the 4th compartment | 5 kg/s (half model), 28 °C; velocity profile from the full-length model when available, uniform otherwise |
| Outlet | pressure-outlet | 0 Pa(g) at the shell-2 front water-outlet nozzle (NPS 8, 193.68 mm) |
| Symmetry | Y = 0 | |
| Walls | Shell, tubesheet, baffles | Adiabatic for the hydraulic run |

**Outputs, each compared with the Bell–Delaware breakdown for v2:**
- Mass-flow split between the bundle crossflow, the annulus bypass and the baffle gaps, against the leakage/bypass factors J_l = 0.76 and J_b = 0.86 and the area ratios S_sb / S_m = 0.086, S_tb / S_m = 0.080, S_b / S_m = 0.416
- Pressure drop per baffle compartment, against the crossflow and window components
- Velocity distribution at the bundle entrance, against the TEMA ρv² ≤ 5,950 kg/m·s² limit and the nozzle ρv² = 116 kg/m·s²
- Dead-zone volume fraction (|u| < 0.1 u_ref) in the end compartments, to check the inlet/outlet spacing correction J_s = 0.95

**Cell budget (Student licence):** poly-hexcore, 6 mm in the bundle, 3 mm in the annulus and gaps, three prism layers on the shell. About 450 k cells for the 1.3 m segment.

---

## 6. Model E: channel inlet distribution (tube side)

**Domain** (`cfd/geometry/E_channel_pass1.step`):
- The pass-1 compartment of the shell-1 channel: bounded by the vertical partition, the upper horizontal partition, the channel barrel, the cover and the tubesheet
- The NPS 6 inlet nozzle, hillside-offset 100 mm
- 32 tube stubs 10 D_i long

**Boundary conditions:**
- Inlet: 8.574 kg/s at 80 °C.
- Each tube stub ends in a porous jump that reproduces the rest of the tube's resistance (friction ΔP of one pass ≈ 9.8 kPa at the pass-1 velocity of 1.342 m/s), then a pressure-outlet at 0 Pa(g).
- Isothermal.

**Outputs:**
- Per-tube mass-flow maldistribution, (ṁ_max − ṁ_min) / ṁ_mean
- Jet impingement on the tubesheet below the nozzle
- Pressure loss of the channel and nozzle against the 1.5 velocity heads assumed in the 1-D model

**Cells:** about 300 k poly-hexcore.

---

## 7. Model D (stretch): thermal porous model of a full shell

Model C plus energy:
- The bundle zone gets a volumetric heat source S = U′ a_v (T_brine(x, pass) − T), with U′ = 1 / (fouled tube-side resistances + wall) taken from the engine.
- The brine temperature for each pass region is a Fluent expression (one linear profile per pass, updated from the 1-D model; one or two passes of outer iteration).

Compare the shell-by-shell duties with `rate_T_dependent`:

| | Shell 1 | Shell 2 |
|---|---|---|
| Duty | 948 kW | 751 kW |
| Water temperature | 27.96 → 50.65 °C | 10.0 → 27.96 °C |

Needs 2–3 M cells, so a research licence.

---

## 8. Compute options

1. **Fluent Student (free):** models A, B, C (segment) and E fit under 512 k cells.
2. **UofT research licence** (lab or department workstation): models C (full length) and D.
3. **Digital Research Alliance of Canada** (faculty-sponsored account): Fluent is available on the national clusters for academic research.
4. **OpenFOAM (no cell cap):** porousSimpleFoam for C, chtMultiRegionFoam for a conjugate version of A.

## 9. Deliverables when the runs are done

- `cfd/results/*.csv`: monitors and the GCI tables
- `figures/cfd_*.png`: contours (velocity, temperature, y⁺), Nu–Re and j/f–Re overlays on the correlations, flow-split bar chart against Bell–Delaware
- An updated README section: "CFD vs 1-D", with any correction factors fed back into `sthe` (for example a calibrated J_b)
