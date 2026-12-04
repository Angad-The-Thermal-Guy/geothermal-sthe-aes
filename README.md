<div align="center">

# Geothermal District-Heating Shell-and-Tube Heat Exchanger

**TEMA AES · 2 shells in series · 1.67 MW · brine 80 → 30 °C / water 10 → 50 °C**

Thermal-hydraulic design → independent verification → re-optimisation → parametric CAD → CFD plan

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![CadQuery](https://img.shields.io/badge/CAD-CadQuery%20%7C%20SolidCraft-4c7a9a)
![Method](https://img.shields.io/badge/Shell%20side-Bell--Delaware-6a4ce2)
![Fluent](https://img.shields.io/badge/CFD-Ansys%20Fluent%202025%20R2%20(planned)-ffb71b)
![Tests](https://img.shields.io/badge/tests-pytest-0aac23)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

<img src="figures/renders/turntable.gif" width="720" alt="Turntable of the two-shell AES exchanger">

</div>

---

## In 30 seconds

I designed this exchanger in **HTRI Xist** for *MIE1132H Heat Exchanger Design* (University of Toronto, Winter 2026). While turning it into a portfolio project I re-checked the HTRI run line by line and found that **both fluid viscosities had been entered 1000× too low** (Pa·s values typed into an mPa·s field). The exchanger looked 8 % oversized. With the correct viscosity it is **33 % undersized**, and the tube-side ΔP is **192 kPa against a 150 kPa limit**.

So this repository does four things:

1. **Verifies.** An open-source Bell–Delaware rating engine (`sthe/`) reproduces the HTRI run from HTRI's own inputs, which proves the diagnosis.
2. **Re-optimises.** 155,232 geometries were rated with the correct properties. **v2** is the lightest design that meets every requirement of the brief, with the water nozzles on opposite sides so the two shells can connect directly.
3. **Builds it.** A fully parametric CAD model of the 2-shell AES (666 bodies) is generated from the same parameter file as the calculation, checked for interferences (0 clashes in 10,948 pairs) and against the design (tube positions to 10⁻¹³ mm).
4. **Plans the CFD.** A four-model Ansys Fluent 2025 R2 ladder is sized to fit a 512 k-cell student licence, with geometry and PyFluent scripts ready to run.

| | **v1**: as submitted (HTRI) | **v1**: correct viscosity | **v2**: this repo |
|---|---|---|---|
| Overdesign (need ≥ 5 %) | +8.2 % *(apparent)* | **−33.0 %** | **+7.0 %** |
| Water outlet temperature (need 50 °C) | 50 °C *(apparent)* | **45.5 °C** | **50.6 °C** |
| Tube-side ΔP (limit 150 kPa) | 129.6 kPa | **192.4 kPa** | **124.6 kPa** |
| Shell-side ΔP (limit 50 kPa) | 4.0 kPa | 4.5 kPa | **13.6 kPa** |
| Effective area | 85.5 m² | 85.5 m² | **133.0 m²** |
| Dry weight, both shells | 3,216 kg | 3,216 kg | **4,029 kg** |

> v1 is lighter only because it is a third too small. v2 is the lightest geometry that does the job (see [the sweep](#4-re-optimisation-v2)).

---

## Contents
1. [The brief](#1-the-brief)
2. [Sizing method](#2-sizing-method)
3. [Verification: the HTRI audit](#3-verification-the-htri-audit)
4. [Re-optimisation: v2](#4-re-optimisation-v2)
5. [Mechanical screening](#5-mechanical-screening)
6. [CAD model](#6-cad-model)
7. [CFD plan (Fluent 2025 R2)](#7-cfd-plan-ansys-fluent-2025-r2)
8. [How AI was used](#8-how-ai-was-used-under-my-supervision)
9. [Reproduce everything](#9-reproduce-everything)
10. [Limitations and next steps](#10-limitations-and-next-steps)

---

## 1. The brief

Size and rate a shell-and-tube exchanger that heats district-heating water with geothermal brine, with tubes no longer than 6.096 m (transport limit). Optimise for **weight and cost**.

| | Geothermal brine (hot) | District-heating water (cold) |
|---|---|---|
| Inlet → outlet | 80 → 30 °C | 10 → 50 °C |
| Mass flow | from the energy balance: **8.574 kg/s** | 10 kg/s |
| Allowable ΔP | 150 kPa | 50 kPa |
| Fouling resistance | 0.0005 m²K/W | 0.0002 m²K/W *(assumed: treated closed loop)* |
| Properties | ρ 1025 kg/m³, c_p 3900 J/kg·K, **μ 0.002 Pa·s**, k 0.6 W/m·K | IAPWS-95 (constant 30 °C values in v1) |

**Key decisions, carried from the report into v2:**
- **Brine on the tube side.** It is the fouling, corrosive fluid, so it goes where the tubes can be cleaned from the channel. That means SS304 tubes with a carbon-steel shell.
- **AES (floating head).** The 70 K inlet temperature difference would over-stress a fixed tubesheet (see §5), and the bundle can be pulled for cleaning.
- **Two shells in series.** A single 1-2 shell is *impossible* here: the temperatures cross (see the F-factor below).

---

## 2. Sizing method

```mermaid
flowchart LR
    A[Brief + assumptions<br/>params/spec.yaml] --> B[Energy balance<br/>Q = 1.672 MW, m_b = 8.574 kg/s]
    B --> C[F-factor:<br/>N shells in series]
    C --> D[Geometry<br/>layout generator]
    D --> E[Tube side<br/>Gnielinski + Petukhov]
    D --> F[Shell side<br/>Bell-Delaware]
    E & F --> G[U, required U,<br/>overdesign, ΔP]
    G --> H{Constraints<br/>met?}
    H -- no --> D
    H -- yes --> I[Shell-by-shell<br/>ε-NTU, IAPWS water]
    I --> J[Mechanical screen<br/>+ weight / cost]
    J --> K[Parametric CAD<br/>same YAML]
```

<details>
<summary><b>Energy balance and mean temperature difference</b> (click to expand)</summary>

$$Q = \dot m_w c_{p,w}(T_{w,o}-T_{w,i}) = 10 \times 4180 \times 40 = 1.672\ \text{MW}, \qquad \dot m_b = \frac{Q}{c_{p,b}(80-30)} = 8.574\ \text{kg/s}$$

Counter-flow LMTD:

$$\Delta T_{lm} = \frac{(80-50)-(30-10)}{\ln(30/20)} = 24.66\ \text{K}$$

With $R = (80-30)/(50-10) = 1.25$ and $P = (50-10)/(80-10) = 0.571$, the Bowman one-shell F-factor

$$F_1=\frac{\sqrt{R^2+1}\,\ln\!\frac{1-PR}{1-P}}{(R-1)\ln\!\frac{2-P(R+1-\sqrt{R^2+1})}{2-P(R+1+\sqrt{R^2+1})}}$$

has no real value: the log argument is negative, i.e. a temperature cross. For N shells in series the per-shell effectiveness is

$$P_1 = \frac{X-1}{X-R}, \qquad X = \left(\frac{1-PR}{1-P}\right)^{1/N}$$

which gives **F = 0.843 for N = 2** and EMTD = 20.79 K (HTRI: 20.9 K). Two shells is the minimum.
</details>

<details>
<summary><b>Overall coefficient (outside-area basis)</b></summary>

$$\frac{1}{U_o} = \underbrace{\frac{1}{h_o}}_{\text{shell film}} + \underbrace{R_{f,o}}_{\text{water fouling}} + \underbrace{\frac{d_o \ln(d_o/d_i)}{2k_w}}_{\text{wall}} + \underbrace{R_{f,i}\frac{d_o}{d_i}}_{\text{brine fouling}} + \underbrace{\frac{d_o}{d_i\,h_i}}_{\text{tube film}}$$

$$\text{Overdesign} = \frac{U_{service}}{U_{required}} - 1, \qquad U_{required} = \frac{Q}{A_o F \Delta T_{lm}}, \qquad A_o = N_s N_t \pi d_o (L - 2t_{ts})$$
</details>

<details>
<summary><b>Tube side: Gnielinski / Petukhov</b></summary>

$$Re = \frac{\rho V d_i}{\mu},\quad f = (0.790\ln Re - 1.64)^{-2},\quad Nu = \frac{(f/8)(Re-1000)Pr}{1+12.7\sqrt{f/8}\,(Pr^{2/3}-1)}$$

The pressure drop per shell (Serth & Lestina, converted to SI) is friction plus $(2n_p-1.5)$ return velocity heads plus 1.5 nozzle velocity heads:

$$\Delta P_t = f\frac{n_p L}{d_i}\frac{\rho V^2}{2} + (2n_p - 1.5)\frac{\rho V^2}{2} + 1.5\frac{\rho V_n^2}{2}$$

v2: Re = 10,195, Pr = 13.0, **h_i = 3,876 W/m²K**, V = 1.13–1.34 m/s per pass, ΔP = 107.0 (friction) + 17.2 (returns) + 0.4 (nozzles) = **124.6 kPa**.
</details>

<details>
<summary><b>Shell side: Bell–Delaware (Taborek)</b></summary>

$$h_o = h_{ideal}\,J_c J_l J_b J_s J_r, \qquad h_{ideal} = j_i\,c_p\,\frac{\dot m}{S_m}\,Pr^{-2/3}\left(\frac{\mu}{\mu_w}\right)^{0.14}$$

| Factor | Meaning | v2 value |
|---|---|---|
| $j_i$ | ideal tube-bank Colburn factor (30°, P/D 1.25, Re_s = 9,204) | 0.00935 → h_ideal = 4,875 W/m²K |
| $J_c$ | baffle-window flow | 1.052 |
| $J_l$ | baffle leakage (tube-hole + shell gap) | 0.759 |
| $J_b$ | bundle bypass (2 sealing-strip pairs, vertical pass lane) | 0.855 |
| $J_s$ | unequal end spacing | 0.949 |
| $J_r$ | adverse gradient (laminar only) | 1.000 |
| **$h_o$** | | **3,158 W/m²K** (Kern check: 4,242) |

The pressure drop is split into crossflow, window and end zones with the $R_l$, $R_b$, $R_s$ corrections: v2 = 5.30 + 7.68 + 0.41 + 0.17 (nozzles) = **13.6 kPa**.
My $J$ factors agree with Caleb Bell's [`ht`](https://github.com/CalebBell/ht) library to **0.0 % (J_c, J_l, J_s) and 1.2 % (J_b)**. The 1.2 % is a chart fit against the formula.
</details>

Full derivations, assumptions and every correlation's range: **[docs/METHODOLOGY.md](docs/METHODOLOGY.md)**.

---

## 3. Verification: the HTRI audit

HTRI's property table labels the viscosity column **mN·s/m²** (= mPa·s). The values entered were `0.0020` (brine) and `8.00e-4` (water). Those are the Pa·s numbers, so both viscosities were **1000× too low**. The course brief gives the brine viscosity as 0.002 N·s/m², i.e. 2.0 mPa·s.

**The fingerprint.** Across all 11 HTRI runs the "actual U" hardly moves (900–1047 W/m²K) while the shell shrinks from 1000 mm to 457 mm and the area falls 7×. With near-zero film resistances, U is set by fouling plus the wall alone.

<img src="figures/htri_iterations.png" width="760">

**Reproduction.** I fed HTRI's own (wrong) inputs into the engine:

| Quantity | HTRI | This engine | Δ |
|---|---|---|---|
| Tube count / pass split | 150 / 27-27-21-21-27-27 | 150 / 27-27-21-21-27-27 | exact |
| Effective area | 85.496 m² | 85.496 m² | 0.0 % |
| EMTD | 20.9 °C | 20.79 °C | −0.5 % |
| Tube velocity | 1.59–2.05 m/s | 1.72 m/s (mean) | in range |
| Required U | 939.1 W/m²K | 943.3 W/m²K | +0.4 % |
| Actual U | 1015.7 W/m²K | 918.9 W/m²K | −9.5 % |
| Shell-side ΔP | 4.02 kPa | 3.82 kPa | −5.1 % |
| Tube h / shell h | 66,995 / 21,849 | 10,662 / 17,213 | both absurd at Re ≈ 10⁷ |
| Bundle weight per shell | 708 kg | 693 kg | −2.1 % |

Geometry, area, EMTD and shell ΔP match closely. The film coefficients differ because at Re ≈ 1.4 × 10⁷ and Pr ≈ 0.013 every correlation is far outside its validity range. **No liquid at 1.7 m/s in a 15.7 mm tube has h = 67,000 W/m²K**, and that is the number that should have been questioned.

**With the correct viscosity** (Re_tube 13,906, Re_shell 6,810), the same geometry gives:

<img src="figures/resistance_breakdown.png" width="760">

- U = 632 W/m²K against 943 required: **overdesign −33 %**
- Shell by shell with IAPWS water: delivers **1,483 of 1,673 kW**, water leaves at **45.5 °C**, and it needs **1.49× the area**
- Tube ΔP **192 kPa > 150 kPa**: the Darcy f is 0.029, not 0.008

Other report errata found during the audit (pitch quoted as 1.5 in where HTRI used pitch ratio 1.5 = 28.575 mm; shell ΔP 194 kPa in the comparison table where HTRI reports 4.02 kPa; swapped limits table; and others) are listed in **[docs/VERIFICATION.md](docs/VERIFICATION.md)**, with an audit of the original CAD model.

---

## 4. Re-optimisation: v2

**Objective (from the brief):** minimise weight and cost.
**Constraints:**
- overdesign ≥ 5 %
- ΔP_tube ≤ 150 kPa and ΔP_shell ≤ 50 kPa
- tube velocity 1–3 m/s
- TEMA maximum unsupported span
- Re_shell ≥ 100
- a vibration screen
- F ≥ 0.75 and L ≤ 6.096 m

**Variables:**

| Variable | Values swept |
|---|---|
| Shells in series | 2, 3 |
| Tube OD | ¾ in, 1 in |
| Layout | 30°, 90° |
| Pitch ratio | 1.25, 1.33, 1.5 |
| Shell ID | 11 standard sizes |
| Tube length | 8–20 ft |
| Tube passes | 2, 4, 6 |
| Baffle cut | 20–35 % |
| Baffle spacing | 0.2–1.0 D_s |

That gives **155,232 designs in 15 s, of which 2,491 are feasible.**

<img src="figures/design_sweep.png" width="760">

**Selection.**
- v2 is rank 3 of the feasible set and 0.6 % heavier than rank 1.
- Ranks 1 and 2 have 19 baffles. That is an even number of crosspasses, which puts each shell's water inlet and outlet on the *same* side of the shell, so the two shells could not be bolted nozzle-to-nozzle in a stack.
- v2's 22 baffles (23 crosspasses) give the stacked, counter-current series arrangement and a 7 % margin instead of 6.2 %.
- Pitch ratio alone is worth about 22 % in weight. The lightest feasible design at P/D 1.5 (v1's ratio) is 4,895 kg against 4,007 kg at 1.25.

**Why triangular now.** The report chose a 90° square layout. A square layout is only justified when the shell side needs mechanical cleaning, and here the shell side is treated closed-loop water. The dirty brine is in the tubes and is cleaned through the channel either way.

| v2 geometry | |
|---|---|
| TEMA type / arrangement | AES, 2 shells in series, stacked, counter-current |
| Shell | NPS 18 STD pipe, ID 438.15 mm, wall 9.525 mm |
| Tubes per shell | 204 × ¾ in 16 BWG SS304, 5.486 m (18 ft) |
| Layout / pitch | 30° triangular, 23.8125 mm (15/16 in) |
| Tube passes / split | 6 / 32-32-38-38-32-32, with 12.7 mm pass lanes |
| Baffles | 22 single-segmental, 25 % cut, 219.1 mm central, 423.4 mm ends |
| Bypass / leakage control | 2 sealing-strip pairs, 6 tie rods, 0.40 mm tube-hole and 4.85 mm shell clearances |
| Effective area | 133.0 m² |
| U clean / service / required | 1,350 / 647 / 604 W/m²K |
| Overdesign | **+7.04 %** (constant properties), **+7.13 %** (shell by shell, IAPWS) |
| ΔP tube / shell | 124.6 / 13.6 kPa |

<img src="figures/temperature_profiles.png" width="760">

<img src="figures/pressure_drop.png" width="760">

**Sensitivity.** Brine fouling is the input that matters most. It is given in the brief as 0.0005 m²K/W; if it is 20 % higher, the margin goes to −0.7 %. In a real project I would ask the operator for fouling data or specify a cleaning interval. Correlation uncertainty of ±20 % on either film moves the margin by about ±4 points.

<img src="figures/sensitivity.png" width="760">

---

## 5. Mechanical screening

*Beyond the brief, which said detailed mechanical design was not required. These are preliminary screens, not code calculations.*

| Check | Basis | v2 result | Status |
|---|---|---|---|
| Shell thickness | ASME VIII-1 UG-27, 517 kPa(g), SA-516-70 at 138 MPa, E = 0.85, CA 1.6 mm | 2.6 mm required; TEMA C minimum 7.9; NPS 18 STD 9.5 mm | OK |
| Tubesheet thickness | TEMA RCB-7 bending form, F = 1.25, η from layout | 17.3 mm required against 19.05 mm (= TEMA minimum for expanded ¾ in tubes) | OK (tight) |
| Unsupported tube span | TEMA RCB-4.52, ¾ in steel: 1,524 mm | 642 mm (end span) | OK |
| Fluid-elastic instability | Connors, K = 3.3, δ = 0.03, C_m = 1.68 | V/V_crit = 0.22 (end span), 0.10 (window) | OK |
| Vortex shedding | St = 0.25 | f_vs/f_n = 0.06 | OK |
| Nozzle ρv² | TEMA RCB-4.6 impingement limit 2,232 kg/m·s² | Shell 116, tube 254 | OK, no impingement plate |
| Differential expansion | SS304 tubes against CS shell, 4.8–5.5 m | Upset (brine 80 °C, water 10 °C): 6.3 mm, about 223 MPa if fixed | **Floating head justified** |
| Weight | Component build-up, checked against HTRI (bundle −2 %) and the CAD (−0.03 %) | 2,015 kg per shell dry | |

---

## 6. CAD model

A fully **parametric** model is generated by `cad/build_sthe.py` (CadQuery) from `params/v2_verified.yaml`. Tube positions, OTL, pass lanes, baffle cut, spacing and count all come from the same Python objects the rating engine uses, so the drawing and the calculation cannot disagree. Change the YAML, rebuild, and the model, the rating and the README figures all update.

|                                                                                    |                                                                                   |
| ---------------------------------------------------------------------------------- | --------------------------------------------------------------------------------- |
| <img src="figures/renders/hero_iso.png">                                           | <img src="figures/renders/rear_iso.png">                                          |
| **Front isometric**: channels, stacked series connection, saddles                  | **Rear isometric**: shell covers (TEMA S), outlet nozzles                         |
| <img src="figures/renders/cutaway.png">                                            | <img src="figures/renders/exploded_shell1.png">                                   |
| **Half-section**: bundle, 22 baffles, tie rods                                     | **Exploded shell 1**: cover, channel, bundle, shell, floating head, shell cover   |
| <img src="figures/renders/channel_partitions.png">                                 | <img src="figures/renders/floating_head_section.png">                             |
| **Channel**: 6-pass partitions, hillside nozzle offset from the vertical partition | **Floating head**: split backing ring, recessed M8 cap screws, FH pass partitions |
| <img src="figures/tube_layout.png">                                                | <img src="figures/renders/tube_bundle.png">                                       |
| **Tubesheet layout**: passes, lanes, tie rods, sealing strips                      | **Tube bundle**                                                                   |

<img src="figures/renders/flow_paths.png" width="900">

**Rotate it yourself:**
- [`cad/STHE_v2_shell1_preview.stl`](cad/STHE_v2_shell1_preview.stl) opens in GitHub's built-in 3D viewer.
- The [interactive page](https://YOUR-GITHUB-USERNAME.github.io/geothermal-sthe-aes/) has an orbit/zoom GLB viewer and the hoverable design sweep.

**What is modelled (per shell):**
- TEMA A channel: flanges, flat cover and 6-pass partitions (9.5 mm plates in 12.7 mm lanes)
- Stationary and floating tubesheets with 204 tube holes
- 204 tubes, 22 baffles with 0.40 mm tube holes and notches for the sealing strips
- 6 tie rods with spacers and 2 sealing-strip pairs
- Shell with NPS 8 sch 80 nozzles
- Split backing ring, floating-head cover with a 2:1 ellipsoidal dish and partitions
- TEMA S shell cover
- 60 flange studs with nuts and 24 floating-head cap screws
- Saddles and stacking supports

**CAD verification** (`cad/check_and_mesh.py`, results in `cad/out/cad_checks.json`):

| Check | Result |
|---|---|
| Interference, every bounding-box-overlapping pair | **0 clashes / 10,948 pairs** (one floating-head bolting clash found and designed out) |
| Tube centres against the layout generator | max error 1 × 10⁻¹³ mm |
| Tube count, baffle count, spacing, cut, inlet spacing, OTL | all equal to the design |
| Heat-transfer area from the CAD | 133.025 m², equal to the rating |
| Mass, without saddles and stacking supports | 4,028 kg (CAD) against 4,029 kg (weight model) |

The CadQuery script is the source of truth. The same model is imported into SolidCraft (`cad/STHE_Geothermal_AES_v2.sc`) for viewing, measuring and rendering.

---

## 7. CFD plan (Ansys Fluent 2025 R2)

Meshing every tube of a shell would need about 10⁸ cells. Instead, a ladder of reduced models is planned. Each answers one question, fits the **512 k-cell student licence**, and is validated against the correlation the 1-D design uses:

| | Model | Question | Validates | Cells |
|---|---|---|---|---|
| **A** | One tube, 2-D axisymmetric, SST k-ω, y⁺ ≈ 1 | h_i and f at Re ≈ 10⁴, Pr 13 | Gnielinski 3,876 W/m²K, Petukhov f 0.031 | ~95 k |
| **B** | Ideal 30° tube bank, streamwise periodic | j and f at Re_s 9,204 | Taborek j_i 0.00935, f_i 0.125 | ~200 k |
| **C** | Half shell, porous bundle (C₂ from B), explicit gaps | Flow split, dead zones, ΔP per compartment | J_l 0.76, J_b 0.86, ΔP breakdown | ~450 k |
| **E** | Pass-1 channel + 32 tube stubs | Tube-to-tube maldistribution | Uniform-flow assumption | ~300 k |

Geometry generators, `inputs.json` with every boundary value, PyFluent scripts and acceptance criteria (GCI < 3 %, ±10 % Nu, ±5 % f) are in **[cfd/CFD_PLAN.md](cfd/CFD_PLAN.md)**. *Status: planned; the runs are pending compute.*

---

## 8. How AI was used (under my supervision)

I used an AI assistant (Claude) as a fast, tireless junior engineer. **I owned the decisions; it did the typing, and every output had to pass a check I could run myself.**

| Stage | I did | AI did | Gate before I accepted it |
|---|---|---|---|
| Original design | Course design in HTRI Xist: fluid allocation, TEMA type, iterations | Nothing | Graded coursework |
| Audit | Confirmed the viscosity unit error against the HTRI printout and the brief | Read the 48-page report, flagged h_tube = 67,000 W/m²K as physically implausible, hand-checked Re/Pr/U | Hand calculation; the brief's value of 0.002 N·s/m² |
| Rating engine | Chose the methods (Bell–Delaware, Gnielinski) and the acceptance targets | Wrote `sthe/` | Reproduces HTRI's area, tube count, EMTD and shell ΔP; J factors equal to the `ht` library |
| Optimisation | Set the objective and constraints; **picked v2** from the candidates | Wrote and ran the sweep | Constraint checks; IAPWS shell-by-shell re-rating |
| CAD | Specified the components and TEMA details; reviewed every render | Wrote the CadQuery generator and the render pipeline | 0 interferences, design checks, mass reconciliation |
| CFD plan | Chose the reduced-model strategy for the licence limit | Drafted the setups and PyFluent scripts | Values traced to `results/`; not yet executed |

The full log, including what the AI got wrong and how it was caught: **[docs/AI_WORKFLOW.md](docs/AI_WORKFLOW.md)**.

---

## 9. Reproduce everything

```bash
git clone https://github.com/YOUR-GITHUB-USERNAME/geothermal-sthe-aes.git
cd geothermal-sthe-aes
pip install -r requirements.txt

python scripts/run_analysis.py        # HTRI reproduction, corrected v1, v2, mechanical, sensitivity -> results/
python scripts/03_design_sweep.py     # 155,232-case sweep -> results/sweep_*.{csv.gz,json}
python scripts/make_figures.py        # README figures + Pages data
python cad/build_sthe.py              # parametric CAD -> cad/out/*.step (about 1 min; zipped copy in cad/)
python cad/check_and_mesh.py          # interference + design checks, meshes (about 7 min)
python scripts/render.py              # renders, turntable, web GLB, preview STL
python cfd/geometry/make_cfd_geometry.py   # CFD domains + cfd/inputs.json
pytest -q                             # regression tests
```

```
geothermal-sthe-aes/
├── params/          spec.yaml (brief) · v1_htri_as_submitted.yaml · v2_verified.yaml · htri_iterations.csv
├── sthe/            rating engine: geometry, tubeside, shellside (Bell-Delaware), thermal, rating, mechanical
├── scripts/         run_analysis · 03_design_sweep · make_figures · render
├── results/         every number in this README (JSON / CSV)
├── cad/             build_sthe.py · check_and_mesh.py · STEP (zip) · preview STL · SolidCraft .sc
├── cfd/             CFD_PLAN.md · geometry/ · pyfluent/ · inputs.json
├── figures/         charts + renders/
├── docs/            METHODOLOGY · VERIFICATION · DESIGN_DECISIONS · AI_WORKFLOW · REPORT_SUMMARY · Pages site
├── report/          original course report (PDF)
└── tests/           pytest regression tests
```

---

## 10. Limitations and next steps

- **No HTRI rerun of v2.** HTRI was not available after the course. v2 rests on the open-source Bell–Delaware engine, which reproduces HTRI's geometry-level outputs. The first thing to do with an HTRI licence is to rerun v2.
- **Fouling dominates.** Brine fouling is 39 % of 1/U. The margin depends on the 0.0005 m²K/W given in the brief (see the sensitivity chart).
- **Preliminary mechanical checks.** These are screens, not an ASME/TEMA design (tubesheet per UHX, flange design per Appendix 2, nozzle loads).
- **CFD is planned, not run.** Models A–E are fully specified; the results will be added with GCI tables.
- **A plate heat exchanger** is likely more compact for this duty (the recommendation in my report). A brazed or gasketed PHE comparison is a natural follow-up.

---

### References
1. Serth, R. W. & Lestina, T. G., *Process Heat Transfer: Principles, Applications and Rules of Thumb*, 2nd ed., Academic Press, 2014.
2. Taborek, J., "Shell-and-tube heat exchangers: single-phase flow", *Heat Exchanger Design Handbook* 3.3, Begell House.
3. TEMA, *Standards of the Tubular Exchanger Manufacturers Association*, 10th ed.
4. ASME BPVC Section VIII Div. 1 (UG-27) and Section II-D.
5. Gnielinski, V., *Int. Chem. Eng.* 16 (1976) 359–368; Petukhov, B. S., *Adv. Heat Transfer* 6 (1970).
6. Connors, H. J., "Fluidelastic vibration of tube arrays excited by cross flow", ASME, 1970.
7. Hall, S. G., Ahmad, S. & Smith, R., *Comput. Chem. Eng.* 14 (1990); Caputo, A. C. et al., *Appl. Therm. Eng.* 28 (2008) 1151–1159.
8. Celik, I. B. et al., "Procedure for estimation and reporting of uncertainty due to discretization in CFD", *J. Fluids Eng.* 130 (2008).
9. Bell, C. *ht: heat transfer component of Chemical Engineering Design Library*, https://github.com/CalebBell/ht
10. Wagner, W. & Pruß, A., IAPWS-95, via CoolProp.

---

<div align="center">

**Angad Deep Singh** · M.Eng. Mechanical & Industrial Engineering, University of Toronto
Thermal design · CFD (Ansys Fluent) · CAD · Python automation
*Course design: MIE1132H Heat Exchanger Design, Winter 2026. Repository code: MIT licence.*

</div>
