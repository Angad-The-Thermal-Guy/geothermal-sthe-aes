# How AI was used in this project

**Principle:** the AI assistant (Anthropic's Claude, used through a coding agent with CAD tool access) worked as a junior engineer under my direction. It drafted code, documents and CAD scripts quickly. Nothing went into the repository until it passed a check I could run or reason through myself. All engineering decisions (fluid allocation, TEMA type, the choice of v2, the CFD strategy) are mine.

## Division of work

| Work package | Decided / done by me | Delegated to AI | Acceptance gate |
|---|---|---|---|
| Course design (HTRI Xist) | All of it, Winter 2026 | None | Graded report |
| Audit of the submitted design | Confirmed the unit error against the HTRI printout and the course brief | Read the report and the HTRI printouts; flagged h_tube = 67,000 W/m²K; Re/Pr hand check; listed the report errata; measured the original CAD | Hand calculation of Re and U_max; values traced to page numbers |
| Rating engine `sthe/` | Method choice (Bell–Delaware, Gnielinski, Bowman F, ε-NTU); acceptance targets | Implementation | Reproduces HTRI's area, tube count and pass split, EMTD and shell ΔP; J factors equal to the independent `ht` library (0–1.2 %) |
| Design sweep | Objective (weight and cost), constraints from the brief and TEMA; **selection of v2** from three presented candidates | Grid, multiprocessing, ranking | Every candidate re-rated shell by shell with IAPWS water |
| Parametric CAD | Component list, TEMA details, arrangement (stacked counter-current series), review of every render | CadQuery generator, mass and interference checker, render pipeline | 0 clashes in 10,948 pairs; tube positions to 10⁻¹³ mm; area and mass reconciled |
| CFD plan | Reduced-model strategy for the 512 k-cell licence; acceptance criteria | Drafting the setups, geometry generators, PyFluent scripts | Boundary values traced to `results/`; *scripts not yet executed* |
| README and docs | Narrative, claims, what to show | Drafting, figures | Every number regenerated from `results/` |

## Where the AI was wrong, and how it was caught

Recorded deliberately. The value of supervision is in these lines.

1. **ε-NTU series march.** The first draft used each shell's water *outlet* temperature as if it were the inlet in ε·C_min·(T_h,in − T_c,in). It was caught in code review before any result was used, and replaced by the explicit inversion T_c,in = (T_c,out − a·T_h,in)/(1 − a), a = ε·C_min/C_c.
2. **Porous resistance for CFD model C.** The first estimate (C₂ ≈ 12 m⁻¹) ignored that Fluent applies C₂ to the *superficial* velocity while the Taborek f is based on the *gap* velocity. Corrected to C₂ = 2(2f_i/s_L)(P_t/(P_t − d_o))² = 606 m⁻¹.
3. **Even baffle count.** The lightest sweep result had 19 baffles (20 crosspasses), which puts the water inlet and outlet of each shell on the same side and makes the stacked nozzle-to-nozzle connection impossible. Found while planning the CAD. v2 uses 22 baffles (rank 3, +0.6 % weight, more margin).
4. **Floating-head bolting.** The first CAD used M10 studs with nuts. The interference check found 80 clashes: the nuts hit the shell bore and the floating-head dish, because the annulus between the outer tubes and the shell is only about 22 mm on an S-type head. Redesigned to 24 M8 socket-head cap screws in counterbores, tapped into the split ring, with the cover bore opened so that no tube end is covered.
5. **Pass-lane definition.** The layout generator's 12.7 mm lane gave 148 tubes for v1, not HTRI's 150. Investigation showed HTRI's count corresponds to a uniform grid with no real lane. That became a finding (§2 of VERIFICATION.md) rather than something to fudge.
6. **Weight model against the CAD.** The weight model first used the TEMA minimum shell wall (7.9 mm) while the CAD used NPS 18 STD pipe (9.5 mm). Found by reconciling CAD mass against the model (+17 %); both now use the actual wall, and they agree to 0.03 %.

## Tools

- **Design and analysis:** HTRI Xist 9.3.1 (original design); Python with CoolProp (IAPWS-95), `ht` and `fluids` (cross-checks), NumPy, pandas, SciPy
- **CAD:** CadQuery / OpenCASCADE (parametric source); SolidCraft (native `.sc`, inspection)
- **Visualisation:** PyVista / VTK (renders), Matplotlib and Plotly (charts), `<model-viewer>` (web 3D)
- **CFD (planned):** Ansys Fluent 2025 R2 with PyFluent
- **AI assistant:** Claude (Anthropic)
