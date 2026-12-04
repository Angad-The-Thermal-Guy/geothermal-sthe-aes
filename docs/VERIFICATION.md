# Verification: HTRI audit, report errata and original-CAD audit

This file documents everything found when the submitted design was re-checked line by line: the HTRI input/output printouts (report Appendix A, pp. 21–40), the report text, the course brief, and the original SolidCraft model `STHE_Geothermal_AES_2-Shell.sc`.

## 1. The viscosity unit error (critical)

| | Brief | Entered in HTRI (property table, unit column **mN·s/m²**) | Means |
|---|---|---|---|
| Brine μ | 0.002 N·s/m² = **2.0 mN·s/m²** | 0.0020 | 2 × 10⁻⁶ Pa·s (1000× low) |
| Water μ at 10–50 °C | (assumed) 0.80 mN·s/m² | 8.00e-4 | 8 × 10⁻⁷ Pa·s (1000× low) |

**Consequences** (v1 geometry, mean tube velocity 1.72 m/s, D_i = 15.75 mm):

| | As entered | Correct |
|---|---|---|
| Re_tube | 1.39 × 10⁷ | 13,906 |
| Pr_tube | 0.013 | 13.0 |
| Darcy f (Petukhov) | 0.008 | 0.029 |
| h_tube | HTRI 66,995 W/m²K | 5,166 W/m²K (Gnielinski) |
| Re_shell | 6.8 × 10⁶ | 6,810 |
| h_shell | HTRI 21,849 W/m²K | 2,315 W/m²K (Bell–Delaware) |
| U_service | HTRI 1015.7 W/m²K | **632 W/m²K** |
| Overdesign | HTRI +8.15 % | **−33.0 %** |
| Tube-side ΔP | HTRI 129.6 kPa | **192.4 kPa** (limit 150) |

**Upper bound, independent of any shell-side correlation.** With h_o → ∞,

$$\frac{1}{U_{max}} = R_{f,o} + R_w + R_{f,i}\frac{d_o}{d_i} + \frac{d_o}{d_i h_i} = (2.00 + 1.12 + 6.05 + 2.34)\times10^{-4} = 1.151\times10^{-3}$$

so U_max = 869 W/m²K, which is below the 939 W/m²K required. The submitted geometry cannot meet the duty whatever the shell-side method.

**Why it wasn't caught.** With both film resistances near zero, U was set by fouling plus the wall alone (HTRI: fouling 81.7 %, metal 11.8 %). The design trends in the iteration table therefore looked plausible: required U moved with area, and actual U stayed constant. The flat actual U across a 7× area change (figure `figures/htri_iterations.png`) is the fingerprint, and the film coefficients are the red flag. The check that would have caught it is a two-line Reynolds number by hand.

## 2. Reproducing HTRI with the open-source engine

`scripts/run_analysis.py` → `results/v1_reproduction.json`

- The layout generator reproduces HTRI's 150 tube positions and the 27/27/21/21/27/27 pass split only with a uniform 28.575 mm grid (a 9.525 mm edge gap at the pass lanes). That leaves no clearance for a pass-partition plate (TEMA minimum 9.5 mm for carbon steel below 24 in), even though HTRI reports a 12.7 mm lane width. v2 uses true 12.7 mm clear lanes.
- Effective area 85.496 m² (exact), EMTD 20.79 °C (HTRI 20.9), required U 943 (939), shell ΔP 3.82 kPa (4.02), bundle weight 693 kg (708).
- Tube-side ΔP with HTRI's inputs: 75.5 kPa against HTRI's 129.6 kPa. HTRI's return and nozzle loss models are proprietary and evidently heavier than the Serth & Lestina (2n_p − 1.5) velocity heads used here. With the correct viscosity the friction term alone is 160 kPa, so the conclusion (ΔP over the limit) does not depend on that difference.

## 3. Report errata

| # | Location | Report says | Correct / HTRI | Note |
|---|---|---|---|---|
| 1 | §8 table, §7.2 table, run table | Pitch 1.5 in / 38.1 mm | **Pitch ratio 1.5 → 28.575 mm (1.125 in)** | HTRI input p. 23 and the CAD both use 28.575 mm |
| 2 | §7.2 comparison table, Run 10 | Shell ΔP 194.02 kPa | **4.024 kPa** (2.012 per shell) | 194 would violate the 50 kPa limit |
| 3 | §5 "preferred limits" table | Tube ΔP < 50, shell ΔP < 150 | Tube 150, shell 50 | Swapped |
| 4 | Table 2 | c_p 3.9 J/kg·K | 3.9 kJ/kg·K = 3900 J/kg·K | Brief: 3900 J/kg·K |
| 5 | §2.3.3 | ṁ = 1672 / (4.18 × 50) | ṁ = 1672 / (3.9 × 50) = 8.574 kg/s | The result is right; the denominator is a typo |
| 6 | Table 4 / §8 | Tubes 316L / 304 SS | 304 SS (HTRI) | Inconsistent |
| 7 | Abstract, §8 | "TEMA type C AES" | AES type, TEMA class C | Wording |
| 8 | §5 vs run table | Base-case required U 1038 / Run 1 required U 127.6 | Different runs (1 shell against 2 shells in series) | Clarify |
| 9 | §5 | Fluid fractions "113, 131" | 0.113, 0.131 | Decimal points |
| 10 | Run table, Run 9 | Shell ΔP "12,819" | 12.819 kPa | Decimal comma |
| 11 | Abstract | "1.672 MW" duty | HTRI rated 1.6755 MW at 8.6 kg/s brine | Rounding of the brine flow |
| 12 | Title page | Student number printed | Removed from the attached copy | Privacy |

## 4. Audit of the original CAD model (`STHE_Geothermal_AES_2-Shell.sc`)

Measured from the STEP embedded in the `.sc` (368 solids, one imported STEP feature, no history):

| Finding | Evidence | Fixed in v2 CAD |
|---|---|---|
| **Half of the baffles are oversized**, Ø485.8 mm, larger than the shell OD of 473.1 mm, so they pass through the shell wall | Bounding boxes of 9 of the 18 baffles per shell | Baffle Ø = D_s − L_sb = 433.3 mm; the interference check passes |
| **No vertical pass lane**: 9.5 mm gap between the centre columns, but a 12.7 mm vertical partition plate | Tube-centre columns at uniform 28.575 mm; partition plate 12.7 mm thick | 12.7 mm clear lanes in both directions; 9.5 mm plates |
| Tubes outside the outer tube limit: OTL 423 mm against HTRI's 414 mm; about 8 mm rim on the floating tubesheet | Max tube radius 211.6 mm | OTL from the bundle-bypass clearance; FT rim, split ring and bolting fitted in the 22 mm annulus |
| Body names do not match the solids (e.g. "BaffleTop" labels on tubes) | Name order against solid order | Every body named by function, e.g. `S1_Baffle_07` |
| Missing: tie rods and spacers, sealing strips, saddles, interconnection, split ring, bolting | Body inventory | All added |
| Not parametric (imported solid) | Single import feature | Generated from YAML by CadQuery |
