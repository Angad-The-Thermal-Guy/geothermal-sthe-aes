# Methodology

All symbols in SI. Code references are to the `sthe/` package.

## 1. Design basis (`params/spec.yaml`)
- **Brine** properties are constant, from the brief.
- **Water** uses two property sets:
  - Constant at the 30 °C bulk mean (c_p 4180 J/kg·K, ρ 996 kg/m³, μ 0.80 mPa·s, k 0.613 W/m·K), used in the sweep and the HTRI comparison.
  - IAPWS-95 via CoolProp at each shell's mean temperature, used in the final rating.
- **Fouling:** brine 0.0005 m²K/W (given), water 0.0002 m²K/W (treated closed loop).

## 2. Thermal model (`sthe/thermal.py`, `sthe/rating.py`)

**Duty and flows.** Q = ṁ_w c_p,w ΔT_w = 1.672 MW, so ṁ_b = 8.574 kg/s.

**LMTD and F.** The Bowman–Mueller–Nagle F applies to one shell pass with 2n tube passes. For N shells in series, the overall P is converted to a per-shell P₁ (see the README). Then:

U_required = Q / (A F ΔT_lm)

overdesign = U_service / U_required − 1

**Shell-by-shell rating** (`rate_T_dependent`). For each shell, the effectiveness of a TEMA E shell is

$$\varepsilon = 2\left[1+C^* + \sqrt{1+C^{*2}}\,\frac{1+e^{-NTU\sqrt{1+C^{*2}}}}{1-e^{-NTU\sqrt{1+C^{*2}}}}\right]^{-1}$$

The procedure:
1. Properties are evaluated at the shell's mean water temperature. The water-side μ_w is taken at a wall temperature estimated from the resistance split.
2. March along the brine path from shell 1. Given the water outlet of shell k, its water inlet follows explicitly: T_c,in = (T_c,out − a T_h,in) / (1 − a), with a = ε C_min / C_c.
3. Shoot on the unit's water outlet until the last shell's water inlet equals 10 °C.
4. Repeat until the shell temperatures stop changing (< 10⁻⁴ K).
5. Overdesign is the area margin: find the area scale s at which the outlet is exactly 50 °C; overdesign = 1/s − 1.

## 3. Geometry (`sthe/geometry.py`)
- **Tube layout generator.** Square (90°) or triangular (30°) grids inside the outer tube limit, r ≤ (D_otl − d_o)/2.
  - Pass lanes: 2 passes have one horizontal lane; 4 passes add a vertical lane (quadrants); 6 passes have two horizontal lanes plus a vertical lane (1|2 / 4|3 / 5|6).
  - A lane is a clear gap between tube edges, 12.7 mm in v2.
  - For 6 passes the middle-band row count is chosen to maximise the tube count and balance the passes.
  - The generator reproduces HTRI's v1 layout (150 tubes, 27-27-21-21-27-27) exactly.
- **Bundle-to-shell clearance** for an S head: L_bb = 0.019 D_s + 34.5 mm, anchored on HTRI's 43.2 mm at 18 in.
- **Shell-to-baffle clearance:** L_sb = 3.1 + 0.004 D_s (mm). **Tube-to-baffle-hole clearance:** 0.397 mm (TEMA, 1/64 in).
- **Baffle layout:** baffled length = L − 2t_ts; equal end spaces of at least max(L_bc, d_nozzle + 150 mm).

## 4. Tube side (`sthe/tubeside.py`)
- **Heat transfer:** Gnielinski with the Petukhov friction factor for Re ≥ 10⁴; Hausen/Sieder–Tate developing laminar flow for Re ≤ 2300; linear blend between.
- **Pressure drop per shell:** f n_p L/d_i · ρV²/2 + (2n_p − 1.5) ρV²/2 + 1.5 ρV_n²/2. The return and nozzle terms are Serth & Lestina's English-unit forms converted to SI (1.334 × 10⁻¹³ α_r G²/s psi = α_r ρV²/2).

## 5. Shell side: Bell–Delaware (`sthe/shellside.py`)

**Geometry:**
- θ_ds = 2 acos(1 − 2B_c)
- θ_ctl = 2 acos(D_s(1 − 2B_c)/D_ctl)
- F_w = θ_ctl/2π − sin θ_ctl/2π
- F_c = 1 − 2F_w

**Areas:**
- S_m = L_bc [L_bb + (D_ctl/P_t)(P_t − d_o)]
- S_w = D_s²/8 (θ_ds − sin θ_ds) − N_t F_w π d_o²/4
- S_sb = π D_s L_sb/2 (1 − θ_ds/2π)
- S_tb = π/4 [(d_o + L_tb)² − d_o²] N_t (1 − F_w)
- S_b = L_bc (L_bb + L_pl), with L_pl = lane/2 when a pass lane is parallel to the (vertical) crossflow

**Rows:** N_c = D_s(1 − 2B_c)/P_p and N_tcw = 0.8/P_p [D_s B_c − (D_s − D_ctl)/2].

**Ideal bank** (Taborek, HEDH 3.3.2, coefficients a₁–a₄ and b₁–b₄ per layout and Re range):

j_i = a₁ (1.33/(P_t/d_o))^a Re^a₂, with a = a₃/(1 + 0.14 Re^a₄); f_i likewise.

**Correction factors:**

| Factor | Formula |
|---|---|
| J_c | 0.55 + 0.72 F_c |
| J_l | 0.44(1 − r_s) + [1 − 0.44(1 − r_s)] e^(−2.2 r_lm) |
| J_b | exp[−C_bh F_sbp (1 − (2r_ss)^(1/3))] |
| J_s | [N_b − 1 + (L_i*)^(1−n) + (L_o*)^(1−n)] / [N_b − 1 + L_i* + L_o*] |
| J_r | Laminar only |

**Pressure drop:** ΔP = [(N_b − 1)ΔP_bi R_b + N_b ΔP_wi] R_l + 2ΔP_bi(1 + N_tcw/N_c) R_b R_s + nozzles, where:
- ΔP_bi = 2 f_i N_c G²/ρ
- ΔP_wi = (2 + 0.6 N_tcw) ṁ²/(2ρ S_m S_w)
- R_l, R_b and R_s are the leakage, bypass and end-spacing corrections

**Cross-checks:**
- Kern's method (sanity)
- `ht` library J factors (0–1.2 % difference)
- HTRI geometry and ΔP reproduction (VERIFICATION.md)

## 6. Mechanical screens and weight (`sthe/mechanical.py`)
- **UG-27:** t = PR/(SE − 0.6P) (circumferential), PR/(2SE + 0.4P) (longitudinal), plus CA.
- **Tubesheet:** T = F (G/3) √(P/(ηS)), with η = 1 − 0.907/(P/d)² (triangular) or 1 − 0.785/(P/d)² (square).
- **Vibration:** pinned-span natural frequency f_n = (π/2)√(EI/(m l⁴)) with the TEMA added-mass coefficient C_m; Connors V_c = K f_n d_o √(m δ/(ρ d_o²)); vortex shedding f = St V/d_o.
- **Weight:** component build-up. It reconciles with HTRI v1 (bundle −2 %, dry +6 %) and with the v2 CAD mass (−0.03 % excluding supports).
- **Cost index:** Hall et al. C = 8000 + 259.2 A^0.91 per shell. This is a relative index only.

## 7. Optimisation (`scripts/03_design_sweep.py`)
- Full factorial over 9 variables: 155,232 cases in about 15 s (2 processes).
- The constraints are listed in the README. Ranking is by dry weight, then cost index.
- Selection is discussed in DESIGN_DECISIONS.md (D8).
