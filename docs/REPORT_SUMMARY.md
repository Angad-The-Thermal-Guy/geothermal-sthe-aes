# Summary of the course report (v1)

*MIE1132H Heat Exchanger Design, University of Toronto, final project, Winter 2026. The full report is attached as [`report/MIE1132H_STHE_Final_Report.pdf`](../report/MIE1132H_STHE_Final_Report.pdf), with the student number removed. Corrections found later are listed in [VERIFICATION.md](VERIFICATION.md).*

## Task
Size and rate a shell-and-tube exchanger that cools geothermal brine from 80 to 30 °C while heating 10 kg/s of district-heating water from 10 to 50 °C. Limits: ΔP of 150 kPa (brine) and 50 kPa (water), and tubes no longer than 6.096 m. Optimise for weight and cost.

## Method
- Duty from the water side: 1.672 MW, so the brine needs about 8.6 kg/s.
- **Fluid allocation and type.** Brine on the tube side for cleanability, giving an AES floating-head unit (the default for fouling service in Serth & Lestina).
- **Starting point.** A 1000 mm shell with 1 in tubes, rated in HTRI Xist 9.3.1. The base case was undersized (−14 %) and showed a temperature-cross warning, which led to two shells in series.
- **Iteration.** Eleven runs:
  - shell ID 1000 → 762 → 635 → 508 → 457 mm
  - tube length 6.096 → 5.0 → 4.8 m
  - tube OD 1 in → ¾ in
  - baffle spacing 300 → 137 → 200 mm and cut 20 → 25 → 35 %
  - tube passes 4 → 6
- **Checks.** Overdesign 5–10 %, the stream fractions (A < 0.15, B > 0.5, C and E < 0.2), and tube velocity 1–3 m/s.

## Submitted design (as reported by HTRI)
- **Configuration:** AES, 2 shells in series, 457.2 mm shell ID.
- **Tubes:** 150 per shell, ¾ in 16 BWG SS304, 4.8 m, 90° square at pitch ratio 1.5, 6 passes.
- **Baffles:** single-segmental, 35 % cut, 200 mm spacing.
- **Rating:**
  - Overdesign +8.15 %, U 1015.7 / 939.1 W/m²K
  - ΔP tube 129.6 kPa, shell 4.0 kPa
  - Crossflow fraction B = 0.729
  - Area 85.5 m²

## Recommendation in the report
A plate heat exchanger may suit this duty better (more compact). This remains a good follow-up.

## What changed afterwards
Re-checking showed the HTRI viscosities were 1000× too low. With correct properties the submitted geometry is 33 % undersized and over the tube-side ΔP limit. The re-optimised **v2** in this repository replaces it (see the README).
