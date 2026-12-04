# Design decisions (ADR log)

Each entry gives the decision, the alternatives, and the deciding evidence.

| # | Decision | Alternatives | Why |
|---|---|---|---|
| D1 | Brine on the **tube side** | Shell side | Brine fouls and corrodes (R_f 0.0005). Tubes can be cleaned from the channel, and only the tubes and tubesheets need alloy (SS304) while the shell stays carbon steel |
| D2 | **TEMA AES** (removable floating head, split ring) | BEM fixed tubesheet, AEU U-tube, AEP/AEW | Upset differential expansion 6.3 mm (about 223 MPa if restrained, against S = 138 MPa); bundle pullable; U-tubes can't be mechanically cleaned inside |
| D3 | **2 shells in series** | 1 shell, 3 shells | One 1-2 shell is infeasible (temperature cross, no real F). Two give F = 0.843. Three are heavier (best 3-shell design is +7 % in the sweep) |
| D4 | ¾ in 16 BWG tubes | 1 in tubes | 1 in designs were feasible only with 3 shells and were 21 % heavier |
| D5 | **30° triangular, P/D 1.25** | 90° square (report), P/D 1.33 / 1.5 | Shell side is treated water, so no mechanical cleaning is needed. The best square layout is 4 % heavier; P/D 1.5 → 1.25 saves about 22 % weight (sweep) |
| D6 | 18 ft (5.486 m) tubes | up to 20 ft | Standard length; the optimum sits below the 6.096 m limit |
| D7 | 6 tube passes, 12.7 mm lanes | 2, 4 passes | Keeps the brine at 1.13–1.34 m/s (≥ 1 m/s against fouling) within 150 kPa |
| D8 | 25 % cut, 219 mm (0.5 D_s), **22 baffles** | Sweep optimum 263 mm / 19 baffles | An odd crosspass count puts the water inlet and outlet on opposite sides, so the shells can stack in counter-current series; margin rises from 6.2 % to 7.0 % for +0.6 % weight |
| D9 | Stacked shells, nozzle-to-nozzle connection | Side by side with piping | No interconnecting pipe; water rises through the stack (self-venting), brine falls |
| D10 | Hillside channel nozzles offset 100 mm | Central radial nozzles | A central nozzle would straddle the vertical pass partition and short-circuit passes 1 and 2 |
| D11 | NPS 18 STD pipe shell (9.5 mm) | Rolled plate at the TEMA minimum (7.9 mm) | Standard pipe; UG-27 needs only 2.6 mm |
| D12 | M8 cap screws in counterbores on the floating head | M10 studs and nuts | Studs and nuts don't fit the 22 mm annulus of an S-type head (found by the interference check) |
| D13 | CFD as a ladder of reduced models | Full 3-D model | 10⁸ cells against a 512 k student cap; each rung validates one correlation |
