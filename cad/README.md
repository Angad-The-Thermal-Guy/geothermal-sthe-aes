# CAD

| File | What it is |
|---|---|
| `build_sthe.py` | Parametric CadQuery generator. Reads `params/v2_verified.yaml` through the `sthe` package (tube layout, OTL, baffles, lanes) and adds the TEMA/ASME mechanical details listed in `MECH`. `python cad/build_sthe.py` writes `cad/out/STHE_Geothermal_AES_v2.step` (about 65 MB, 666 named bodies). |
| `check_and_mesh.py` | Interference check (every bounding-box-overlapping pair), design checks, mass reconciliation and meshes. Results in `cad_checks.json`. |
| `STHE_Geothermal_AES_v2_step.zip` | The generated STEP assembly (zipped, 9.4 MB). Opens in SolidWorks, Fusion, FreeCAD, SpaceClaim/Discovery and SolidCraft. |
| `STHE_Geothermal_AES_v2.sc` | The same model as a SolidCraft design (to be added: insert the STEP in SolidCraft and save it here). |
| `STHE_v2_shell1_preview.stl` | Decimated shell 1. Click it on GitHub to rotate it in the built-in 3D viewer. |
| `STHE_Geothermal_AES_v2_manifest.json` | Every body: name, material class, volume, bounding box. |

Body names follow `S{shell}_{Part}_{index}`, for example `S1_Baffle_07`, `S2_Tube_118` or `S1_FH_CapScrew_03`. Shell 1 is the hot end (top), shell 2 the cold end (bottom).
