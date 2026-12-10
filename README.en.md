[简体中文](README.md) | **English** | [日本語](README.ja.md)

# GrooveFix · ZBrush Plugin

After DynaMesh, narrow grooves such as finger gaps, cloth folds and hair partings often have both walls bulging into the groove and sticking together, making the groove shallow or closing it completely.
This plugin re-cuts the damaged stretch from the groove shape at the two intact ends: it removes lumps that stick into the groove, opens the little "bridges" spanning the two walls, and joins the groove bottom smoothly back to both ends.

- Tested on **ZBrush 2022.0.5 / 2024.0.4 / 2025.0.1 / 2026.1**, Chinese and English builds
- v1.0.2 adds a Japanese build: UI and engine report in Japanese, same code as the Chinese and English builds
- Only the masked area changes; not a single point outside the mask moves, and the whole part is not remeshed
- Preview first and undo in one click if you don't like it: mesh, polygroups, colour and mask are all restored exactly
- You can use the original saved before DynaMesh as a reference; for long damaged stretches it cuts from the original
- Bundled calculation program, no Python install needed

![Real DynaMesh cloth folds before and after repair](docs/before_after_cloth.png)

Cloth folds after DynaMesh (resolution 192) in ZBrush. Left: after DynaMesh, the groove is smeared flat and the walls stick together. Right: after repair.

> If you find it useful, please give it a ⭐ Star!

## Installation

1. Download `GrooveFix_v1.0.2.zip` from [Releases](../../releases) and extract all of it.
2. Close ZBrush, double-click `安装.bat` (install) and press **1 = Chinese**, **2 = English** or **3 = Japanese**.
   - If ZBrush is not found, drag the ZBrush installation folder onto `安装.bat`.
   - If it says it cannot write, right-click and choose "Run as administrator".
3. Open ZBrush and use it from **ZPlugin → Groove Fix**. The plugin compiles automatically on first start.

The plugin file is installed into every ZBrush found; the calculation program goes to `C:\ZGroove`.
Uninstall: close ZBrush and double-click `卸载.bat` (uninstall).

## Usage

<img src="docs/panel.png" width="200" alt="Plugin panel">

1. Select the model after DynaMesh. It must not have subdivision levels or layers.
2. Hold Ctrl and paint a mask strip along the groove covering the damaged stretch. Cover a bit of intact groove at each end, about one or two groove widths.
   You can paint several stretches at once; each is processed separately.
3. Click **Preview Repair**. Changed areas get a light mask; spots that need a manual look are marked with a dark mask.
4. Look at the result from an oblique angle:
   - Happy with it: click **Apply** to clear the preview mask.
   - Not happy: click **Undo Repair** to go back, adjust the sliders and preview again.
   - Clicking "Preview Repair" again before applying first goes back to the original, then calculates with the new settings.

| Button / slider | Description |
|---|---|
| **Range** | How wide the re-cut groove is. 100 = as wide as the intact groove at both ends; lower keeps more material on both sides, higher removes more of the bulges too |
| **Depth** | How deep the re-cut groove is. 100 = as deep as both ends; if the ends were also filled in, try 120–150 |
| **Set Reference / Use Reference / Clear Ref** | Use the pre-DynaMesh original (in the same position) as the groove shape. Good for long damaged stretches or when neither end is intact. The original can be several interpenetrating parts |
| **How To Use** | Opens the full guide |

A black command window pops up during calculation and closes by itself when done; do not close it midway.
See [docs/manual_en.html](docs/manual_en.html) for the full guide.

## Limitations

- It only repairs grooves and never adds material; it cannot create grooves that were never there.
- Lumps right next to the end of a groove may not be detected.
- Residual slits at the groove bottom thinner than one mesh edge may remain.
- Running the same input twice may give tiny local differences, about a tenth of an edge length.
- The calculation program occasionally crashes inside numpy / libigl; the cause has not been found yet. It retries automatically up to 3 times; if it still fails it asks you to click "Preview Repair" again.
  Every crash is logged in `C:\ZGroove\crash_log.txt`.
- ZBrush 2027 has not been tested.

## How it works

1. The plugin exports the current SubTool and mask as OBJ for the calculation program.
   ZBrush only writes the mask into the OBJ when Colorize is on, so the plugin turns Colorize on temporarily and restores it afterwards.
2. The calculation program finds the groove centre line along the mask strip and measures groove width and depth at each cross-section.
   It then interpolates the groove shape the damaged stretch should have from the intact sections at both ends, or uses the reference mesh directly.
3. Each cross-section is classified as intact, filled shallow, fused shut, bridged across, or with lumps sticking in.
4. A "cutting body" is built from the parts to remove (marching cubes), subtracted with a manifold3d boolean,
   fragments are cleaned up, and only faces inside the mask are written back. Unchanged lines are copied verbatim.
5. The plugin imports the result back into the current SubTool. Undo imports the original saved before the calculation, restoring it bit for bit.

ZBrush behaviours discovered while making this plugin:
- Models without colour export OBJ without the mask (no `#MRGB`); Colorize must be turned on first. Importing an OBJ with `#MRGB` turns Colorize on automatically.
- DynaMesh voxel size is about 1 / resolution "internal units", regardless of model size. To simulate a given voxel size, scale the OBJ down before importing.
- In 2026's default hotkeys, Ctrl+Shift+8 is taken by "Store Config".

## Acceptance

- Offline acceptance: 3 models with narrow grooves, each with 4 simulated kinds of DynaMesh smearing, plus quad input — all 14 cases pass.
  - 0 points changed outside the mask.
  - No material added, no broken faces, no self-intersections.
  - See [验收/验收报告.html](验收/验收报告.html).
- Real ZBrush DynaMesh parts:
  - Cloth folds: groove depth restored to 85%–100% of the ends, all bridges opened.
  - Knuckles: shallowest point restored to 79%, average 91%.
- All four versions ran the full flow in clean virtual machines: Preview Repair → Undo Repair (point-for-point restore) → preview again → Apply.
  Test parts included synthetic parts, real DynaMesh parts and uncoloured models.
- The release package was unzipped, installed, uninstalled and auto-compiled on first start in virtual machines; all four versions pass.

See [验收记录.md](验收记录.md) (Chinese).

## Modifying / building

```
python generate_plugin.py          # generate build/{zh,en,ja}/{2022,2025}/GrooveFix.txt
py -3.12 -m venv .venv312
.venv312\Scripts\python -m pip install -r requirements.txt
build_engine.bat                   # package the calculation program into dist/GrooveFixEngine
python make_release.py 1.0.2       # assemble release/GrooveFix_v1.0.2/ and the zip
```

- The plugin source is `zscript/GrooveFix_body.txt`; UI text lives in `generate_plugin.py`.
  The 2022 build is for 2022 and 2024; the 2025 build is for 2025 and 2026.
- The calculation program source is in `engine/`, entry point `gf_engine.py`.
  It is split into a watchdog process and a worker process: if the worker crashes it retries, and Windows crash dialogs are disabled so ZBrush doesn't wait forever.
- `build/seed.zsc` is compiled with ZBrush 2022. At install time it is placed next to the plugin with an old timestamp, so ZBrush recompiles the plugin itself at start-up.
- Offline tests: `python tests/acceptance.py` generates `验收/验收报告.html`.

Please package with Python 3.12; native extensions crash intermittently more often under 3.14.

## License

GNU AGPL-3.0
