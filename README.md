# Chitosan STM Builder

Python GUI for building beta(1->4)-linked chitosan chains from labeled `A.sdf` and `D.sdf` templates and overlaying a ball-and-stick top view on an STM/SXM background.

## Installation

Python 3.10 or newer is recommended. The examples below use a virtual environment so the GUI dependencies do not affect the rest of your Python installation.

### Option A: Install With Git

```powershell
git clone https://github.com/dhaneeshk/Chitosan_builder_GUI.git
cd Chitosan_builder_GUI
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

If PowerShell blocks environment activation, run this once for the current PowerShell session:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
.\.venv\Scripts\Activate.ps1
```

### Option B: Install Without Git

1. Go to `https://github.com/dhaneeshk/Chitosan_builder_GUI` in a browser.
2. Click `Code` then `Download ZIP`.
3. Extract the ZIP file.
4. Open PowerShell in the extracted folder.
5. Run:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

## Run

```powershell
python -m chitosan_builder
```

When the GUI starts, choose a folder for temporary autosave SDF files. The GUI will not continue until this folder is selected.

## Basic Use

1. Enter an A/D sequence such as `AAAA`, `ADAA`, or `DADA`, then click `Build`.
2. Load an STM background with `Load SXM Background`, or load a PNG with `Load PNG Background`.
3. Use `Top View` for fitting the molecule to the image.
4. Use the placement sliders to move and rotate the whole molecule.
5. Select a monosaccharide unit to adjust `phi`, `psi`, `C2-N`, or `Flip C1-C4` for that unit.
6. Use `Save Current SDF` if you want to continue later in this GUI.
7. Use `Load Saved/Temp SDF` to reload a GUI save or autosave.
8. Use `Export Avogadro SDF` to create a molecule-only SDF for Avogadro.

## Dependencies


`numpy` is used for responsive SXM channel parsing and colormapping. `Pillow` is used for PNG backgrounds. `PySide6` and `ase` provide the interactive projected 3D molecule viewer.

## Current Behavior

- Uses `A.sdf` plus `A_labelled.txt` as the authoritative acetylated template.
- Requires a user-selected temporary SDF folder at startup before proceeding.
- Autosaves the current structure as `chitosan_autosave_*.sdf` every 5 minutes and keeps only the 6 newest temp files.
- Saves GUI state metadata inside manual and temporary SDF files so users can reload them and continue fitting.
- Provides a separate `Export Avogadro SDF` option that writes a molecule-only strict V2000 SDF without GUI metadata.
- Can load older geometry-only SDF files by asking for the A/D sequence and treating the loaded coordinates as the new zeroed reference structure.
- Builds `D` units from the `A` template by removing `C1Ac`, `C2Ac`, `O2Ac`, and `HC2Ac` atoms, then adding a replacement `HN` at the old `N-C1Ac` direction.
- Builds arbitrary sequences such as `AAAA`, `ADAA`, or `DADA`.
- Applies beta(1->4) joining as: remove `O1C1` and `HO1` from unit `i`, remove `HO4` from unit `i+1`, keep `O4C4` on unit `i+1`, and add `C1(i)-O4C4(i+1)`.
- Provides molecule placement sliders anchored on unit 1. `x` and `y` move the model relative to the image center; rotations rotate the full chain around the first unit anchor.
- Uses a PySide6 projected 3D molecule viewer similar to the DFT workflow preview: left-drag rotates, right/middle-drag pans, mouse wheel zooms, and double-click refocuses.
- Draws the SXM/PNG background as a cached fixed image behind the depth-sorted ball-and-stick molecule for responsive manipulation.
- Provides `Top View` and `Isometric` view buttons.
- Provides monosaccharide unit selection. For unit 1, `phi` and `psi` do nothing; for unit N>1 they control the linkage between units N-1 and N.
- Provides a `C2-N` torsion slider for each monosaccharide unit. This rotates N substituent atoms, including the acetyl group on A units when present.
- Provides a `Flip C1-C4` button for each monosaccharide unit. This toggles a 180 degree flip of that unit around its `C1-C4` axis while keeping glycosidic oxygen anchors fixed.
- Fills each pyranose ring in the 2D canvas view to make the molecular structure easier to read over STM images.
- Allows the pyranose ring fill color and opacity to be adjusted from the GUI.
- Uses larger atom markers for a clearer ball-and-stick style view.
- Provides a molecule scale slider for visually matching the molecular model size to the image.
- Provides an atom/bond size slider that multiplies atom radii and bond widths while still following molecule scale.
- Provides a simple red/green steric clash indicator using heavy-atom distances while ignoring directly bonded pairs.
- Loads Nanonis SXM files by extracting all available channel/direction frames from big-endian float data.
- Provides an SXM channel dropdown, defaulting to `Z forward` when available.
- Provides background color scales: `gray`, `hot`, `viridis`, `blue-red`, `hsv`, and `julio`.
- Provides interactive contrast percentile controls with a live colorbar preview.
- Provides a reset contrast button to return contrast to the default 1-99 percentile range.
- Provides a `Filter / Processing` tile with optional Gaussian smoothing followed by an optional cosine high-pass filter for long-wavelength background removal.
- Scales the selected background image to fill most of the canvas view while preserving aspect ratio.
- Provides `Mirror X` and `Mirror Y` controls for the background image.
- Can use a PNG image as the background instead of an SXM file.
- Saves the current fitted chain as SDF.

## Template Labels

The `*_labelled.txt` files must contain one atom label per SDF atom, in SDF atom order.
