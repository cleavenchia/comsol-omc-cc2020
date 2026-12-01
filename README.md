# comsol-omc-cc2020

MATLAB scripts that drive COMSOL Multiphysics through LiveLink for MATLAB. They simulate and optimize diamond optomechanical crystal (OMC) nanobeams. The repository covers mechanical and optical band structures of 1D and 2D unit cells, and full 3D nanobeam cavity simulations. The cavity simulations compute optomechanical coupling (g0) and strain coupling to a silicon-vacancy (SiV) colour centre, and include an optimization driver.

## Overview

An optomechanical crystal is a patterned nanobeam. The pattern forms a photonic crystal for near-infrared light and a phononic crystal for GHz mechanical waves. A defect in the pattern localizes an optical mode and a mechanical mode in the same region, and the two interact through radiation pressure and the photoelastic effect. In diamond, a mechanical mode can also couple to a silicon-vacancy centre through strain. The theory and experimental context are in the [references](#references).

Terms used in the code:

- **Bands.** The eigenfrequencies of one periodic unit cell, solved over a sweep of Bloch wavevectors with Floquet boundary conditions. 1D cells sweep from Γ to X (`kx` from 0 to π/a). 2D cells sweep Γ→X→M→Γ. Mechanical bands are in GHz and optical bands are around 200 THz. Distances are in metres in the code, typically tens to hundreds of nm.
- **Symmetry sectors.** Modes are solved separately for even and odd parity about the y and z mid-planes (`eveny` / `evenz`, with +1 for even and −1 for odd). The code uses this to separate bands.
- **Gaps.** `findGaps.m` locates band gaps (mid-gap frequency and gap size) from the band arrays. With `P.completeBandGaps = 1`, gaps are computed across all symmetry sectors.
- **Cavity and optimization.** A cavity is built by tapering the hole dimensions across `P.ndef` defect cells, controlled by `P.maxdef`, `P.oblong` and `P.taperFunc`. The optimizer searches over these parameters to maximize a fitness function built from g0, optical Q and the SiV strain coupling.

Cross-sections are rectangular (`P.xsect = 'rect'`) or triangular (`P.xsect = 'tri'`, set by the etch angle `P.theta`, for example 35° or 45°). Unit cells are either beam-with-holes (the default) or block-with-tethers (`P.celltype = 'blockTet'`).

Material parameters are set in `LoadMaterialParams.m`. They cover diamond (default) and silicon. For diamond the file sets E = 1050 GPa, ρ = 3500 kg/m³, ν = 0.2, a cubic stiffness tensor (c11 = 1076, c12 = 125, c44 = 578 GPa), n = 2.386 and the photoelastic constants p11, p12, p44. `P.rxtal` rotates the stiffness tensor about the surface normal, in degrees from the in-plane ⟨100⟩ direction, using `RotateXtalTensor.m`. SiV strain susceptibilities `dg` and `fg` are also set there, with the code citing Sohn & Meesala et al., arXiv (2017) as the source.

## Repository structure

```
mechbands1D/   mechanical bands, 1D nanobeam unit cell
mechbands2D/   mechanical bands, 2D unit cells (cross, square-lattice tethers)
optbands1D/    optical bands, 1D nanobeam unit cell
nanobeam/      full nanobeam cavity: mechanics, optics, couplings, optimization
```

![Cross unit cell: solid versus hollow definition](mechbands2D/CrossBandsHollowSolidDefinition.jpg)

*Definition of the "solid" and "hollow" cross unit cells used in `mechbands2D`.*

### `mechbands1D/`

| File | Role |
|---|---|
| `solveBands.m` | Entry function `solveBands(P, datLoc)`. Runs the symmetric and optionally the antisymmetric sectors, finds gaps, plots and saves the band diagram and a `*_bds.mat` file. Reloads saved data if present. |
| `RunNanobeamBands.m` | Builds one COMSOL model for one symmetry sector (Solid Mechanics, Floquet periodic BCs, parametric sweep over `kx`, eigenfrequency study) and returns frequencies `F` and normalized `kx_norm`. |
| `DrawUnitCell.m`, `DrawBlockTet.m` | Geometry of the beam-with-hole and block-with-tether unit cells. |
| `findGaps.m` | Band-gap finder. |
| `test_nanobeamRectBands.m` | Example front panel with parameter sweeps (rect cross-section). |
| `test_nanobeamBands.m`, `test_blockTetBands.m`, `test_blockTetBandsSweep*.m`, `testblocktet.m` | Other example front panels (see each file's header for the geometry it sets up). |

### `mechbands2D/`

| File | Role |
|---|---|
| `solveBands2D.m` | Entry function for the cross unit cell. Sweeps Γ→X→M→Γ and runs the symmetric and antisymmetric sectors. |
| `RunCrossBands.m` | COMSOL model and solver for the cross unit cell. |
| `solveBands2DSquareLattice.m`, `RunBands2DSquareLattice.m` | The same for the square-lattice tethered cells. |
| `DrawCrossUnitCell.m`, `DrawUnitCell2DCross.m`, `DrawUnitCell2DSqTets.m`, `DrawUnitCell2DCircTetsSqLatt.m` | Unit-cell geometries. |
| `test_crossBands.m`, `test_runBands2DSquareLattice.m`, `test_runBands2DCircTetsSqLattice.m` | Example front panels. |
| `bands_evenz.m` | A COMSOL-exported model script (COMSOL 5.3.1) for a square-tethered cell, kept as a reference. |
| `test2DsqTets/`, `test2DcircTets/` | Example outputs (geometry, displacement profiles, band diagram). |

![Band diagram of a circular-tethered 2D unit cell](mechbands2D/test2DcircTets/circTets_a_135nm_w_135nm_t_80nm_cx_100nm_cy_100nm_tx_10nm_ty_10nm_fullBands.png)

*Example mechanical band diagram produced by `solveBands2DSquareLattice` for a circular-tether unit cell (a = w = 135 nm, t = 80 nm).*

### `optbands1D/`

The same structure as `mechbands1D/`, but `RunNanobeamBands.m` sets up an Electromagnetic Waves (RF) model with perfect-magnetic-conductor symmetry boundaries. The solver settings are `P.obfreq` (target frequency), `P.obeveny`, `P.obevenz` and `P.airrad` (surrounding air radius). The front panel `test_nanobeamBands.m` is the optical example; `test_nanobeamRectBands.m` and some header comments are carried over from the mechanical version.

![Unit-cell geometry for the 45° triangular nanobeam](optbands1D/matlabtest/45o_a566nm_w1075nm_hx226nm_hy699nm_rxt45o/45o_a566nm_w1075nm_hx226nm_hy699nm_rxt45o_geom.png)

*Unit-cell geometry (45° etch angle, a = 566 nm, w = 1075 nm) written by `P.plotgeom = 1`.*

### `nanobeam/`

| Group | Files |
|---|---|
| Geometry | `CreateNanobeamGeom.m`, `CreateNanobeamGeom_asym.m`, `CreateNanobeamBlockTetGeom.m` generate the hole dimensions for every cell of the cavity (including tapers, mirrors and asymmetric cavities). `PlotDefectCells.m` plots them. |
| FEM pipeline | `RunNanobeamFEM.m` is the main driver. It calls `BuildNanobeamFEM.m` (COMSOL geometry), `SetupNanobeamFEM.m` (Solid Mechanics and Electromagnetic Waves physics, meshes, studies), `SolveNanobeamFEM.m` (solve and post-process), then the couplings below. It saves a `.mph` and a `.mat` file. |
| Couplings | `CalcGOM.m` computes the optomechanical coupling (moving-boundary and photoelastic contributions). `CalcStrCplSiV.m` computes SiV strain coupling for the four ⟨111⟩ SiV axes. |
| Plotting | `PlotEy.m`, `PlotDispStr.m`, `PlotStrCplSiV.m` |
| Optimization | `OptimizeNanobeamRect.m`, `OptimizeNanobeamTri.m` and the dated `OptimizeNanobeam*_2019*/2020*.m` variants. |
| Analysis | `analyzeOptimizations*.m` |
| Front panels | `test_nanobeam*.m` |

The dated `OptimizeNanobeam*` files are snapshots of the optimization workflow from 2019–2020.

### Shared helper functions

`bndindex.m`, `edgeindex.m`, `findGaps.m`, `CreateFileBase.m`, `LoadMaterialParams.m` and `RotateXtalTensor.m` appear as separate copies in several folders. Each folder is self-contained, so add only one folder to the MATLAB path at a time.

## Requirements and setup

- MATLAB 2019
- COMSOL Multiphysics 5.5 with the Structural Mechanics and RF modules
- LiveLink for MATLAB

1. Start MATLAB through COMSOL's LiveLink (for example the "COMSOL Multiphysics with MATLAB" launcher), or start a COMSOL server and connect with `mphstart`.
2. Add the folder you want to run to the MATLAB path, for example `addpath('nanobeam')`.
3. Edit the paths in the front-panel script. Output locations (`datLoc`) are hard-coded in the example scripts as Windows paths and use `\` separators. For example, `D:\Files\OMC-SiV\...` in the 1D band scripts and `.\OMCTri35SiV\` in the nanobeam script.

TODO: expected run times and memory requirements.

## Quick start

All front-panel scripts define a struct `P` of parameters and call a function that writes results into `datLoc`.

**1D mechanical bands.** Run `mechbands1D/test_nanobeamRectBands.m` (rectangular beam). Set `datLoc`, and uncomment the single-solve line `bds = solveBands(P,datLoc);` to run one geometry. The script also contains sweeps over `hx`, `hy`, `a`, `w` and `th`. Main parameters: `a`, `w`, `th`, `hx`, `hy` (all in metres), `kpts`, `nbands`, `rxtal`, `max_dof`. Output: a folder named from the parameters (via `CreateFileBase.m`) with displacement and strain profiles at Γ and X, a `*_fullBands.png/.fig` band diagram, and `*_bds.mat`.

**1D optical bands.** Run `optbands1D/test_nanobeamBands.m` (45° triangular beam). It uses `P.obfreq` as the target frequency and `P.airrad` for the air region.

**2D mechanical bands.** Run `mechbands2D/test_crossBands.m` for the cross unit cell. `P.celltype` is `'solid'` or `'hollow'`; `P.cx`, `P.cy`, `P.tx`, `P.ty` and `P.filRad` set the cell. For square-lattice tethered cells use `test_runBands2DSquareLattice.m` or `test_runBands2DCircTetsSqLattice.m`.

**Nanobeam cavity.** Run `nanobeam/test_nanobeamTri35FEM.m`. It defines a 35° triangular nanobeam with a tapered defect, solves mechanical and optical modes, and computes g0 and SiV strain coupling. It calls `RunNanobeamFEM(P, datLoc)` and saves the `.mph`, `.mat` and plots.

```matlab
addpath('nanobeam');
cd nanobeam
test_nanobeamTri35FEM      % edit datLoc first if desired
```

Main flags: `P.solveMech`, `P.solveOpt`, `P.calcG`, `P.calcS`, symmetry settings `P.mevenx/y/z` and `P.oevenx/y/z`, target frequency `P.freq`, mesh quality `P.mMesh` / `P.oMesh`, and `P.max_dof`.

**Optimization.** `OptimizeNanobeamTri.m` varies parameters (for example `oblong` and `maxdef`) over random starting points, with the fitness function defined in `P.fitStr`. The fitness function includes a transmission term `ofdtd.Trans` from an FDTD calculation, and the script points to FDTD template files (`.fsp`) at a hard-coded path. TODO: document the FDTD software and version, and whether the template files are available.

## References

The code in this repository was developed for the work in the following publications:

- G. Joe, M. Haas, K. Kuruma, C. Jin, D. D. Kang, S. W. Ding, C. Chia, H. Warner, B. Pingault, B. Machielse et al., "Purcell-enhanced spin–phonon coupling with a single colour centre," Nature pp. 1–6 (2026).
- K. Kuruma, B. Pingault, C. Chia, M. Haas, G. D. Joe, D. R. Assumpcao, S. W. Ding, C. Jin, C. Xin, M. Yeh et al., "Controlling interactions between high-frequency phonons and single quantum systems using phononic crystals," Nat. Phys. 21, 77–82 (2025).
- G. Joe, C. Chia, B. Pingault, M. Haas, M. Chalupnik, E. Cornell, K. Kuruma, B. Machielse, N. Sinclair, S. Meesala et al., "High q-factor diamond optomechanical resonators with silicon vacancy centers at millikelvin temperatures," Nano Lett. 24, 6831–6837 (2024).
- M. J. Burek, J. D. Cohen, S. M. Meenehan, N. El-Sawah, C. Chia, T. Ruelle, S. Meesala, J. Rochman, H. A. Atikian, M. Markham et al., "Diamond optomechanical crystals," Optica 3, 1404–1411 (2016).
- C. Chia, "Quantum optomechanics with color centers in diamond," Doctoral dissertation, Harvard University (2021).
