# Milestone 5 Progress Report: All 16 Figures, Companions & Supplementary Plots

**Status:** **COMPLETE** (Approved by independent read-only Verification 4 `reviewer_verify4` — **`APPROVE`**; Forensic Integrity Audit `auditor_verify4` — **`CLEAN`**; **126/126** full-suite tests passing)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

In Milestone 4, we ran all of the PDE experiments and stored the resulting error tables, convergence studies, diagnostics, and 2D/3D solution snapshots inside `results/`. In **Milestone 5**, we built the automated visualization and export pipeline (`figures_export.py` + `scripts/generate_figures.py` + `scripts/run_all.py`) to turn those documented geometric definitions and computed solver outputs into **all 16 figures from `paper.pdf`** (`Fig01`–`Fig16`), plus **2 companion figures** clarifying geometric contradictions/topologies and **3 supplementary plots** visualizing our separate convergence studies and forcing-sign diagnostics.

To stay strictly faithful to scientific transparency (Requirements R4 and R5):
- **Figs. 1–4** are drawn directly from the paper's mathematical seed definitions (`REFERENCE_SEEDS_2D`, `REFERENCE_SEEDS_3D`) and Section 3.4 boundary equations.
- **Figs. 5–16**, the companion figures, and the supplementary plots are generated **100% from real computed outputs in `results/`**—never from hardcoded paper error values, CPU times, or synthetic fields.
- Where `paper.pdf` omits plotted resolutions (`M`), defines contradictory shapes ($\Omega_5$ solid vs. hollow), or leaves exact block topologies unstated (`reconstructed_blocked`), every figure states that provenance explicitly on the plot and in `figures/figures_manifest_report.json`.

---

## 2. What Was Implemented (`worker_m5`)

Implemented in Milestone 5 (keeping `paper.pdf`, `research/*`, `configs/*`, `results/*`, and locked Modules 1–10 untouched):

1. **Module 11 (`src/fractional_cable/figures_export.py`, 1,828 lines) & Public Exports (`src/fractional_cable/__init__.py`):**
   - Implemented and exported `FIGURE_SPECS`, `marching_tetrahedra_isosurface`, `generate_figure`, and `generate_all_figures`.
   - **Reference Schematics (`Fig01`–`Fig04`):** Rendered 2D 8-node and 3D 20-node serendipity element diagrams (`Fig01`), exact Sec. 3.4 domains $\Omega_1$–$\Omega_4$ (`Fig02`, `Fig03`), and 3D $\Omega_5$/$\Omega_6$ schematics (`Fig04`, explicitly noting the paper's $\Omega_5$ solid-vs-hollow contradiction).
   - **Computed Experiment & Field Plots (`Fig05`–`Fig16`):** Loaded error curves, measured local CPU times, and `.npz` field snapshots directly from `results/`—fixing paper label defects (`V^N` instead of `U` on `Fig06`, error heatmap on `Fig05` right, explicit `M=20` labels on `Fig07`/`Fig08`/`Fig10`/`Fig15`/`Fig16`, coupled smooth interfaces on `Fig13`, and `[reconstructed]` / `[BLOCKED 3D norm]` annotations).
   - **Pure-NumPy 3D Isosurfaces (`marching_tetrahedra_isosurface`):** Implemented a 6-tetrahedra Kuhn decomposition per curvilinear hexahedral block cell with linear edge interpolation and two-sided directional shading via Matplotlib `projection="3d"` `plot_trisurf` (zero external 3D libraries such as `skimage`, `pyvista`, `vtk`, or `mpl_toolkits`), extracting exact paper isovalues `9.245e-02` (`Fig15`/`Fig15b`) and `7.879e-01` (`Fig16`/`Fig16b`).
   - **Companion & Supplementary Figures:**
     - `Fig15b_omega5_solid_stated`: Plots the stated solid quarter-cylinder $\Omega_5$ ($V^N \in [0, +1.0029] \ge 0$), contrasting directly with `Fig15` (`[-0.8644, +0.6331]` on the hollow quarter-annulus) to document `DEV-04`.
     - `Fig16b_omega6_7block_M10`: Compares our independent 7-block cubed-sphere reconstruction ($M=10$) against the single-block inferred $\Omega_6$ (`Fig16`).
     - `FigS1_temporal_convergence`, `FigS2_spatial_convergence`, `FigS3_forcing_diagnostics`: Plot our separate $O(\tau^2)$ temporal studies, spectral/algebraic spatial studies, and LHS-vs-RHS forcing-sign residual diagnostics (`DEV-01`).
2. **CLI Entry Points (`scripts/generate_figures.py` & `scripts/run_all.py`):**
   - `scripts/generate_figures.py` supports `--results-dir`, `--figures-dir`, `--log-dir`, `--only`, `--formats`, `--skip-supplementary`, and `--skip-companions`.
   - `scripts/run_all.py` provides the full clean-environment workflow (`pytest` $\to$ `run_experiments.py` $\to$ `generate_figures.py`) with `--skip-*` and directory-forwarding flags.
   - Executed `python -B scripts/generate_figures.py --results-dir results --figures-dir figures --log-dir logs` cleanly in `44.82s` (logged in `logs/latest_figures.log`), producing **43 files** in `figures/` (21 figures in both 300-DPI `.png` and vector `.pdf`, plus `figures/figures_manifest_report.json`).
3. **Governance, Milestone 4 Report & Tests:**
   - Recorded Decision `D-008` in `reports/decision_log.md` and authored `reports/milestone_4_progress.md`.
   - Added `tests/test_figures_export.py` (4 tests checking clean-room AST imports, zero hardcoded benchmark literals from `configs/experiments_paper.json`, marching-tetrahedra sphere accuracy, temporary figure generation, and presence/validity of all generated PNG/PDF artifacts).

---

## 3. What Was Tested and Verified

1. **Independent Verification 4 (`reviewer_verify4`, strictly read-only):**
   - **Verdict: `APPROVE` (LOW risk; zero integrity violations; zero functional defects).**
   - **Side-by-Side Audit of All 16 Paper Figures + 5 Companions/Supplementary (`21` figures, `43` files):** Visually inspected every `.png` output alongside `paper.pdf` and `research/figure_manifest.csv`, confirming matching figure numbers, domains, $(\alpha, \beta)$, $M$/$T$, panel counts, axes/labels, colorbars, physical interpretation, and provenance headers.
   - **Exact Data-to-Plot Parity & Live Temp-Probe Regeneration:** Independently verified **`atol=0, rtol=0`** equality between `figures/figures_manifest_report.json` (`plotted_stats`) and `results/*.json` + `results/fields/*.npz` across all **21/21** figures, and confirmed byte-for-byte identical PNG regeneration in an isolated temporary probe directory.
   - **Full Repository Test Suite:** Executed `python -B -m pytest -p no:cacheprovider -v tests/` $\to$ **`126 passed in 162.80s`** (`0` failed, `0` skipped).
2. **Forensic Integrity Audit (`auditor_verify4`, strictly read-only):**
   - **Verdict: `CLEAN`.**
   - **Clean-Room AST & Dependency Scan:** `0` AST violations across all 16 Python files (`13` in `src/fractional_cable/` + `3` in `scripts/`), confirming zero prohibited imports (`sympy`, `mpmath`, `skimage`, `pyvista`, `vtk`, `pandas`, `mpl_toolkits`) and zero stubs.
   - **Anti-Hardcoding & Geometric Check:** `0` hardcoded paper benchmark errors, COs, or CPU times; verified `_KUHN_TETS` unit-cube tetrahedron volumes (`1/6` each, sum `1.0`) and linear plane interpolation residual (`1.0214e-14`); live temp-probe regeneration of `Fig05`, `Fig11`, and `Fig16` matched `figures_manifest_report.json` exactly.
   - **Artifact & Workspace Integrity:** Confirmed all `43` files in `figures/` have valid `\x89PNG` / `%PDF-` headers and UTC mtimes matching `logs/latest_figures.log`, `paper.pdf` / `research/*` / `configs/*` / `results/*` remained untouched, and `.agents` is absent from `d:\Fractional_Cable_Research`.
   - **Target-Scoped Pytest:** Executed `python -B -m pytest -p no:cacheprovider -v tests/test_figures_export.py` $\to$ **`4 passed in 19.00s`** (`0` failed, `0` skipped).

---

## 4. What Passed vs. What Failed

- **Passed:**
  - **`126/126`** full-suite pytest tests pass (`0` failed, `0` skipped) as independently verified by `reviewer_verify4`.
  - **`4/4`** target-scoped `tests/test_figures_export.py` tests pass (`auditor_verify4`).
  - **`16/16`** paper figures (`Fig01`–`Fig16`) plus **`5`** companion/supplementary figures (`Fig15b_omega5_solid_stated`, `Fig16b_omega6_7block_M10`, `FigS1`–`FigS3`) verified (`43` files total in `figures/`) with **`atol=0, rtol=0`** data-to-plot parity and **`0`** AST or hardcoding violations.
- **Failed:**
  - **None** (`0` test failures and `0` audit defects).
  - *Minor non-blocking visual observations noted by `reviewer_verify4`:* (1) on `Fig01` right, the $\eta$ arrow tip sits close to node `6`'s circle (both legible); (2) on `Fig15`/`Fig16` left, 3D bottom ticks are slightly tight along the axis edge; (3) on `FigS2`, `2D Rect [0,\pi]^2` at `M=2` has near-machine-zero error (`1.19e-33`) intentionally floored at `1e-12` for log-scale plotting (`figures_export.py:1514`).

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

1. **Exact Nonrectangular Geometries ($\Omega_1$–$\Omega_6$, `Figs. 11–16`):** Exact paper block counts, seed points, algebraic interface equations, and FBM discrete norms are omitted from `paper.pdf`; all six domains remain explicitly tagged `reconstructed_blocked`.
2. **Unresolved 3D Rectangular Discrete Norms & Plotted $M$ (`Figs. 7, 8, 10, 15, 16`):** 3D rectangular discrete norms remain `BLOCKED` (`exact_paper_domain_blocked_norm`, plotting both `RMS` and `L2_LGL` in `Fig07`/`Fig10`), and omitted paper $M$ values are transparently labeled `M=20`.
3. **$\Omega_5$ Solid-vs-Hollow Contradiction (`DEV-04`):** Resolved transparently by rendering both `Fig15` (hollow quarter-annulus matching paper colorbar) and `Fig15b_omega5_solid_stated` (stated solid quarter-cylinder with $V^N \ge 0$).
4. **Next Step (Milestone 6):** Final clean-environment reproducibility audit (Independent Verification 5) across code, tests, configs, CSVs/raw data, all 16+ figures, logs, and documentation, followed by the final verification report.
