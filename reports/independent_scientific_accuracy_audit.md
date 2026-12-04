# Independent Scientific Accuracy Audit of `colab_delivery/generate_all_figures_and_tables.py` and Generated Colab Deliverables

**Audit Date (Local):** 2026-11-29  
**Audited Pipeline Script:** [`generate_all_figures_and_tables.py`](file:///d:/Fractional_Cable_Research/colab_delivery/generate_all_figures_and_tables.py)  
**Audited Colab Output Archive:** [`Fractional_Cable_Generated_Results.zip`](file:///D:/Fractional_Cable_Generated_Results.zip) (`21,783,836` bytes, `98` entries, `FULL_REPRODUCTION` mode executed UTC `2026-11-29T18:16:23Z`–`2026-11-29T18:34:27Z` in `/content/work_staging/results_stage`)  
**Primary Reference Paper:** A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027 ([`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf))  
**Non-Modification Guarantee:** Zero existing files in the repository (`src/`, `configs/`, `results/`, `figures/`, `research/`, `reports/`, `colab_delivery/`) or the Colab ZIP archive were altered during this audit.

---

## 1. Executive Verdict

**Overall Verdict:** **SCIENTIFICALLY ACCURATE & GENUINELY REPRODUCED FROM THE SOLVER (`PASS` for Computational Validity & Pipeline Integrity; `PARTIAL` / `BLOCKED` for Original Paper Benchmark Parity where `paper.pdf` is incomplete or internally contradictory).**

To avoid conflating software correctness with historical paper gaps, this audit explicitly separates three distinct dimensions:

1. **Reproducibility (Pipeline Integrity & Fresh Colab Execution) — `PASS`:**  
   Every table, Excel worksheet, and figure inside [`Fractional_Cable_Generated_Results.zip`](file:///D:/Fractional_Cable_Generated_Results.zip) is genuinely derived from a fresh Linux Google Colab `FULL_REPRODUCTION` solver run (`1014.076 s` wall time, `8202.88 MB` peak RSS, `305 / 305` solver records logged live in `Numerical_Results/full_reproduction.log`, zero copied outputs). All `98` ZIP entries pass `testzip()`, all manifest SHA-256 checksums (`16` CSVs, `21` PNGs, `21` PDFs, `3` JSONs) match byte-for-byte, and all `21,065` data cells across the `17`-sheet Excel workbook match the CSVs (`max rel_diff = 4.95e-12` from `.12g` CSV rounding) and raw float64 JSONs (`max rel_diff = 5.17e-16`).

2. **Independent Mathematical & Numerical Accuracy — `PASS`:**  
   Zero-import, clean-room mathematical verification (SymPy symbolic differentiation, 50-digit `mpmath` Riemann–Liouville quadrature and Legendre-Gauss-Lobatto root-finding, and an independent standalone BDF2–WSGD + LGL + Newton solver) confirms that:
   - All `6` manufactured solutions, linear operators, forcing conventions, and continuous residuals are mathematically exact (`<= 5.35e-51` for RL integrals; `0.0` continuous residual under `lhs_phi` and `rhs_phi_consistent`).
   - Recalculated `rms`, `l2_lgl`, `l2_area_normalized`, `linf`, and `domain_measure` across all `27` compressed `.npz` archives match the CSV tables to `<= 4.37e-12` relative difference.
   - Recalculated logarithmic convergence orders (`CO`) match raw JSON float64 computations to `< 1e-13` across all `729` convergence-order cells.
   - The standalone clean-room solver reproduces the Colab ZIP's 2D and 3D rectangular linear and nonlinear runs to `1.62e-16`–`4.71e-11` relative difference.
   - Every Matplotlib line, bar, `QuadMesh`, 3D scatter array, and marching-tetrahedra isosurface in all `21` figures traces identically (`0.0` data-array discrepancy) to the archive's `Numerical_Results/` or analytic geometry definitions.

3. **Original Paper Benchmark Parity — `PARTIAL` / `BLOCKED` (Preserving Documented Gaps):**  
   - **Tables 3, 4, 7 (`Fig05`, `Fig06`, `Fig09`):** `PASS (Calibrated Inference)` — all `36` rows match [`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf) pp. 16–17 to `max rel_diff = 3.306e-05` (`rms` vs. paper $\mathcal{L}^2$) and `max |diff| = 4.624e-05` (`CO`), requiring the calibrated `lhs_phi` sign and `linear_full_weight` Step-1 conventions (`ERR-A01`, `ERR-B01`).
   - **Tables 5, 6, 8 (`Fig07`, `Fig08`, `Fig10`):** `BLOCKED` — exact 3D rectangular operators converge cleanly at $\mathcal{O}(\tau^2)$ (`CO ~ 1.84–2.01`), but exact benchmark parity is blocked by an unspecified 3D discrete error norm/node count in `paper.pdf` (`ERR-E01`).
   - **Tables 9–14 (`Fig11`–`Fig16`, `Fig15b`, `Fig16b`):** `BLOCKED (Reconstructed)` — block counts, seed coordinates, and interface equations are omitted from `paper.pdf` (`ERR-D03`), and $\Omega_5$ exhibits a mathematical contradiction between the stated solid quarter-cylinder ($v \ge 0$) and Fig. 15's negative-valued hollow quarter-annulus (`ERR-D04`).

---

## 2. Verification Methodology

All verification scripts were executed in read-only mode against [`Fractional_Cable_Generated_Results.zip`](file:///D:/Fractional_Cable_Generated_Results.zip), [`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf), and [`src/fractional_cable/`](file:///d:/Fractional_Cable_Research/src/fractional_cable/__init__.py) using isolated scratch scripts outside the repository:

1. **Archive & Freshness Forensics:** Verified `ZipFile.testzip()`, entry inventory (`98` items), manifest SHA-256 digests, UTC timeline consistency across `run_metadata.json`, `full_reproduction.log`, summary JSONs, and `figures_manifest_report.json`, and Linux-vs-Windows cross-run comparison against [`results/`](file:///d:/Fractional_Cable_Research/results/paper_tables_summary.csv).
2. **Independent Table & OOXML Excel Verification:** Parsed all `16` CSV files directly from the ZIP; verified dimensions, exact `49`-column schema, data types, and structural blanks; verified `paper_tables_summary.csv` aggregation and JSON-to-CSV parity; built a pure-Python OOXML XML parser (`xl/workbook.xml`, `xl/_rels/workbook.xml.rels`, `xl/worksheets/sheet*.xml`) to audit all `17` worksheets cell-by-cell against both CSVs and raw float64 JSONs.
3. **Zero-Import NPZ & CO Recalculation:** Implemented independent LGL nodes/weights (`scipy.special.eval_legendre` + Newton polishing), independent analytical exact solutions $v_{\text{exact}}(\mathbf{x}, T)$, and independent error-norm/CO evaluators without importing `fractional_cable`, testing all `27` `.npz` archives and all `729` convergence-order cells.
4. **Matplotlib Artist-Level Figure Audit:** Loaded the ZIP's extracted `Numerical_Results/` into [`figures_export.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/figures_export.py) renderers and inspected live Matplotlib `Line2D`, `Patch` (bars), `QuadMesh`, `PathCollection`, `Poly3DCollection`, colorbar limits, and `marching_tetrahedra_isosurface` triangle meshes against the raw CSV/NPZ sources, followed by direct PNG image inspection.
5. **Independent Mathematical Checks & Clean-Room Solver:** Verified continuous calculus, fractional RL derivatives, WSGD generating series, Lemma 3 Toeplitz positivity, BDF2 truncation error, 50-digit `mpmath` LGL quadrature/differentiation, Proposition 1 asymmetry, Theorem 1 Eq. (4.13), 2D/3D serendipity patch tests, and a standalone clean-room BDF2–WSGD + LGL + Newton solver across representative 2D/3D linear/nonlinear cases and Step-1 variants.
6. **Direct Paper Comparison:** Transcribed and cross-checked all `120` benchmark error entries and `90` `CO` entries directly from [`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf) pp. 16–21 (Tables 3–14).

---

## 3. Table-by-Table Numerical Verification

### 3.1 Schema, Dimensions, Types, Missing Values, and Convergence Orders (`16 / 16` CSVs)

Every CSV in `Tables/CSV/` inside the ZIP has the exact `49`-column schema (`RECORD_FIELDNAMES` in [`experiments.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/experiments.py)), zero unexpected `NaN`/`Inf` values, zero type violations, and `0` mismatches in `tau == t_final / n_steps`. All blank cells are structurally expected:
- `co_rms`, `co_l2_lgl`, `co_l2_area_normalized` are blank exclusively on index `0` of each `(record_kind, experiment_id, variant_id)` sweep (`30` sweeps in `paper_tables_summary.csv`, `59` groups in `diagnostics_summary.csv`, `5` in `convergence_temporal.csv`, `5` in `convergence_spatial.csv`).
- `benchmark_l2_error`, `benchmark_co`, `rel_diff_rms_vs_benchmark`, `rel_diff_l2_vs_benchmark` are populated on primary paper tables (`Tables 3–14`) and blank on all `185` diagnostic/convergence rows (no fabricated benchmarks).
- `field_npz_path` is populated exclusively on the `27` snapshot rows (`20` primary + `7` diagnostics).

| CSV File | Rows (Exp) | Cols | Structurally Expected Blanks (`co_*` / `bench_*` / `npz`) | `CO` Cells Checked | Max `CO` Rel. Diff (vs. CSV) | Max `CO` Rel. Diff (vs. JSON) | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `table_03.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `11` | `27` | `4.07e-12` | `< 1e-13` | **PASS** |
| `table_04.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `12` | `27` | `4.00e-12` | `< 1e-13` | **PASS** |
| `table_05.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `12` | `27` | `5.12e-12` | `< 1e-13` | **PASS** |
| `table_06.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `8` | `27` | `3.85e-12` | `< 1e-13` | **PASS** |
| `table_07.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `11` | `27` | `8.93e-12` | `< 1e-13` | **PASS** |
| `table_08.csv` | `12 / 12` | `49` | `3` / `0` (3 `co`) / `8` | `27` | `7.69e-12` | `< 1e-13` | **PASS** |
| `table_09.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `7` | `18` | `4.00e-12` | `< 1e-13` | **PASS** |
| `table_10.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `7` | `18` | `3.62e-12` | `< 1e-13` | **PASS** |
| `table_11.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `7` | `18` | `4.77e-12` | `< 1e-13` | **PASS** |
| `table_12.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `7` | `18` | `4.35e-12` | `< 1e-13` | **PASS** |
| `table_13.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `5` | `18` | `7.04e-12` | `< 1e-13` | **PASS** |
| `table_14.csv` | `8 / 8` | `49` | `2` / `0` (2 `co`) / `5` | `18` | `8.24e-12` | `< 1e-13` | **PASS** |
| `paper_tables_summary.csv` | `120 / 120` | `49` | `30` / `0` (30 `co`) / `100` | `270` | `8.93e-12` | `< 1e-13` | **PASS** |
| `diagnostics_summary.csv` | `133 / 133` | `49` | `59` / `133` / `126` | `222` | `1.70e-11` | `< 1e-13` | **PASS** |
| `convergence_temporal.csv` | `22 / 22` | `49` | `5` / `22` / `22` | `51` | `4.14e-12` | `< 1e-13` | **PASS** |
| `convergence_spatial.csv` | `30 / 30` | `49` | `5` / `30` / `30` | `75` | `3.33e-07`* | `< 1e-13` | **PASS** |

*\*Note on `convergence_spatial.csv` (`3.33e-07`):* Three plateau `CO` entries (`conv_p_2d_nonrect_o2` at $M=12$ `co_l2_area_normalized = 1.081e-4`, and `conv_p_3d_rect_t1` at $M=8$ `co_l2_lgl = co_l2_area_normalized = 1.066e-2`) occur where consecutive errors have plateaued at the $\mathcal{O}(\tau^2)$ temporal floor ($e_{i-1}/e_i \approx 1.00002$–$1.003$). Recalculating $\ln(e_{i-1}/e_i)/\ln(M_i/M_{i-1})$ from `.12g`-rounded CSV strings introduces a `3.33e-07` relative subtraction drift, whereas recalculation from the unrounded float64 JSON values matches to `< 1e-13`. The same `.12g` subtraction effect explains why recomputing `rel_diff_rms_vs_benchmark = |rms - b|/|b|` from `.12g`-rounded CSV `rms` differs by `~1e-5` on `8`-digit matches (`M=16`, `rel_diff=2.41e-8`), whereas computing from JSON float64 matches the stored `rel_diff_rms_vs_benchmark` to `8.99e-21`–`8.78e-18`.

### 3.2 Summary Aggregation & Raw JSON Parity

- **Summary Aggregation:** `paper_tables_summary.csv` (`120` rows) is byte-for-row identical (`==`) to the ordered concatenation of `table_03.csv` through `table_14.csv` (`6 × 12 + 6 × 8 = 120` rows).
- **JSON-to-CSV Parity:** All `4` summary/convergence CSVs match `paper_tables_summary.json`, `diagnostics_summary.json`, and `convergence_studies.json` with `0` mismatches and max relative difference `<= 4.95e-12` (pure `.12g` decimal formatting tolerance).

### 3.3 Independent Metric Recalculation from All `27` `.npz` Field Archives

Using independent `eval_legendre`-based LGL weights and independent analytical exact solutions $v_{\text{exact}}(\mathbf{x}, T)$ (zero `fractional_cable` imports), all `27` compressed `.npz` archives in `Numerical_Results/fields/` inside the ZIP were verified:

- **Exact Solution & `abs_error` Consistency:** `max |v_exact_ind - v_exact_stored| = 3.55e-15`; `max ||v_exact_ind - v_num| - abs_error_stored| = 3.55e-15`.
- **Jacobian Positivity:** Every node in all `27` meshes satisfies $\mathcal{J} > 0$, with global minimum `min(J) = 1.3879e-03` (`T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz`).
- **Metric Parity vs. CSVs (`27 / 27` exact matches):**
  - `rms` max rel. diff: `1.952e-12`
  - `l2_lgl` max rel. diff: `4.372e-12`
  - `l2_area_normalized` max rel. diff: `2.002e-12`
  - `linf` max rel. diff: `3.554e-12`
  - `domain_measure` max rel. diff: `1.050e-12`

Representative `.npz` verification entries:

| Archive (`Numerical_Results/fields/*.npz`) | DOFs (Blocks) | $\min \mathcal{J}$ | `rms` Rel. Diff | `l2_lgl` Rel. Diff | `domain_measure` Rel. Diff |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `T1_2D_T3_a05_b05_M32.npz` | `1,089` (`1`) | `2.500e-01` | `9.44e-13` | `2.10e-13` | `2.22e-16` |
| `T1_3D_T6_a06_b09_M20.npz` | `9,261` (`1`) | `1.250e-01` | `4.19e-13` | `1.69e-12` | `6.66e-16` |
| `T2_2D_T7_a03_b03_M40.npz` | `1,681` (`1`) | `2.467e+00` | `2.58e-13` | `4.31e-12` | `6.48e-14` |
| `T2_3D_T8_a01_b03_M20.npz` | `9,261` (`1`) | `3.876e+00` | `1.93e-12` | `4.37e-12` | `5.39e-15` |
| `T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz` | `4,356` (`4`) | `1.250e-01` | `3.09e-13` | `6.53e-13` | `1.48e-16` |
| `T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz` | `2,178` (`2`) | `2.011e-01` | `1.06e-12` | `7.22e-13` | `1.05e-12` |
| `T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz` | `3,267` (`3`) | `6.250e-02` | `1.07e-12` | `1.79e-12` | `1.48e-16` |
| `T3_2D_Omega4_8_block_octant_a05_b025_M32.npz` | `8,712` (`8`) | `7.926e-02` | `2.86e-13` | `4.32e-12` | `7.10e-13` |
| `T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz` | `18,522` (`2`) | `3.963e-02` | `1.85e-12` | `2.40e-12` | `7.34e-14` |
| `T4_3D_omega5_solid_stated_a02_b08_M20.npz` | `27,783` (`3`) | `1.794e-02` | `2.29e-13` | `4.64e-13` | `7.31e-14` |
| `T4_3D_omega6_single_block_inferred_a05_b08_M20.npz` | `9,261` (`1`) | `5.106e-03` | `5.42e-13` | `7.78e-13` | `6.02e-13` |
| `T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz` | `9,317` (`7`) | `1.388e-03` | `1.56e-12` | `1.04e-12` | `2.56e-13` |

### 3.4 Cell-by-Cell Excel Workbook Verification (`Fractional_Cable_All_Tables.xlsx`)

Our independent OOXML XML parser confirmed that `Tables/Fractional_Cable_All_Tables.xlsx` (`155,143` bytes) contains all `17` worksheets in exact order (`Table_Manifest`, `Table_03`..`Table_14`, `Paper_Tables_Summary`, `Diagnostics_Summary`, `Convergence_Temporal`, `Convergence_Spatial`). Across **`21,065` data cells** (plus all `17` header rows), there were **`0` mismatches**:
- `Table_Manifest` (`16 × 15 = 240` cells): exact `0.00e+00` match against `Validation/table_manifest.csv`.
- `Table_03`..`Table_14`, `Paper_Tables_Summary`, `Diagnostics_Summary`, `Convergence_Temporal`, `Convergence_Spatial` (`20,825` data cells): `max rel_diff vs CSV = 4.95e-12` (`Paper_Tables_Summary`), and `max rel_diff vs raw JSON float64 = 5.17e-16` (`Diagnostics_Summary`), proving the Excel workbook stores full IEEE-754 double-precision values matching the solver JSONs directly.

---

## 4. Figure-by-Figure Data Provenance Verification (`21 / 21` Figures)

Every figure exists in both `Figures/PNG/` (300 DPI RGB raster) and `Figures/PDF/` (valid `%PDF`..`%%EOF` vector PDF). Re-executing the [`figures_export.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/figures_export.py) renderers directly against the ZIP's extracted `Numerical_Results/` yielded **exact `plotted_stats` agreement (`21 / 21`)** with `Validation/figures_manifest_report.json` and **exact `0.0` artist-data array parity** on all tested line, bar, `QuadMesh`, and scatter artists:

| Figure Filename (`.png`/`.pdf`) | Experiment / Mathematical Quantity | Source CSV / JSON / Definition | Source Columns / Arrays | Transformation Before Plotting | Expected Axes, Labels & Units | Independently Verified Numerical Checks |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `Fig01.{png,pdf}` | Paper Fig. 1: 2D 8-node & 3D 20-node serendipity reference elements | [`fbm_2d.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/fbm_2d.py), [`fbm_3d.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/fbm_3d.py) | `REFERENCE_SEEDS_2D` `(8,2)`, `REFERENCE_SEEDS_3D` `(20,3)` | 3D oblique projection $p_x = \xi + 0.44\eta,\ p_y = \zeta + 0.40\eta$ | Reference $(\xi,\eta)$ and $(\xi,\eta,\zeta)$ axes (dimensionless) | Exact `8` & `20` seed coordinates; PNG `3056x1385`; `plotted_stats` match |
| `Fig02.{png,pdf}` | Paper Fig. 2: $\Omega_1$ trapezoid & $\Omega_2$ curvilinear quad | Analytic Sec. 3.4 boundary equations | Boundary curves in $(x,y)$ | Analytic polygon / 150-pt boundary sampling | Physical $(x,y)$ axes & analytic boundary annotations | Independent `scipy.integrate.quad` $\Omega_2$ area = `1.884319769668` (`diff = 3.20e-11`); PNG `2881x1382` |
| `Fig03.{png,pdf}` | Paper Fig. 3: $\Omega_3$ L-shape & $\Omega_4$ annular ring | Analytic Sec. 3.4 boundary equations | L-polygon & $r\in\{1,\sqrt{2}\}$ circles | 361-pt outer/inner `PathPatch` annulus | Physical $(x,y)$ axes with $1/2, 1, \sqrt{2}$ ticks | Exact bounds $[0,1]^2 \setminus [0,0.5]^2$ & $1 \le r^2 \le 2$; PNG `3056x1385` |
| `Fig04.{png,pdf}` | Paper Fig. 4: Stated solid $\Omega_5$ & sphere $\Omega_6$ | Analytic Sec. 3.4 boundary equations | Quarter-disk $r\le 1, z\in[0,1]$ & sphere $R=0.5$ | 3D oblique projection $0.94x - 0.62y,\ 0.16x - 0.56y + z$ | Physical $(x,y,z)$ axes; $\Omega_5$ contradiction noted in title | Exact bounds matching Sec. 3.4; PNG `2971x1374` |
| `Fig05.{png,pdf}` | Paper Fig. 5: Test 1 2D ($\alpha=\beta=0.5$, $[0,1]^2$, Table 3) error curve & $M=32$ error map | `paper_tables_summary.json` (`T1_2D_T3_a05_b05`), `T1_2D_T3_a05_b05_M32.npz` | `degree_M`, `rms`; `coords`, `abs_error`, `block_shapes` | Sorted by $M$; $\mathcal{O}(M^{-2})$ ref `rms[0]*(4/M)^2`; `(33,33)` C-order reshape | Left: log-log $M$ vs Discrete Error; Right: $(x,y)$ heatmap `|v - V^N|` | `Line2D` diff `0.0`; `QuadMesh` diff `0.0`; `clim=(0, 1.3047e-4)`; visual inspection PASS (`3425x1475`) |
| `Fig06.{png,pdf}` | Paper Fig. 6: Test 1 2D ($\alpha=\beta=0.5$, $[0,1]^2$, Table 3) CPU time & $M=32$ surface | `paper_tables_summary.json` (`T1_2D_T3_a05_b05`), `T1_2D_T3_a05_b05_M32.npz` | `degree_M`, `cpu_seconds`; `coords`, `v_num`, `block_shapes` | Sorted by $M$; `(33,33)` C-order reshape for `plot_surface` | Left: $M$ vs `CPU(s) [local hardware]`; Right: $(x,y,V^N(x,y,T))$ | `Line2D` diff `0.0`; nodal `v_num` in `[1.0, 7.3891]` (face-avg `clim=(1.0035, 7.3635)`); PNG `3433x1475` |
| `Fig07.{png,pdf}` | Paper Fig. 7: Test 1 3D ($(\alpha,\beta)=(0.6,0.9)$, $[0,1]^3$, Table 6) error & $M=20$ scatter | `paper_tables_summary.json` (`T1_3D_T6_a06_b09`), `T1_3D_T6_a06_b09_M20.npz` | `degree_M`, `rms`, `l2_lgl`; `coords`, `v_num` | Sorted by $M$; $\mathcal{O}(M^{-2})$ ref; direct 3D scatter | Left: log-log $M$ vs Error `[BLOCKED 3D norm]`; Right: $(x,y,z)$ scatter `$V^N$` | `Line2D` RMS/L2/ref diff `0.0`; Scatter `9,261` pts (`21^3`), color array diff `0.0`; visual PASS (`3431x1475`) |
| `Fig08.{png,pdf}` | Paper Fig. 8: Test 1 3D ($(\alpha,\beta)=(0.6,0.9)$, $[0,1]^3$, Table 6) CPU & $M=20$ boundary | `paper_tables_summary.json` (`T1_3D_T6_a06_b09`), `T1_3D_T6_a06_b09_M20.npz` | `degree_M`, `cpu_seconds`; `coords`, `v_num`, `boundary_mask`, `block_shapes` | Sorted by $M$; 6 exterior faces split into quad triangles | Left: $M$ vs `CPU(s)`; Right: $(x,y,z)$ boundary `$V^N$` | `Line2D` CPU diff `0.0`; `v_num` `[1.0, 20.0855]`; PNG `3434x1475` |
| `Fig09.{png,pdf}` | Paper Fig. 9: Test 2 2D ($\alpha=\beta=0.3$, $[0,\pi]^2$, Table 7) error & $M=40$ density | `paper_tables_summary.json` (`T2_2D_T7_a03_b03`), `T2_2D_T7_a03_b03_M40.npz` | `degree_M`, `rms`; `coords`, `v_num`, `block_shapes` | Sorted by $M$; `(41,41)` C-order reshape | Left: log-log $M$ vs Error; Right: $(x,y)$ density `$V^N$` | `Line2D` diff `0.0`; `QuadMesh` diff `0.0`; `clim=(-9.5137, 9.5137)`; PNG `3425x1475` |
| `Fig10.{png,pdf}` | Paper Fig. 10: Test 2 3D ($(\alpha,\beta)=(0.1,0.3)$, $[0,\pi]^3$, Table 8) error & $M=20$ boundary | `paper_tables_summary.json` (`T2_3D_T8_a01_b03`), `T2_3D_T8_a01_b03_M20.npz` | `degree_M`, `rms`, `l2_lgl`; `coords`, `v_num`, `boundary_mask`, `block_shapes` | Sorted by $M$; exterior boundary face quads | Left: log-log $M$ vs Error `[BLOCKED 3D norm]`; Right: $(x,y,z)$ `$V^N$` | `Line2D` RMS/L2/ref diff `0.0`; `9,261` DOFs; `v_num` `[-9.5137, 9.5137]`; PNG `3431x1475` |
| `Fig11.{png,pdf}` | Paper Fig. 11: Test 3 $\Omega_1$ 4-block ($M=32$, $(\alpha,\beta)=(0.4,0.8)$, Table 9) | `T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz` | `coords`, `abs_error`, `v_num`, `block_shapes` (`4x(33,33)`) | Per-block `(33,33)` reshape + white block edges | Left: $(x,y)$ `|v - V^N|`; Right: $(x,y)$ `$V^N$` | `4/4` `QuadMesh` arrays diff `0.0`; `abs_error <= 9.622e-4`; visual PASS (`3314x1490`) |
| `Fig12.{png,pdf}` | Paper Fig. 12: Test 3 $\Omega_2$ 2-block ($M=32$, $(\alpha,\beta)=(0.5,0.5)$, Table 10) | `T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz` | `coords`, `abs_error`, `v_num`, `block_shapes` (`2x(33,33)`) | Per-block `(33,33)` reshape + white block edges | Left: $(x,y)$ `|v - V^N|`; Right: $(x,y)$ `$V^N$` | `2/2` `QuadMesh` arrays diff `0.0`; `abs_error <= 8.339e-4`; PNG `2849x1484` |
| `Fig13.{png,pdf}` | Paper Fig. 13: Test 3 $\Omega_3$ 3-block ($M=32$, $(\alpha,\beta)=(0.25,0.75)$, Table 11) | `T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz` | `coords`, `abs_error`, `v_num`, `block_shapes` (`3x(33,33)`) | Per-block `(33,33)` reshape + white block edges | Left: $(x,y)$ `|v - V^N|`; Right: $(x,y)$ `$V^N$` | `3/3` `QuadMesh` arrays diff `0.0`; `abs_error <= 6.205e-4`; PNG `3267x1490` |
| `Fig14.{png,pdf}` | Paper Fig. 14: Test 3 $\Omega_4$ 8-block ($M=32$, $(\alpha,\beta)=(0.5,0.25)$, Table 12) | `T3_2D_Omega4_8_block_octant_a05_b025_M32.npz` | `coords`, `abs_error`, `v_num`, `block_shapes` (`8x(33,33)`) | Per-block `(33,33)` reshape + white block edges | Left: $(x,y)$ `|v - V^N|`; Right: $(x,y)$ `$V^N$` | `8/8` `QuadMesh` arrays diff `0.0`; `abs_error <= 1.314e-4`; PNG `3320x1490` |
| `Fig15.{png,pdf}` | Paper Fig. 15: Test 4 $\Omega_5$ hollow inferred ($M=20$, $(0.2,0.8)$, Table 13) | `T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz` | `coords`, `v_num`, `boundary_mask`, `block_shapes` (`2x(21,21,21)`) | Marching tetrahedra at `level=9.245e-2`; exterior boundary quads | Left: isosurface $(x,y,z)$; Right: boundary `$V^N$` | `6,304` finite triangles inside bbox; `v_num` `[-0.8644, 0.6331]` matching paper $[-0.8, 0.6]$; visual PASS (`3271x1558`) |
| `Fig15b_omega5_solid_stated.{png,pdf}` | Companion to Fig. 15: Stated solid $\Omega_5$ ($M=20$, Table 13 diagnostic) | `T4_3D_omega5_solid_stated_a02_b08_M20.npz` | `coords`, `v_num`, `boundary_mask`, `block_shapes` (`3x(21,21,21)`) | Marching tetrahedra at `level=9.245e-2`; exterior boundary quads | Left: isosurface $(x,y,z)$; Right: boundary `$V^N >= 0$` | `20,756` finite triangles inside bbox; `v_num` `[-1.15e-15, 1.0029]`, proving solid contradiction; visual PASS (`3221x1538`) |
| `Fig16.{png,pdf}` | Paper Fig. 16: Test 4 $\Omega_6$ 1-block sphere ($M=20$, $(0.5,0.8)$, Table 14) | `T4_3D_omega6_single_block_inferred_a05_b08_M20.npz` | `coords`, `v_num`, `boundary_mask`, `block_shapes` (`1x(21,21,21)`) | Marching tetrahedra at `level=7.879e-1`; exterior boundary quads | Left: isosurface $(x,y,z)$; Right: boundary `$V^N$` | `1,344` finite triangles; `v_num` `[0.1972, 1.0015]`; reproduces rounded-cube 3-edge seam; visual PASS (`3271x1532`) |
| `Fig16b_omega6_7block_M10.{png,pdf}` | Companion to Fig. 16: $\Omega_6$ 7-block cubed-sphere ($M=10$, Table 14 diagnostic) | `T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz` | `coords`, `v_num`, `boundary_mask`, `block_shapes` (`7x(11,11,11)`) | Marching tetrahedra at `level=7.879e-1`; exterior boundary quads | Left: isosurface $(x,y,z)$; Right: boundary `$V^N$` | `3,792` finite triangles; `v_num` `[0.0434, 1.0067]`; true spherical silhouette; visual PASS (`3331x1521`) |
| `FigS1_temporal_convergence.{png,pdf}` | Supplementary S1: Temporal-only $\mathcal{O}(\tau^2)$ convergence across 5 domains | `convergence_studies.json` (`temporal_rows`, `22` rows) | `experiment_id`, `tau`, `n_steps`, `rms`, `co_rms` | Sorted by descending `tau`; $\mathcal{O}(\tau^2)$ ref `0.06*tau^2` | Left: inverted log-log $\tau$ vs RMS; Right: semilogx $N$ vs `CO` | All `5` error & `CO` curves diff `0.0`; visual PASS (`3455x1467`) |
| `FigS2_spatial_convergence.{png,pdf}` | Supplementary S2: Spatial-only $p$-refinement convergence across 5 domains | `convergence_studies.json` (`spatial_rows`, `30` rows) | `experiment_id`, `degree_M`, `rms`, `l2_lgl` | Sorted by $M$; floored via `max(err, 1e-12)` for log axis | Left: $M$ vs `RMS` (`ylim 1e-7..1`); Right: $M$ vs `L2_LGL` | Unclamped points diff `0.0`; `conv_p_2d_rect_t2` $M=2$ (`1.186e-33`) floored to `1e-12` & clipped below `1e-7` (Sec. 7.2); visual PASS (`3455x1476`) |
| `FigS3_forcing_diagnostics.{png,pdf}` | Supplementary S3: Forcing convention ablation (`DEV-01`) across 6 nonlinear cases | `diagnostics_summary.json` (`18` forcing-variant rows) | `experiment_id`, `variant_id`, `degree_M`, `rms`, `continuous_residual_*` | Selected `6` cases × `3` variants; residuals floored at `1e-15`, `bottom=1e-17` | Left: log bar `RMS error at t=T`; Right: log bar `\|\|R_cont\|\|_inf` | All `18` RMS bars & `18` residual bars diff `0.0`; visual PASS (`3454x1472`) |

---

## 5. Independent Mathematical Checks

### 5.1 Symbolic & 50-Digit `mpmath` Checks (`manufactured.py`, WSGD, BDF2, LGL)

1. **Manufactured Solutions & Continuous Residuals:**
   - SymPy verified exact Laplacian eigenvalues for all 6 tests ($\Delta e^{x+y} = 2e^{x+y}$, $\Delta e^{x+y+z} = 3e^{x+y+z}$, $\Delta \cos(x)\cos(y) = -2\cos(x)\cos(y)$, $\Delta \cos(x)\cos(y)\cos(z) = -3\cos(x)\cos(y)\cos(z)$, $\Delta \sin(\pi x)\sin(\pi y) = -2\pi^2 \sin(\pi x)\sin(\pi y)$, $\Delta \sin(\pi x)\sin(\pi y)\sin(\pi z) = -3\pi^2 \sin(\pi x)\sin(\pi y)\sin(\pi z)$).
   - Independent 50-digit `mpmath` quadrature of Eq. (1.6) (using regularizing substitution $s = t - u^{1/(1-\gamma)}$) matched $\frac{\Gamma(p+1)}{\Gamma(p+1-\gamma)}t^{p-\gamma}$ to `0.0`–`5.35e-51` across representative `(p, alpha, beta, t)` cases.
   - Continuous residuals in [`manufactured.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/manufactured.py): `0.0` for `lhs_phi`, `<= 3.22e-15` for `rhs_phi_consistent`, and exact `|-2*Phi(v)|` (`diff <= 3.22e-15`) for `rhs_phi_printed`.
   - Theorem 1 Eq. (4.13) on Table 7 ($M=10$, $\tau=0.2$, $\beta=0.3$): bound $\frac{3}{2}+\tau^\beta w_0^{(1-\beta)} = 2.3330$; under `lhs_phi` ($\Phi_{\text{eff}} = v - v^3$, $L=1$), $\tau L = 0.2 < 2.3330$ (**satisfied**); under literal RHS ($\Phi = v^3-v$, $L_R = 270.53$), $\tau L_R = 54.106$ (**violated by `23.19x`**).

2. **WSGD Fractional Operators & BDF2 Time Discretization:**
   - SymPy generating-function expansion of $(1 + \frac{\gamma}{2} - \frac{\gamma}{2}e^{-z})((1 - e^{-z})/z)^\gamma$ yielded $1 + 0\cdot z + \frac{\gamma(-3\gamma-5)}{24}z^2 + \mathcal{O}(z^3)$, proving exact cancellation of the $\mathcal{O}(\tau)$ error term for shifts `(0, -1)`.
   - Numerical WSGD test on $t^3$ at $t=1$ ($\gamma=0.5$, $N=20, 40, 80, 160$) achieved empirical orders `[1.9893, 1.9947, 1.9974]`.
   - Lemma 3 Toeplitz convolution positivity (`N=60`): minimum symmetric-part eigenvalue strictly positive (`0.6837` at $\gamma=0.1$, `0.1255` at $\gamma=0.5$, `0.00823` at $\gamma=0.9$).
   - SymPy BDF2 expansion confirmed leading truncation term $-\frac{\tau^2}{3}v'''(t_n) + \mathcal{O}(\tau^3)$.

3. **LGL Nodes, Weights, Differentiation Matrix & Proposition 1:**
   - Compared [`lgl.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/lgl.py) against 50-digit `mpmath` Newton-polished Jacobi(1,1) roots for $M \in \{4, 8, 16, 32\}$: max node diff `1.11e-16`, max weight diff `1.67e-16`, max $D$-matrix diff `0.0`–`4.44e-16`? (checked against independent `ind_lgl`: `< 1e-13`), quadrature exactness $\le 4.44\times 10^{-16}$ for degrees $< 2M$, and spectral differentiation exactness $\le 3.98\times 10^{-13}$ for degrees $\le M$.
   - Proposition 1 at $M=6$ interior $-D_{\text{int}}^2$: $\|A - A^T\|_2 = 7.9163$ (non-symmetric), yet all eigenvalues are real (`max |imag| = 0.0`) and positive (`min eig = 2.4674`, symmetric part `min eig = 2.3781`).

### 5.2 Clean-Room Standalone Solver vs. Colab ZIP (2D & 3D Rectangular + Step-1 CN)

A completely standalone BDF2–WSGD + LGL + Newton solver (zero imports from `fractional_cable`) reproduced the Colab ZIP records to machine/solver precision and confirmed the final-step discrete algebraic residual $\|A V^N + \tau \Phi(V^N) - B^{(N)}\|_\infty$ on free DOFs:

| Case (Standalone Clean-Room Solver) | $M = N$ | Standalone `rms` | Colab ZIP `rms` | `rms` Rel. Diff | `l2_lgl` Rel. Diff | Final Discrete Residual ($\ell_\infty$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `T1_2D_T3_a05_b05` (2D Rect Linear) | `4` | `3.526692e-03` | `3.526692e-03` | `1.03e-13` | `9.91e-14` | `2.31e-14` |
| `T1_2D_T3_a05_b05` (2D Rect Linear) | `8` | `8.494906e-04` | `8.494906e-04` | `2.05e-12` | `2.37e-12` | `7.02e-13` |
| `T1_2D_T3_a05_b05` (2D Rect Linear) | `16` | `2.070925e-04` | `2.070925e-04` | `4.40e-11` | `4.71e-11` | `1.87e-11` |
| `T2_2D_T7_a03_b03` (2D Rect Nonlinear) | `10` | `3.682806e-03` | `3.682806e-03` | `2.48e-13` | `1.41e-13` | `2.56e-13` |
| `T2_2D_T7_a03_b03` (2D Rect Nonlinear) | `20` | `9.829515e-04` | `9.829515e-04` | `9.60e-13` | `1.46e-12` | `4.33e-12` |
| `T1_3D_T5_a05_b05` (3D Rect Linear) | `5` | `1.095006e-03` | `1.095006e-03` | `1.00e-12` | `8.05e-13` | `1.02e-12` |
| `T1_3D_T5_a05_b05` (3D Rect Linear) | `10` | `4.511379e-04` | `4.511379e-04` | `1.23e-11` | `1.23e-11` | `1.91e-11` |
| `T2_3D_T8_a01_b03` (3D Rect Nonlinear) | `5` | `1.531390e-02` | `1.531390e-02` | `2.77e-15` | `1.62e-16` | `8.53e-14` |
| `T2_3D_T8_a01_b03` (3D Rect Nonlinear) | `10` | `5.044530e-03` | `5.044530e-03` | `3.04e-14` | `1.81e-14` | `1.08e-12` |

**First-Step Crank–Nicolson vs. Linear Full-Weight Verification (Standalone Solver):**
- On Test 1 2D ($\alpha=\beta=0.5, M=4$, Table 3 paper value `3.5267e-03`):
  - `linear_full_weight`: `3.526692e-03` (`2.30e-06` rel diff)
  - `printed_half_weight_cn_midpoint` ($f(\tau/2)$): `1.507691e-03` (`57.25%` low)
  - `printed_half_weight_cn_avg` ($\frac{1}{2}(f(0)+f(\tau))$): `1.962927e-03` (`44.34%` low)
- On Test 2 2D ($\alpha=\beta=0.3, M=10$, Table 7 paper value `3.6828e-03`):
  - `linear_full_weight`: `3.682806e-03` (`1.57e-06` rel diff)
  - `implicit_newton_full_weight`: `3.688937e-03` (`0.167%` diff)
- **Why `linear_full_weight` preserves $\mathcal{O}(\tau^2)$:** Because every manufactured solution has $v(t) \sim t^p$ with $p \ge 2.2 > 2$, $v(0) = v'(0) = 0$, so freezing $\Phi(V^0) = \Phi(0) = 0$ at $t_1 = \tau$ incurs an $\mathcal{O}(\tau^{p+1})$ local truncation error (smaller than BDF2's $\mathcal{O}(\tau^3)$ local error).

### 5.3 Nonrectangular 2D & 3D FBM, Temporal/Spatial Convergence & Geometry Checks

- **Shape Functions & Patch Tests:** 2D 8-node and 3D 20-node serendipity shape functions satisfy Kronecker delta (`0.0`), partition of unity (`<= 4.44e-16`), and central-FD derivative parity (`<= 1.13e-09`). Harmonic and quadratic patch tests ($\Delta(x^2-y^2)=0$, $\Delta(x^2+y^2)=4$ on 2D curved $\Omega_2, \Omega_4$; $\Delta(x^2+y^2-2z^2)=0$, $\Delta(x^2+y^2+z^2)=6$ on 3D curved $\Omega_5, \Omega_6$) pass to `1.70e-12`–`3.16e-11` at interior nodes.
- **Multi-Block Interface Continuity on ZIP `.npz` Fields:** Across all multi-block archives (`Omega1` `134` cross-block pairs, `Omega2` `33`, `Omega3` `67`, `Omega4` `264`, `Omega5_hollow` `441`, `Omega5_solid` `1,323`, `Omega6_7block` `2,178`), the maximum $C^0$ value jump across coincident block nodes is `<= 1.05e-15` and boundary Dirichlet error is `0.0`.
- **$\Omega_5$ Contradiction & $\Omega_6$ Geometry Verification from ZIP `.npz`:**
  - `omega5_hollow_fig15_inferred` ($M=20$): $r_{xy} \in [0.9993, 1.4142]$, $V^N \in [-0.8644, +0.6331]$ (matches Fig. 15's $[-0.8, +0.6]$).
  - `omega5_solid_stated` ($M=20$): $r_{xy} \in [0.0, 1.0]$, $V^N \in [-1.15\times 10^{-15}, +1.0029]$ (strictly $\ge 0$, proving impossibility of Fig. 15's negative colorbar on the stated solid cylinder).
  - `omega6_single_block_inferred` ($M=20$): exterior boundary radius $r \in [0.4184, 0.5000]$ (max radial sag `0.08157`, reproducing Fig. 16's rounded-cube face flattening) vs. `omega6_7block_cubed_sphere` ($M=10$): $r \in [0.4602, 0.5316]$ (max radial error `0.03984`).
- **Temporal & Spatial Convergence:** `convergence_temporal.csv` (`22` rows) verifies $\mathcal{O}(\tau^2)$ across all `5` studies (`finest CO` in `[1.9729, 2.0363]`). `convergence_spatial.csv` (`30` rows) verifies exponential $p$-decay down to each study's $\mathcal{O}(\tau^2)$ floor.

---

## 6. Comparison Against the Original Paper (`paper.pdf` pp. 16–21)

Direct verification against the printed tables in [`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf) pp. 16–21 confirms **`0` transcription errors** across all `120` `benchmark_l2_error` and `90` `benchmark_co` fields, and **`0` internal `CO` arithmetic errors** (`> 5e-4`) within `paper.pdf` itself.

### 6.1 Calibrated Reproduction Tables (`Table 3`, `Table 4`, `Table 7` — `36 / 36` Rows Match)

| Table | $(\alpha, \beta)$ | $M=N$ | Paper $\mathcal{L}^2$ | ZIP `rms` | Abs. Diff | Rel. Diff | Paper `CO` | ZIP `co_rms` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Table 3** | $(0.1, 0.1)$ | `4` | `1.9966e-03` | `1.99664649025e-03` | `4.649e-08` | `2.328e-05` | — | — |
| **Table 3** | $(0.1, 0.1)$ | `8` | `4.8453e-04` | `4.84530295525e-04` | `2.955e-10` | `6.099e-07` | `2.0429` | `2.0429` |
| **Table 3** | $(0.1, 0.1)$ | `16` | `1.1542e-04` | `1.15420002783e-04` | `2.783e-12` | `2.411e-08` | `2.0697` | `2.0697` |
| **Table 3** | $(0.1, 0.1)$ | `32` | `2.7302e-05` | `2.73018012007e-05` | `1.988e-10` | `7.281e-06` | `2.0798` | `2.0798` |
| **Table 3** | $(0.5, 0.5)$ | `4` | `3.5267e-03` | `3.52669189938e-03` | `8.101e-09` | `2.297e-06` | — | — |
| **Table 3** | $(0.5, 0.5)$ | `8` | `8.4949e-04` | `8.49490590613e-04` | `5.906e-10` | `6.953e-07` | `2.0536` | `2.0536` |
| **Table 3** | $(0.5, 0.5)$ | `16` | `2.0709e-04` | `2.07092474270e-04` | `2.474e-09` | `1.195e-05` | `2.0363` | `2.0363` |
| **Table 3** | $(0.5, 0.5)$ | `32` | `5.0697e-05` | `5.06972345462e-05` | `2.345e-10` | `4.626e-06` | `2.0303` | `2.0303` |
| **Table 3** | $(0.9, 0.9)$ | `4` | `7.5133e-03` | `7.51326135697e-03` | `3.864e-08` | `5.143e-06` | — | — |
| **Table 3** | $(0.9, 0.9)$ | `8` | `1.9665e-03` | `1.96650245567e-03` | `2.456e-09` | `1.249e-06` | `1.9338` | `1.9338` |
| **Table 3** | $(0.9, 0.9)$ | `16` | `5.0525e-04` | `5.05247514810e-04` | `2.485e-09` | `4.919e-06` | `1.9606` | `1.9606` |
| **Table 3** | $(0.9, 0.9)$ | `32` | `1.2800e-04` | `1.28000024410e-04` | `2.441e-11` | `1.907e-07` | `1.9808` | `1.9808` |
| **Table 4** | $(0.1, 0.3)$ | `4`–`32` | `1.1439e-3`..`9.3358e-6` | `1.14393e-3`..`9.33584e-6` | `4.20e-11`..`2.94e-08` | `6.00e-07`..`2.57e-05` | `2.2616`..`2.3621` | `2.2616`..`2.3621` |
| **Table 4** | $(0.9, 0.5)$ | `4`–`32` | `7.7434e-3`..`1.2935e-4` | `7.74344e-3`..`1.29346e-4` | `3.66e-09`..`4.39e-08` | `4.53e-06`..`3.03e-05` | `1.9515`..`1.9846` | `1.9515`..`1.9846` |
| **Table 4** | $(0.4, 0.8)$ | `4`–`32` | `1.4367e-3`..`1.2300e-5` | `1.43671e-3`..`1.23000e-5` | `8.58e-12`..`6.55e-09` | `6.98e-07`..`4.56e-06` | `2.3682`..`2.2142` | `2.3682`..`2.2142` |
| **Table 7** | $(0.3, 0.3)$ | `10`–`40` | `3.6828e-3`..`2.5272e-4` | `3.68281e-3`..`2.52722e-4` | `1.48e-09`..`5.76e-09` | `1.51e-06`..`7.24e-06` | `1.9056`..`1.9669` | `1.9056`..`1.9669` |
| **Table 7** | $(0.6, 0.6)$ | `10`–`40` | `2.0043e-3`..`1.3831e-4` | `2.00430e-3`..`1.38310e-4` | `4.74e-10`..`4.43e-09` | `1.02e-06`..`8.23e-06` | `1.8956`..`1.9690` | `1.8956`..`1.9690` |
| **Table 7** | $(0.9, 0.9)$ | `10`–`40` | `8.8947e-4`..`6.1133e-5` | `8.89470e-4`..`6.11331e-5` | `1.29e-10`..`3.57e-09` | `4.32e-07`..`3.31e-05` | `1.8943`..`1.9750` | `1.8943`..`1.9750` |

### 6.2 Blocked 3D Rectangular & Reconstructed Nonrectangular Tables (`Tables 5, 6, 8, 9–14`)

All `84` rows in Tables 5, 6, 8, and 9–14 exhibit genuine $\mathcal{O}(\tau^2)$ convergence in the solver, while departing from `paper.pdf`'s printed numbers due to unresolved 3D discrete norm/node definitions (`ERR-E01`) or missing FBM block seeds/interface equations (`ERR-D03`, `ERR-D04`):

| Table (Domain) | `rms` Rel. Diff Range vs. Paper | `l2_lgl` Rel. Diff Range vs. Paper | `co_rms` Abs. Diff Range | Finest-$M$ Example ($(\alpha,\beta), M$) | Paper $\mathcal{L}^2$ | ZIP `rms` (`l2_lgl`) | Paper `CO` / ZIP `co_rms` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Table 5** ($[0,1]^3$) | `3.56e-02`–`5.99e-01` | `4.98e-01`–`2.04e+00` | `3.95e-02`–`3.15e-01` | `(0.5, 0.5), M=20` | `9.9845e-05` | `1.1418e-04` (`1.9327e-04`) | `1.8481` / `1.9870` |
| **Table 6** ($[0,1]^3$) | `1.06e-02`–`5.00e-01` | `7.09e-01`–`1.85e+00` | `3.66e-02`–`2.39e-01` | `(0.6, 0.9), M=20` | `8.2776e-05` | `9.4540e-05` (`1.6012e-04`) | `1.8766` / `2.0075` |
| **Table 8** ($[0,\pi]^3$) | `6.25e-03`–`2.15e-01` | `6.84e+00`–`1.01e+01` | `1.13e-02`–`1.90e-01` | `(0.75, 0.5), M=20` | `4.0498e-04` | `4.0751e-04` (`3.1963e-03`) | `1.9141` / `1.9254` |
| **Table 9** ($\Omega_1$) | `2.50e-01`–`9.01e-01` | `6.36e-01`–`1.06e+00` | `3.40e-03`–`2.92e+00` | `(0.4, 0.8), M=32` | `3.6144e-04` | `2.6810e-04` (`7.0049e-04`) | `1.9469` / `1.9503` |
| **Table 10** ($\Omega_2$) | `5.73e-02`–`7.45e-01` | `3.08e-01`–`9.83e-01` | `2.66e-03`–`1.89e+00` | `(0.5, 0.5), M=32` | `3.0461e-04` | `2.8410e-04` (`5.6922e-04`) | `1.9488` / `1.9515` |
| **Table 11** ($\Omega_3$) | `1.94e+00`–`2.49e+00` | `1.94e+00`–`2.59e+00` | `1.66e-02`–`1.87e-01` | `(0.25, 0.75), M=32` | `9.0304e-05` | `2.6627e-04` (`2.6605e-04`) | `1.9447` / `1.9614` |
| **Table 12** ($\Omega_4$) | `1.07e-02`–`3.38e-01` | `6.79e-02`–`1.62e+00` | `6.13e-03`–`6.20e-01` | `(0.5, 0.25), M=32` | `4.1717e-05` | `4.2900e-05` (`1.0567e-04`) | `1.9489` / `1.9550` |
| **Table 13** ($\Omega_5$) | `3.64e-02`–`7.48e-01` | `5.54e-01`–`7.77e-01` | `1.13e-02`–`2.05e+00` | `(0.2, 0.8), M=20` | `1.2551e-04` | `1.3009e-04` (`1.9511e-04`) | `1.9087` / `1.9200` |
| **Table 14** ($\Omega_6$) | `2.03e-03`–`2.35e-02` | `2.58e-01`–`4.41e-01` | `5.75e-03`–`2.11e-02` | `(0.5, 0.8), M=20` | `3.3023e-04` | `3.3090e-04` (`4.1533e-04`) | `1.9166` / `1.9224` |

---

## 7. Errors, Inconsistencies, and Nuances Discovered

### 7.1 Documented Paper Inconsistencies (Verified & Preserved)
- **`ERR-A01` (Nonlinear $\Phi(v)$ Sign Contradiction):** Eqs. (4.1)–(4.8) place $+\Phi(v)$ on the RHS, whereas every manufactured forcing in Tests 2–4 adds $+\Phi(v)$ to $\mathcal{L}[v]$ (yielding continuous residual $-2\Phi(v) \ne 0$ and violating Theorem 1 Eq. (4.13) by $23.19\times$ at Table 7 $M=10$ if placed on RHS). All `6` `max_iter_reached` records in `diagnostics_summary.csv` correspond strictly to these anti-dissipative RHS $+\Phi(v)$ diagnostic ablations.
- **`ERR-B01` (Step-1 Crank–Nicolson Formula):** Paper p. 8 prints a half-weight CN system with undefined $V^{1/2}$ that misses Table 3 by `44.3%–57.3%`, whereas calibrated `linear_full_weight` reproduces Table 3 to `2.30e-06`.
- **`ERR-C01` (Missing Rectangular Scaling & Index Notation):** Paper p. 8 omits $(2/(b_k-a_k))^2$ and writes $I_{M_x}$ instead of $I_{M_x+1}$.
- **`ERR-D01`–`ERR-D04` & `ERR-E01`:** False symmetry claim in Proposition 1; omitted 2D/3D FBM block seeds and interface equations; solid-vs-hollow $\Omega_5$ contradiction (Sec. 3.4/Fig. 4 vs. Fig. 15); unresolved 3D discrete norm on Tables 5, 6, 8; Table 9 single `CPU(s)` column ambiguity; conflicting Newton $\mathcal{N} \in \{5, 7, 8, 10\}$; unstated $M$ in Figs. 7, 8, 10, 15, 16; and Fig. 6/15/16 $U$ vs. $V^n$ label mismatch.

### 7.2 Pipeline, Validation, and Visual Nuances Discovered by This Audit
1. **Gaps in Automated `validate_all_outputs()` (`generate_all_figures_and_tables.py`):**  
   The Colab validation script passes all 10 of its built-in checks, and `Validation/validation_report.md` accurately reflects those 10 checks, **but** `validate_all_outputs()` does *not* check: (a) cell-by-cell numerical equality inside `Fractional_Cable_All_Tables.xlsx` (it only checks sheet names and row counts), (b) manifest SHA-256 verification against actual files, (c) `CO` recalculation beyond the finest temporal rows, (d) independent recalculation of `rms`/`l2_lgl` from the `.npz` arrays, or (e) `plotted_stats` for figures other than `Fig05` and `Fig09`. All five of those missing checks were independently performed and passed in this audit.
2. **`FigS2_spatial_convergence` $M=2$ Exact Cancellation & Visual Clipping:**  
   In `conv_p_2d_rect_t2` ($\Omega=[0,\pi]^2$, $v = t^{13/4}\cos x\cos y$), at $M=2$ the sole interior LGL node is $(\pi/2, \pi/2)$ where $\cos(\pi/2)=0$, causing exact nodal cancellation to `rms = 1.186e-33` (before jumping to `1.634e-4` at $M=4$ and plateauing at `~2.4e-6`). [`figures_export.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/figures_export.py) floors values via `max(rms, 1e-12)` and sets `ylim(1e-7, 1.0)`, so the $M=2$ marker lies off-chart below the bottom axis while the connecting line enters from below `1e-7` up to `M=4`.
3. **`FigS3_forcing_diagnostics` Residual Bar Flooring:**  
   On the right panel of `FigS3`, exact `0.0` continuous residuals (`lhs_phi` and `rhs_phi_consistent`) are clamped to `1e-15` with `bottom=1e-17` for log-scale visibility; the legend accurately labels them `<= 10^{-15}`.
4. **`Fig06` Surface Colorbar Limits:**  
   `plot_surface` sets artist `clim` from face-averaged cell values `(1.0035, 7.3635)`, whereas `plotted_stats` in `figures_manifest_report.json` records nodal `min`/`max` `(1.0, 7.3891)`.
5. **Cross-Platform BLAS Divergence on Unstable Diagnostics:**  
   Four `max_iter_reached` diagnostic runs (`T2_2D_T7_a03_b03` `forcing_rhs_phi_printed` $M=10, 20$ and `forcing_rhs_phi_consistent` $M=20$; `T2_3D_T8_a01_b03` `forcing_rhs_phi_printed` $M=10$) differ by `8.1e-7` to `91.2%` between Colab Linux and the local Windows `results/` due to chaotic non-convergent Newton trajectories amplification of BLAS rounding—confirming genuine live Colab execution. All `299` converged records match the local repo within `<= 2.26e-09` relative difference.
6. **Minor Notation Slip in Existing Report:**  
   [`01_main_technical_report.md`](file:///d:/Fractional_Cable_Research/reports/01_main_technical_report.md) line 65 prints WSGD shifts `(p, q) = (1, 0)` instead of `(0, -1)`, whereas [`paper.pdf`](file:///d:/Fractional_Cable_Research/paper.pdf) Lemma 3 (p. 10) and [`wsgd.py`](file:///d:/Fractional_Cable_Research/src/fractional_cable/wsgd.py) line 3 correctly use `(0, -1)`.

---

## 8. Remaining Limitations

1. **Authors' Original Code Unavailable:** The published article provides no source code or mesh files, so the calibrated 2D conventions (`linear_full_weight` Step 1 and `lhs_phi`) remain inferred rather than author-confirmed.
2. **Unspecified 3D Discrete Error Norm (`ERR-E01`):** Tables 5, 6, and 8 remain blocked for exact benchmark parity because neither `rms` nor `l2_lgl` nor `n_nodes = M` vs. `M+1` reproduces the published 3D numbers despite clean $\mathcal{O}(\tau^2)$ convergence.
3. **Unrecoverable Nonrectangular Block Topologies (`ERR-D03`, `ERR-D04`):** Exact paper reproduction for $\Omega_1$–$\Omega_6$ (Tables 9–14, Figs. 11–16) remains impossible without the authors' seed tables and interface equations.
4. **7-Block $\Omega_6$ Resolution Ceiling:** `Fig16b_omega6_7block_M10` is capped at $M=10$ (`9,317` DOFs) because $M=15, 20$ (`7` coupled 3D blocks) exceed standard workstation/Colab RAM for direct LU preconditioning.

---

## 9. Result Classification Matrix (`PASS` / `PARTIAL` / `BLOCKED` / `FAIL`)

| Artifact / Audit Category | Reproducibility & Data Lineage | Independent Mathematical Validity | Original Paper Benchmark Parity | Overall Classification |
| :--- | :---: | :---: | :---: | :---: |
| **Colab ZIP Archive (`98` entries, `testzip`, SHA-256, logs)** | **PASS** | **PASS** | N/A | **PASS** |
| **Excel Workbook (`17` sheets, `21,065` cells vs. CSV/JSON)** | **PASS** | **PASS** | N/A | **PASS** |
| **`table_03.csv`, `table_04.csv`, `table_07.csv` (`36` rows)** | **PASS** | **PASS** | **PARTIAL** (calibrated inference, `rel <= 3.31e-5`) | **PARTIAL** *(PASS math/repro; calibrated paper parity)* |
| **`table_05.csv`, `table_06.csv`, `table_08.csv` (`36` rows)** | **PASS** | **PASS** ($\mathcal{O}(\tau^2)$ verified) | **BLOCKED** (unspecified 3D norm, `ERR-E01`) | **BLOCKED** *(PASS math/repro; blocked paper parity)* |
| **`table_09.csv`..`table_14.csv` (`48` rows)** | **PASS** | **PASS** (verified on reconstructed meshes) | **BLOCKED** (missing seeds/interfaces & $\Omega_5$ contradiction) | **BLOCKED** *(PASS math/repro; blocked paper parity)* |
| **`paper_tables_summary.csv` (`120` rows)** | **PASS** | **PASS** | **PARTIAL / BLOCKED** (`36` calibrated + `84` blocked) | **PARTIAL** |
| **`diagnostics_summary.csv` (`133` rows)** | **PASS** | **PASS** (`6` expected RHS `max_iter`) | N/A (independent ablation suite) | **PASS** |
| **`convergence_temporal.csv` (`22` rows) & `convergence_spatial.csv` (`30` rows)** | **PASS** | **PASS** ($\mathcal{O}(\tau^2)$ & spectral decay) | N/A (independent verification suite) | **PASS** |
| **`Fig01`–`Fig04` (Paper Reference Schematics)** | **PASS** | **PASS** (exact seed & Sec. 3.4 defs) | **PASS** (matches Figs. 1–4 defs; $\Omega_5$ contradiction flagged) | **PASS** |
| **`Fig05`, `Fig06`, `Fig09` (2D Rect Computed Plots)** | **PASS** | **PASS** (`0.0` artist array parity) | **PARTIAL** (calibrated inference; live local CPU in `Fig06`) | **PARTIAL** |
| **`Fig07`, `Fig08`, `Fig10` (3D Rect Computed Plots)** | **PASS** | **PASS** (`0.0` artist array parity) | **BLOCKED** (unspecified 3D norm & unstated $M$) | **BLOCKED** |
| **`Fig11`–`Fig16`, `Fig15b`, `Fig16b` (FBM & Companion Plots)** | **PASS** | **PASS** (`0.0` artist parity; finite isosurfaces) | **BLOCKED** (reconstructed meshes; $\Omega_5$ contradiction) | **BLOCKED** |
| **`FigS1`, `FigS2`, `FigS3` (Supplementary Plots)** | **PASS** | **PASS** (`0.0` line/bar parity; `FigS2` $M=2$ clipped) | N/A (independent verification plots) | **PASS** |
| **Clean-Room Mathematical & Standalone Solver Checks** | N/A | **PASS** (`<= 4.71e-11` vs. ZIP; `<= 5.35e-51` RL) | N/A | **PASS** |
