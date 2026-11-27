# Figure Provenance, Data Lineage, and Fresh Regeneration Verification

**Target Publication:**
A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027.

**Verification Scope:**
This report documents the independent source-code audit, input data lineage, hard-coding inspection, statistical parity check, vector PDF validation, visual inspection, and fresh clean-directory regeneration of all **21 project figures** (42 raster/vector image files plus `figures_manifest_report.json`):
- **16 original paper figures:** `Fig01`–`Fig16` (corresponding to Figs. 1–16 of `paper.pdf`, pp. 5–22).
- **2 companion diagnostic figures:** `Fig15b_omega5_solid_stated` ($\Omega_5$ solid-vs-hollow contradiction proof) and `Fig16b_omega6_7block_M10` ($\Omega_6$ 7-block cubed-sphere topology comparison).
- **3 supplementary verification figures:** `FigS1_temporal_convergence` (temporal-only refinement), `FigS2_spatial_convergence` (spatial-only $p$-refinement), and `FigS3_forcing_diagnostics` (nonlinear $\Phi(v)$ forcing convention ablation).

---

## 1. Execution of Fresh Clean-Directory Regeneration

To verify that every committed figure in [`figures/`](../figures/) is genuinely produced by the project's Python codebase without reusing pre-existing image files or overwriting preserved artifacts, two independent fresh figure-generation runs were executed on **2026-11-27** inside the isolated Python `3.14.6` virtual environment (`Matplotlib 3.11.2`, `NumPy 2.5.3`, headless `Agg` backend):

```powershell
python scripts/generate_figures.py `
  --results-dir d:\Fractional_Cable_Research\results `
  --figures-dir $env:TEMP\fc_audit_env\figures_fresh `
  --log-dir $env:TEMP\fc_audit_env\logs_fresh
```

A second clean run (`figures_fresh_run2`) was executed immediately afterward into a separate empty directory to test run-to-run determinism directly. Full execution logs and SHA-256 inventories are archived in `professor_handover/evidence/figure_generation_log.txt`, `professor_handover/evidence/figure_provenance.csv`, and `professor_handover/evidence/figure_hashes.csv`.

### Summary of Regeneration Outcomes

| Verification Check | Result | Evidence |
| :--- | :---: | :--- |
| Clean output directory initially empty | **PASS** | Created fresh empty `$env:TEMP\fc_audit_env\figures_fresh` |
| Committed `figures/` preserved untouched | **PASS** | Zero timestamps or bytes modified in `d:\Fractional_Cable_Research\figures\` |
| Expected file count created | **PASS (`43 / 43`)** | `21` `.png` (300 DPI) + `21` `.pdf` (vector) + `1` `figures_manifest_report.json` |
| Total wall-clock generation time | **`35.71 s`** | UTC `2026-11-27T20:59:12Z` to `2026-11-27T20:59:47Z` |
| PNG SHA-256 exact match: Fresh Run 1 vs. Fresh Run 2 | **PASS (`21 / 21`)** | 100% byte-for-byte deterministic raster output |
| PNG SHA-256 exact match: Fresh Run 1 vs. Committed `figures/` | **PASS (`21 / 21`)** | Every single committed `.png` matches fresh generation byte-for-byte |
| Vector PDF structural validity (`%PDF-1.4` header, `%%EOF`, size) | **PASS (`21 / 21`)** | All 21 PDFs verified non-empty (`9.9 KB` to `2.29 MB`) with valid trailers |
| Hard-coded benchmark error / CPU / solution array audit | **PASS (`0` found)** | Inspected all `1,828` lines of [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) |
| Visual inspection of all 21 rendered PNG figures | **PASS (`21 / 21`)** | Axes, colorbars, mesh boundaries, isosurfaces, and provenance headers verified |

---

## 2. Conceptual/Schematic Figures vs. Computed Numerical Result Figures

A rigorous reproducibility audit must distinguish between programmatic schematic illustrations of mathematical definitions and plots driven by computed PDE solutions:

1. **Conceptual and Analytic Geometry Schematics (`Fig01`–`Fig04`, 4 figures):**
   - **`Fig01` (Paper Fig. 1, p. 5):** Programmatically plots the canonical 2D 8-node quadrilateral (`[-1,1]^2`) and 3D 20-node hexahedral (`[-1,1]^3`) serendipity reference elements directly from the module constants `REFERENCE_SEEDS_2D` ([`fbm_2d.py`](../src/fractional_cable/fbm_2d.py)) and `REFERENCE_SEEDS_3D` ([`fbm_3d.py`](../src/fractional_cable/fbm_3d.py)). No PDE solve is involved because Fig. 1 in the paper is a reference-element node-numbering diagram.
   - **`Fig02`, `Fig03`, `Fig04` (Paper Figs. 2–4, pp. 6–7):** Programmatically render the analytic boundary curves and surfaces of $\Omega_1, \Omega_2$ (`Fig02`), $\Omega_3, \Omega_4$ (`Fig03`), and the stated solid quarter-cylinder $\Omega_5$ and sphere $\Omega_6$ (`Fig04`) directly from the analytic boundary equations printed in Section 3.4 of `paper.pdf`. Notably, `Fig04` explicitly annotates that the paper's Section 3.4 / Fig. 4 solid quarter-cylinder ($0 \le r \le 1$) contradicts Fig. 15's hollow quarter-annulus rendering.

2. **Computed Numerical PDE and Convergence Figures (`Fig05`–`Fig16`, `Fig15b`, `Fig16b`, `FigS1`–`FigS3`, 17 figures):**
   - Every curve, bar, scatter point, 2D error/density pseudocolor map, 3D boundary surface, and 3D marching-tetrahedra isosurface in these 17 figures is computed dynamically from the solver outputs stored in [`results/paper_tables_summary.json`](../results/paper_tables_summary.json), [`results/diagnostics_summary.json`](../results/diagnostics_summary.json), [`results/convergence_studies.json`](../results/convergence_studies.json), and [`results/fields/*.npz`](../results/fields/).
   - **Zero hard-coded numerical results:** Inspection of [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) confirms that **no** published table error values, convergence rates, CPU timings, or pre-baked surface meshes are embedded in the plotting code. The only scalar configuration constants in `FIGURE_SPECS` are problem metadata (experiment IDs, $(\alpha,\beta)$ labels, degree $M$) and the two scalar contour levels (`isovalue = 0.09245` for `Fig15`/`Fig15b` and `isovalue = 0.7879` for `Fig16`/`Fig16b`) at which `marching_tetrahedra_isosurface` slices the computed 3D LGL solution array `v_num` loaded from `.npz`.

---

## 3. Complete 21-Entry Figure Provenance Table

All source functions reside in [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) (invoked via [`scripts/generate_figures.py`](../scripts/generate_figures.py) $\to$ `generate_all_figures` $\to$ `generate_figure`).

| # | Figure Filename (`.png` / `.pdf`) | Role & Paper Mapping | Generator Function | Input Data / Geometry Source | Data-Driven vs. Schematic | Hard-Coded Benchmarks? | Stats Match Data? | Deterministic PNG? |
| :-: | :--- | :--- | :--- | :--- | :--- | :-: | :-: | :-: |
| 1 | `Fig01.{png,pdf}` | Original paper (`Fig. 1`, p. 5) | `_render_fig01` | `fbm_2d.REFERENCE_SEEDS_2D` (8 seeds), `fbm_3d.REFERENCE_SEEDS_3D` (20 seeds) | Conceptual reference-element schematic | No | Yes (`8` & `20` seeds) | Yes (`SHA-256` exact) |
| 2 | `Fig02.{png,pdf}` | Original paper (`Fig. 2`, p. 6) | `_render_fig02` | Analytic boundary eqs. of $\Omega_1$ & $\Omega_2$ (Sec. 3.4) | Analytic geometry schematic | No | Yes (exact bounds) | Yes (`SHA-256` exact) |
| 3 | `Fig03.{png,pdf}` | Original paper (`Fig. 3`, p. 7) | `_render_fig03` | Analytic boundary eqs. of $\Omega_3$ & $\Omega_4$ (Sec. 3.4) | Analytic geometry schematic | No | Yes (exact bounds) | Yes (`SHA-256` exact) |
| 4 | `Fig04.{png,pdf}` | Original paper (`Fig. 4`, p. 7) | `_render_fig04` | Analytic boundary eqs. of solid $\Omega_5$ & sphere $\Omega_6$ (Sec. 3.4) | Analytic geometry schematic | No | Yes (exact bounds) | Yes (`SHA-256` exact) |
| 5 | `Fig05.{png,pdf}` | Original paper (`Fig. 5`, p. 16) | `_render_fig05` | `paper_tables_summary.json` (`T1_2D_T3_a05_b05`), `fields/T1_2D_T3_a05_b05_M32.npz` | Computed PDE results (RMS curve + $M=32$ $|v-V^N|$) | No | Yes (`max=1.3047e-4`) | Yes (`SHA-256` exact) |
| 6 | `Fig06.{png,pdf}` | Original paper (`Fig. 6`, p. 16) | `_render_fig06` | `paper_tables_summary.json` (`T1_2D_T3_a05_b05`), `fields/T1_2D_T3_a05_b05_M32.npz` | Computed PDE results (local CPU + $M=32$ surface $V^N$) | No | Yes (`max=7.3891`) | Yes (`SHA-256` exact) |
| 7 | `Fig07.{png,pdf}` | Original paper (`Fig. 7`, p. 17) | `_render_fig07` | `paper_tables_summary.json` (`T1_3D_T6_a06_b09`), `fields/T1_3D_T6_a06_b09_M20.npz` | Computed PDE results (3D RMS/$L^2_{\text{LGL}}$ + $M=20$ scatter) | No | Yes (`9261` nodes) | Yes (`SHA-256` exact) |
| 8 | `Fig08.{png,pdf}` | Original paper (`Fig. 8`, p. 17) | `_render_fig08` | `paper_tables_summary.json` (`T1_3D_T6_a06_b09`), `fields/T1_3D_T6_a06_b09_M20.npz` | Computed PDE results (local CPU + $M=20$ boundary $V^N$) | No | Yes (`[1.0, 20.086]`) | Yes (`SHA-256` exact) |
| 9 | `Fig09.{png,pdf}` | Original paper (`Fig. 9`, p. 19) | `_render_fig09` | `paper_tables_summary.json` (`T2_2D_T7_a03_b03`), `fields/T2_2D_T7_a03_b03_M40.npz` | Computed PDE results (RMS curve + $M=40$ density $V^N$) | No | Yes (`[-8.0, +8.0]`) | Yes (`SHA-256` exact) |
| 10 | `Fig10.{png,pdf}` | Original paper (`Fig. 10`, p. 19) | `_render_fig10` | `paper_tables_summary.json` (`T2_3D_T8_a01_b03`), `fields/T2_3D_T8_a01_b03_M20.npz` | Computed PDE results (3D RMS/$L^2_{\text{LGL}}$ + $M=20$ boundary) | No | Yes (`[-8.0, +8.0]`) | Yes (`SHA-256` exact) |
| 11 | `Fig11.{png,pdf}` | Original paper (`Fig. 11`, p. 20) | `_render_2d_fbm_pair` | `fields/T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz` | Computed 2D FBM PDE results ($\Omega_1$ 4-block, $M=32$) | No | Yes (`err<=9.622e-4`) | Yes (`SHA-256` exact) |
| 12 | `Fig12.{png,pdf}` | Original paper (`Fig. 12`, p. 20) | `_render_2d_fbm_pair` | `fields/T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz` | Computed 2D FBM PDE results ($\Omega_2$ 2-block, $M=32$) | No | Yes (`err<=8.339e-4`) | Yes (`SHA-256` exact) |
| 13 | `Fig13.{png,pdf}` | Original paper (`Fig. 13`, p. 21) | `_render_2d_fbm_pair` | `fields/T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz` | Computed 2D FBM PDE results ($\Omega_3$ 3-block, $M=32$) | No | Yes (`err<=6.205e-4`) | Yes (`SHA-256` exact) |
| 14 | `Fig14.{png,pdf}` | Original paper (`Fig. 14`, p. 21) | `_render_2d_fbm_pair` | `fields/T3_2D_Omega4_8_block_octant_a05_b025_M32.npz` | Computed 2D FBM PDE results ($\Omega_4$ 8-block, $M=32$) | No | Yes (`err<=1.314e-4`) | Yes (`SHA-256` exact) |
| 15 | `Fig15.{png,pdf}` | Original paper (`Fig. 15`, p. 22) | `_render_3d_fbm_pair` | `fields/T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz` | Computed 3D FBM isosurface & boundary ($\Omega_5$ hollow, $M=20$) | No | Yes (`[-0.858, +0.638]`) | Yes (`SHA-256` exact) |
| 16 | `Fig15b_omega5_solid_stated.{png,pdf}` | Companion figure (to `Fig. 15`) | `_render_3d_fbm_pair` | `fields/T4_3D_omega5_solid_stated_a02_b08_M20.npz` | Computed 3D FBM isosurface & boundary ($\Omega_5$ solid, $M=20$) | No | Yes (`[0.0, 1.0029]`)* | Yes (`SHA-256` exact) |
| 17 | `Fig16.{png,pdf}` | Original paper (`Fig. 16`, p. 22) | `_render_3d_fbm_pair` | `fields/T4_3D_omega6_single_block_inferred_a05_b08_M20.npz` | Computed 3D FBM isosurface & boundary ($\Omega_6$ 1-block, $M=20$) | No | Yes (`[0.180, 1.0015]`) | Yes (`SHA-256` exact) |
| 18 | `Fig16b_omega6_7block_M10.{png,pdf}` | Companion figure (to `Fig. 16`) | `_render_3d_fbm_pair` | `fields/T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz` | Computed 3D FBM isosurface & boundary ($\Omega_6$ 7-block, $M=10$) | No | Yes (`[0.043, 1.0067]`) | Yes (`SHA-256` exact) |
| 19 | `FigS1_temporal_convergence.{png,pdf}` | Supplementary (`S1`) | `_render_figs1` | `results/convergence_studies.json` (`temporal_rows`, 22 rows) | Computed decoupled temporal convergence & CO plot | No | Yes (`1.203e-5..9.403e-3`) | Yes (`SHA-256` exact) |
| 20 | `FigS2_spatial_convergence.{png,pdf}` | Supplementary (`S2`) | `_render_figs2` | `results/convergence_studies.json` (`spatial_rows`, 30 rows) | Computed decoupled spatial $p$-refinement plot | No | Yes (`1.186e-33..1.509e-1`) | Yes (`SHA-256` exact) |
| 21 | `FigS3_forcing_diagnostics.{png,pdf}` | Supplementary (`S3`) | `_render_figs3` | `results/diagnostics_summary.json` (forcing convention rows) | Computed $\Phi(v)$ convention RMS & continuous residual bar chart | No | Yes (`max res=1703.13`) | Yes (`SHA-256` exact) |

*\*Audit note on `Fig15b_omega5_solid_stated`: Between the earlier `2026-11-27T17:02:54Z` manifest and the `2026-11-27T19:15Z` verification rerun of `T4_3D_omega5_solid_stated_a02_b08_M20.npz` (27,783 DOFs, multi-threaded OpenBLAS LU), `field_max` in JSON metadata shifted by $4.44\times 10^{-15}$ (`1.002915685979591` vs. `1.0029156859795954`, 20 IEEE-754 float64 $\epsilon$), leaving `n_isosurface_triangles = 20,756` and the 300-DPI raster `Fig15b_omega5_solid_stated.png` **100% byte-for-byte identical** (`SHA-256: FDF016EDC7...`). Between Fresh Run 1 and Fresh Run 2 on the current `results/`, all 21 `plotted_stats` dictionaries and all 21 PNG hashes match identically with zero discrepancy.*

---

## 4. Cryptographic Hash Comparison and Vector PDF Verification

### 4.1 Raster PNG Determinism (`21 / 21` Exact SHA-256 Match)

Every 300-DPI PNG generated in `figures_fresh` (Run 1) and `figures_fresh_run2` (Run 2) achieved an **exact byte-for-byte SHA-256 match** with the committed file in [`figures/`](../figures/):

| Figure ID | PNG Size (Bytes) | PNG SHA-256 (Committed = Fresh Run 1 = Fresh Run 2) | Fresh PDF Size (Bytes) | PDF Valid (`%PDF`..`%%EOF`) |
| :--- | ---: | :--- | ---: | :---: |
| `Fig01` | `99,737` | `0FF82CA873778C1A474F0E140A541FEA2818FF3A349A2BA06DFB50BB424823A5` | `9,881` | PASS |
| `Fig02` | `129,708` | `50DA9012A526EA9EB638A119DFDFAA3527A7ACC47F04DE4682C751C2C80EA157` | `14,018` | PASS |
| `Fig03` | `129,875` | `5F56C5433864F855EEC60A197E42D3E2BFD4BBAD25E15D89240E3D72652C883E` | `14,934` | PASS |
| `Fig04` | `230,311` | `CF2EA45954590262FA8B31F43F8D780736A10D81CFF9A4D23A9CA54DB7C56D5F` | `27,479` | PASS |
| `Fig05` | `835,088` | `3C177F0F41B04E4E08E244640FAA3B73ACCE19C061673DC373DEF65ECB3AC2D3` | `549,069` | PASS |
| `Fig06` | `475,044` | `278978191840D372630E9FFBFE2ACA17927A1B3F7F920FB051DD30D96895ABCD` | `58,556` | PASS |
| `Fig07` | `1,389,620` | `776C2F4A869D69D40A8EEDCAD3A9018C53B517757039DFED6698646FB089FCA0` | `2,289,045` | PASS |
| `Fig08` | `498,082` | `B5143978C81FD0BD87B2AF51C400B1E3F4D04CCCAA617311DFC7554C5A81B8E5` | `114,159` | PASS |
| `Fig09` | `769,988` | `29B1A13AB22A243E7644B7DE60D492F996013AB84D911BA4B4E8E572F3AB677C` | `508,354` | PASS |
| `Fig10` | `597,674` | `3B443B4D42F10008FF9ABE054598BD5CF55EF2B75C1D55712AE54ECFFADEE58B` | `112,918` | PASS |
| `Fig11` | `1,278,584` | `C4840B7D6F6C21B471A98795DC608699E038A4A0A7B6B0ED240214F16FFEC8E5` | `989,741` | PASS |
| `Fig12` | `922,648` | `4752F91B62F00F4312327962D4A52580314722D124BBC3BE71343A5F3DEBB51C` | `652,523` | PASS |
| `Fig13` | `1,173,068` | `68D74E11C263C0E2FC7FF83D8F70275E6A19B0E3BEED0BC3111D79F437A8DF5D` | `928,351` | PASS |
| `Fig14` | `1,234,521` | `6B3CDD9C1EDC708721C298439742BEFD4A8A85D07F1B346E039BBE38BF36B141` | `919,907` | PASS |
| `Fig15` | `621,544` | `1E72D02DAB172FE0451BB3A23D4BFFE168D239F884D013EA00FC0F03D0FA3FED` | `350,872` | PASS |
| `Fig15b_omega5_solid_stated` | `582,449` | `FDF016EDC76354DC20AF4FAAC46517E1799E617E09D1EE84F1BC2BBCC0CA434B` | `802,677` | PASS |
| `Fig16` | `621,430` | `B0CFA34E3CF2BCF5A83487EF95843567521965CD1CE12DF04C340B557F73C695` | `124,441` | PASS |
| `Fig16b_omega6_7block_M10` | `556,689` | `47C862BA35F4E4E1FB6579D3C55B90EA31B7457D240349B648CEB2BC9064E1F3` | `133,032` | PASS |
| `FigS1_temporal_convergence` | `412,021` | `4F676233D31F13E3D478AC2532837BFC8F566B75BAFF7BB0DFD46F8167106217` | `34,339` | PASS |
| `FigS2_spatial_convergence` | `436,498` | `A64A429622D5B642B6FAE63E9B5E84AF1A25126DBC5C5932939017F955CB05A4` | `35,164` | PASS |
| `FigS3_forcing_diagnostics` | `193,893` | `70BEA93D8DDC1D297E5464472DF322056672CA60EE271F7561AFD30BF41D6EED` | `31,111` | PASS |

### 4.2 Vector PDF Behavior and Validation

By default, Matplotlib's PDF backend writes `/CreationDate (D:YYYYMMDDHHMMSS...)` into the PDF document info dictionary, so raw PDF file SHA-256 hashes naturally differ across timestamps even when all vector drawing streams are identical (`20 / 21` PDFs have identical byte lengths to the last byte, and `Fig15b` differs by 46 bytes in deflate stream compression due to the $4.44\times 10^{-15}$ float64 ULP vertex coordinate mentioned above). Every fresh `.pdf` was programmatically verified to begin with `%PDF-1.4`, terminate with `%%EOF`, and contain complete non-empty vector page streams.

---

## 5. Visual Inspection Summary of All 21 Figures

All 21 PNG images were directly inspected during this audit:
- **Reference & Domain Schematics (`Fig01`–`Fig04`):** `Fig01` displays all 8 quadrilateral and 20 hexahedral seed nodes with dashed hidden back-edges matching Fig. 1 of `paper.pdf`. `Fig02`–`Fig04` accurately plot the purple shaded regions, coordinate axes, algebraic boundary labels, and the explicit $\Omega_5$ contradiction notice on `Fig04`.
- **2D & 3D Rectangular PDE Plots (`Fig05`–`Fig10`):** `Fig05` and `Fig09` show clean $\mathcal{O}(M^{-2})$ RMS convergence curves matching Tables 3 and 7 alongside smooth 2D pseudocolor fields. `Fig07`, `Fig08`, and `Fig10` plot both RMS and $L^2_{\text{LGL}}$ curves (transparently labeled `[BLOCKED 3D norm]`) and disclose `M = 20; unstated in paper` on the 3D scatter and boundary surface panels.
- **2D Nonrectangular FBM Plots (`Fig11`–`Fig14`):** All four domains ($\Omega_1$ 4-block trapezoid, $\Omega_2$ 2-block curved quadrilateral, $\Omega_3$ 3-block L-shape, $\Omega_4$ 8-block annulus) display continuous solution density contours across internal block seams (thin white lines) and vanishing homogeneous Dirichlet error along outer boundaries.
- **3D Nonrectangular FBM & Companion Plots (`Fig15`, `Fig15b`, `Fig16`, `Fig16b`):** `Fig15` reproduces the negative $[-0.8, +0.6]$ colorbar lobes on the radial cuts of the hollow quarter-annulus, whereas `Fig15b` visually proves $V^N \ge 0$ (`[0.0, 1.0]`) everywhere on the stated solid quarter-cylinder. `Fig16` reproduces the rounded-cube silhouette (`[0.1, 0.9]^3`) of the 1-block radially projected sphere, whereas `Fig16b` demonstrates true spherical curvature on the 7-block cubed-sphere mesh.
- **Supplementary Verification Plots (`FigS1`–`FigS3`):** `FigS1` shows all five decoupled temporal trajectories clustering tightly around slope $2.0$; `FigS2` shows steep exponential spectral $p$-convergence plateauing cleanly at each fixed $\mathcal{O}(\tau^2)$ temporal floor; and `FigS3` illustrates the $3\text{--}5$ order-of-magnitude error blow-up when the printed RHS $+\Phi(v)$ convention is paired with $f_{\text{paper}}$.
