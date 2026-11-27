# Decision Log (Governance & Technical Baseline)

**Project:** Independent BDF2–WSGD Legendre Finite Block Reproduction (`paper.pdf`)  
**Maintained under Requirement R1 / R3 / R4**

> **Change-Control Rule:** All diagnostic variants, calibrated inferences, reconstructed geometries, and any future modifications to the six reference specification files in `research/` MUST be logged here with timestamp, rationale, and exact change details. `paper.pdf` and `research/` must NOT be modified without an explicit logged decision.

---

## D-001: Workspace Confirmation & Reference Specification Integrity (2026-11-27)
- **Context:** Requirement R1 (`ORIGINAL_REQUEST.md`).
- **Decision:** Confirmed `d:\Fractional_Cable_Research` (absolute path) as the active working directory.
- **Verification:** Confirmed `d:\Fractional_Cable_Research\paper.pdf` (`4,292,949` bytes) and all six reference specification files in `d:\Fractional_Cable_Research\research\` are present and untouched by Milestone 0:
  - `research/equation_audit.md` (`37,755` bytes)
  - `research/experiment_manifest.csv` (`32,232` bytes)
  - `research/figure_manifest.csv` (`16,951` bytes)
  - `research/reproduction_checklist.md` (`20,538` bytes)
  - `research/reproduction_spec.md` (`56,343` bytes)
  - `research/unresolved_questions.md` (`26,705` bytes)
- **Git Baseline Note:** Pre-existing unstaged diffs on `research/*` in the unborn `master` repository were observed at Step 0; per R1, `research/*` is treated as read-only and `git checkout` / `git restore` must never be run on `research/`.

---

## D-002: Live Python Environment & Permitted Dependency Pinning (2026-11-27)
- **Context:** Requirement R2 & Clean-Room Rule.
- **Observed Environment:**
  - OS / Hardware: `Windows-11-10.0.26200-SP0`, `Intel(R) Core(TM) i5-14400F` (10 cores, 16 logical processors)
  - Python executable: `C:\Users\momen\AppData\Local\Python\pythoncore-3.14-64\python.exe`
  - Python version: `3.14.6 (tags/v3.14.6:c63aec6, Jun 10 2026, 10:26:10) [MSC v.1944 64 bit (AMD64)]`
- **Pinned Core Runtime/Test Stack (`requirements.txt`):**
  - `numpy==2.5.3`
  - `scipy==1.18.1`
  - `matplotlib==3.11.2`
  - `pytest==9.1.1`
- **Pinned Dev/Verification-Only Stack (`requirements-dev.txt`):**
  - `sympy==1.14.0` *(strictly restricted to verification/audit scripts and tests; forbidden inside `src/fractional_cable/`)*
  - `mpmath==1.3.0`
- **Observed Optional Utilities (not required by core solver):** `pandas==3.0.6`, `pillow==12.3.0`, `PyYAML==6.0.3`.
- **Clean-Room Rule:** Third-party packages implementing BDF2, WSGD, fractional PDE solvers, LGL differentiation matrices, spectral collocation, finite block methods, or mapped Laplacians are strictly prohibited.

---

## D-003: Locked 11-Module Architecture & Shared Interface Contracts (2026-11-27)
- **Context:** Requirement R2 & `PROJECT.md`.
- **Decision:** Locked `src/fractional_cable/types.py` before parallel module implementation, establishing 1-to-1 ownership across 11 modules (`manufactured.py`, `bdf2.py`, `wsgd.py`, `lgl.py`, `rectangular.py`, `fbm_2d.py`, `fbm_3d.py`, `solver.py`, `experiments.py`, `metrics.py`, `figures_export.py`).
- **Locked Global Conventions:**
  1. **1D LGL Node Ordering:** Descending nodes $x_0 = +1.0 > x_1 > \dots > x_M = -1.0$ of length $M+1$ (`n_nodes_per_axis = degree + 1`), matching Definition 2.1 (`D[0,0] = +M*(M+1)/4`, `D[M,M] = -M*(M+1)/4`).
  2. **Tensor-Product Flattening:** Strict C-order (`indexing="ij"`, `.ravel(order="C")`):
     - 2D: `idx = i * ny + j`, `D_x = kron(D_x_1d, I_ny)`, `D_y = kron(I_nx, D_y_1d)`.
     - 3D: `idx = (i * ny + j) * nz + k`, `D_x = kron3(D_x_1d, I_ny, I_nz)`, etc.
  3. **Multi-Block Global DOF Ordering:** Concatenation of per-block flattened arrays; adjacent block interface nodes are retained per block and coupled via `InterfaceSpec` (`InterfacePair(node_a, node_b, normal, is_junction)`).
  4. **Matrix Typing (`MatrixLike`):** `FloatArray | spmatrix | sparray` on SciPy `1.18.1` (`scipy.sparse.issparse`-compatible).

---

## D-004: Calibrated 2D Rectangular Defaults vs. Labelled Diagnostics (2026-11-27)
- **Context:** Requirements R3, R4 & `research/equation_audit.md` / `research/reproduction_checklist.md`.
- **Decision (2D Rectangular Calibrated Inferences — authors' own code unconfirmed):**
  - **Nonlinear reaction placement (`forcing_convention`):** Default `"lhs_phi"` ($\mathcal{A} V + \tau\Phi(V) = \mathcal{B}$ with $f_{\text{paper}}$). Diagnostic alternatives `"rhs_phi_printed"` and `"rhs_phi_consistent"` must remain explicitly selectable and continuous manufactured-solution residuals computed and reported for both LHS and RHS forms.
  - **First time step (`step1_scheme`):** Default `"linear_full_weight"` ($\Phi$ frozen at $V^0$: $(1+\tau^\beta w_0^{(1-\beta)})V^1 - \tau^\alpha w_0^{(1-\alpha)}\Delta^{(2)} V^1 = \tau f(t_1) - \tau\Phi(V^0)$). Diagnostic alternatives `"implicit_newton_full_weight"`, `"printed_half_weight_cn_midpoint"`, and `"printed_half_weight_cn_avg"` remain explicitly labelled diagnostics.
  - **Rectangular Physical Scaling:** $\mathbf{D}_k = \frac{2}{b_k - a_k}\mathbf{D}$ on $[a_k, b_k]$.
  - **2D Rectangular Error Metric:** Plain RMS over all $(M+1)^2$ nodes at $t = T$.
- **Governance Rule for Diagnostics & 3D/FBM:**
  - All 3D and FBM runs must log all candidate error norms (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`) and $M$ vs. $M+1$ node-count diagnostics without silently promoting unconfirmed conventions.
  - Any geometric reconstruction (`reconstructed_blocked`) must set `is_reconstructed = True` and `geometry_status = "reconstructed_blocked"` on `SpatialOperator`, and every diagnostic variant run in experiments must be logged in `decision_log.md` and run logs.

---

## D-005: Alignment of Section 3.3 Continuity Wording & AST Clean-Import Hardening (2026-11-27)
- **Context:** Milestone 0 Independent Review (`reviewer_m0`) Minor Findings 1 & 2.
- **Decision:**
  1. Aligned `reports/deviations.md` (`DEV-06`) and `reports/geometry_status.md` wording strictly with `research/equation_audit.md:233`: classified the p. 6 Section 3.3 continuity-order text as garbled in text extraction and uncertain (only visually resembling $C^1$), while noting mathematically that quadratic 8-node and 20-node isoparametric serendipity mappings provide only $C^0$ geometric continuity.
  2. Extended `tests/test_milestone0_contract.py::test_clean_import_without_sympy_or_prohibited_packages` to AST-scan all `.py` files under `src/fractional_cable/` for prohibited imports and verify `"sympy" not in sys.modules` in a clean subprocess import.

---

## D-006: Milestone 4 `solver.py` Pre-Condensation, LU Caching (`dense_free_threshold=23000`), and Preconditioned GMRES Newton (2026-11-27)
- **Context:** Profiling on `i5-14400F` (`31.8 GB` RAM) revealed that unoptimized `solver.py` timed out (`>60s` per solve) on 3D `M=20` due to SuperLU's default `COLAMD` fill-in (`>50M` nnz) and spent `10x-100x` extra time rebuilding `lil_matrix` boundary/interface rows and re-factorizing Jacobians on every Newton iteration.
- **Decision:**
  1. Implemented static exterior-Dirichlet and interface pre-condensation (`_PreparedSystem`) once per linear system (`a1` for Step 1, `a_bdf2` for $n \ge 2$), replacing `sp.lil_matrix` row loops with vectorized COO/CSR assembly and vectorized flux-matrix extraction (`_compute_flux_matrix`).
  2. Cached a single LU factorization of the condensed `(n_free, n_free)` matrix `A_free`:
     - Uses multi-threaded BLAS3 `scipy.linalg.lu_factor` for `n_free <= 23000` (`_DENSE_FREE_THRESHOLD = 23000`), and `scipy.sparse.linalg.splu(..., permc_spec="MMD_AT_PLUS_A")` otherwise (`COLAMD` eliminated everywhere).
     - **Empirical Benchmark Justification (`omega5_solid_stated` at `M=20`):** Measured `n_dof = 27,783`, `n_free = 22,800`, `nnz = 22,801,834` in `A_free`. On this `31.8 GB` RAM host, dense `la.lu_factor` (`~4.16 GB` array, zero OOM) completed in `54.94s` (`lu_solve = 0.6765s`), outperforming sparse `splu(MMD_AT_PLUS_A)` on dense curved 3D blocks.
  3. Solved Newton updates for `n_free > 300` via **right-preconditioned GMRES** (`(A_free + diag_add) A_free^{-1} y = neg_res`, `delta = A_free^{-1} y`, `scipy.sparse.linalg.gmres(..., rtol=1e-13, atol=1e-14, restart=30, maxiter=4)`), clustering eigenvalues near `1` without `O(M^4 * eps)` matrix-vector roundoff on flux rows, using `la.lu_factor(..., overwrite_a=True)` on sparse-assembled systems to halve peak memory (`~4.2 GiB` vs `~8.9 GiB` at `n_free=22,800`), with automatic direct LU fallback when `info != 0`.
- **Verification:** All 116 existing tests pass with `~3.2x` suite speedup (`81.68s` vs `262.19s`), and dedicated parity tests in `tests/test_experiments.py` confirm `atol=1e-11` agreement and identical `newton_iters_per_step` against step-by-step uncondensed direct `np.linalg.solve`.

---

## D-007: Milestone 4 Experiment Manifest, 3D FBM Feasibility Boundary, Diagnostics & Convergence Configs (2026-11-27)
- **Context:** Requirements R3, R4, R5, and Milestone 4 execution (`configs/experiments_paper.json`, `configs/convergence_studies.json`).
- **Decision:**
  1. **`omega6_7block_cubed_sphere` Feasibility Boundary (`M=5, 10` vs. `M=15, 20`):** The 7-block cubed-sphere reconstruction produces `28,672` DOFs (`14.21M` nnz) at `M=15` and `64,827` DOFs (`61.40M` nnz, `>25 GB` dense) at `M=20`, exceeding direct-LU memory/time limits on standard 8–32 GB workstations. Milestone 4 runs `omega6_7block_cubed_sphere` at `M=5` (`1,512` DOFs) and `M=10` (`9,317` DOFs) while running `omega6_single_block_inferred` across full `M=5, 10, 15, 20` (`<= 9,261` DOFs, `n_free <= 6,859`).
  2. **30-Row Manifest & Governance Labels (`configs/experiments_paper.json`):** Preserved all 30 manifest rows (`N=M`) from `research/experiment_manifest.csv`, tagging Tables 3, 4, 7 as `calibrated_pass` and Tables 5, 6, 8–14 as `blocked_unresolved` while recording all four discrete norms (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`) and saving `.npz` field snapshots for all figure-linked runs (Figs. 5–16).
  3. **Diagnostic Suite (`diagnostics`):** Included explicit runs for `forcing_convention` (`lhs_phi`, `rhs_phi_printed`, `rhs_phi_consistent` with continuous residuals), `step1_scheme` (`DEV-02`), `M` vs. `M+1` node counts on 3D/FBM (`Q4`), `newton_max_iter` / `inf_abs` vs. `inf_rel` (`DEV-07`), and topology/coupling comparisons across `omega1`–`omega6` (including both `omega5_hollow_fig15_inferred` and `omega5_solid_stated`).
  4. **Separate Convergence Studies (`configs/convergence_studies.json`):** Configured 5 temporal-only and 5 spatial-only refinement studies across 2D & 3D rectangular and nonrectangular domains (`omega2`, `omega3`, `omega5_hollow_fig15_inferred`, `omega6_single_block_inferred`) with documented fixed complementary resolutions.

---

## D-008: Milestone 5 Figure Rendering Architecture, Pure-NumPy Isosurfaces & Contradiction Companions (2026-11-27)
- **Context:** Requirement R5, `research/figure_manifest.csv`, `DEV-04`, `DEV-09`, and Clean-Room Import Rule.
- **Decision:**
  1. **Pure-NumPy Marching Tetrahedra (`marching_tetrahedra_isosurface`):** Implemented 6-tetrahedra Kuhn decomposition per `(nx-1) x (ny-1) x (nz-1)` curvilinear hexahedral cell with exact linear interpolation and two-sided directional shading via Matplotlib `projection="3d"` `plot_trisurf` (zero `mpl_toolkits` direct imports) for Figs. 15, 15b, 16, and 16b—avoiding prohibited/external 3D meshing libraries (`skimage`, `pyvista`, `vtk`).
  2. **Strict Data Provenance & Zero Hardcoding:** Figs. 1–4 render directly from `REFERENCE_SEEDS_2D`, `REFERENCE_SEEDS_3D`, and Sec. 3.4 analytic equations. Figs. 5–16, companions, and supplementary plots load exclusively from `results/` (`paper_tables_summary.json`, `diagnostics_summary.json`, `convergence_studies.json`, and `results/fields/*.npz`), with zero hardcoded paper benchmark errors, CPU times, or coordinates.
  3. **Transparent Unresolved/Contradictory Metadata:** Explicitly labeled hardware-dependent `CPU(s)` (Figs. 6, 8), `BLOCKED` 3D discrete norms (Figs. 7, 10, plotting both `RMS` and `L2_LGL`), unstated resolution `M=20` (Figs. 7, 8, 10, 15, 16), accurate $V^N$ labeling (replacing paper's $U$ on Fig. 6), and `reconstructed_blocked` provenance (Figs. 11–16).
  4. **Contradiction & Supplementary Companions:** Generated `Fig15b_omega5_solid_stated` (showing $V^N \ge 0$ on the stated solid $\Omega_5$ vs. `Fig15` hollow negative colorbar), `Fig16b_omega6_7block_M10` (independent 7-block cubed-sphere comparison), and `FigS1`–`FigS3` covering separate temporal-only, spatial-only, and forcing-convention (`DEV-01`) diagnostics, all exported in 300-DPI `.png` and vector `.pdf` alongside `figures/figures_manifest_report.json`.
