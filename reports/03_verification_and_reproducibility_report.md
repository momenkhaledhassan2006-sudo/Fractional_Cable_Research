# Consolidated Verification and Reproducibility Report

**Project:** Independent BDF2–WSGD Legendre Finite Block Reproduction (`fractional_cable` v0.1.0)  
**Target Paper:** A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, 2027.  
**Independent Verification Date:** 2026-11-27 (UTC `20:40Z`–`21:03Z`)  
**Active Workspace Root:** `d:\Fractional_Cable_Research`

---

## 1. Software Environment and Pinned Dependency Versions

All independent verification checks reported in this document were executed in a freshly created, isolated virtual environment (`$env:TEMP\fc_audit_env\venv`) built from Python `3.14.6` (`win32` `AMD64`) using the project's pinned requirement manifests ([`requirements.txt`](../requirements.txt), [`requirements-dev.txt`](../requirements-dev.txt), [`pyproject.toml`](../pyproject.toml)).

| Package | Pinned / Installed Version | Scope | Verification Role |
| :--- | :--- | :--- | :--- |
| **Python** | `3.14.6` | Interpreter | Core runtime (`win32`, 64-bit) |
| **NumPy** | `2.5.3` | Runtime (`requirements.txt`) | Dense arrays, Kronecker operators, linear algebra |
| **SciPy** | `1.18.1` | Runtime (`requirements.txt`) | Sparse CSR/CSC matrices, SuperLU `splu`, GMRES, `lu_factor`, `gamma` |
| **Matplotlib** | `3.11.2` | Runtime (`requirements.txt`) | Deterministic `Agg` 300-DPI PNG and vector PDF rendering |
| **pytest** | `9.1.1` | Test (`requirements.txt`) | Automated test runner |
| **SymPy** | `1.14.0` | Dev/Test only (`requirements-dev.txt`) | Symbolic PDE, Laplacian, and shape-function verification (never imported by `src/`) |
| **mpmath** | `1.3.0` | Dev/Test only (`requirements-dev.txt`) | 50-digit arbitrary-precision fractional derivative checks |
| **setuptools** | `84.2.1` | Build backend (`pyproject.toml`) | Editable PEP 660 installation of `fractional-cable==0.1.0` |

`python -m pip check` output in the isolated environment:
```text
No broken requirements found.
```
Full verbatim `pip list` and `pytest` output is preserved in `professor_handover/evidence/verification_test_log.txt`.

---

## 2. Clean Environment Installation Procedure

> **Audit Finding on Python 3.12+ Virtual Environments:** Python 3.12+ (`python -m venv`) no longer pre-installs `setuptools` inside fresh virtual environments. Consequently, running `pip install --no-build-isolation --no-deps -e .` before installing `setuptools>=68` raises `BackendUnavailable: Cannot import 'setuptools.build_meta'`. Installing `setuptools>=68` first (or allowing standard `pip install -e .`) resolves editable installation cleanly offline/online from cached wheels.

### Verified Windows PowerShell Setup Commands
```powershell
python -m venv .venv_verify
.\.venv_verify\Scripts\python.exe -m pip install -r requirements-dev.txt "setuptools>=68"
.\.venv_verify\Scripts\python.exe -m pip install --no-build-isolation --no-deps -e .
.\.venv_verify\Scripts\python.exe -m pip check
```

### Verified Linux / macOS Setup Commands
```bash
python3 -m venv .venv_verify
./.venv_verify/bin/python -m pip install -r requirements-dev.txt "setuptools>=68"
./.venv_verify/bin/python -m pip install --no-build-isolation --no-deps -e .
./.venv_verify/bin/python -m pip check
```

---

## 3. Automated Test Suite Execution and Results

### Executed Command
```powershell
python -B -m pytest -p no:cacheprovider -v tests/
```

### Actual Execution Summary (2026-11-27T20:43:46Z)
- **Collected:** `126` tests across `11` test modules (zero mocks, zero skipped core numerical tests).
- **Passed:** **`126`** (`100%`)
- **Failed:** `0`
- **Skipped / XFailed:** `0`
- **Wall-Clock Duration:** `70.35 s` (`0:01:10`)

| Test Module (`tests/`) | Tests | Verified Scope | Result |
| :--- | ---: | :--- | :---: |
| [`test_milestone0_contract.py`](../tests/test_milestone0_contract.py) | 8 | Pinned package versions, clean-room AST import audit (zero `sympy`/`mpmath` in `src/`), baseline spec integrity | **8 PASSED** |
| [`test_manufactured.py`](../tests/test_manufactured.py) | 15 | Tests 1–4 exact solutions, SymPy/`mpmath` RL derivatives, Test 4 3D Laplacian (`-3*pi^2`), `lhs_phi` vs. `rhs_phi_printed` residuals | **15 PASSED** |
| [`test_bdf2_wsgd.py`](../tests/test_bdf2_wsgd.py) | 18 | GL/WSGD recurrence, Fourier symbol, Lemma 3 Toeplitz positivity, $\mathcal{O}(\tau^2)$ monomial & scalar cable ODE convergence | **18 PASSED** |
| [`test_lgl_rectangular.py`](../tests/test_lgl_rectangular.py) | 16 | LGL nodes/weights, exact polynomial differentiation, physical interval scaling, Prop. 1 asymmetry & weighted SPD property | **16 PASSED** |
| [`test_metrics_export.py`](../tests/test_metrics_export.py) | 8 | Plain `rms`, quadrature `l2_lgl`, `l2_area_normalized`, `linf`, domain measure, and logarithmic `CO` formulas | **8 PASSED** |
| [`test_solver_2d_calibration.py`](../tests/test_solver_2d_calibration.py) | 16 | Full calibration against **all 36 rows of Tables 3, 4, and 7** (`rel_diff <= 3.31e-5`), dense-vs-sparse parity, multi-block $C^0$+flux patching | **16 PASSED** |
| [`test_fbm_2d.py`](../tests/test_fbm_2d.py) | 14 | 8-node serendipity Kronecker/partition-of-unity, positive $|J|>0$, curved polynomial patch tests, $\Omega_1$–$\Omega_4$ presets | **14 PASSED** |
| [`test_fbm_3d.py`](../tests/test_fbm_3d.py) | 13 | 20-node serendipity basis, $3\times 3$ cofactor curl-free identities, $\Omega_5$ solid vs. hollow, $\Omega_6$ 1-block vs. 7-block volumes | **13 PASSED** |
| [`test_m3_integration.py`](../tests/test_m3_integration.py) | 5 | End-to-end 2D/3D FBM nonlinear PDE convergence & `configs/reconstructed_geometries.json` consistency | **5 PASSED** |
| [`test_experiments.py`](../tests/test_experiments.py) | 8 | Experiment manifest runner, CSV/JSON/NPZ export schemas, decoupled temporal/spatial convergence runner | **8 PASSED** |
| [`test_figures_export.py`](../tests/test_figures_export.py) | 5 | Marching-tetrahedra sphere area/topology test, figure generation pipeline, manifest schema validation | **5 PASSED** |

---

## 4. Independent Mathematical, Spatial Operator, and Geometry Audit Results

In addition to running `pytest`, standalone mathematical and operator probes were executed live in the isolated environment:

1. **Test 4 3D Laplacian & Fractional Coefficients:** Symbolic differentiation via SymPy confirmed $\Delta(t^3\sin\pi x\sin\pi y\sin\pi z) / v = -3\pi^2$ identically, confirming $-{}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v = +\frac{18\pi^2}{\Gamma(3+\alpha)}t^{2+\alpha}\sin\pi x\sin\pi y\sin\pi z$ and $+{}_0^{RL}\mathcal{D}_t^{1-\beta}v = +\frac{6}{\Gamma(3+\beta)}t^{2+\beta}\sin\pi x\sin\pi y\sin\pi z$.
2. **Nonlinear Continuous PDE Residual (`ERR-A01`):**
   - `lhs_phi` ($\mathcal{L}[v] + \Phi(v) = f_{\text{paper}}$): $\|\mathcal{R}_{\text{cont}}\|_\infty = 0.0$ across Tests 2, 3, and 4.
   - `rhs_phi_printed` ($\mathcal{L}[v] - \Phi(v) = f_{\text{paper}}$): $\|\mathcal{R}_{\text{cont}}\|_\infty = 1703.1285$ on Test 2 ($[0,\pi]^2$, $t=2$), $3.9980$ on Test 3 ($\Omega_1$, $t=1$), and $2.0000$ on Test 4 ($\Omega_6$, $t=1$).
3. **First Time Step $n=1$ Calibration (`ERR-B01`, Table 3, $\alpha=\beta=0.5$):**
   - `linear_full_weight`: $M=4$ RMS $= 3.526692\times 10^{-3}$ (Table 3: `3.5267e-3`, rel. diff $2.30\times 10^{-6}$), $M=8$ RMS $= 8.494906\times 10^{-4}$ (Table 3: `8.4949e-4`, $\mathrm{CO} = 2.0536$).
   - `printed_half_weight_cn_midpoint`: $M=4$ RMS $= 1.507691\times 10^{-3}$ ($57.2\%$ off), $M=8$ RMS $= 4.703103\times 10^{-4}$ ($\mathrm{CO} = 1.6807$).
   - `printed_half_weight_cn_avg`: $M=4$ RMS $= 1.962927\times 10^{-3}$ ($44.3\%$ off), $M=8$ RMS $= 5.765037\times 10^{-4}$ ($\mathrm{CO} = 1.7676$).
4. **Proposition 1 Collocation Asymmetry vs. Positive Spectrum (`ERR-C02`):** On $[0,1]$ and $[0,1]^2$, interior $A = -\Delta^{(2)}_{\text{int}}$ is non-symmetric ($\|A_{1\text{D}}-A_{1\text{D}}^T\|_2 = 7.0711, 31.6651, 91.2623$ and $\|A_{2\text{D}}-A_{2\text{D}}^T\|_2 = 14.1421, 63.3302, 182.5246$ for $M=4,6,8$), while $W_{\text{int}}A$ is symmetric positive definite ($\|W_{\text{int}}A - (W_{\text{int}}A)^T\|_2 < 10^{-13}$) and $\lambda_{\min}(A_{1\text{D}}) \to 9.8696044 = \pi^2 > 0$ with zero imaginary part.
5. **$\Omega_5$ Contradiction & $\Omega_6$ Volume Audit (`ERR-D04`):**
   - On `omega5_solid_stated` ($M=10$), exact $v(\cdot,1) \in [0.0, 0.9970]$ (non-negative everywhere), whereas on `omega5_hollow_fig15_inferred` ($1\le r^2\le 2$), $v(\cdot,1) \in [-0.8499, +0.6331]$, matching Fig. 15's $[-0.8, +0.6]$ colorbar.
   - Exact sphere $\Omega_6$ volume is $\pi/6 = 0.523599$: `omega6_single_block_inferred` ($M=10$) has volume `0.409264` (**$-21.84\%$** radial projection deficit matching Fig. 16's $[0.1, 0.9]^3$ silhouette), whereas `omega6_7block_cubed_sphere` ($M=10$) achieves `0.520716` (**$-0.55\%$**).

---

## 5. CSV / JSON / NPZ Data Provenance and Live PDE Experiment Verification

### 5.1 Complete Recalculation of Committed Numerical Outputs (`305` Records, `27` `.npz` Archives)

Every exported data file in [`results/`](../results/) was programmatically cross-checked:
- **Row-for-row table parity:** [`paper_tables_summary.csv`](../results/paper_tables_summary.csv) and `.json` (`120` rows) match the exact union of [`table_03.csv`](../results/table_03.csv)–[`table_14.csv`](../results/table_14.csv) (`12` rows each in Tables 3–8; `8` rows each in Tables 9–14). [`diagnostics_summary.csv`](../results/diagnostics_summary.csv)/`.json` (`133` rows) and [`convergence_temporal.csv`](../results/convergence_temporal.csv) (`22` rows) + [`convergence_spatial.csv`](../results/convergence_spatial.csv) (`30` rows) = [`convergence_studies.json`](../results/convergence_studies.json) (`52` rows) are 100% consistent.
- **Convergence order recalculation:** All **`618` recorded `CO` values** (`co_rms`, `co_l2_lgl`, `co_l2_area_normalized`) across all four datasets were recalculated from consecutive error/step pairs; maximum absolute discrepancy = **`0.0`**.
- **Raw `.npz` field recomputation:** All **`27` compressed `.npz` field archives** in [`results/fields/`](../results/fields/) were loaded directly; all arrays (`coords`, `v_num`, `v_exact`, `abs_error`, `jacobian_det`, `block_shapes`) were verified finite, and `rms`, `l2_lgl`, `l2_area_normalized`, and `linf` were recomputed from scratch using independently reconstructed 1D/2D/3D LGL quadrature weights. Maximum absolute difference vs. summary CSV/JSON = **`1.33e-15`** (machine epsilon; `abs_error` array diff = `0.0`).

### 5.2 Independent Live PDE Solver Re-Execution (`35` Representative Runs)

Without overwriting `d:\Fractional_Cable_Research\results\`, we executed **35 live PDE solves** into `$env:TEMP\fc_audit_env\results_live` via `scripts/run_experiments.py` and `solve_fractional_cable`, covering 2D & 3D, linear & nonlinear, rectangular & curved multi-block FBM, coupled $N=M$, temporal-only, and spatial-only sweeps:

| Live Experiment / Study ID | Problem & Domain | Levels Executed Live | Live Finest RMS | Committed Finest RMS | Max Abs. Diff (`rms`, `l2`, `linf`) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| `T1_2D_T3_a05_b05` (Table 3) | 2D linear, $[0,1]^2$ | $M=N \in \{4,8,16,32\}$ | `5.06972345e-05` | `5.06972345e-05` | **`0.0`** |
| `T2_2D_T7_a03_b03` (Table 7) | 2D nonlinear, $[0,\pi]^2$ | $M=N \in \{10,20,30,40\}$ | `2.52721575e-04` | `2.52721575e-04` | **`0.0`** |
| `T3_2D_Omega2_T10_a05_b05` (Table 10) | 2D nonlinear FBM, $\Omega_2$ (2-block) | $M=N \in \{4,8,16,32\}$ | `2.84095823e-04` | `2.84095823e-04` | **`0.0`** |
| `T1_3D_T5_a05_b05` (Table 5) | 3D linear, $[0,1]^3$ | $M=N \in \{5,10,15,20\}$ | `1.14180027e-04` | `1.14180027e-04` | **`0.0`** |
| `T4_3D_Omega5_T13_a02_b08` (Table 13) | 3D nonlinear FBM, $\Omega_5$ hollow | $M=N \in \{5,10\}$ | `4.85468689e-04` | `4.85468689e-04` | **`0.0`** |
| `T4_3D_Omega6_T14_a05_b08` (Table 14) | 3D nonlinear FBM, $\Omega_6$ 1-block | $M=N \in \{5,10\}$ | `1.23715818e-03` | `1.23715818e-03` | **`0.0`** |
| `conv_t_2d_rect_t1` | Temporal-only 2D ($M=12$) | $N \in \{4,8,16,32,64\}$ | `1.20331424e-05` | `1.20331424e-05` | **`0.0`** |
| `conv_t_3d_rect_t1` | Temporal-only 3D ($M=10$) | $N \in \{5,10,20,40\}$ | `2.70596245e-05` | `2.70596245e-05` | **`0.0`** |
| `conv_p_3d_rect_t1` | Spatial-only 3D ($N=200$) | $M \in \{2,3,4,5,6,8\}$ | `1.04808825e-06` | `1.04808825e-06` | **`0.0`** |

Across all **35 live PDE runs**, every metric (`rms`, `l2_lgl`, `linf`) matched the committed `results/` files to **`0.0` absolute difference** (exact bit-for-bit IEEE-754 reproducibility).

---

## 6. Fresh Figure-Generation and Cryptographic Hash Verification

Executing `python scripts/generate_figures.py` into two clean temporary directories (`figures_fresh` and `figures_fresh_run2`, preserving `d:\Fractional_Cable_Research\figures\` untouched) generated all **`43` expected files** (`21` PNGs, `21` PDFs, `1` JSON manifest) in **`35.71 s`**:
- **`21 / 21` PNG SHA-256 exact matches** between committed `figures/` and fresh `figures_fresh/`.
- **`21 / 21` PNG SHA-256 exact matches** between fresh Run 1 and fresh Run 2.
- **`21 / 21` valid vector PDFs** (`%PDF-1.4` header, `%%EOF` trailer, verified sizes `9,881 B` to `2,289,045 B`).
- Complete 21-figure provenance and hash tables are provided in [`reports/figure_provenance_and_verification.md`](figure_provenance_and_verification.md) and `professor_handover/evidence/figure_hashes.csv`.

---

## 7. Scope Disclosure: What Was Executed Live vs. Verified from Raw Archives, and Known Limitations

1. **Executed in Full in Fresh Isolated Environment (2026-11-27):**
   - All `126 / 126` automated unit, symbolic, calibration, and integration tests (`70.35 s`).
   - All `21 / 21` project figures (`42` PNG/PDF files + manifest, regenerated twice cleanly).
   - `35 / 305` representative PDE runs spanning every 2D/3D rectangular and curved multi-block solver pathway (`0.0` diff vs. committed `results/`).
   - `100%` of committed CSV/JSON rows (`305` rows, `618` CO values) and `27 / 27` `.npz` field archives recomputed from raw nodal arrays.
2. **Not Re-Executed from Scratch in This Audit Session (Verified via Raw Logs & `.npz` Archives):**
   - The remaining `270 / 305` rows of the full experiment + diagnostic sweep (which includes dense/sparse 3D nonlinear sweeps at $M=20$ up to `27,783` DOFs taking `2,694.28 s` $\approx 44.9$ minutes total, logged verbatim in [`logs/latest_experiments.log`](../logs/latest_experiments.log)). Full re-execution is supported at any time via `python scripts/run_experiments.py`.
   - On the 7-block cubed-sphere companion mesh (`omega6_7block_cubed_sphere`), $M=15$ (`28,672` DOFs) and $M=20$ (`64,827` DOFs) are omitted by design due to 3D direct-LU memory scaling on standard workstations.
3. **Scientific Reproduction Blockers Originating in `paper.pdf`:**
   - **3D discrete error norm (`Tables 5, 6, 8`):** Unspecified in `paper.pdf` (`ERR-E01`); marked `blocked_unresolved`.
   - **Nonrectangular block decompositions (`Tables 9–14`, $\Omega_1$–$\Omega_6$):** Block counts, seed coordinates, and interface equations omitted in `paper.pdf` (`ERR-D03`), plus the $\Omega_5$ solid-vs-hollow contradiction (`ERR-D04`); marked `reconstructed_blocked`.

---

## 8. Complete Reproduction Commands

```powershell
# 1. Run full automated verification test suite (~70 s)
python -B -m pytest -p no:cacheprovider -v tests/

# 2. Run fast representative verification subset into an isolated directory (~45 s)
python scripts/run_experiments.py `
  --only T1_2D_T3_a05_b05,T2_2D_T7_a03_b03,T3_2D_Omega2_T10_a05_b05,T1_3D_T5_a05_b05,conv_t_2d_rect_t1,conv_t_3d_rect_t1,conv_p_3d_rect_t1 `
  --skip-diagnostics `
  --output-dir results_verify `
  --log-dir logs_verify

# 3. Regenerate all 21 figures (PNG + PDF + manifest) from results/ (~36 s)
python scripts/generate_figures.py --results-dir results --figures-dir figures_verify --log-dir logs_verify

# 4. Run full 305-row experiment, diagnostic, and convergence suite (~45 min)
python scripts/run_all.py
```
