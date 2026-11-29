# Independent Cold Reproduction & Pre-Publication Audit Report

**Project:** Independent Computational Reproduction — BDF2–WSGD Legendre Finite Block Method for Time-Fractional Cable Equations (`fractional-cable` v0.1.0)  
**Target Publication:** A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027.  
**Audit Date (UTC):** `2026-11-27T21:44Z` – `2026-11-27T22:08Z`  
**Preserved Original Project Root:** `d:\Fractional_Cable_Research` *(verified `164 / 164` files byte-for-byte and timestamp unmodified)*  
**Isolated Cold-Reproduction Workspace:** `d:\Fractional_Cable_Research\tmp\cold_reproduction\workspace`  
**Isolated GitHub Clean-Clone Workspace:** `d:\Fractional_Cable_Research\tmp\cold_reproduction\clean_clone`  
**Verbatim Evidence Archive:** `d:\Fractional_Cable_Research\reports\cold_reproduction_evidence\`

---

## Executive Requirement Classification Matrix

Every requirement in the audit specification is classified strictly as **`PASS`**, **`FAIL`**, or **`NOT VERIFIED`** based solely on actual executions performed during this session:

| Req. # | Audit Requirement | Classification | Summary of Actual Execution & Findings |
| :---: | :--- | :---: | :--- |
| **1** | **Protect existing project & isolate fresh workspace + venv** | **`PASS`** | Created `tmp/cold_reproduction/workspace` with `0` pre-existing files in `results/`, `figures/`, `logs/` and a fresh Python `3.14.6` `.venv`. SHA-256 + mtime snapshots before and after confirm `164 / 164` original project files untouched (`14_preservation_verification.log`). |
| **2a** | **Documented CLI commands (`run_experiments.py`, `generate_figures.py`)** | **`PASS`** | Documented commands in `README.md` execute the complete 305-row experiment suite and 21-figure generation pipeline without undocumented flags. |
| **2b** | **Single-command cold start via bare `python scripts/run_all.py`** | **`FAIL`** | `scripts/run_all.py` runs `pytest` *before* `run_experiments.py` and `generate_figures.py`. On an empty cold workspace (`figures/` empty), Step 1 (`pytest`) fails `test_all_16_generated_figures_and_manifest_present_on_disk` (`exit=1`) and aborts before running experiments (`04_run_all_attempt.log`). Running `run_experiments.py` $\to$ `generate_figures.py` $\to$ `pytest` (or `run_all.py --skip-tests` then `pytest`) succeeds `100%`. |
| **3** | **Execute full numerical experiments from scratch (`305` rows, `27` `.npz`)** | **`PASS`** | Executed all `30` primary experiment groups (`120` rows), `59` diagnostic groups (`133` rows), `5` temporal-only studies (`22` rows), and `5` spatial-only studies (`30` rows) from empty directories in `757.01 s` (`12m 37s`, `exit=0`), generating all `19` CSV/JSON files and all `27` `.npz` field archives (`06_run_experiments_full.log`). *(Note: `omega6_7block_cubed_sphere` at $M=15, 20$ is not in the runnable sweep by documented workstation direct-LU memory design; classified `NOT VERIFIED` for $M=15,20$.)* |
| **4** | **Validate newly computed numerical results independently** | **`PASS`** | Independent stdlib + NumPy validator (`05_validate_results.py`, without importing `fractional_cable`) verified `0` NaN/Inf values, `120 / 120` primary + `52 / 52` convergence solver convergence (`3–7` Newton iters, `max_corr < 1e-12`), `618 / 618` CO values recalculated (`max_abs_diff = 4.83e-11`), `0` CSV-vs-table or CSV-vs-JSON mismatches, `27 / 27` `.npz` metrics recomputed (`max_rel_diff <= 1.36e-15` vs. CSV; `0.0` vs. JSON), and exact `36 / 36` `calibrated_pass` match on Tables 3, 4, 7 (`max_rel_diff <= 3.31e-5`) while preserving `blocked_unresolved` / `reconstructed_blocked` labels on Tables 5, 6, 8, 9–14. |
| **5** | **Regenerate, hash-check, and visually inspect all `21` figures** | **`PASS`** | Regenerated all `16` paper + `2` companion + `3` supplementary figures (`42` PNG/PDF files + `figures_manifest_report.json`) from fresh `results/` in `19.36 s` (`11_generate_figures_fresh.log`). `21 / 21` data-to-plot checks pass; `21 / 21` PNGs match byte-for-byte across fresh Run 1 vs. Run 2; `19 / 21` PNGs and PDF vector bodies match preserved `figures/` byte-for-byte (`Fig06` and `Fig08` differ solely in their live wall-clock CPU-time curves). All `21` PNGs and sample vector PDFs visually inspected. |
| **6a** | **Clean-clone installation & zero machine-specific code paths** | **`PASS`** | Created `tmp/cold_reproduction/clean_clone` (`151` publishable files), installed from documented `requirements-dev.txt` in a fresh `.venv`, passed `pip check` (`0` broken requirements), and verified `0` machine-specific paths in `src/`, `scripts/`, `configs/`, `tests/` (`08_clean_clone_install.log`, `07b_machine_path_scan.log`). |
| **6b** | **Clean-clone `pytest` without `paper.pdf` and without pre-generated outputs** | **`FAIL`** | In a GitHub-like clone where `paper.pdf` is excluded per `.gitignore`, `pytest` fails `test_milestone0_contract.py::test_reference_files_present` (`1 failed, 125 passed`). When `results/` and `figures/` are also emptied, `pytest` additionally fails `test_figures_export.py::test_all_16_generated_figures_and_manifest_present_on_disk` (`2 failed, 123 passed, 1 skipped`, `09_clean_clone_pytest.log`). Furthermore, `test_milestone0_contract.py:148` hard-asserts `Python == 3.14.6` despite `requires-python >= 3.11`, and `git ls-files` currently tracks `paper.pdf` and `21` `.pyc` files (`07c_git_index_audit.log`). |
| **7** | **Produce cold-run audit report & verbatim terminal evidence logs** | **`PASS`** | Produced this report (`reports/cold_reproduction_audit.md`) plus `21` verbatim log/CSV/JSON evidence artifacts and `6` reproducible audit scripts under `reports/cold_reproduction_evidence/`. |
| **8** | **Preserve original project without silent changes** | **`PASS`** | Zero files in `src/`, `tests/`, `configs/`, `research/`, `scripts/`, `results/`, `figures/`, `logs/`, `paper.pdf`, `professor_handover/`, or pre-existing `reports/*.md` were modified (`164 / 164` SHA-256 and mtime hashes identical before and after). |

---

## 1. Environment Details

All cold-reproduction and clean-clone executions were performed on the following workstation inside newly created, isolated Python virtual environments (`02_venv_install.log`, `08_clean_clone_install.log`):

| Component | Value |
| :--- | :--- |
| **Operating System** | `Windows-11-10.0.26200-SP0` (`win32`, `AMD64`, little-endian) |
| **Processor & Memory** | `Intel64 Family 6 Model 183 Stepping 1, GenuineIntel` (`16` logical CPUs, `X86_V3` SIMD), `31.81 GB` RAM |
| **Python Interpreter** | `Python 3.14.6` (`tags/v3.14.6:c63aec6`, MSC v.1944 64-bit AMD64) |
| **BLAS / LAPACK Backend** | `scipy-openblas 0.3.34.106.0` (`USE64BITINT DYNAMIC_ARCH NO_AFFINITY Haswell MAX_THREADS=24`) |
| **Cold Workspace Venv** | `d:\Fractional_Cable_Research\tmp\cold_reproduction\workspace\.venv` |
| **Clean-Clone Venv** | `d:\Fractional_Cable_Research\tmp\cold_reproduction\clean_clone\.venv` |
| **Pinned Direct Packages** | `numpy==2.5.3`, `scipy==1.18.1`, `matplotlib==3.11.2`, `pytest==9.1.1`, `sympy==1.14.0`, `mpmath==1.3.0`, `setuptools==84.2.1` (`fractional-cable==0.1.0` editable) |
| **Resolved Transitive Packages** | `colorama==0.4.6`, `contourpy==1.4.0`, `cycler==0.12.1`, `fonttools==4.69.1`, `iniconfig==2.3.1`, `kiwisolver==1.5.1`, `packaging==26.4`, `pillow==13.0.0`, `pip==26.1.2`, `pluggy==1.7.0`, `Pygments==2.21.0`, `pyparsing==3.3.3`, `python-dateutil==4.0.0`, `tzdata==2026.6` |
| **Dependency Health Check** | `python -m pip check` $\to$ `No broken requirements found.` (`exit=0` in both environments) |

### Isolation Verification (`01_create_workspace.log`, `03_source_identity.log`)
- Copied **only** the `57` source/input files (`src/`, `tests/`, `configs/`, `research/`, `scripts/`, governance `reports/`, `pyproject.toml`, `requirements.txt`, `requirements-dev.txt`, `README.md`, `.gitignore`, `paper.pdf`) into `tmp/cold_reproduction/workspace`, matching all `57 / 57` original SHA-256 hashes (`0` mismatches).
- Initialized empty `results/`, `figures/`, and `logs/` directories (`0` `.npz`, `0` `.png`, `0` result `.csv`/`.json` files anywhere in the cold workspace prior to execution).

---

## 2. Pipeline Inspection & Exact Commands Executed

### 2.1 Pipeline Inspection Findings (`README.md`, `scripts/*.py`, `configs/*.json`)
Before running any experiment, all entry points and configurations were inspected:
- **[`scripts/run_experiments.py`](../scripts/run_experiments.py):** Accepts `--paper-config` (default `configs/experiments_paper.json`), `--conv-config` (default `configs/convergence_studies.json`), `--output-dir` (default `results`), `--log-dir` (default `logs`), `--only`, `--skip-diagnostics`, and `--skip-convergence`. By default (`only=None`, no skip flags), a single invocation executes **all four experiment tiers**: (1) `paper_experiments` (`30` entries, `120` rows), (2) `diagnostics` (`59` entries, `133` rows), (3) `temporal` convergence studies (`5` studies, `22` rows), and (4) `spatial` convergence studies (`5` studies, `30` rows), writing `19` CSV/JSON files to `--output-dir` and `27` `.npz` archives to `--output-dir/fields/`.
- **[`scripts/generate_figures.py`](../scripts/generate_figures.py):** Accepts `--results-dir` (default `results`), `--figures-dir` (default `figures`), `--log-dir` (default `logs`), `--only`, `--formats` (default `png,pdf`), `--skip-supplementary`, and `--skip-companions`. Reads exclusively from `--results-dir` (`paper_tables_summary.json`, `diagnostics_summary.json`, `convergence_studies.json`, and `fields/*.npz`) plus analytic reference definitions (`fbm_2d.py`, `fbm_3d.py`, Sec. 3.4 equations) to generate all `21` figures (`42` PNG/PDF files) and `figures_manifest_report.json`.
- **Does `scripts/run_all.py` execute the complete cold process?**
  - **No — not from empty `results/` and `figures/` directories without flags (`FAIL` on bare `python scripts/run_all.py`).**
  - `scripts/run_all.py` chains three subprocesses in order: **(1)** `pytest tests/`, **(2)** `scripts/run_experiments.py`, **(3)** `scripts/generate_figures.py`, halting immediately if any step returns non-zero (`lines 86–92`).
  - However, `tests/test_figures_export.py::test_all_16_generated_figures_and_manifest_present_on_disk` (`lines 138–167`) unconditionally asserts `assert (FIGURES_DIR / "figures_manifest_report.json").is_file()` without a `pytest.skip` guard when `figures/` has not been generated yet.
  - Consequently, running bare `python scripts/run_all.py` on a cold workspace fails at Step 1 (`1 failed, 124 passed, 1 skipped`, `exit=1`) before `run_experiments.py` is ever invoked (`04_run_all_attempt.log`).
  - **Working documented commands from cold start:** Execute the two documented pipeline scripts in order (`run_experiments.py` $\to$ `generate_figures.py`) and then run `pytest` (or run `python scripts/run_all.py --skip-tests` followed by `pytest`).

### 2.2 Exact Commands Executed

```powershell
# 1. Baseline SHA-256 snapshot of original project & cold workspace creation
powershell -NoProfile -ExecutionPolicy Bypass -File reports\cold_reproduction_evidence\scripts\00_snapshot_hashes.ps1 `
  -Root d:\Fractional_Cable_Research `
  -Out d:\Fractional_Cable_Research\reports\cold_reproduction_evidence\original_project_hashes_BEFORE.csv
powershell -NoProfile -ExecutionPolicy Bypass -File reports\cold_reproduction_evidence\scripts\01_create_workspace.ps1

# 2. Fresh virtual environment & documented dependency installation (in tmp\cold_reproduction\workspace)
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-dev.txt "setuptools>=68"
.\.venv\Scripts\python.exe -m pip install --no-build-isolation --no-deps -e .
.\.venv\Scripts\python.exe -m pip check

# 3. Cold test of bare end-to-end runner (documented in reports/03_verification_and_reproducibility_report.md §8)
.\.venv\Scripts\python.exe scripts/run_all.py
# -> Exited with code 1 at Step 1 (pytest) because figures/figures_manifest_report.json did not exist yet.

# 4. Full numerical experiment suite from scratch (documented in README.md §"2. Run Numerical Experiments")
.\.venv\Scripts\python.exe -B scripts/run_experiments.py --output-dir results --log-dir logs
# -> Exited with code 0 in 757.01s (305 solver records + 27 .npz archives).

# 5. Full figure regeneration from fresh results (documented in README.md §"3. Regenerate All 21 Figures")
.\.venv\Scripts\python.exe -B scripts/generate_figures.py --results-dir results --figures-dir figures --log-dir logs
.\.venv\Scripts\python.exe -B scripts/generate_figures.py --results-dir results --figures-dir figures_run2 --log-dir logs
# -> Exited with code 0 in 19.36s (Run 1) and 19.43s (Run 2); 43 files created in each directory.

# 6. Full automated test suite after cold generation (documented in README.md §"1. Run the Full Automated Test Suite")
.\.venv\Scripts\python.exe -B -m pytest -p no:cacheprovider -v tests/
# -> Exited with code 0 in 52.91s (126 passed, 0 failed, 0 skipped).

# 7. Clean-clone GitHub simulation (in tmp\cold_reproduction\clean_clone, paper.pdf & __pycache__ excluded)
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -q -r requirements-dev.txt "setuptools>=68"
.\.venv\Scripts\python.exe -m pip install --no-build-isolation --no-deps -e .
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -B -m pytest -p no:cacheprovider -v tests/
# -> Test A (with committed results/ & figures/, no paper.pdf): 1 failed, 125 passed (exit=1).
# -> Test B (with results/, figures/, logs/ emptied, no paper.pdf): 2 failed, 123 passed, 1 skipped (exit=1).
```

---

## 3. Experiment Counts, Manifest Comparison & Completion Status

### 3.1 Comparison Across Manifests, Previous Reports, and Cold Execution

| Suite Tier | `research/experiment_manifest.csv` | `configs/*.json` Configured | Previous Report (`reports/03_...md`) Live Executed | Previous Report (`reports/verification_report.md`) Archived | **This Cold Run Executed from Scratch** | Completion Status |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| **Primary Paper Tables (`Tables 3–14`)** | `30` groups (`120` $(M,N)$ pts) | `30` groups (`120` rows) | `18` rows (`5` groups) | `120` rows | **`120` rows (`30` groups)** | **`120 / 120` converged** |
| **Diagnostic Ablations** | *(motivating notes)* | `59` groups (`133` rows) | `0` rows (`--skip-diagnostics`) | `133` rows | **`133` rows (`59` groups)** | **`127` converged + `6` expected `max_iter_reached`** |
| **Temporal-Only Convergence (`conv_t_*`)** | *(Req. R3 spec)* | `5` studies (`22` rows) | `9` rows (`2` studies) | `22` rows | **`22` rows (`5` studies)** | **`22 / 22` converged** |
| **Spatial-Only Convergence (`conv_p_*`)** | *(Req. R3 spec)* | `5` studies (`30` rows) | `6` rows (`1` study) | `30` rows | **`30` rows (`5` studies)** | **`30 / 30` converged** |
| **Total Solver Records** | `120` primary | **`305` rows** | `35` live + `270` archived | `305` rows | **`305` rows (`100%` live)** | **`0` unexpected failures** |
| **Raw `.npz` Field Snapshots** | *(figure-linked runs)* | `27` files | `27` archived | `27` files | **`27` files (`100%` fresh)** | **`27 / 27` finite & verified** |

- **Total Cold-Run Wall Time:** `757.01 s` (`12 min 37.01 s`, UTC `2026-11-27T21:51:10Z` to `2026-11-27T22:03:47Z`; logged in `06_run_experiments_full.log`).
- **Workstation Memory-Bounded Companion Cases (`NOT VERIFIED` at $M=15, 20$):** As explicitly documented in `configs/experiments_paper.json` (`feasibility_notes`), the independent 7-block cubed-sphere companion mesh (`omega6_7block_cubed_sphere`, not from `paper.pdf`) is configured and executed at $M=5$ (`1,512` DOFs) and $M=10$ (`9,317` DOFs), while $M=15$ (`28,672` DOFs) and $M=20$ (`64,827` DOFs, `>25 GB` dense) are omitted by design due to direct-LU workstation memory limits.

---

## 4. Output Files Generated in the Cold Workspace

Starting from `0` files in `results/`, `figures/`, and `logs/`, the cold pipeline generated:

1. **Per-Table & Summary CSV/JSON Files in `workspace/results/` (`19` files):**
   - `table_03.csv`–`table_08.csv` (`12` rows each = `72` 2D/3D rectangular rows).
   - `table_09.csv`–`table_14.csv` (`8` rows each = `48` 2D/3D FBM rows).
   - `paper_tables_summary.csv` & `paper_tables_summary.json` (`120` rows).
   - `diagnostics_summary.csv` & `diagnostics_summary.json` (`133` rows).
   - `convergence_temporal.csv` (`22` rows), `convergence_spatial.csv` (`30` rows), and `convergence_studies.json` (`52` rows).
2. **Raw Compressed Nodal Solution Snapshots in `workspace/results/fields/` (`27` `.npz` files):**
   - `T1_2D_T3_a05_b05_M32.npz`, `T1_3D_T6_a06_b09_M{5,10,15,20}.npz`, `T2_2D_T7_a03_b03_M40.npz`, `T2_3D_T8_a01_b03_M{5,10,15,20}.npz`, `T3_2D_Omega1_{default_reconstructed,single_block}_a04_b08_M32.npz`, `T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz`, `T3_2D_Omega3_{default_reconstructed,decoupled}_a025_b075_M32.npz`, `T3_2D_Omega4_{8_block_octant,4_block_quadrant}_a05_b025_M32.npz`, `T4_3D_omega5_{hollow_fig15_inferred,solid_stated}_a02_b08_M{10,15,20}.npz`, `T4_3D_omega6_single_block_inferred_a05_b08_M{10,15,20}.npz`, and `T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz`.
3. **Publication Figures & Manifest in `workspace/figures/` (`43` files):**
   - `Fig01`–`Fig16` (`32` `.png`/`.pdf` files), `Fig15b_omega5_solid_stated` & `Fig16b_omega6_7block_M10` (`4` `.png`/`.pdf` files), `FigS1_temporal_convergence`–`FigS3_forcing_diagnostics` (`6` `.png`/`.pdf` files), and `figures_manifest_report.json`.
4. **Execution Logs in `workspace/logs/` (`4` files + `figures_run2` log):**
   - `run_experiments_20261127T215110Z.log`, `latest_experiments.log`, `generate_figures_20261127T220413Z.log`, `generate_figures_20261127T220608Z.log`, and `latest_figures.log`.

---

## 5. Independent Numerical Validation Results

An independent validation script (`reports/cold_reproduction_evidence/scripts/05_validate_results.py`, logged in `10_validate_fresh_results.log` and `10b_fresh_npz_vs_fresh_json.log`) verified all freshly generated outputs using only Python stdlib and `numpy` (without importing `fractional_cable`):

### 5.1 Solver Convergence, Newton Behavior & Finiteness
- **NaN / Inf Audit:** `0` NaN or infinite entries across all `305` CSV/JSON rows (`21` numeric columns $\times$ `305` rows = `6,405` numeric cells) and across all `27` `.npz` floating-point arrays (`coords`, `v_num`, `v_exact`, `abs_error`, `jacobian_det`).
- **Nonlinear Newton Convergence:**
  - **Primary suite (`120` rows; `72` nonlinear):** `120 / 120` `solver_status == "converged"`; `newton_iters_max` $\in [3, 7]$ (well below `newton_max_iter = 10`); `max_newton_corr < 1e-12` on every nonlinear step.
  - **Temporal-only (`22` rows; `13` nonlinear) & Spatial-only (`30` rows; `24` nonlinear):** `52 / 52` `solver_status == "converged"`; `newton_iters_max` $\in [3, 6]$ (temporal) and $[1, 4]$ (spatial); `0` max-iteration terminations.
  - **Diagnostic suite (`133` rows; `107` nonlinear):** `127` `converged` + **`6` expected diagnostic `max_iter_reached` rows**, occurring exclusively on the intentionally sign-flipped RHS nonlinear cubic diagnostic variants where $+\Phi(v)=+(v^3-v)$ is placed on the destabilizing RHS (`ERR-A01` / `DEV-01`):
    - `T2_2D_T7_a03_b03 / forcing_rhs_phi_printed` at $M=N=10$ (`max_corr = 73.18`) and $M=N=20$ (`max_corr = 21,167.27`, `rms = 352.90`).
    - `T2_2D_T7_a03_b03 / forcing_rhs_phi_consistent` at $M=N=10$ (`max_corr = 1.489`) and $M=N=20$ (`max_corr = 1.925`).
    - `T2_3D_T8_a01_b03 / forcing_rhs_phi_printed` at $M=N=5$ (`max_corr = 3.512`) and $M=N=10$ (`max_corr = 13.832`).
    - Zero primary, convergence, or `lhs_phi` diagnostic rows hit `newton_max_iter`.

### 5.2 CSV/Table/JSON Consistency & Raw `.npz` Field Recomputation
- **`paper_tables_summary.csv` vs. `table_03.csv`–`table_14.csv`:** Exact bijection (`120` keys vs. `120` keys, `0` missing/extra keys, `0` cell mismatches across all `5,760` cells).
- **CSV vs. JSON Summaries:** `0` mismatches across `paper_tables_summary` (`120` rows), `diagnostics_summary` (`133` rows), and `convergence_studies` (`22 + 30 = 52` rows) within CSV's 12-significant-digit formatting (`rel_tol = 1e-11`).
- **Independent `.npz` Quadrature & Metric Recomputation (`27 / 27` files):** Recomputing 1D LGL nodes/weights from `numpy.polynomial.legendre` roots, forming tensor-product weights per block, and recomputing `rms`, `linf`, `l2_lgl`, and `domain_measure` directly from `v_exact - v_num` and `jacobian_det` yielded:
  - `|abs_error - |v_exact - v_num||_max = 0.0` across all `27 / 27` `.npz` archives.
  - Exact `0.00e+00` relative difference (`exact=YES` in IEEE-754 float64) between all `27 / 27` fresh `.npz` archives and their corresponding fresh JSON records (`10b_fresh_npz_vs_fresh_json.log`).
  - Maximum relative difference vs. 12-digit CSV columns: `rms = 0.00e+00`, `linf = 0.00e+00`, `l2_lgl = 8.10e-16`, `domain_measure = 1.36e-15`.

### 5.3 Independent Recalculation of Convergence Orders
- **All `618` recorded CO entries** (`co_rms`, `co_l2_lgl`, `co_l2_area_normalized` across primary, diagnostic, temporal, and spatial tables) were recalculated independently from consecutive `(error, resolution)` pairs: **`0` discrepancies**, `max |recomputed - recorded| = 4.830e-11` (pure 12-digit CSV rounding).
- **Representative Temporal-Only Convergence Orders (Fixed High Spatial $M$, Varying $N$):**

| Study ID | Problem & Domain | Fixed $M$ | $N$ Sweep | Fresh Finest RMS | Pairwise $\mathrm{CO}_{\text{RMS}}$ | Least-Squares Order |
| :--- | :--- | :---: | :--- | :---: | :--- | :---: |
| `conv_t_2d_rect_t1` | Test 1 2D linear, $[0,1]^2$ | $12$ | $4,8,16,32,64$ | `1.2033e-05` | `2.1402, 2.0830, 2.0534, 2.0363` | **`2.0762`** |
| `conv_t_2d_rect_t2` | Test 2 2D nonlinear, $[0,\pi]^2$ | $16$ | $10,20,40,80$ | `6.2449e-05` | `1.9598, 1.9786, 1.9882` | **`1.9758`** |
| `conv_t_2d_nonrect_o3` | Test 3 2D nonlinear FBM, $\Omega_3$ | $14$ | $4,8,16,32,64$ | `4.2276e-05` | `1.8872, 1.9476, 1.9748, 1.9876` | **`1.9517`** |
| `conv_t_3d_rect_t1` | Test 1 3D linear, $[0,1]^3$ | $10$ | $5,10,20,40$ | `2.7060e-05` | `2.0654, 2.0384, 2.0209` | **`2.0413`** |
| `conv_t_3d_nonrect_o5h` | Test 4 3D nonlinear FBM, $\Omega_5$ hollow | $10$ | $5,10,20,40$ | `3.2027e-05` | `1.8942, 1.9491, 1.9729` | **`1.9398`** |

- **Representative Spatial-Only Spectral Convergence (Fixed Small $\tau$, Varying $M$):**
  - `conv_p_2d_nonrect_o2` ($\Omega_2$, $N=200, \tau=0.005$): RMS drops `8,490x` from `6.100e-02` ($M=2$) $\to$ `1.071e-03` ($M=4$) $\to$ `8.663e-05` ($M=6$) $\to$ `7.906e-06` ($M=8$) before plateauing at the $\mathcal{O}(\tau^2) \approx 7.1\times 10^{-6}$ temporal floor.
  - `conv_p_3d_rect_t1` ($[0,1]^3$, $N=200, \tau=0.005$): RMS drops `1,935x` from `2.028e-03` ($M=2$) $\to$ `9.106e-05` ($M=3$) $\to$ `3.915e-06` ($M=4$) $\to$ `1.000e-06` ($M=5$, temporal floor).
  - `conv_p_3d_nonrect_o5h` ($\Omega_5$ hollow, $N=80, \tau=0.0125$): RMS drops `14,230x` from `1.509e-01` ($M=2$) $\to$ `1.060e-05` ($M=8$).
  - `conv_p_3d_nonrect_o6` ($\Omega_6$ 1-block, $N=80, \tau=0.0125$): RMS drops `1,030x` from `2.052e-02` ($M=2$) $\to$ `1.993e-05` ($M=8$).
  - *(Note on `conv_p_2d_rect_t2` at $M=2$):* On $[0,\pi]^2$, the single interior LGL node $(\pi/2, \pi/2)$ lies on the exact nodal zero line of $\cos(x)\cos(y)$, yielding machine-zero `rms = 1.186e-33` at $M=2$, followed by `1.634e-04` ($M=4$) $\to$ `2.589e-06` ($M=6$, temporal floor).

### 5.4 Agreement with Published Paper Tables & Provenance Discipline

| Paper Tables | Domain & Geometry Provenance | Reproduction Status | Rows | Max Rel. Diff (`rms` vs. Paper) | Median Rel. Diff (`rms`) | Audit Verdict on Exact Paper Agreement |
| :--- | :--- | :--- | ---: | :---: | :---: | :--- |
| **Table 3** | $[0,1]^2$ (`exact_paper`) | `calibrated_pass` | 12 | **`2.328e-05`** | `3.462e-06` | **Exact 4-digit table reproduction confirmed** |
| **Table 4** | $[0,1]^2$ (`exact_paper`) | `calibrated_pass` | 12 | **`3.028e-05`** | `4.547e-06` | **Exact 4-digit table reproduction confirmed** |
| **Table 7** | $[0,\pi]^2$ (`exact_paper`) | `calibrated_pass` | 12 | **`3.306e-05`** | `4.829e-06` | **Exact 4-digit table reproduction confirmed** |
| **Tables 5, 6, 8** | $[0,1]^3, [0,\pi]^3$ (`exact_paper`) | `blocked_unresolved` | 36 | `2.15e-01` – `5.99e-01` | `2.71e-02` – `1.45e-01` | **Blocked** (3D discrete norm / convention omitted in `paper.pdf`; clean $\mathcal{O}(\tau^2)$ verified) |
| **Tables 9–12** | 2D FBM $\Omega_1$–$\Omega_4$ (`reconstructed_blocked`) | `blocked_unresolved` | 32 | `3.38e-01` – `2.49e+00` | `3.14e-02` – `2.02e+00` | **Reconstructed (Not exact reproduction)** — paper omits block counts, seeds & coupling |
| **Tables 13–14** | 3D FBM $\Omega_5$–$\Omega_6$ (`reconstructed_blocked`) | `blocked_unresolved` | 16 | `2.35e-02` – `7.48e-01` | `6.19e-03` – `4.34e-02` | **Reconstructed (Not exact reproduction)** — paper omits 3D seeds/blocks & contradicts $\Omega_5$ |

No reconstructed or incompletely specified geometry (`Tables 9–14`, `Figs. 11–16`) or unresolved 3D norm (`Tables 5, 6, 8`, `Figs. 7, 8, 10`) is labeled as an exact reproduction anywhere in the CSV/JSON outputs or generated figure titles/suptitles.

---

## 6. Figure Regeneration, Provenance & SHA-256 Hash Comparisons

All `21` figures (`16` paper + `2` companion + `3` supplementary) were regenerated from scratch into an initially empty directory (`workspace/figures/`, `19.36 s`) and a second empty directory (`workspace/figures_run2/`, `19.43 s`) using only `workspace/results/` (`11_generate_figures_fresh.log`, `12_verify_figures.log`, `12_figure_hashes_and_provenance.csv`).

### 6.1 Complete 21-Figure Provenance, Data-Agreement & Hash Table

All generator functions reside in `src/fractional_cable/figures_export.py`. Every PNG was verified for valid PNG header/IEND chunks and high-resolution 300-DPI dimensions (`2855x1489` to `3459x1499` px), and every PDF was verified for valid `%PDF-1.4` header and `%%EOF` trailer:

| # | Figure Filename (`.png` & `.pdf`) | Generator Function | Source Numerical Data / Geometry Config | Type | Freshly Created? | Data Match? | Run1=Run2 PNG? | Fresh PNG SHA-256 (`workspace/figures/`) | Match Prev `figures/`? |
| :-: | :--- | :--- | :--- | :--- | :-: | :-: | :-: | :--- | :-: |
| 1 | `Fig01.{png,pdf}` | `_render_fig01` | `fbm_2d.REFERENCE_SEEDS_2D`, `fbm_3d.REFERENCE_SEEDS_3D` | Conceptual | Yes | **PASS** | **Yes** | `0FF82CA873778C1A...424823A5` | **EXACT** |
| 2 | `Fig02.{png,pdf}` | `_render_fig02` | Analytic $\Omega_1, \Omega_2$ boundary eqs. (Sec. 3.4) | Conceptual | Yes | **PASS** | **Yes** | `50DA9012A526EA9E...C80EA157` | **EXACT** |
| 3 | `Fig03.{png,pdf}` | `_render_fig03` | Analytic $\Omega_3, \Omega_4$ boundary eqs. (Sec. 3.4) | Conceptual | Yes | **PASS** | **Yes** | `5F56C5433864F855...2652C883E` | **EXACT** |
| 4 | `Fig04.{png,pdf}` | `_render_fig04` | Analytic solid $\Omega_5$ & sphere $\Omega_6$ eqs. (Sec. 3.4) | Conceptual | Yes | **PASS** | **Yes** | `CF2EA45954590262...B7C56D5F` | **EXACT** |
| 5 | `Fig05.{png,pdf}` | `_render_fig05` | `paper_tables_summary.json` (`T1_2D_T3_a05_b05`); `fields/T1_2D_T3_a05_b05_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `3C177F0F41B04E4E...CB3AC2D3` | **EXACT** |
| 6 | `Fig06.{png,pdf}` | `_render_fig06` | `paper_tables_summary.json` (`T1_2D_T3_a05_b05` CPU); `fields/T1_2D_T3_a05_b05_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `D9F8EC131946D7C0...F0A54B26` | **CPU diff\*** |
| 7 | `Fig07.{png,pdf}` | `_render_fig07` | `paper_tables_summary.json` (`T1_3D_T6_a06_b09`); `fields/T1_3D_T6_a06_b09_M20.npz` | Data-derived | Yes | **PASS** | **Yes** | `776C2F4A869D69D4...B089FCA0` | **EXACT** |
| 8 | `Fig08.{png,pdf}` | `_render_fig08` | `paper_tables_summary.json` (`T1_3D_T6_a06_b09` CPU); `fields/T1_3D_T6_a06_b09_M20.npz` | Data-derived | Yes | **PASS** | **Yes** | `A3C36975DA9165FC...58AE166B` | **CPU diff\*** |
| 9 | `Fig09.{png,pdf}` | `_render_fig09` | `paper_tables_summary.json` (`T2_2D_T7_a03_b03`); `fields/T2_2D_T7_a03_b03_M40.npz` | Data-derived | Yes | **PASS** | **Yes** | `29B1A13AB22A243E...F3AB677C` | **EXACT** |
| 10 | `Fig10.{png,pdf}` | `_render_fig10` | `paper_tables_summary.json` (`T2_3D_T8_a01_b03`); `fields/T2_3D_T8_a01_b03_M20.npz` | Data-derived | Yes | **PASS** | **Yes** | `3B443B4D42F10008...FADEE58B` | **EXACT** |
| 11 | `Fig11.{png,pdf}` | `_render_2d_fbm_pair` | `fields/T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `C4840B7D6F6C21B4...6FFEC8E5` | **EXACT** |
| 12 | `Fig12.{png,pdf}` | `_render_2d_fbm_pair` | `fields/T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `4752F91B62F00F43...3DEBB51C` | **EXACT** |
| 13 | `Fig13.{png,pdf}` | `_render_2d_fbm_pair` | `fields/T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `68D74E11C263C0E2...7A8DF5D` | **EXACT** |
| 14 | `Fig14.{png,pdf}` | `_render_2d_fbm_pair` | `fields/T3_2D_Omega4_8_block_octant_a05_b025_M32.npz` | Data-derived | Yes | **PASS** | **Yes** | `6B3CDD9C1EDC7087...BF36B141` | **EXACT** |
| 15 | `Fig15.{png,pdf}` | `_render_3d_fbm_pair` | `fields/T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz` (`iso=0.09245`) | Data-derived | Yes | **PASS** | **Yes** | `1E72D02DAB172FE0...3D0FA3FED` | **EXACT** |
| 16 | `Fig15b_omega5_solid_stated.{png,pdf}` | `_render_3d_fbm_pair` | `fields/T4_3D_omega5_solid_stated_a02_b08_M20.npz` (`iso=0.09245`) | Data-derived (Companion) | Yes | **PASS** | **Yes** | `FDF016EDC76354DC...C0CA434B` | **EXACT** |
| 17 | `Fig16.{png,pdf}` | `_render_3d_fbm_pair` | `fields/T4_3D_omega6_single_block_inferred_a05_b08_M20.npz` (`iso=0.7879`) | Data-derived | Yes | **PASS** | **Yes** | `B0CFA34E3CF2BCF5...57F73C695` | **EXACT** |
| 18 | `Fig16b_omega6_7block_M10.{png,pdf}` | `_render_3d_fbm_pair` | `fields/T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz` (`iso=0.7879`) | Data-derived (Companion) | Yes | **PASS** | **Yes** | `47C862BA35F4E4E1...9064E1F3` | **EXACT** |
| 19 | `FigS1_temporal_convergence.{png,pdf}` | `_render_figs1` | `convergence_studies.json` (`temporal_rows`, 22 rows) | Data-derived (Supp.) | Yes | **PASS** | **Yes** | `4F676233D31F13E3...167106217` | **EXACT** |
| 20 | `FigS2_spatial_convergence.{png,pdf}` | `_render_figs2` | `convergence_studies.json` (`spatial_rows`, 30 rows) | Data-derived (Supp.) | Yes | **PASS** | **Yes** | `A64A429622D5B642...955CB05A4` | **EXACT** |
| 21 | `FigS3_forcing_diagnostics.{png,pdf}` | `_render_figs3` | `diagnostics_summary.json` (forcing-convention rows) | Data-derived (Supp.) | Yes | **PASS** | **Yes** | `70BEA93D8DDC1D29...BF41D6EED` | **EXACT** |

*(Full 64-character SHA-256 digests for all 42 fresh and 42 previous PNG/PDF files are archived in `reports/cold_reproduction_evidence/12_figure_hashes_and_provenance.csv`.)*

### 6.2 Visual & PDF Inspection Notes
All `21` freshly rendered PNGs and representative vector PDFs (`Fig01.pdf`, `Fig15.pdf`) were visually inspected:
- Every plot title, provenance header (`calibrated_inference`, `exact_paper_domain_blocked_norm`, `reconstructed_blocked`), axis label, colorbar, 2D block seam, and 3D marching-tetrahedra isosurface renders cleanly and matches the freshly computed numerical values.
- Three minor non-blocking visual layout details were noted: (1) on `FigS2_spatial_convergence`, the machine-zero $M=2$ point (`rms = 1.186e-33`, floored to `1e-12`) lies below `ylim = [1e-7, 1.0]`, so the blue `[0, pi]^2` curve enters from the lower axis border toward $M=4$; (2) on `Fig01` right panel, the $\eta$-axis arrowhead slightly touches node `6`'s marker ring; (3) on `Fig15`/`Fig16`/`Fig16b` left panels, bottom 3D tick labels (`0.30..0.70` / `0.3..0.9`) sit closely spaced along the perspective axes.

---

## 7. Differences Between Fresh Cold Outputs and Previous Verified Outputs

Comparing all freshly computed files in `workspace/results/` and `workspace/figures/` against the preserved original `d:\Fractional_Cable_Research\results\` and `figures\` (`10_validate_fresh_results.log`, `12_figure_hashes_and_provenance.csv`):

1. **All `16` CSV Tables (`19,975` non-CPU/non-path cells across `305` rows): `0` differences (`max_rel_diff = 0.000e+00`).** Every single error metric (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`), convergence order (`co_*`), domain measure, Newton iteration count, continuous PDE residual, and provenance tag is **100% identical** to 12 significant digits.
2. **Raw `.npz` Field Snapshots (`27` files):**
   - **`26 / 27` `.npz` archives are bit-for-bit identical** (`np.array_equal == True` on every stored array).
   - **`1 / 27` `.npz` archive (`T4_3D_omega5_solid_stated_a02_b08_M20.npz`, `27,783` DOFs, 3D sparse SuperLU/OpenBLAS solve) exhibits `max_abs_diff = 1.532e-14`** (~69 IEEE-754 float64 ULPs, `22x` below the `1e-12` Newton tolerance) due to multi-threaded OpenBLAS (`MAX_THREADS=24`) floating-point non-associativity. Importantly, in our cold run all `27 / 27` `.npz` archives match their own fresh JSON summaries to exact `0.00e+00` IEEE-754 precision (`10b_fresh_npz_vs_fresh_json.log`), and `Fig15b_omega5_solid_stated.png` still achieves an **exact byte-for-byte SHA-256 match** (`FDF016ED...`) with the preserved PNG.
3. **Figures (`21` PNGs & `21` PDFs):**
   - **`19 / 21` PNGs and `19 / 21` `/CreationDate`-stripped PDF vector bodies are 100% byte-for-byte identical** to the preserved `figures/` directory (notwithstanding `pillow==13.0.0` in the fresh venv).
   - **`Fig06` and `Fig08` (`2 / 21`) differ solely because their left panels plot live measured wall-clock `cpu_seconds`:**
     - `T1_2D_T3_a05_b05` (`Fig06` left): fresh `[(4, 0.0005s), (8, 0.0007s), (16, 0.0051s), (32, 0.1515s)]` vs. previous `[(4, 0.0029s), (8, 0.0026s), (16, 0.0508s), (32, 0.9879s)]`.
     - `T1_3D_T6_a06_b09` (`Fig08` left): fresh `[(5, 0.0014s), (10, 0.0688s), (15, 0.7036s), (20, 4.2887s)]` vs. previous `[(5, 0.0040s), (10, 0.4026s), (15, 1.8693s), (20, 11.4391s)]`.
     - Across two consecutive figure runs on the fresh `results/` (`figures` vs. `figures_run2`), **`21 / 21` PNGs match byte-for-byte**.

---

## 8. Failures, Pre-Publication Defects & Unresolved Issues

In accordance with **Requirement 8**, no source, test, configuration, or git state in `d:\Fractional_Cable_Research` was modified. Below is every defect discovered during the cold-run and clean-clone audits, its impact, and the proposed fix:

### 8.1 Actionable Repository, Test & Git-Hygiene Issues to Fix Before GitHub Publication

| Issue ID | Severity | Location | Defect Discovered & Empirical Effect | Proposed Minimal Correction |
| :--- | :---: | :--- | :--- | :--- |
| **`AUD-01`** | **CRITICAL (Legal / Git)** | Git index (`git ls-files`) | **Copyrighted `paper.pdf` (`4.09 MB`) is tracked in git (`commit 94cac56`) despite being listed in `.gitignore`.** Because `.gitignore` does not untrack already-committed files, `git push` would publicly upload Elsevier's copyrighted PDF to GitHub. | Run `git rm --cached paper.pdf` AND rewrite history (`git filter-repo --path paper.pdf --invert-paths` or fresh initial commit) before pushing to a public GitHub remote so `paper.pdf` is not recoverable from commit `94cac56`. |
| **`AUD-02`** | **HIGH (Clean-Clone Test Failure)** | `tests/test_milestone0_contract.py:48` | `test_reference_files_present` asserts `assert (REPO_ROOT / "paper.pdf").is_file()`. In our clean-clone test (`09_clean_clone_pytest.log`, Test A), excluding `paper.pdf` per `.gitignore` caused `pytest` to **FAIL (`1 failed, 125 passed`)**. Every external GitHub user will hit this failure. | Keep verifying `research/*` unconditionally, and guard `paper.pdf` with: `if (REPO_ROOT / "paper.pdf").is_file(): assert (REPO_ROOT / "paper.pdf").stat().st_size > 0` (or separate `paper.pdf` into a `pytest.mark.skipif(not (REPO_ROOT / "paper.pdf").is_file(), ...)` test). |
| **`AUD-03`** | **HIGH (Portability Test Failure)** | `tests/test_milestone0_contract.py:148` | `test_python_and_core_dependency_versions` asserts `sys.version_info == "3.14.6"`, contradicting `pyproject.toml` (`requires-python = ">=3.11"`) and `README.md`. Any reviewer running Python `3.11`, `3.12`, `3.13`, or `3.14.x != 3.14.6` will fail `pytest`. | Remove the exact `"3.14.6"` equality assertion on line 148 while retaining `assert sys.version_info >= (3, 11)`. (Also consider relaxing exact `==` version checks in lines 149–150 if non-pinned environments are supported, or document strict pin requirement.) |
| **`AUD-04`** | **MEDIUM (Cold-Run `run_all.py` & Empty-Output Test Failure)** | `scripts/run_all.py:86–129` & `tests/test_figures_export.py:138–140` | **(1)** `scripts/run_all.py` runs `pytest` *before* generating `results/` and `figures/`. **(2)** `test_all_16_generated_figures_and_manifest_present_on_disk` lacks a `pytest.skip` guard when `figures/figures_manifest_report.json` is absent (unlike line 101's guard on `results/`). Thus bare `python scripts/run_all.py` fails on a cold workspace (`04_run_all_attempt.log`), and `pytest` fails when pre-generated `figures/` are absent (`09_clean_clone_pytest.log`, Test B). | **(1)** In `test_figures_export.py:140`, add `if not manifest_path.is_file(): pytest.skip("figures/figures_manifest_report.json not present (run scripts/generate_figures.py)")`. **(2)** In `scripts/run_all.py`, run `run_experiments` $\to$ `generate_figures` $\to$ `pytest` (or run `pytest` before *and* after figure generation once guarded). |
| **`AUD-05`** | **MEDIUM (Git Index Hygiene)** | Git index & working tree (`07c_git_index_audit.log`) | **(1)** `21` compiled `.pyc` files under `src/fractional_cable/__pycache__/` and `tests/__pycache__/` are tracked in `git ls-files`. **(2)** `.gitignore`, `README.md` edits, and the 4 primary reports (`reports/01_...md`, `03_...md`, `figure_provenance_...md`, `paper_errata_...md`) are untracked/unstaged. | Run `git rm -r --cached src/fractional_cable/__pycache__ tests/__pycache__`, stage `.gitignore`, `README.md`, and the intended `reports/*.md` files (excluding `cold_reproduction_evidence/` scratch if desired, or keeping the audit report), and verify `git status` is clean. |
| **`AUD-06`** | **LOW (Packaging & Licensing)** | `pyproject.toml`, `requirements.txt`, `LICENSE`, `logs/*.log` | **(1)** No `LICENSE` file exists (noted in `README.md`, needed for open academic reuse). **(2)** `pyproject.toml` `[project.optional-dependencies].dev` omits `mpmath==1.3.0` (pinned in `requirements-dev.txt`), while `requirements.txt` includes `pytest==9.1.1` without `sympy==1.14.0` (imported by 4 test modules), so `pytest` requires `requirements-dev.txt`. **(3)** `pillow` (`13.0.0`) is unpinned. **(4)** Committed `logs/*.log` and some `reports/*.md` contain local path strings (`C:\Users\momen\...`, `d:\Fractional_Cable_Research`) in metadata headers (`07b_machine_path_scan.log`). | **(1)** Add an explicit `LICENSE` (e.g., MIT or BSD-3-Clause, per author preference). **(2)** Add `"mpmath==1.3.0"` to `pyproject.toml` `dev` extras and clarify in `requirements.txt` that running `tests/` requires `requirements-dev.txt`. **(3)** Optionally pin `pillow==13.0.0` (or `12.3.0`). **(4)** Sanitize username paths in `logs/` / `reports/` if privacy is desired before public release. |

### 8.2 Inherent Scientific Reproduction Blockers in the Target Paper (Properly Handled)
- **`ERR-E01` (Tables 5, 6, 8 — 3D Rectangular):** Unspecified 3D discrete error norm / node-count convention in `paper.pdf`; transparently marked `blocked_unresolved`.
- **`ERR-D03` / `ERR-D04` (Tables 9–14 — Nonrectangular $\Omega_1$–$\Omega_6$):** Missing seed points, block topologies, and interface equations in `paper.pdf`, plus the $\Omega_5$ solid-vs-hollow contradiction between Sec. 3.4/Fig. 4 and Fig. 15; transparently marked `reconstructed_blocked` with companion figures `Fig15b` and `Fig16b`.

---

## 9. Verbatim Evidence Logs Index

All terminal outputs, independent verification scripts, and hash inventories produced during this audit are preserved in [`reports/cold_reproduction_evidence/`](cold_reproduction_evidence/):

- [`01_create_workspace.log`](cold_reproduction_evidence/01_create_workspace.log) & [`03_source_identity.log`](cold_reproduction_evidence/03_source_identity.log) — Cold workspace creation, zero pre-existing output check, and `57 / 57` source SHA-256 identity check.
- [`02_venv_install.log`](cold_reproduction_evidence/02_venv_install.log) — Fresh `.venv` creation, `pip install`, `pip check`, `pip list`, and `numpy.show_config()` (OpenBLAS metadata).
- [`04_run_all_attempt.log`](cold_reproduction_evidence/04_run_all_attempt.log) — Verbatim terminal output of bare `python scripts/run_all.py` failing at Step 1 (`pytest`) on an empty cold `figures/` directory (`AUD-04`).
- [`06_run_experiments_full.log`](cold_reproduction_evidence/06_run_experiments_full.log) — Complete verbatim terminal log of all `305` cold PDE solves (`757.01 s`, `exit=0`).
- [`07_make_clean_clone.log`](cold_reproduction_evidence/07_make_clean_clone.log), [`07b_machine_path_scan.log`](cold_reproduction_evidence/07b_machine_path_scan.log), [`07c_git_index_audit.log`](cold_reproduction_evidence/07c_git_index_audit.log) — Clean-clone construction, machine-path scan, and git index audit (`AUD-01`, `AUD-05`).
- [`08_clean_clone_install.log`](cold_reproduction_evidence/08_clean_clone_install.log) & [`09_clean_clone_pytest.log`](cold_reproduction_evidence/09_clean_clone_pytest.log) — Clean-clone installation and Test A / Test B `pytest` outputs (`AUD-02`, `AUD-04`).
- [`10_validate_fresh_results.log`](cold_reproduction_evidence/10_validate_fresh_results.log), [`10_validate_fresh_results.json`](cold_reproduction_evidence/10_validate_fresh_results.json), [`10b_fresh_npz_vs_fresh_json.log`](cold_reproduction_evidence/10b_fresh_npz_vs_fresh_json.log) — Independent stdlib+NumPy validation of all `305` fresh records and `27` `.npz` files plus fresh-vs-previous comparisons.
- [`11_generate_figures_fresh.log`](cold_reproduction_evidence/11_generate_figures_fresh.log), [`12_verify_figures.log`](cold_reproduction_evidence/12_verify_figures.log), [`12_figure_hashes_and_provenance.csv`](cold_reproduction_evidence/12_figure_hashes_and_provenance.csv), [`12_figure_verification_summary.json`](cold_reproduction_evidence/12_figure_verification_summary.json) — Fresh 21-figure generation logs, data-parity verification, Run 1 vs. Run 2 determinism (`21/21`), and fresh vs. previous SHA-256 hash tables (`19/21` exact + `2/21` expected CPU-time updates).
- [`13_post_generation_pytest.log`](cold_reproduction_evidence/13_post_generation_pytest.log) — Post-generation `pytest` run in the cold workspace (`126 passed in 52.91s`).
- [`15_post_fix_clean_clone_verification.log`](cold_reproduction_evidence/15_post_fix_clean_clone_verification.log) — Post-remediation verification across root workspace (`126 passed`), clean clone without `paper.pdf` (`125 passed, 1 skipped`), clean clone without `results/`/`figures/`/`paper.pdf` (`123 passed, 3 skipped`), and cold-start `scripts/run_all.py` (`exit=0`).
- [`original_project_hashes_BEFORE.csv`](cold_reproduction_evidence/original_project_hashes_BEFORE.csv), [`original_project_hashes_AFTER.csv`](cold_reproduction_evidence/original_project_hashes_AFTER.csv), [`14_preservation_verification.log`](cold_reproduction_evidence/14_preservation_verification.log) — Cryptographic proof that `164 / 164` original project files remained untouched throughout the cold audit.

---

## 10. Final Reproducibility & Publication Readiness Assessment (Initial Audit Snapshot)

1. **Is the numerical research and figure pipeline reproducible from scratch?**  
   **YES (`PASS` for scientific & computational reproducibility).** Starting from empty output directories in a fresh virtual environment, `scripts/run_experiments.py` and `scripts/generate_figures.py` recomputed all `305` solver records, all `27` `.npz` solution fields, and all `21` figures (`42` PNG/PDF files) cleanly in `~13 minutes` (`757.01 s` + `19.36 s`) with **`0.000e+00` non-CPU difference across all `16` CSV tables**, **`26 / 27` bit-identical `.npz` archives** (`1.53e-14` float64 ULP diff on the 27th 27,783-DOF sparse solve), **`19 / 21` byte-for-byte identical PNGs** (`2 / 21` differing solely in live measured CPU-time plots), and **`126 / 126` passing tests** once outputs are present.
2. **Initial Public Packaging Verdict (Prior to Section 11 Remediation):**  
   - **Scientific / Numerical Content for Academic Submission:** **READY.**
   - **Test Guards & Cold-Start Runner (`AUD-02`, `AUD-03`, `AUD-04`):** Remediated and re-verified in **Section 11** below. *(Note: Before pushing the local `.git` repository to a public GitHub remote, remember to untrack/purge `paper.pdf` and `__pycache__/*.pyc` from git history per `AUD-01` and `AUD-05`.)*

---

## 11. Post-Audit Packaging & Cold-Start Remediation Verification (`2026-11-28`)

Following the cold audit above, the targeted test-guard, cold-start pipeline, and handover-packaging fixes (`AUD-02`, `AUD-03`, `AUD-04`) were applied without touching any numerical solver module (`src/fractional_cable/`), experiment configuration (`configs/`), research specification (`research/`), or computed result (`results/`, `figures/`):

1. **`paper.pdf` Exclusion Skip Guard (`AUD-02` — RESOLVED):** Updated `tests/test_milestone0_contract.py::test_reference_files_present` so all six `research/*` specification files are always asserted unconditionally, while `pytest.skip("paper.pdf intentionally excluded from source archive")` is triggered cleanly when `paper.pdf` is omitted from source archives or GitHub clones.
2. **Python `>= 3.11` Version Requirement (`AUD-03` — RESOLVED):** Removed the hard-coded `== "3.14.6"` equality check from `tests/test_milestone0_contract.py::test_python_and_core_dependency_versions`, retaining `assert sys.version_info >= (3, 11)` in agreement with `pyproject.toml`.
3. **Cold-Start `run_all.py` Execution Order & Empty-`figures/` Guard (`AUD-04` — RESOLVED):**
   - Reordered `scripts/run_all.py` to execute `run_experiments.py` $\to$ `generate_figures.py` $\to$ `pytest` so cold workspaces generate `results/` and `figures/` before output-verification tests execute.
   - Added `if not manifest_path.is_file(): pytest.skip("figures/figures_manifest_report.json not present")` to `tests/test_figures_export.py::test_all_16_generated_figures_and_manifest_present_on_disk` so running `pytest` directly prior to figure generation skips cleanly instead of failing.
4. **Handover Archive & Documentation Sync (`RESOLVED`):** Rebuilt `professor_handover/Fractional_Cable_Research_Source.zip` (`152` publishable files, `0` `.pyc` files, `paper.pdf` excluded), added `cold_reproduction_audit.md` and the cold-reproduction evidence logs under `professor_handover/`, and updated `professor_handover/README_FIRST.md` with the exact working command sequence.

### Re-Executed Clean-Clone & Cold-Start Verification Summary ([`15_post_fix_clean_clone_verification.log`](cold_reproduction_evidence/15_post_fix_clean_clone_verification.log))

| Verification Check | Environment & Pre-Conditions | Outcome | Exit Code |
| :--- | :--- | :--- | :---: |
| **1. Root Repository `pytest`** | Local root (`paper.pdf`, `results/`, `figures/` present) | **`126 passed` in `86.89 s`** (`0` failed, `0` skipped) | `0` (`PASS`) |
| **2. Clean-Clone Install (`Fractional_Cable_Research_Source.zip`)** | Fresh `.venv` in `clean_clone_v2` (`152` extracted files, `paper.pdf` absent) | `pip install` + `pip check` (`No broken requirements found.`) | `0` (`PASS`) |
| **3. Clean-Clone `pytest` — Test A (Standard Archive State)** | `results/` & `figures/` present; `paper.pdf` excluded | **`125 passed, 1 skipped` in `69.45 s`** (`0` failed; skips only `paper.pdf`) | `0` (`PASS`) |
| **4. Clean-Clone `pytest` — Test B (Zero Pre-Generated Outputs)** | `results/`, `figures/`, `logs/` emptied (`0` files); `paper.pdf` excluded | **`123 passed, 3 skipped` in `59.89 s`** (`0` failed; skips `paper.pdf`, `results/`, `figures/`) | `0` (`PASS`) |
| **5. Cold-Start `scripts/run_all.py` Pipeline Order** | `figures/` empty (`0` files) $\to$ `run_all.py --skip-experiments`, plus 3-step `experiments -> figures -> pytest` smoke run | `generate_figures` (`21.70 s`, `43` files created) $\to$ `pytest` (**`125 passed, 1 skipped`**, figure tests executed & passed); 3-step smoke run `exit=0` | `0` (`PASS`) |

