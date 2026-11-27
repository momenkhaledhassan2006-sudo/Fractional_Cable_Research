# Final Verification Report — Independent BDF2–WSGD Legendre Finite Block Reproduction

**Project Root:** `d:\Fractional_Cable_Research`  
**Reference Paper:** A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains"*, *Engineering Analysis with Boundary Elements* **194** (2027) 107117 (`paper.pdf`)  
**Overall Final Verdict:** **`PASS`** *(with explicit **`BLOCKED`** provenance for missing/contradictory paper specifications under Requirements R4 & R6)*  
**Final Clean-Environment & Forensic Audit Status:** **`APPROVE`** (`reviewer_verify5_gen3`, Risk: `LOW`) & **`CLEAN`** (`auditor_verify5_gen3`, `0` integrity violations)  
**Date:** 2026-11-27  

---

## 1. Executive Summary

This report documents the end-to-end verification of the independent, clean-room Python reproduction of `paper.pdf` across all seven project milestones (Milestones 0–6), five Independent Verification Audits (`Verify 1`–`Verify 5`), two milestone gate reviews (M0, M2), and an empirical adversarial challenge (`challenger_m4`).

- **Clean-Environment Reproducibility (`Verify 5` Wave 2):** Installing `fractional-cable-0.1.0` in an isolated clean virtual environment (`$probe\venv_clean`, `pip check` clean, `"sympy" not in sys.modules`) passed **`126/126` `pytest` tests in `110.24s`** (`0` failed, `0` skipped, `0` mocked core tests), regenerated representative fast experiments (`T1_2D_T3_a01_b01`, `conv_t_2d_rect_t1`) in `0.92s` with **`0.000e+00`** RMS/$L^2$ difference against `results/`, regenerated all **21 figures (43 files)** with **`21/21` SHA256 byte-identical PNGs** and `21/21` valid PDFs, and passed `scripts/run_all.py --skip-tests --skip-experiments` (`5/5` PNGs byte-identical).
- **Clean-Room & Anti-Cheating Integrity (`Demo` Mode):** Static AST inspection across all **`13` `src/fractional_cable/*.py`** modules and **`3` `scripts/*.py`** entry points found **`0` prohibited imports** (`sympy`, `mpmath`, `skimage`, `pyvista`, `vtk`, `pandas`, `fenics`, `skfem`, etc.), **`0` stubs/facades**, and **`0` hardcoded paper benchmark values** across `211` distinct benchmark floats and `340` string tokens. Across all **`11` test files (`72` `test_*` functions, `126` parametrized items, `497` `assert` statements)**, there are `0` mocks/monkeypatches and `0` skipped core tests.
- **Live Solver & Calibration Parity:** Five live `solve_fractional_cable` parity probes across 2D rectangular, 2D FBM ($\Omega_1, \Omega_3$), and 3D FBM ($\Omega_5$) matched restored `results/*.csv` tables to **`max_abs_diff = 1.884e-14`** (`<= 1e-13`). Calibrated 2D rectangular tables (**Tables 3, 4, and 7**, `36` primary rows) reproduce `paper.pdf` with **`max_rel_diff_rms <= 3.31e-05`** (`calibrated_pass`).
- **Transparent `BLOCKED` & Deviation Governance:** All six `research/` reference specification files and `paper.pdf` remain completely unmodified (`git diff -- research/ paper.pdf` empty). Every mathematical discrepancy (`DEV-01`–`DEV-10`), engineering decision (`D-001`–`D-008`), and missing/contradictory paper geometry or norm (**Tables 5, 6, 8**; **Tables 9–14**; $\Omega_1$–$\Omega_6$ reconstructions; `DEV-04` $\Omega_5$ solid-vs-hollow contradiction; `D-007` 7-block cubed-sphere `M=15,20` memory limit) is explicitly tagged and documented as **`BLOCKED`** (`blocked_unresolved` / `reconstructed_blocked`).

---

## 2. Environment & Clean-Room Verification Summary

### 2.1 Verified Runtime & Pinned Dependencies (`D-002`)
| Component | Verified Value / Pin | Scope & Clean-Room Status |
|---|---|---|
| **OS / Hardware** | `Windows-11-10.0.26200-SP0`, `Intel(R) Core(TM) i5-14400F` (10 cores / 16 logical CPUs, `31.8 GB` RAM) | Local benchmark host (`logs/latest_experiments.log`) |
| **Python Runtime** | `3.14.6` (`requires-python >= 3.11`) | Verified in `pyproject.toml`, `test_milestone0_contract.py`, and `$probe\venv_clean` |
| **Core Runtime (`requirements.txt`)** | `numpy==2.5.3`, `scipy==1.18.1`, `matplotlib==3.11.2`, `pytest==9.1.1` | `pip check` clean (`No broken requirements found.`) |
| **Dev/Verification Only (`requirements-dev.txt`)** | `sympy==1.14.0`, `mpmath==1.3.0` | Restricted strictly to symbolic tests/audits; verified `"sympy" not in sys.modules` in runtime imports |

### 2.2 Clean-Room AST, Anti-Hardcoding & Test-Integrity Checks
- **Runtime Scope (`13` `src/fractional_cable/*.py` + `3` `scripts/*.py` = `16` files):**
  - `src/fractional_cable/` imports exclusively Python stdlib, intra-package modules, `numpy`, `scipy` (`scipy.sparse`, `scipy.sparse.linalg`, `scipy.linalg`, `scipy.spatial.cKDTree`, `scipy.special.gamma`), and `matplotlib` (`figures_export.py` only).
  - First-principles implementations verified: three-term Legendre recurrence + Newton-Raphson polishing + Def. 2.1 differentiation matrix in `lgl.py`; 8-node / 20-node serendipity mappings & explicit cofactors in `fbm_2d.py` / `fbm_3d.py`; pure-NumPy 6-tetrahedra Kuhn decomposition in `figures_export.py::marching_tetrahedra_isosurface`.
  - `scripts/run_all.py:8` uses `subprocess` strictly as a top-level CLI runner invoking `pytest`, `scripts/run_experiments.py`, and `scripts/generate_figures.py`; `scripts/run_experiments.py:33-50` uses `ctypes` strictly inside `_get_ram_gb()` (`GlobalMemoryStatusEx`) for hardware log metadata.
  - **`0`** single-statement constant/stub/`pass`/`NotImplementedError` facades; **`0`** dynamic `eval`/`exec`/`__import__` calls.
  - **`0`** float literal collisions (`211` distinct benchmark floats) and **`0`** string token hits (`340` manifest tokens) across all `16` runtime `.py` files; **`0`** bit-for-bit benchmark copies in `results/table_*.csv`.
- **Test Suite Scope (`11` test files, `72` `test_*` functions, `126` parametrized test items, `497` `assert` statements):**
  - **`0`** mock imports or calls (`unittest.mock`, `MagicMock`, `patch`, `monkeypatch`), **`0`** `xfail` markers, **`0`** unconditional skips.
  - Only `1` conditional guard exists (`tests/test_figures_export.py:102`: skips only if `results/paper_tables_summary.json` is absent); because `results/paper_tables_summary.json` is present on disk, it did **not** trigger during any Milestone 5–6 verification run (`126 passed, 0 skipped`).

---

## 3. Summary of Independent Verification Audits (Milestones 0–6)

| Milestone / Gate | Independent Reviewers & Auditors | Verdict | Test Scope & Result | Key Verified Findings |
|---|---|---|---|---|
| **M0** (Spec & Architecture) | `reviewer_m0` (read-only) | **`APPROVE`** (Risk: `LOW`) | `6/6` contract tests (`0.26s`) | Verified `paper.pdf` + 6 `research/*` intact, pinned dependencies, locked `types.py` interfaces, `D-001`–`D-004`, `DEV-01`–`DEV-10`. 2 minor suggestions (`DEV-06` wording & AST import scan) resolved in `D-005`. |
| **M1 / Verify 1** (Math Core) | `reviewer_verify1`, `auditor_verify1` (read-only) | **`APPROVE`** / **`CLEAN`** | `35/35` pytest (`15.95s` / `16.52s`) | **9/9** Math Core items PASS: manufactured solutions, Eq. (1.6) RL derivatives (`< 1e-11` vs SymPy, `<= 4.54e-10` vs `quad`/FD), `lhs_phi`/`rhs_phi_printed`/`rhs_phi_consistent` (`-2*Phi(v)` residuals), Test 4 Laplacian (`0.0` residuals), Lemma 2 WSGD weights & `(0,-1)` shifts, BDF2 (`CO=(1.9806, 1.9914)` / `1.9854`), isolated Step 1 (`4` schemes). Cleared M2 gate. |
| **M2** (Rectangular Spatial & 2D Solver) | `reviewer_m2` (read-only) | **`APPROVE`** (Risk: `LOW`) | `83/83` pytest (`75.54s`) | LGL (`M<=100`), physical scaling `2/(b_k-a_k)`, 2D/3D `kron` operators (`<= 8.88e-16` vs `tplquad`), Prop. 1 check, quadratic Newton decay, Tables 3/4/7 calibrated. 2 minor M3-readiness notes (`_plan_interface_assignments` open chain & `boundary_mask` shape check) fixed in M3. |
| **M3 / Verify 2** (Nonrectangular Geometry) | `reviewer_verify2`, `auditor_verify2` (read-only) | **`APPROVE`** / **`CLEAN`** | `116/116` full (`262.19s`); `58/58` target (`181.05s`) | **10/10** Spatial/Geometry items PASS: 8-node & 20-node serendipity mappings, dense-grid $J>0$ & bowed/tangled rejection, physical `D_k`/`Delta^(2)` (`~1e-13` on quadratics), curved multi-block convergence, 4-way junction union-find $C^0$ (`<= 3.58e-12`) & flux (`<= 1.81e-11`), live recomputation matching all 12 `reconstructed_geometries.json` presets (`reconstructed_blocked` / `BLOCKED`). |
| **M4 / Verify 3** (Experiments & Convergence) | `reviewer_verify3`, `challenger_m4`, `auditor_verify3` (read-only) | **`APPROVE`** / **`CONFIRM`** / **`CLEAN`** | `122/122` full (`118.11s`); `6/6` target (`7.00s`) | `2694.28s` suite (`120` primary + `133` diagnostic + `22` temporal + `30` spatial + `27` `.npz`); **`618/618` CO entries** recalculated (`max_abs_diff <= 4.83e-11`); Tables 3/4/7 `max_rel_diff <= 3.31e-05`; Challenger `16/16` live runs (`0.00e+00` JSON rel diff, GMRES parity `5.551e-16`); `O(tau^2)` temporal & spectral spatial convergence confirmed. |
| **M5 / Verify 4** (Figures & Data Export) | `reviewer_verify4`, `auditor_verify4` (read-only) | **`APPROVE`** / **`CLEAN`** | `126/126` full (`162.80s`); `4/4` target (`19.00s`) | Side-by-side audit of all **16 paper figures + 5 companion/supplementary plots** (`43` files in `figures/`), `21/21` `atol=0, rtol=0` data-to-plot parity, pure-NumPy 6-tet Kuhn marching tetrahedra (`1.0214e-14` plane residual), `0` AST/hardcoding violations. |
| **M6 / Verify 5 Wave 1** (Clean-Env Audit) | `reviewer_verify5_gen2`, `auditor_verify5_gen2` (read-only) | **`REQUEST_CHANGES`** / **`CLEAN`** | `126/126` clean-env (`95.67s`); `10/10` target | Code, math, solver, configs, and tests PASSED with `0` integrity violations, but forensic timestamp checks caught **3 disk-sync findings**: an orphaned pre-`D-006` `14:50:28Z` `run_experiments.py` run (`13,465.98s`) finished at `18:34:54Z` and overwrote `results/` & `logs/latest_experiments.log`, plus 2 orphaned Python probe PIDs (`3592`, `16116`). |
| **M6 Sync** (Remediation) | `worker_m6_sync` | **`DONE`** | `126/126` pytest (`63.02s`) | Terminated PIDs `3592`/`16116`, restored `results/` from staged post-`D-006` git index (`16:24:12Z`), restored `logs/latest_experiments.log` (`2694.28s`, SHA256 `88A31286...`), deleted stale `145028Z` log, verified `21/21` PNG SHA256 parity. |
| **M6 / Verify 5 Wave 2** (Final Re-Audit) | `reviewer_verify5_gen3`, `auditor_verify5_gen3` (read-only) | **`APPROVE`** (Risk: `LOW`) / **`CLEAN`** | `126/126` clean-env (`110.24s`); `10/10` target (`24.48s`) | All 3 Wave 1 sync findings verified resolved; **15/15** Final Acceptance Matrix categories PASS (or PASS/BLOCKED); `21/21` PNGs byte-identical; `0.000e+00` fast experiment parity; `<= 1.884e-14` live solver parity; `0` integrity violations. |

---

## 4. 15-Category Final Acceptance Matrix (`Verify 5` Wave 2)

| # | Category | Final Status | Verified Evidence (`reviewer_verify5_gen3` & `auditor_verify5_gen3`) |
|---:|---|---|---|
| 1 | **Repository structure & documentation** | **PASS** | `paper.pdf` (`4,292,949` B) & `research/*` (`6` files) untouched (`git diff -- research/ paper.pdf` empty); `pyproject.toml`, `requirements.txt`, `requirements-dev.txt`, `README.md`, `13` `src/fractional_cable/*.py`, `3` `scripts/*.py`, `3` `configs/*.json`, `11` `tests/*.py`, and `reports/*.md` (`decision_log.md`, `deviations.md`, `geometry_status.md`, `milestone_0..6_progress.md`, `verification_report.md`). `Test-Path d:\Fractional_Cable_Research\.agents` = `False`. `README.md:188` (`2694.28s`, `44.82s`) matches `logs/`. |
| 2 | **Mathematical consistency** | **PASS** | `manufactured.py`, `bdf2.py`, `wsgd.py`: Eq. (1.4), WSGD `(0,-1)` shifts, BDF2, isolated Step 1 (`4` schemes), and explicit `lhs_phi` / `rhs_phi_printed` / `rhs_phi_consistent` with `max_cont_residual = 0.000e+00` (`lhs_phi`, `rhs_phi_consistent`) vs. `1703.1285445995638` (`rhs_phi_printed` `T2_2D_T7` `M=20`), plus exact Test 4 Laplacian verified by `test_manufactured.py` & `test_bdf2_wsgd.py`. |
| 3 | **Operator accuracy** | **PASS** | `lgl.py`, `rectangular.py`, `fbm_2d.py`, `fbm_3d.py`: descending `M+1` LGL nodes, `2/(b_k-a_k)` physical scaling, 8/20-node serendipity mappings, `J>0` validation, dense/sparse parity, and union-find/flux multi-block coupling pass `test_lgl_rectangular.py`, `test_fbm_2d.py`, `test_fbm_3d.py`, and `test_m3_integration.py` in `$probe\venv_clean`. |
| 4 | **Solver integrity** | **PASS** | `solver.py`: static exterior-Dirichlet/interface pre-condensation, cached LU (`_DENSE_FREE_THRESHOLD=23000`) / `splu(MMD_AT_PLUS_A)`, right-preconditioned GMRES (`n_free > 300`, `rtol=1e-13, atol=1e-14`) + direct LU fallback. AST scan of `13` `src/` + `3` `scripts/` files found `0` prohibited imports; runtime import verified `"sympy" not in sys.modules`. |
| 5 | **Tests 1–4 completeness** | **PASS** | `configs/experiments_paper.json` matches all `30` rows of `research/experiment_manifest.csv` (`N=M` preserved, Tables 3–14, `120` primary + `133` diagnostic rows); `configs/convergence_studies.json` covers `5` temporal-only (`22` rows) + `5` spatial-only (`30` rows) studies across 2D/3D rect & FBM. **Tables 3, 4, 7** (`36` rows) are `calibrated_pass` with `max_rel_diff_rms`: **`2.328471e-05`** (Table 3), **`3.028410e-05`** (Table 4), **`3.305997e-05`** (Table 7). |
| 6 | **All 16 figures** | **PASS** | `figures/` contains **`43` files** (`Fig01`–`Fig16`, `Fig15b_omega5_solid_stated`, `Fig16b_omega6_7block_M10`, `FigS1`–`FigS3` in `.png` + `.pdf`, plus `figures_manifest_report.json`). Clean-env regeneration produced **`21/21` SHA256 byte-identical PNGs** and `21/21` valid PDFs. `20/21` `plotted_stats` match with `0.0` diff; `Fig15b_omega5_solid_stated` shows a benign `4.44e-15` IEEE-754 rounding note (details in §4.1). |
| 7 | **CSV tables & raw data** | **PASS** | All **`19` top-level files** (`table_03.csv`–`table_14.csv`, `paper_tables_summary.{csv,json}`, `diagnostics_summary.{csv,json}`, `convergence_{temporal,spatial}.csv`, `convergence_studies.json`) and **`27` `results/fields/*.npz`** snapshots match the post-`D-006` `2026-11-27T16:24:12Z` run (`120` primary rows: `36` `calibrated_pass`, `84` `blocked_unresolved`; `48` `reconstructed_blocked`). Live solver parity across 5 probes: **`max_abs_diff = 1.884e-14 <= 1e-13`**. |
| 8 | **Configs** | **PASS** | `configs/experiments_paper.json` (`30` primary + `59` diagnostic groups), `configs/convergence_studies.json` (`10` studies), and `configs/reconstructed_geometries.json` (`12` presets) validated by `test_experiments.py` & `test_m3_integration.py`. |
| 9 | **Dependency specs** | **PASS** | `pyproject.toml`, `requirements.txt`, and `requirements-dev.txt` match `$probe\venv_clean` runtime (`Python 3.14.6`, `numpy 2.5.3`, `scipy 1.18.1`, `matplotlib 3.11.2`, `pytest 9.1.1`); `pip check` returned `No broken requirements found.` |
| 10 | **Test coverage** | **PASS** | `11` test files (`72` `test_*` functions, `126` parametrized items, `497` `assert`s); `0` mocks, `0` monkeypatches, `0` skipped tests. Clean-env run (`$probe\venv_clean`): **`126 passed in 110.24s (0:01:50)`**; target-scoped audit run (`auditor_verify5_gen3`): **`10 passed in 24.48s`**. |
| 11 | **Run logs** | **PASS** | Stale pre-`D-006` `logs/run_experiments_20261127T145028Z.log` deleted; `logs/latest_experiments.log` (`58,939` B, `2694.28s`) is SHA256-identical (`88A31286117728936B268B503B6C15762D3C323F81600DE1F3636755233CFC28`) to `logs/run_experiments_20261127T154102Z.log`; `logs/latest_figures.log` (`4,535` B, `44.82s`) is SHA256-identical (`9F46FD57322390FA0CAE6A60714086F690C7048D8F72601FA0B7977A9AD6FE8D`) to `logs/generate_figures_20261127T170209Z.log`. |
| 12 | **Clean-environment regeneration** | **PASS** | In `$probe\venv_clean`: `pytest` **`126/126`** passed (`110.24s`); `run_experiments.py --only T1_2D_T3_a01_b01,conv_t_2d_rect_t1 --skip-diagnostics` exited `0` in `0.92s` with **`0.000e+00`** max RMS/$L^2$ diff vs. `results/`; `generate_figures.py` regenerated all `21` figures in `42.26s` (**`21/21` PNGs byte-identical**); `run_all.py --skip-tests --skip-experiments --only-figures Fig01,Fig05,Fig11,Fig15,Fig16` exited `0` in `11.40s` (`5/5` PNGs byte-identical). Temp `$probe` deleted (`PROBE_EXISTS=False`). |
| 13 | **Naming consistency** | **PASS** | All `11` modules + `types.py`, `Fig01`–`Fig16` + `Fig15b`, `Fig16b`, `FigS1`–`FigS3`, `table_03`–`table_14`, and config IDs follow `PROJECT.md` and `README.md` consistently. |
| 14 | **Documented deviations & assumptions** | **PASS** | `reports/deviations.md` (`DEV-01`–`DEV-10`), `reports/geometry_status.md`, and `reports/decision_log.md` (`D-001`–`D-008`) transparently record all paper errors, calibrated 2D defaults, solver decisions, and unstated geometric assumptions. |
| 15 | **Unresolved issues** | **PASS / BLOCKED** | `research/unresolved_questions.md`, `reports/geometry_status.md`, and `configs/*.json` explicitly mark 3D rectangular discrete norms/resolutions (**Tables 5, 6, 8**) and $\Omega_1$–$\Omega_6$ exact geometries/seed points/coupling (**Tables 9–14**, **Figs. 11–16**) as `BLOCKED` (`blocked_unresolved` / `reconstructed_blocked`), plus `DEV-04` $\Omega_5$ contradiction and `D-007` 7-block cubed-sphere `M=15,20` memory limit. |

### 4.1 Benign Machine-Epsilon Note on `Fig15b_omega5_solid_stated`
In `Verify 5` Wave 2, `20/21` figures matched `figures/figures_manifest_report.json` `plotted_stats` with exact `0.0` difference, and all `21/21` PNGs were SHA256 byte-identical. Only `Fig15b_omega5_solid_stated` showed a `4.440892e-15` (`4` ULPs, `rel_diff = 4.43e-15`) IEEE-754 floating-point rounding difference on `field_max` and `boundary_max` (`1.002915685979591` recorded in `figures_manifest_report.json` vs. `1.0029156859795954` in `results/fields/T4_3D_omega5_solid_stated_a02_b08_M20.npz`). As verified by `reviewer_verify5_gen3`, this difference equals `20 * eps_mach` at magnitude `~1.0029` (225x smaller than the `1e-12` Newton tolerance) and yields `0` byte differences in `Fig15b_omega5_solid_stated.png`.

---

## 5. Calibrated Tables, Live Parity & Convergence Summary

### 5.1 Calibrated 2D Rectangular Tables (`exact_paper` / `calibrated_pass`)
| Table | Problem / Domain | Rows | Calibration Status | `max_rel_diff_rms` vs. `paper.pdf` | `max_co_abs_diff` |
|---|---|---:|---|---:|---:|
| **Table 3** | Test 1 2D (`[0,1]^2`, $\alpha=\beta\in\{0.1,0.5,0.9\}$) | 12 | `calibrated_pass` | `2.328471e-05` | `4.6235e-05` |
| **Table 4** | Test 1 2D (`[0,1]^2`, $\alpha\ne\beta\in\{(0.1,0.3),(0.9,0.5),(0.4,0.8)\}$) | 12 | `calibrated_pass` | `3.028410e-05` | `4.5555e-05` |
| **Table 7** | Test 2 2D (`[0,\pi]^2`, $\alpha=\beta\in\{0.3,0.6,0.9\}$) | 12 | `calibrated_pass` | `3.305997e-05` | `4.4068e-05` |

### 5.2 Separate Temporal-Only & Spatial-Only Convergence Studies (Requirement R3)
- **Temporal-only refinement (`results/convergence_temporal.csv`, `22` rows across 5 studies):** Fixing sufficiently fine spatial degree $M \in \{10..16\}$ across 2D/3D rectangular and nonrectangular ($\Omega_3$, $\Omega_5$ hollow) problems yields confirmed second-order $O(\tau^2)$ convergence (final `co_rms`: `2.0363`, `1.9882`, `1.9876`, `2.0209`, `1.9729`).
- **Spatial-only refinement (`results/convergence_spatial.csv`, `30` rows across 5 studies):** Fixing small $\tau \in \{0.005, 0.0125\}$ across 2D/3D rectangular and curved FBM domains ($\Omega_2$, $\Omega_5$ hollow, $\Omega_6$ 1-block) exhibits rapid spectral decay down to the fixed temporal floor (`FigS2_spatial_convergence`).

### 5.3 Live Solver Parity Probes (`auditor_verify5_gen3`)
| Table / Experiment | Degree `M` | `|d_rms|` | `|d_l2|` | `|d_linf|` |
|---|---:|---:|---:|---:|
| `table_03.csv` (`T1_2D_T3_a05_b05`) | 8 | `9.812e-17` | `2.931e-15` | `1.451e-15` |
| `table_09.csv` (`T3_2D_Omega1_T9_a04_b08`) | 8 | `4.522e-15` | `4.946e-15` | `1.884e-14` |
| `table_11.csv` (`T3_2D_Omega3_T11_a025_b075`) | 8 | `2.453e-15` | `2.420e-16` | `4.774e-15` |
| `table_13.csv` (`T4_3D_Omega5_T13_a02_b08`) | 5 | `2.513e-15` | `3.217e-15` | `4.934e-15` |
| `table_13.csv` (`T4_3D_Omega5_T13_a02_b08`) | 10 | `3.984e-17` | `3.926e-16` | `1.459e-15` |

---

## 6. Governance, Deviations (`DEV-01`–`DEV-10`), Decision Log (`D-001`–`D-008`) & `BLOCKED` Summary

### 6.1 Summary of Documented Paper Deviations (`reports/deviations.md`)
| ID | Severity | Summary of Paper Issue & Implemented Handling |
|---|---|---|
| **DEV-01** | CRITICAL | Printed Eqs. (4.1)–(4.3)/(4.8) & Sec. 5 place $+\Phi(v)$ on the RHS, whereas Tests 2–4 forcing uses $f_{\text{paper}} = \mathcal{L}[v]+\Phi(v)$ (leaving continuous residual $-2\Phi(v) \ne 0$ in `rhs_phi_printed`). Calibrated default uses `lhs_phi`; `rhs_phi_printed` & `rhs_phi_consistent` are kept selectable and plotted in `FigS3`. |
| **DEV-02** | HIGH | Printed unnumbered Step 1 Crank–Nicolson formula (p. 8) contains undefined $V^{1/2}$ and fails Table 3. Calibrated default uses `linear_full_weight`; 3 diagnostic alternatives remain selectable. |
| **DEV-03** | HIGH | Section 4 omits affine domain scaling $2/(b_k-a_k)$ and writes $I_{M_x}, I_{M_y}, I_{M_z}$ despite $(M+1)$-node Def. 2.1. Exact scaling and `M+1` nodes are used by default; `M`-node counts are logged as 3D/FBM diagnostics. |
| **DEV-04** | CRITICAL | **$\Omega_5$ geometric contradiction:** Sec. 3.4 & Fig. 4 define solid quarter-cylinder $0\le r\le 1$ ($v\in[0,1]\ge 0$), whereas Fig. 15 renders hollow quarter-annulus $1\le r^2\le 2$ with negative colorbar $[-0.8,+0.6]$. Both `omega5_hollow_fig15_inferred` (`Fig15`) and `omega5_solid_stated` (`Fig15b`) are computed and plotted under `reconstructed_blocked`. |
| **DEV-05** | MEDIUM | Prop. 1 claims $-\Delta^{(2)}$ is SPD; Euclidean symmetry is false ($\|A-A^T\|_2 = 7.9163$ in 1D $M=6$), though eigenvalues and symmetric part remain strictly positive. |
| **DEV-06** | MEDIUM | Sec. 3.3 p. 6 continuity text is garbled/uncertain (visually resembling $\mathcal{C}^1$); quadratic serendipity blocks are strictly $C^0$ geometrically, requiring algebraic $C^0$ + normal-flux coupling (`solver.py`). |
| **DEV-07** | MEDIUM | Conflicting Newton $\mathcal{N}\in\{5,7,8,10\}$, absolute vs. relative stopping wording, and BC imposition outside Algorithm 1's Newton loop. Solver enforces Dirichlet/interface rows inside the residual/Jacobian system and tests $\mathcal{N}$ & norm variants in diagnostics. |
| **DEV-08** | MEDIUM | Sec. 2/3/5 typos ($\mathcal{P}(\lambda)$, *"eight edges"* on 3D hex, omitted $\zeta$, $(M^2)$ indexing, overloaded $\Phi$, proof slips, homogeneous vs. nonhomogeneous BCs). |
| **DEV-09** | MEDIUM | Table 9 single `CPU(s)` column ambiguity; unstated $M$ in Figs. 7, 8, 10, 15, 16; unstated isovalues; `U` vs `V^N` & error-plot text mismatches (corrected and labeled on figures). |
| **DEV-10** | LOW | Unexplained Table 4 $\mathrm{CO} \in [2.2142, 2.3682] > 2$ when $\alpha < \beta$. |

*(Note: Test 4 Laplacian $\Delta(t^3\sin(\pi x)\sin(\pi y)\sin(\pi z)) = -3\pi^2 v$ and all Tests 1–4 linear forcing terms were independently verified exact with zero deviation.)*

### 6.2 Decision Log Summary (`reports/decision_log.md`)
- **`D-001`:** Confirmed `d:\Fractional_Cable_Research` and immutability of `paper.pdf` + 6 `research/*` files (`git diff -- research/ paper.pdf` remains empty).
- **`D-002`:** Recorded Python `3.14.6` and exact dependency pins (`requirements.txt` vs. dev-only `requirements-dev.txt`).
- **`D-003`:** Locked `types.py` 11-module architecture, descending `M+1` LGL ordering, C-order `ij`/`ijk` flattening, and `InterfaceSpec`.
- **`D-004`:** Locked calibrated 2D rectangular defaults (`lhs_phi`, `linear_full_weight`, $2/(b_k-a_k)$, plain RMS) vs. explicitly labeled 3D/FBM diagnostics.
- **`D-005`:** Aligned `DEV-06` wording with `research/equation_audit.md:233` and hardened AST clean-import checks in `test_milestone0_contract.py`.
- **`D-006`:** Implemented `_PreparedSystem` static pre-condensation, cached LU (`_DENSE_FREE_THRESHOLD = 23000`) / `splu(MMD_AT_PLUS_A)`, and right-preconditioned GMRES (`n_free > 300`, `rtol=1e-13, atol=1e-14`) with direct LU fallback (`~3.2x` speedup).
- **`D-007`:** Configured all 30 manifest rows ($N=M$), 59 diagnostic groups (`133` rows), 10 convergence studies (`52` rows), and documented the `omega6_7block_cubed_sphere` `M=15, 20` memory feasibility boundary (`28,672` / `64,827` DOFs, `>25 GB` dense).
- **`D-008`:** Implemented pure-NumPy 6-tetrahedra Kuhn marching tetrahedra, strict data-to-plot provenance, explicit `M=20`/`BLOCKED`/`[reconstructed]` annotations, and `Fig15b`/`Fig16b`/`FigS1`–`FigS3` exports.

### 6.3 Explicit `BLOCKED` Geometry & Calibration Summary (`reports/geometry_status.md`)
- **3D Rectangular (Tables 5, 6, 8 — `36` primary rows; Figs. 7, 8, 10):** `geometry_status="exact_paper"`, `reproducibility_status="blocked_unresolved"` due to unresolved 3D discrete norm / temporal offset (`Table 5` $\pm 60\%$ RMS / $+204\%$ LGL $L^2$) and unstated $M$ in Figs. 7, 8, 10 right.
- **2D & 3D Nonrectangular FBM (Tables 9–14 — `48` primary rows; Figs. 11–16):** `geometry_status="reconstructed_blocked"` (`is_reconstructed=True`), `reproducibility_status="blocked_unresolved"` across all reconstructed domains:
  - **2D $\Omega_1$–$\Omega_4$ (`fbm_2d.py`):** 4-block $2\times 2$ trapezoid (`omega1`), 2-block curvilinear quad (`omega2`), 3-block L-shape (`omega3`), and 8-block octant / 4-block quadrant annular ring (`omega4`). Exact paper seed points, block decompositions, algebraic coupling, and Table 9 `CPU(s)` group ownership remain `BLOCKED`.
  - **3D $\Omega_5$–$\Omega_6$ (`fbm_3d.py`):** Both `omega5_solid_stated` (3-block) and `omega5_hollow_fig15_inferred` (2-block) for $\Omega_5$ (`DEV-04`), plus `omega6_single_block_inferred` (1-block, `M=5..20`) and `omega6_7block_cubed_sphere` (7-block, `M=5, 10`; `M=15, 20` memory-bounded per `D-007`). Exact paper block topologies, seeds, coupling, norms, and plotted $M$ values remain `BLOCKED`.
