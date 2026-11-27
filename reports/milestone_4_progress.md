# Milestone 4 Progress Report: Numerical Experiments & Separate Convergence Studies

**Status:** **COMPLETE** (Approved by independent read-only Verification 3 `reviewer_verify3` — **`APPROVE`**; Empirical Adversarial Challenge `challenger_m4` — **`CONFIRM`**; Forensic Integrity Audit `auditor_verify3` — **`CLEAN`**; **122/122** full-suite tests passing)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

In Milestones 1–3, we built and individually verified the mathematical building blocks (time stepping, fractional memory history, spectral grid derivatives, and curved finite block geometries). In **Milestone 4**, we connected all of those pieces into a fast, automated experiment runner (`experiments.py` + `scripts/run_experiments.py`) and executed **all four numerical test suites** from `paper.pdf` (Tests 1–4, Tables 3–14), along with:

1. **Diagnostic Experiments** that test every ambiguity or contradiction in the paper (forcing sign placement `DEV-01`, Step-1 starting schemes `DEV-02`, $M$ vs. $M+1$ node counts `DEV-03`, Newton iteration/norm conflicts `DEV-07`, and alternative block topologies such as solid vs. hollow $\Omega_5$ `DEV-04` and 1-block vs. 7-block $\Omega_6$).
2. **Separate Temporal-Only and Spatial-Only Convergence Studies** (Requirement R3) that hold space finely fixed while refining time step $\tau$ (confirming the theoretical second-order $O(\tau^2)$ rate), and hold time finely fixed while increasing polynomial degree $M$ (revealing spectral decay down to the temporal floor).

---

## 2. What Was Implemented

Implemented and verified in Milestone 4 (without modifying `paper.pdf`, `research/*`, or locked Modules 1–7 & 10):

1. **Solver Pre-Condensation, LU Caching & Right-Preconditioned GMRES (`src/fractional_cable/solver.py`, Decision `D-006`):**
   - Replaced slow step-by-step `lil_matrix` boundary loops with vectorized COO/CSR assembly and static exterior-Dirichlet/interface pre-condensation (`_PreparedSystem`), caching a single LU factorization (`scipy.linalg.lu_factor` for `n_free <= 23000` and `scipy.sparse.linalg.splu(..., permc_spec="MMD_AT_PLUS_A")` for larger sparse systems).
   - Used right-preconditioned GMRES (`rtol=1e-13, atol=1e-14, restart=30, maxiter=4`, with automatic direct LU fallback) for nonlinear Newton updates when `n_free > 300`, achieving `~3.2x` suite speedup and exact `atol=1e-11` parity with uncondensed direct `np.linalg.solve`.
2. **Config-Driven Experiment Runner (`src/fractional_cable/experiments.py`, Module 9):**
   - Executes all **30** paper manifest entries (`120` primary rows across Tables 3–14, strictly preserving $N=M$), **59** diagnostic configurations (`133` diagnostic rows), and **10** separate convergence studies (`22` temporal rows + `30` spatial rows).
   - Evaluates all four discrete error norms (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`), recalculates convergence orders (`co_*`), computes continuous manufactured-solution residuals for both LHS and RHS $\Phi$ conventions, and exports **27** `.npz` field snapshots (`results/fields/`) for Figs. 5–16 and topology companions.
3. **Configs, CLI, and Verification Tests:**
   - Added `configs/experiments_paper.json`, `configs/convergence_studies.json`, `scripts/run_experiments.py`, and `tests/test_experiments.py` (6 new parity, schema, residual, and end-to-end tests).
   - Executed `scripts/run_experiments.py` (`Total wall time: 2694.28s`, logged in `logs/latest_experiments.log`), writing `results/paper_tables_summary.{csv,json}`, `results/table_03.csv`..`table_14.csv`, `results/diagnostics_summary.{csv,json}`, `results/convergence_{temporal,spatial}.csv`, and `results/convergence_studies.json`.

---

## 3. What Was Tested and Verified

1. **Full Repository Test Suite (`reviewer_verify3`):**
   - Command: `python -B -m pytest -p no:cacheprovider -v tests/`
   - Result: **`122 passed in 118.11s`** (`0` failed, `0` skipped).
2. **Independent Verification 3 (`reviewer_verify3`, strictly read-only):**
   - **Verdict: `APPROVE` (LOW risk, CLEAN integrity).**
   - **Manifest & Field Snapshot Parity:** `0` mismatches across all 30 entries in `configs/experiments_paper.json` vs. `research/experiment_manifest.csv`; all `27` `.npz` files in `results/fields/` match CSV/JSON norms to `< 1e-10` relative difference and satisfy `abs_error == |v_exact - v_num|` to `< 1e-15`.
   - **Convergence Order Recalculation:** Independently verified all **618** CO entries (`270` primary, `222` diagnostic, `51` temporal, `75` spatial) with `max_abs_diff <= 4.83e-11`.
   - **Calibrated 2D Rectangular Tables (Tables 3, 4, 7):** Tagged `calibrated_pass`; match paper tables to `max_rel_diff = 2.328e-05` (Table 3), `3.028e-05` (Table 4), and `3.306e-05` (Table 7).
   - **Forcing-Convention & Continuous Residuals (R3):** `continuous_residual_lhs_linf < 1e-11` and `continuous_residual_rhs_consistent_linf < 1e-11` across all `253` primary + diagnostic rows, while `continuous_residual_rhs_printed_linf` equals `max|-2*Phi(v)|` (`0.5` to `1703.13`) on nonlinear tests (`DEV-01`).
   - **Separate Convergence Studies (R3):** All 5 temporal studies confirm $O(\tau^2)$ convergence (final `co_rms`: `2.0363`, `1.9882`, `1.9876`, `2.0209`, `1.9729`); all 5 spatial studies show spectral decay down to the fixed $\tau$ floor.
3. **Empirical Adversarial Challenger (`challenger_m4`, strictly read-only):**
   - **Verdict: `CONFIRM`.**
   - Re-ran `16` representative configurations directly via `solve_fractional_cable` (without importing `experiments.py`): `0.00e+00` relative difference vs. `results/*.json`, exact `%.12g` string match vs. `results/*.csv`, and `0.0e+00` diff on `.npz` snapshots.
   - Confirmed right-preconditioned GMRES parity on 3D `omega5_hollow` (`M=7, N=4`, `n_free=504`: `max|v_new - v_ref| = 5.551e-16`, `rel_res = 1.022e-15`, identical Newton iterations `[0, 3, 3, 4]`).
4. **Forensic Integrity Audit (`auditor_verify3`, strictly read-only):**
   - **Verdict: `CLEAN`.**
   - Confirmed clean-room AST imports across all 12 package modules, zero hardcoded benchmark values, authentic live `time.perf_counter()` timings, synchronized `logs/latest_experiments.log` vs. `46` `results/` files, `6/6` passing `tests/test_experiments.py`, and `.agents` absent in `d:\Fractional_Cable_Research`.

---

## 4. What Passed vs. What Failed

- **Passed:**
  - **`122/122`** full-suite tests pass (`0` failed, `0` skipped).
  - Tables 3, 4, 7 (`36` rows) match `paper.pdf` within `3.31e-05` relative error (`calibrated_pass`).
  - All `120` primary rows, `133` diagnostic rows, `52` convergence-study rows, and `27` `.npz` field snapshots verified by `reviewer_verify3`, `challenger_m4`, and `auditor_verify3`.
- **Failed / Anomalies Explained:**
  - **0 test failures** and **0 audit defects**.
  - On `conv_p_2d_rect_t2` at `M=2`, the single interior LGL node $(\pi/2, \pi/2)$ sits at a zero of $\cos(x)\cos(y)$, giving benign machine-zero `rms = 1.19e-33` before spectral decay appears across `M=4..12`.
  - Under `forcing_convention="rhs_phi_printed"`, nonlinear Test 2 (2D/3D) hits `max_iter_reached` / blows up (`rms ~ 352.9` at `M=20`), empirically confirming the paper's printed sign inconsistency (`DEV-01`).

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

1. **Tables 5, 6, 8–14 (`84` primary rows, `blocked_unresolved`):** Exact reproduction of 3D rectangular and all 2D/3D nonrectangular FBM tables remains `BLOCKED` due to missing 3D discrete norm definitions, missing block decompositions/seed points/coupling equations for $\Omega_1$–$\Omega_6$, the $\Omega_5$ solid-vs-hollow contradiction (`DEV-04`), and Table 9 `CPU(s)` group ambiguity (`DEV-09`).
2. **`omega6_7block_cubed_sphere` High-Resolution Feasibility (`D-007`):** Executed cleanly at `M=5` (`1,512` DOFs) and `M=10` (`9,317` DOFs); `M=15` (`28,672` DOFs) and `M=20` (`64,827` DOFs, `>25 GB` dense) exceed single-workstation direct-LU memory and are transparently documented in `D-007` and `configs/experiments_paper.json`.
3. **Next Step (Milestone 5):** Render all 16 publication figures (`Fig01`–`Fig16`), contradiction companions (`Fig15b`, `Fig16b`), and supplementary convergence/diagnostic plots (`FigS1`–`FigS3`) directly from `results/` and documented definitions, followed by Independent Verification 4.
