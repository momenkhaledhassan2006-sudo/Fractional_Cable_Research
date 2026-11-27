# Milestone 1 Progress Report: Mathematical Core

**Status:** **COMPLETE** (Approved by independent read-only review `reviewer_verify1` — `APPROVE`, 9/9 items — and independent forensic audit `auditor_verify1` — `CLEAN`)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

Milestone 1 built and verified the **mathematical core** of our fractional cable equation solver—everything having to do with **time stepping** and **known exact test problems**—before adding any 2D or 3D spatial grids.

In plain terms, solving a time-dependent PDE means moving a solution forward step by step in time while knowing how to test whether the answer is right:
1. **`manufactured.py` (Module 1)** implements the six exact analytical test problems from `paper.pdf` (Tests 1–4 in 2D and 3D) so we can plug in known formulas and measure exact errors and equation residuals.
2. **`bdf2.py` (Module 2)** implements how the solver moves from one time step to the next using the BDF2 method (`n >= 2`), plus a separate starting step (`n = 1`) to get the simulation off the ground from `t = 0`.
3. **`wsgd.py` (Module 3)** computes the fractional-derivative memory weights and sums up past time snapshots (`WSGD` history convolution), because fractional derivatives remember the entire history of the solution from `t = 0` rather than just the previous instant.

---

## 2. What Was Implemented

Implemented by `worker_m1` (with `paper.pdf`, `research/*`, and locked `src/fractional_cable/types.py` left untouched):

1. **Module 1 — Manufactured Solutions & Forcing (`src/fractional_cable/manufactured.py`):**
   - `get_problem_spec(test_id, alpha, beta)` for all six benchmark problems (`test1_2d`, `test1_3d`, `test2_2d`, `test2_3d`, `test3_2d`, `test4_3d`), evaluating exact solutions, Riemann–Liouville fractional operators via `scipy.special.gamma`, nonlinear reactions $\Phi(v)$ and $\Phi'(v)$, and clean $t = 0$ zero values.
   - `eval_forcing` and `eval_continuous_residual` explicitly keeping `"lhs_phi"`, `"rhs_phi_printed"`, and `"rhs_phi_consistent"` separate (never silently choosing between the paper's conflicting conventions).
   - `verify_test4_laplacian` independently checking $\Delta(t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)) = -3\pi^2 v$ and confirming Test 4's printed coefficients $\frac{18\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha}$ and $\frac{6}{\Gamma(3+\beta)} t^{2+\beta}$ are exact.
2. **Module 2 — BDF2 & Separate Step 1 (`src/fractional_cable/bdf2.py`):**
   - `bdf2_history_rhs` ($2V^{n-1} - \frac{1}{2}V^{n-2}$) and `build_bdf2_lhs_matrix` ($\mathcal{A}$) supporting dense NumPy arrays and SciPy sparse `spmatrix` / `sparray` matrices.
   - `build_step1_system` kept strictly separate from BDF2 (`n >= 2`), supporting all four `Step1Scheme` options (`"linear_full_weight"`, `"implicit_newton_full_weight"`, `"printed_half_weight_cn_midpoint"`, `"printed_half_weight_cn_avg"`).
3. **Module 3 — WSGD Weights & History Convolution (`src/fractional_cable/wsgd.py`):**
   - `gl_coefficients` and `wsgd_weights` implementing Lemma 2 / Eq. (2.2) with shifts $(0, -1)$.
   - `wsgd_history_convolution` computing $\sum_{k=1}^{n} w_k^{(\gamma)} U^{n-k}$ with exact index mapping (`k=1` hits $U^{n-1}$, `k=n` hits $U^0$) and strict bounds/shape validation.
4. **Package Exports & Milestone 0 Follow-Ups:**
   - Updated `src/fractional_cable/__init__.py` to export the Milestone 1 public API.
   - Created `reports/milestone_0_progress.md`, aligned `DEV-06` and `reports/geometry_status.md` with `research/equation_audit.md:233` (logged as `D-005` in `reports/decision_log.md`), and upgraded `tests/test_milestone0_contract.py` to AST-scan `src/fractional_cable/` and verify `sympy`/`mpmath` are never imported at runtime.
5. **Automated Tests (`tests/test_manufactured.py`, `tests/test_bdf2_wsgd.py`):**
   - Added 29 new unit and symbolic verification tests (8 in `test_manufactured.py`, 21 in `test_bdf2_wsgd.py`), bringing the total suite to 35 tests.

---

## 3. What Was Tested and Verification Results

1. **Worker Test Run (`worker_m1`):**
   - Command: `python -m pytest -v`
   - Result: **`35 passed in 16.59s`** (exit code `0`).
2. **Independent Read-Only Mathematical Review (`reviewer_verify1`):**
   - **Verdict: `APPROVE`** (Risk: `LOW`, **9/9** Mathematical Core checklist items **PASS**).
   - Ran `python -B -m pytest -p no:cacheprovider -v` → **`35 passed in 15.95s`**.
   - Executed independent SymPy analytical checks on all 6 manufactured solutions, Eq. (1.6) Riemann–Liouville integrals/derivatives (matched `< 1e-11`), continuous residuals (`0` vs `-2*Phi(v)`), Test 4 Laplacian (`< 1e-13`), WSGD weights and Fourier symbol, nonzero $V^0$/$U^0$ history terms, and a nonlinear 0D fractional cable ODE test achieving second-order convergence (`CO = (1.9806, 1.9914)`).
3. **Independent Forensic Audit (`auditor_verify1`):**
   - **Verdict: `CLEAN` (PASS for Independent Verification 1).**
   - Ran `python -B -m pytest -p no:cacheprovider -v tests/test_milestone0_contract.py tests/test_manufactured.py tests/test_bdf2_wsgd.py` → **`35 passed in 16.52s`** (0 skipped, 0 failed).
   - Verified clean-room AST imports and clean subprocess import (no `sympy`, `mpmath`, or prohibited PDE/spectral libraries in `src/fractional_cable/`), untouched `paper.pdf`, `research/*`, and `types.py`, zero pre-populated result files, and independent `scipy.integrate.quad` + 4th-order FD + nonlinear 0D ODE (`CO = 1.9854`) probes at `alpha=0.37, beta=0.71`.

---

## 4. What Passed vs. What Failed

- **Passed:**
  - All **`35/35`** tests across `test_milestone0_contract.py` (6), `test_manufactured.py` (8), and `test_bdf2_wsgd.py` (21).
  - All **9/9** Independent Verification 1 mathematical core checks (`reviewer_verify1`: `APPROVE`) and full forensic anti-cheating / clean-room audit (`auditor_verify1`: `CLEAN`).
- **Failed:**
  - **0 test failures** and **0 integrity violations**.
  - Two minor, non-blocking caveats were documented by `reviewer_verify1` for transparency:
    1. `build_bdf2_lhs_matrix` and `build_step1_system` validate `tau`, `alpha`, `beta`, and array shapes, while assuming caller-supplied scalar weights `w0_alpha`/`w0_beta`/`w1_alpha`/`w1_beta` from `wsgd_weights` are finite.
    2. Because `paper.pdf` (p. 8) never defines $V^{1/2}$ in its printed half-weight Step 1 formula, `printed_half_weight_cn_midpoint` and `printed_half_weight_cn_avg` approximate $\Phi(V^{1/2})$ at $V^0$ (which reduces identically on all benchmark problems since $V^0 = 0$).

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

Milestone 1 cleared the gate to Milestone 2 (`Rectangular Spatial Implementation`), while the following scientific ambiguities from `paper.pdf` remain **explicitly unresolved / `BLOCKED`** for exact reproduction:
- **Undefined $V^{1/2}$ & Authors' Own Step 1 Code (`DEV-02` / Q2):** The paper's printed half-weight Step 1 Crank–Nicolson formula leaves $V^{1/2}$ undefined and fails to reproduce Table 3; while `linear_full_weight` ($\Phi$ frozen at $V^0$) is calibrated for 2D rectangular domains, the authors' actual Step 1 code remains unconfirmed.
- **Internal $\Phi(v)$ Sign Inconsistency (`DEV-01` / Q1):** Equations (4.1)–(4.3), (4.8) and Section 5 stability proofs place $+\Phi(v)$ on the RHS, whereas Tests 2–4 printed forcing functions and Remark 4.1 / numerical tables correspond to $+\Phi(v)$ on the LHS (`-2*Phi(v)` continuous discrepancy if mixed). Both conventions remain explicitly exposed.
- **3D Rectangular & Nonrectangular FBM Geometry (`BLOCKED` for Exact Reproduction):** 3D rectangular conventions (Tables 5, 6, 8) and nonrectangular FBM domains $\Omega_1$–$\Omega_6$ (Tables 9–14: missing seed points, block counts/connectivity, interface-coupling equations, $M$ vs $M+1$, discrete error norms, $\Omega_5$ solid vs Fig. 15 hollow-annulus contradiction, unstated Fig. resolutions, and Table 9 CPU column ownership) remain `BLOCKED` and belong to Milestones 2–4 evaluation.
