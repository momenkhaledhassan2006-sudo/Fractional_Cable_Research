# Milestone 2 Progress Report: Rectangular Spatial Implementation

**Status:** **COMPLETE** (Approved by independent read-only review `reviewer_m2` — `APPROVE`, Risk: `LOW`, **83/83** tests passing; 2 minor Milestone 3 readiness notes resolved at the start of Milestone 3)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

Milestone 2 added **2D and 3D rectangular grids**, the **full time-marching PDE solver**, and **error/convergence measurement tools** on top of Milestone 1's time-stepping core, and tested them end-to-end against the paper's published 2D rectangular benchmark tables.

In plain terms, solving a partial differential equation (PDE) over space and time requires four new pieces:
1. **`lgl.py` (Module 4):** Chooses the special Legendre–Gauss–Lobatto (LGL) grid points on $[-1, 1]$ (which cluster near the edges for spectral accuracy), computes integration weights, and builds the 1D derivative matrix $\mathbf{D}$.
2. **`rectangular.py` (Module 5):** Stretches those 1D grid points onto 2D rectangles and 3D boxes $[a_k, b_k]$ with the missing physical scaling factor $2/(b_k - a_k)$ restored (`DEV-03`), marks boundary points, and builds the discrete 2D/3D gradient and Laplacian operators.
3. **`solver.py` (Module 8):** Combines the spatial operators with Milestone 1's separate Step 1 (`n = 1`) and BDF2–WSGD (`n >= 2`) methods, enforces Dirichlet boundary conditions (plus multi-block interface continuity for Milestone 3), reuses matrix factorizations for linear problems, and runs Newton–Raphson iteration for nonlinear problems.
4. **`metrics.py` (Module 10):** Measures numerical error in four candidate ways (plain RMS, weighted LGL $L^2$, area-normalized $L^2$, and max-norm $L^\infty$) and computes logarithmic Convergence Orders (`CO`).

---

## 2. What Was Implemented

Implemented across two parallel Milestone 2 workstreams (leaving `paper.pdf`, `research/*`, `types.py`, `manufactured.py`, `bdf2.py`, and `wsgd.py` untouched):

1. **Workstream B — Spatial Operators & Milestone 1 Report (`worker_m2_spatial`):**
   - **`src/fractional_cable/lgl.py` (Module 4):** Implemented `lgl_nodes_weights(degree)` from the three-term Legendre recurrence with Newton–Raphson polishing in strictly descending order ($x_0 = +1.0 > x_1 > \dots > x_M = -1.0$), exact symmetry, and `legendre_diff_matrix(nodes)` matching Definition 2.1 of `paper.pdf`.
   - **`src/fractional_cable/rectangular.py` (Module 5):** Implemented `build_rectangular_operator(bounds, degree, n_nodes_per_axis=None, use_sparse=False)` supporting 2D and 3D boxes in strict C-order (`indexing="ij"`), restoring physical derivative scaling $\mathbf{D}_k = \frac{2}{b_k - a_k}\mathbf{D}$ (`DEV-03`), supporting both dense NumPy and CSR SciPy sparse matrices, and preserving `n_nodes_per_axis` overrides for 3D diagnostic checks.
   - **`tests/test_lgl_rectangular.py`:** Added 26 tests checking LGL quadrature exactness up to degree $2M-1$, polynomial differentiation exactness, conditioning scaling ($\mathcal{O}(M^2)$ / $\mathcal{O}(M^4)$), 2D/3D spectral accuracy, dense/sparse parity, and Proposition 1's non-symmetry yet positive-part definiteness (`||A - A^T||_2 = 7.9163` at $M=6$, symmetric min eigenvalue $= 2.3781$).
   - **`reports/milestone_1_progress.md`:** Published the beginner-friendly Milestone 1 progress report.

2. **Workstream D-core — Nonlinear Solver, Metrics & 2D Calibration (`worker_m2_solver`):**
   - **`src/fractional_cable/solver.py` (Module 8):** Implemented `apply_dirichlet_and_interface_rows` (supporting dense arrays, SciPy `csr_matrix`, and SciPy `csr_array`, with both `c0_value_and_normal_flux` and `decoupled_exact_dirichlet` multi-block interface modes) and `solve_fractional_cable` (strictly separating Step 1 from BDF2, reusing LU/SuperLU factorizations for linear solves, and executing Algorithm 1 Newton–Raphson with `inf_abs`/`inf_rel` stopping rules).
   - **`src/fractional_cable/metrics.py` (Module 10):** Implemented `compute_error_metrics` and `compute_convergence_orders`.
   - **`src/fractional_cable/__init__.py`:** Exported all Milestone 2 public APIs.
   - **`tests/test_metrics_export.py` & `tests/test_solver_2d_calibration.py`:** Added 22 tests covering analytical integral verification, **full 2D rectangular calibration against Tables 3, 4, and 7**, diagnostic checks (`DEV-01`, `DEV-02`), 2D/3D dense-vs-sparse parity, and synthetic $2\times 2$ multi-block junction coupling.

---

## 3. What Was Tested and Calibration Results

1. **Full Test Suite (`worker_m2_solver` & `reviewer_m2`):**
   - Command: `python -B -m pytest -p no:cacheprovider -v`
   - Result: **`83 passed in 75.54s`** (`0` skipped, `0` failed; `35` Milestone 1 tests + `48` new Milestone 2 tests).

2. **2D Rectangular Table 3, Table 4, and Table 7 Calibration (Genuine PDE Solves):**
   Using the calibrated 2D rectangular settings (degree $M$ with $M+1$ LGL nodes per axis, physical scaling $2/(b_k-a_k)$, linear full-weight Step 1, $\Phi$ on the LHS with $f_{\text{paper}}$, and plain RMS error at $t = T$), genuine time-marching runs reproduced **all 36 error entries and 27 convergence orders** across Tables 3, 4, and 7 to **all 4 printed significant digits**:
   - **Table 3 (Test 1 2D linear, equal orders $\alpha=\beta \in \{0.1, 0.5, 0.9\}$, $M=N \in \{4, 8, 16, 32\}$):** Exact 4-significant-digit match (e.g., $3.5267\times 10^{-3} \to 8.4949\times 10^{-4} \to 2.0709\times 10^{-4} \to 5.0697\times 10^{-5}$ at $\alpha=\beta=0.5$, $\mathrm{CO} \approx 2.03\text{–}2.05$).
   - **Table 4 (Test 1 2D linear, unequal orders $(\alpha,\beta) \in \{(0.1,0.3), (0.9,0.5), (0.4,0.8)\}$, $M=N \in \{4, 8, 16, 32\}$):** Exact 4-significant-digit match, including the observed $\mathrm{CO} \in [2.2142, 2.3682]$ when $\alpha < \beta$ (`DEV-10`).
   - **Table 7 (Test 2 2D nonlinear, $\alpha=\beta \in \{0.3, 0.6, 0.9\}$, $M=N \in \{10, 20, 30, 40\}$):** Exact 4-significant-digit match (e.g., $3.6828\times 10^{-3} \to 9.8295\times 10^{-4} \to 4.4502\times 10^{-4} \to 2.5272\times 10^{-4}$ at $\alpha=\beta=0.3$), with Newton corrections $< 10^{-12}$ in 1–6 iterations per step.
   - **Diagnostic Confirmations:**
     - Paper's printed half-weight Step 1 (`printed_half_weight_cn_midpoint` $= 1.5077\times 10^{-3}$, `printed_half_weight_cn_avg` $= 1.9629\times 10^{-3}$) does **not** reproduce Table 3 ($3.5267\times 10^{-3}$ at $M=4, \alpha=\beta=0.5$).
     - Placing $\Phi$ on the RHS (`rhs_phi_printed` / `rhs_phi_consistent`) diverges / hits spurious large-amplitude branches ($> 1.0$ RMS error at $M=10, \alpha=\beta=0.3$).
     - Implicit Newton Step 1 differs by $\approx 0.17\%$ at Table 7 ($M=10, \alpha=\beta=0.3$).

3. **Independent Read-Only Review (`reviewer_m2`):**
   - **Verdict: `APPROVE`** (Overall Risk: **`LOW`**).
   - Verified clean-room AST imports (zero `sympy` or prohibited libraries in `src/fractional_cable/`), untouched protected files, empty `results/` and `figures/`, and zero mocked/skipped tests.
   - Passed independent adversarial probes: LGL differentiation & quadrature up to $M=100$ (`quad err <= 8.882e-16`), anisotropic 2D/3D Laplacians against `scipy.integrate.tplquad` (`4.867e-11` / `8.882e-16`), Newton quadratic error decay (`5.706e-01 -> 4.019e-02 -> 1.164e-04 -> 1.002e-09 -> 1.776e-15`), and `scipy.sparse.csr_array` end-to-end parity.

---

## 4. What Passed vs. What Failed (and Minor Notes Resolved in M3)

- **Passed:**
  - All **`83/83`** Milestone 2 tests passed with zero integrity violations.
  - Full 4-significant-digit calibration across Tables 3, 4, and 7.
- **Failed:**
  - **0 test failures** and **0 blocking review findings**.
- **Two Minor Notes from `reviewer_m2` (Resolved in Milestone 3):**
  1. **Open-ended multi-block junction chain in `_plan_interface_assignments` (`src/fractional_cable/solver.py`):** In Milestone 2, Pass 1's greedy check skipped edges whose endpoints were both already in `assigned_value`, which could leave an open 4-node chain `(0,1)-(2,3)-(0,2)` (without closing `(1,3)`) disconnected in $C^0$ value continuity. In Milestone 3, `_plan_interface_assignments` was updated to keep the union-find root as each component's unique unassigned representative and connect `ra` to `rb` whenever `find(a) != find(b)`, plus a regression test in `tests/test_solver_2d_calibration.py`.
  2. **Explicit `spatial.boundary_mask.shape` validation (`src/fractional_cable/solver.py`):** Added explicit `(n_dof,)` shape checks on `spatial.boundary_mask` in `apply_dirichlet_and_interface_rows` and `solve_fractional_cable` with regression coverage in `tests/test_solver_2d_calibration.py`.

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

While 2D rectangular reproduction is calibrated and verified, the following items from `paper.pdf` remain **explicitly `BLOCKED` / unresolved**:
- **3D Rectangular Conventions (`Tables 5, 6, 8`):** Unresolved discrete error norm, Step 1 details, temporal-dominant offset ($\pm 60\%$ plain RMS / $+204\%$ LGL $L^2$ on Table 5), unstated figure resolutions $M$ (Figs. 7, 8, 10 right), and conflicting $\mathcal{N} = 7$ vs $10$.
- **Nonrectangular FBM Geometry ($\Omega_1$–$\Omega_6$, `Tables 9–14`):** Missing block counts, seed-point coordinates, and algebraic interface-coupling equations; unresolved FBM $M$ vs $M+1$ and error norm; Table 9 `CPU(s)` column ambiguity; and the $\Omega_5$ contradiction (stated solid quarter-cylinder vs. Fig. 15 inferred hollow annulus). These move into Milestone 3 (`fbm_2d.py`, `fbm_3d.py` tagged `reconstructed_blocked`) and Milestone 4 (`experiments.py`).
