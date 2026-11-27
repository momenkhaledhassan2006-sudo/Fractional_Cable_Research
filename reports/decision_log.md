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
