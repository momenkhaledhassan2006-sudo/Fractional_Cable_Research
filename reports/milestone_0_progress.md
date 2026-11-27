# Milestone 0 Progress Report: Specification and Architecture

**Status:** **COMPLETE** (Approved by independent read-only review `reviewer_m0`)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

Before writing any numerical PDE solvers, Milestone 0 established the scientific rules, software environment, and shared code contracts for reproducing *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains"* (`paper.pdf`).

Think of Milestone 0 as laying the foundation and drawing the blueprints before building the house: every future module now agrees on how numbers, grids, boundary conditions, and known paper ambiguities are represented, and every missing detail from the paper is clearly marked instead of being guessed silently.

---

## 2. What Was Implemented

1. **Workspace & Reference Verification (`paper.pdf` and `research/`):**
   - Confirmed `d:\Fractional_Cable_Research\paper.pdf` and all six reference specification files (`equation_audit.md`, `experiment_manifest.csv`, `figure_manifest.csv`, `reproduction_checklist.md`, `reproduction_spec.md`, `unresolved_questions.md`) are present and kept strictly read-only.
2. **Reproducible Python Packaging & Clean-Room Dependencies:**
   - Created `pyproject.toml`, `requirements.txt`, `requirements-dev.txt`, and `README.md`.
   - Pinned exact live environment versions: Python `3.14.6`, `numpy==2.5.3`, `scipy==1.18.1`, `matplotlib==3.11.2`, `pytest==9.1.1`.
   - Isolated `sympy==1.14.0` and `mpmath==1.3.0` strictly to `requirements-dev.txt` and `[project.optional-dependencies].dev` so core solver code never depends on symbolic math packages or prohibited third-party fractional/spectral libraries.
   - Installed the package in editable mode (`fractional-cable==0.1.0`).
3. **Locked Shared Interface Contracts (`src/fractional_cable/types.py`, `__init__.py`):**
   - Locked the global conventions across all 11 planned modules:
     - **1D LGL node ordering:** descending nodes from $+1.0$ down to $-1.0$ of length $M+1$.
     - **Tensor-product flattening:** strict C-order (`indexing="ij"`, `.ravel(order="C")`).
     - **Multi-block DOF ordering:** concatenation of per-block arrays with explicit `InterfaceSpec` / `InterfacePair` pairing.
     - **Explicit provenance & diagnostic flags:** `ForcingConvention`, `Step1Scheme`, `GeometryStatus`, `CouplingMode`, `SpatialOperator`, `ProblemSpec`, `SolverConfig`, `SolveResult`, and `ErrorMetrics`.
4. **Governance & Audit Logs (`reports/`):**
   - `reports/decision_log.md` (`D-001`–`D-004`, plus `D-005` follow-up): records workspace confirmation, dependency pinning, locked conventions, and calibrated 2D defaults vs. labelled diagnostics.
   - `reports/deviations.md` (`DEV-01`–`DEV-10`): documents every mathematical inconsistency, omission, and typo found in `paper.pdf` (such as the LHS vs. RHS $\Phi$ sign inconsistency, Step 1 Crank–Nicolson discrepancy, and missing domain scaling in $\Delta^{(2)}$) alongside verified exact items (such as the Test 4 Laplacian).
   - `reports/geometry_status.md`: explicitly separates 2D rectangular (`CALIBRATED_INFERENCE`) from 3D rectangular and nonrectangular $\Omega_1$–$\Omega_6$ cases (`BLOCKED` for exact paper reproduction due to missing paper details, with planned Milestone 3 independent reconstructions tagged `reconstructed_blocked`).
5. **Contract Smoke Tests (`tests/test_milestone0_contract.py`):**
   - Added 6 automated tests checking reference files, governance files, clean package imports, pinned versions, dense/sparse `MatrixLike` compatibility, and locked dataclass defaults.

---

## 3. What Was Tested and Verification Results

1. **Editable Package Installation:**
   - Command: `python -m pip install -e . --no-build-isolation --no-deps`
   - Result: `Successfully installed fractional-cable-0.1.0` (exit code `0`).
2. **Automated Contract Test Suite:**
   - Command: `python -m pytest -v tests/test_milestone0_contract.py`
   - Result: **`6 passed in 0.25s`** (exit code `0`).
3. **Independent Read-Only Review (`reviewer_m0`):**
   - Independently ran `python -B -c "import fractional_cable; print(fractional_cable.__version__, fractional_cable.__file__)"` and `python -B -m pytest -p no:cacheprovider -v tests/test_milestone0_contract.py` (`6 passed in 0.26s`), verified `paper.pdf` and `research/` were untouched, and issued **Verdict: `APPROVE`** (Risk: `LOW`).

---

## 4. What Passed vs. What Failed

- **Passed:**
  - All `6/6` contract tests in `tests/test_milestone0_contract.py`.
  - Independent verification of Python `3.14.6`, dependency pinning, clean editable install, locked interface conformance, and untouched reference files.
- **Failed:**
  - **0 test failures.**
  - Two **minor, non-blocking** governance/testing follow-ups were flagged by `reviewer_m0` and resolved during Milestone 1 startup:
    1. Aligning `DEV-06` in `reports/deviations.md` and `reports/geometry_status.md` with `research/equation_audit.md:233` to state that the p. 6 continuity text is garbled/uncertain (visually resembling $C^1$), rather than overstated as "visually verified/confirmed".
    2. Extending `test_clean_import_without_sympy_or_prohibited_packages` to AST-scan all `.py` files under `src/fractional_cable/` and assert `"sympy" not in sys.modules` in a fresh subprocess.

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

Milestone 0 is complete as a foundation, while the following scientific items in the original paper remain **unresolved / `BLOCKED`** for exact reproduction until additional information or documented reconstructions are evaluated in later milestones:
- **Authors' own Step 1 code (`DEV-02` / Q2):** Linear full-weight Step 1 ($\Phi$ frozen at $V^0$) is calibrated for 2D rectangles, but the authors' own code remains unconfirmed.
- **3D rectangular discrete conventions (Tables 5, 6, 8 / Q4, Q5):** Unresolved temporal-dominant offset and discrete norm definition.
- **Nonrectangular FBM geometry & coupling ($\Omega_1$–$\Omega_6$, Tables 9–14 / Q6–Q8):** Missing seed-point coordinates, block topologies, interface-coupling equations, and FBM discrete norm/$M$ vs. $M+1$ conventions; $\Omega_5$ also has an unresolved contradiction between the stated solid quarter-cylinder and Fig. 15's inferred hollow quarter-annulus.
- **Missing paper metadata (Q10):** Unstated spatial resolution $M$ in Figs. 7, 8, 10, 15, and 16, and ambiguous $(\alpha, \beta)$ ownership of Table 9's single `CPU(s)` column.
