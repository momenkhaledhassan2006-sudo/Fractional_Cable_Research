# Independent Numerical Reproduction: BDF2–WSGD Legendre Finite Block Method

An independent, clean-room Python reproduction of the numerical method in:
> A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains"*, *Engineering Analysis with Boundary Elements* **194** (2027) 107117 (`paper.pdf`).

This repository strictly separates verified paper specifications (`paper.pdf` and `research/`), calibrated 2D rectangular inferences (`Tables 3, 4, 7`), independent finite-block reconstructions (`reconstructed_blocked`), and explicitly `BLOCKED` items (`Tables 5, 6, 8–14`, $\Omega_1$–$\Omega_6$ exact geometries) where essential specifications in `paper.pdf` are missing or contradictory.

---

## Repository Layout

```text
d:\Fractional_Cable_Research\
├── paper.pdf                   # Reference paper (READ-ONLY)
├── research\                   # Six verified reference specification files (READ-ONLY unless logged)
│   ├── equation_audit.md
│   ├── experiment_manifest.csv
│   ├── figure_manifest.csv
│   ├── reproduction_checklist.md
│   ├── reproduction_spec.md
│   └── unresolved_questions.md
├── pyproject.toml              # Package metadata (fractional-cable) & pytest configuration
├── requirements.txt            # Pinned runtime & test core dependencies
├── requirements-dev.txt        # Verification/audit dependencies (includes sympy)
├── README.md                   # Repository guide & clean-environment reproduction instructions
├── src\fractional_cable\       # 11-module independent numerical package + shared types (13 .py files)
│   ├── __init__.py
│   ├── types.py                # Shared locked dataclasses, enums, and provenance tags
│   ├── manufactured.py         # Module 1
│   ├── bdf2.py                 # Module 2
│   ├── wsgd.py                 # Module 3
│   ├── lgl.py                  # Module 4
│   ├── rectangular.py          # Module 5
│   ├── fbm_2d.py               # Module 6
│   ├── fbm_3d.py               # Module 7
│   ├── solver.py               # Module 8
│   ├── experiments.py          # Module 9
│   ├── metrics.py              # Module 10
│   └── figures_export.py       # Module 11
├── configs\                    # JSON configs (3 files)
│   ├── experiments_paper.json
│   ├── convergence_studies.json
│   └── reconstructed_geometries.json
├── scripts\                    # Reproducible CLI entry points (3 files)
│   ├── run_experiments.py
│   ├── generate_figures.py
│   └── run_all.py
├── tests\                      # 11 test modules (126 unit, symbolic, calibration, and integration tests)
├── results\                    # 19 top-level CSV/JSON files + 27 .npz field snapshots in results\fields\
├── figures\                    # 43 files: Fig01..Fig16, Fig15b, Fig16b, FigS1..FigS3 (PNG+PDF) + manifest JSON
├── logs\                       # Timestamped run logs + latest_experiments.log & latest_figures.log
└── reports\                    # Governance logs & beginner-friendly milestone progress reports
    ├── decision_log.md
    ├── deviations.md
    ├── geometry_status.md
    └── milestone_{0..5}_progress.md
```

---

## 11-Module Architecture (`src/fractional_cable/`)

| Module # | File | Responsibility |
|---:|---|---|
| Shared | `types.py` | Locked dataclasses, type aliases, parameter enums, and provenance tags |
| 1 | `manufactured.py` | Manufactured solutions, $\Phi/\Phi'$, printed vs. consistent forcing, continuous residuals |
| 2 | `bdf2.py` | BDF2 temporal discretization & separate Step 1 starting schemes |
| 3 | `wsgd.py` | Grünwald–Letnikov & 2nd-order WSGD weights and cached convolution history |
| 4 | `lgl.py` | Descending LGL nodes ($x_0=+1 > \dots > x_M=-1$), quadrature weights, and reference $\mathbf{D}$ |
| 5 | `rectangular.py` | 2D/3D scaled tensor-product $\mathbf{D}_k$, Laplacian $\Delta^{(2)}$, and `SpatialOperator` |
| 6 | `fbm_2d.py` | 2D 8-node serendipity mappings, Jacobians, cofactors, physical operators, $\Omega_1$–$\Omega_4$ |
| 7 | `fbm_3d.py` | 3D 20-node serendipity mappings, Jacobians, cofactors, physical operators, $\Omega_5$–$\Omega_6$ |
| 8 | `solver.py` | Pre-condensed linear/Newton-GMRES solver, Dirichlet BC/interface row enforcement |
| 9 | `experiments.py` | Config-driven execution of Tests 1–4 ($N=M$), diagnostics, and separate $t$-only/$p$-only convergence studies |
| 10 | `metrics.py` | Plain RMS, Jacobian-weighted LGL $L^2$, area-normalized $L^2$, $L^\infty$, and CO calculations |
| 11 | `figures_export.py` | Generation of `Fig01`–`Fig16`, companions, supplementary plots (PNG + PDF), and pure-NumPy marching tetrahedra |

---

## Python Version, Pinned Dependencies & Clean-Room Rule

- **Verified Python runtime:** `Python 3.14.6` (`requires-python >= 3.11`).
- **Core runtime & test dependencies (`requirements.txt`):**
  - `numpy==2.5.3`
  - `scipy==1.18.1` *(generic linear algebra, special functions, root finding, quadrature, and sparse operations only)*
  - `matplotlib==3.11.2`
  - `pytest==9.1.1`
- **Verification-only dependencies (`requirements-dev.txt`):**
  - `sympy==1.14.0` (`mpmath==1.3.0`) — permitted **only** in symbolic verification tests/audits, never imported in `src/fractional_cable/` or `scripts/`.
- **Clean-room rule:** No third-party packages implementing BDF2, WSGD, fractional PDE solvers, LGL differentiation matrices, spectral collocation, finite block methods, mapped Laplacians, or external 3D isosurface meshing (`skimage`, `pyvista`, `vtk`, `mpl_toolkits`). Enforced automatically by AST import scans in `tests/test_milestone0_contract.py`, `tests/test_m3_integration.py`, and `tests/test_figures_export.py`.

---

## Calibrated vs. `BLOCKED` Reproduction Status

Every result, domain, and figure is tagged with explicit provenance (`reports/decision_log.md`, `reports/deviations.md`, `reports/geometry_status.md`):

| Scope | Paper Reference | Governance Tag | Status & Key Findings |
|---|---|---|---|
| **2D Rectangular** ($[0,1]^2$, $[0,\pi]^2$) | Tests 1–2 (**Tables 3, 4, 7**; Figs. 5, 6, 9) | `CALIBRATED_INFERENCE` (`calibrated_pass`) | All **36** primary rows match `paper.pdf` (`max_rel_diff <= 3.31e-05`) using calibrated defaults: $M+1$ descending LGL nodes/axis, $\frac{2}{b_k-a_k}$ scaling, $\Phi$ on LHS (`lhs_phi`) with $f_{\text{paper}}$, linear full-weight Step 1 (`DEV-02`), and plain RMS at $t=T$. Authors' own Step 1 code remains unconfirmed. |
| **3D Rectangular** ($[0,1]^3$, $[0,\pi]^3$) | Tests 1–2 (**Tables 5, 6, 8**; Figs. 7, 8, 10) | `BLOCKED` (`blocked_unresolved`) | **36** primary rows run and export all 4 candidate norms (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`) and $M$ vs. $M+1$ diagnostics, but exact reproduction is **`BLOCKED`** due to unresolved 3D discrete norm / temporal offset (`DEV-03`) and omitted $M$ in Figs. 7, 8, 10 right (`DEV-09`). |
| **2D Nonrectangular** ($\Omega_1$–$\Omega_4$) | Test 3 (**Tables 9–12**; Figs. 11–14) | `BLOCKED` (`reconstructed_blocked`) | **24** primary rows run on documented reconstructions (`configs/reconstructed_geometries.json`). Exact reproduction is **`BLOCKED`**: `paper.pdf` omits block counts, seed points, algebraic interface coupling (`DEV-06`), FBM discrete norm, and Table 9 `CPU(s)` group ownership (`DEV-09`). |
| **3D Nonrectangular** ($\Omega_5$–$\Omega_6$) | Test 4 (**Tables 13–14**; Figs. 15–16) | `BLOCKED` (`reconstructed_blocked`) | **24** primary rows run. Exact reproduction is **`BLOCKED`**: missing block topologies/seeds/coupling/norms, unstated Fig. 15/16 $M$, and **`DEV-04`** contradiction on $\Omega_5$ (Sec. 3.4/Fig. 4 solid $0 \le r \le 1$ vs. Fig. 15 hollow $1 \le r^2 \le 2$). Both `omega5_solid_stated` (`Fig15b`) and `omega5_hollow_fig15_inferred` (`Fig15`) are computed and plotted. |
| **Separate Convergence & Diagnostics** | Requirement R3 & `DEV-01`–`DEV-07` | `exact_paper` / Diagnostic | **10** separate temporal-only ($O(\tau^2)$ confirmed) and spatial-only studies (`FigS1`, `FigS2`) + **59** diagnostic runs (`133` rows) verifying continuous residuals for both LHS and RHS $\Phi$ conventions (`FigS3`). |

*Workstation feasibility note (`D-007`):* `omega6_7block_cubed_sphere` runs cleanly at $M=5$ (`1,512` DOFs) and $M=10$ (`9,317` DOFs; `Fig16b_omega6_7block_M10`); $M=15, 20$ (`28,672` / `64,827` DOFs, `>25 GB` dense LU) are omitted cleanly while `omega6_single_block_inferred` runs across full $M=5, 10, 15, 20$.

---

## Clean-Environment Setup & Reproduction Commands

### 1. Environment Setup (Fresh Virtualenv or Provisioned Local Python 3.14.6)

To create an isolated clean environment from scratch (requires Python 3.14.6 / `>=3.11`):

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt
python -m pip install -e . --no-build-isolation --no-deps
```

*(If running in an already-provisioned environment with pinned dependencies installed, run `python -m pip install -e . --no-build-isolation --no-deps` or invoke scripts directly—all `scripts/*.py` prepend `src/` automatically.)*

### 2. Full Test Suite (`126` Tests, Zero Skipped/Mocked)

```powershell
python -B -m pytest -p no:cacheprovider -v tests/
```

Expected result: `126 passed` (`0` failed, `0` skipped). Run individual contract or module tests quickly, e.g.:

```powershell
python -B -m pytest -p no:cacheprovider -v tests/test_milestone0_contract.py tests/test_figures_export.py
```

### 3. Fast Clean-Environment Verification (Isolated Temp Directories — Does Not Overwrite Committed Artifacts)

Use `--output-dir`, `--results-dir`, `--figures-dir`, `--log-dir`, and `--only` to verify live execution cleanly in a temporary directory without mutating `results/`, `figures/`, or `logs/`:

```powershell
# 1) Fast subset of experiments + separate temporal convergence to a temporary directory
python -B scripts/run_experiments.py `
  --only T1_2D_T3_a01_b01,conv_t_2d_rect_t1 `
  --skip-diagnostics `
  --output-dir "$env:TEMP\fc_verify_results" `
  --log-dir "$env:TEMP\fc_verify_logs"

# 2) Regenerate representative figures from existing results/ into a temporary directory
python -B scripts/generate_figures.py `
  --results-dir results `
  --figures-dir "$env:TEMP\fc_verify_figures" `
  --log-dir "$env:TEMP\fc_verify_logs" `
  --only Fig01,Fig05,Fig11,Fig15,Fig16,FigS3_forcing_diagnostics

# 3) Or regenerate all 21 figures (43 files) from existing results/ into a temporary directory (~45s)
python -B scripts/generate_figures.py `
  --results-dir results `
  --figures-dir "$env:TEMP\fc_verify_figures" `
  --log-dir "$env:TEMP\fc_verify_logs"

# 4) Or run pytest + figure regeneration via the top-level orchestrator without re-running the 45-min PDE sweep
python -B scripts/run_all.py `
  --skip-experiments `
  --results-dir results `
  --figures-dir "$env:TEMP\fc_verify_figures" `
  --log-dir "$env:TEMP\fc_verify_logs"
```

*(Remove `$env:TEMP\fc_verify_*` after verification.)*

### 4. Full End-to-End Reproduction (`pytest` -> All Experiments -> All Figures)

To regenerate the entire repository from scratch (runs all `126` tests, all `30` primary manifest configurations + `59` diagnostics + `10` convergence studies, and all `21` figures / `43` figure files):

```powershell
python -B scripts/run_all.py
```

Equivalent standalone steps:

```powershell
python -B -m pytest -p no:cacheprovider -v tests/
python -B scripts/run_experiments.py --output-dir results --log-dir logs
python -B scripts/generate_figures.py --results-dir results --figures-dir figures --log-dir logs
```

*Expected runtime on an Intel Core i5-14400F (16 logical CPUs, 31.8 GB RAM):* `pytest` `~2–3 min`, `run_experiments.py` `~45 min` (`2694.28s` logged in `logs/latest_experiments.log`), `generate_figures.py` `~45s` (`44.82s` logged in `logs/latest_figures.log`).

---

## Generated Artifacts Overview

- **`results/` (`19` top-level files + `27` `.npz` files in `results/fields/`):**
  - `table_03.csv`..`table_14.csv` and `paper_tables_summary.{csv,json}` (`120` primary $N=M$ rows across Tests 1–4)
  - `diagnostics_summary.{csv,json}` (`133` diagnostic rows covering `DEV-01`, `DEV-02`, `DEV-03`, `DEV-04`, `DEV-07`, and coupling/topology variants)
  - `convergence_temporal.csv`, `convergence_spatial.csv`, and `convergence_studies.json` (`22` temporal + `30` spatial rows across 2D/3D rectangular and nonrectangular domains)
  - `results/fields/*.npz` (`27` solution/coordinate/block-ID snapshots)
- **`figures/` (`43` files):**
  - `Fig01`–`Fig16` (`.png` at 300 DPI + vector `.pdf`, `32` files)
  - `Fig15b_omega5_solid_stated.{png,pdf}` ($\Omega_5$ solid-vs-hollow contradiction companion) and `Fig16b_omega6_7block_M10.{png,pdf}` (7-block cubed-sphere companion)
  - `FigS1_temporal_convergence.{png,pdf}`, `FigS2_spatial_convergence.{png,pdf}`, and `FigS3_forcing_diagnostics.{png,pdf}`
  - `figures_manifest_report.json` (provenance, source paths, and exact `plotted_stats` per figure)
- **`reports/`:**
  - `decision_log.md` (`D-001`–`D-008`), `deviations.md` (`DEV-01`–`DEV-10`), `geometry_status.md`, and `milestone_0_progress.md`–`milestone_5_progress.md`
