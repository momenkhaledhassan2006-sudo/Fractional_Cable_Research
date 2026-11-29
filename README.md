# Independent Computational Reproduction: BDF2–WSGD Legendre Finite Block Method for Time-Fractional Cable Equations

An independently implemented, clean-room Python reproduction and scientific audit of the numerical method published in:

> A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027. DOI: `10.1016/j.enganabound.2026.107117`.

---

## Primary Scientific & Verification Reports

Start with the three main technical and audit documents in [`reports/`](reports/):

1. **[Main Technical Report (`reports/01_main_technical_report.md`)](reports/01_main_technical_report.md)** — Academic overview of the fractional cable PDE formulation, BDF2–WSGD Legendre finite block discretization, 11-module software architecture, mathematical validation, decoupled temporal/spatial convergence studies, and comparison against Tables 3–14.
2. **[Paper Errata & Reproducibility Findings (`reports/paper_errata_and_reproducibility_findings.md`)](reports/paper_errata_and_reproducibility_findings.md)** — 20-entry scientific issue register (`ERR-A01`–`ERR-E04`) documenting confirmed mathematical errors, notational slips, the nonlinear $\Phi(v)$ forcing contradiction, the $n=1$ starter discrepancy, the $\Omega_5$ solid-vs-hollow domain contradiction, and missing implementation details in the published article.
3. **[Verification & Reproducibility Report (`reports/03_verification_and_reproducibility_report.md`)](reports/03_verification_and_reproducibility_report.md)** — Consolidated isolated-environment test logs (`126 passed`), live PDE solver re-execution results, raw `.npz`/CSV provenance checks, and exact reproduction commands.
4. **[Figure Provenance & Verification (`reports/figure_provenance_and_verification.md`)](reports/figure_provenance_and_verification.md)** — 21-figure lineage audit, fresh clean-directory regeneration proof, and `21 / 21` byte-for-byte PNG SHA-256 hash comparisons.
5. **[Cold Reproduction & Pre-Publication Audit (`reports/cold_reproduction_audit.md`)](reports/cold_reproduction_audit.md)** — Complete cold-start execution of all `305` solver records (`757.01 s`), independent stdlib+NumPy recalculation, 21-figure regeneration, and clean-clone packaging verification.

---

## What This Project Does & Numerical Methods Implemented

This repository solves two- and three-dimensional linear and nonlinear time-fractional cable equations involving two independent Riemann–Liouville fractional derivatives (${}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v$ and ${}_0^{RL}\mathcal{D}_t^{1-\beta}v$, $0 < \alpha, \beta < 1$) on both Cartesian boxes ($[0,1]^d$, $[0,\pi]^d$) and curved/nonconvex multi-block domains ($\Omega_1$–$\Omega_6$):

- **Temporal Discretization (`wsgd.py`, `bdf2.py`):** Second-order two-step Backward Differentiation Formula (BDF2) for $\partial_t v$ coupled with $(p,q)=(1,0)$ Weighted and Shifted Grünwald Difference (WSGD) convolution weights for Riemann–Liouville fractional operators, initialized by a calibrated full-weight linear Step-1 starter (`linear_full_weight`) alongside diagnostic Crank–Nicolson variants.
- **Spatial Discretization (`lgl.py`, `rectangular.py`, `fbm_2d.py`, `fbm_3d.py`):** Tensor-product Legendre–Gauss–Lobatto (LGL) collocation on $[-1, 1]^d$, affine-scaled Kronecker Laplacians on rectangular domains, and quadratic isoparametric finite block mappings (8-node serendipity quadrilaterals in 2D; 20-node serendipity hexahedra in 3D) with exact Jacobian/cofactor metrics and strong inter-block $\mathcal{C}^0$ value + normal-flux ($\nabla v \cdot \mathbf{n}$) patching.
- **Nonlinear Solver (`solver.py`):** Cached dense (`scipy.linalg.lu_factor`) and sparse (`scipy.sparse.linalg.splu`) linear LHS factorizations with Newton–Raphson iteration and Sherman–Morrison–Woodbury GMRES acceleration for 3D nonlinear systems.
- **Clean-Room Implementation Guarantee:** Core runtime modules (`src/fractional_cable/`) use only Python standard library, `numpy`, `scipy`, and `matplotlib` (no external fractional calculus, spectral collocation, FBM, or 3D isosurface meshing libraries; `sympy` and `mpmath` are restricted strictly to `tests/`).

---

## Project Structure

```text
Fractional_Cable_Research/
├── README.md                                        # Project overview and reproduction guide
├── .gitignore                                       # Excludes venvs, caches, secrets, and paper.pdf
├── pyproject.toml                                   # PEP 621 package metadata & pytest config
├── requirements.txt                                 # Pinned runtime & test dependencies
├── requirements-dev.txt                             # Pinned symbolic verification dependencies
├── research/                                        # Six preserved baseline specification documents
│   ├── equation_audit.md
│   ├── experiment_manifest.csv
│   ├── figure_manifest.csv
│   ├── reproduction_checklist.md
│   ├── reproduction_spec.md
│   └── unresolved_questions.md
├── src/fractional_cable/                            # 11 numerical modules + types.py + __init__.py
│   ├── __init__.py
│   ├── types.py                                     # Shared dataclasses and provenance enums
│   ├── manufactured.py                              # Module 1: Exact solutions, forcing & residuals
│   ├── bdf2.py                                      # Module 2: BDF2 & Step-1 temporal schemes
│   ├── wsgd.py                                      # Module 3: GL/WSGD weights & history convolution
│   ├── lgl.py                                       # Module 4: 1D LGL nodes, weights & diff matrices
│   ├── rectangular.py                               # Module 5: 2D/3D scaled Kronecker Laplacians
│   ├── fbm_2d.py                                    # Module 6: 2D 8-node serendipity FBM (Omega_1..4)
│   ├── fbm_3d.py                                    # Module 7: 3D 20-node serendipity FBM (Omega_5..6)
│   ├── solver.py                                    # Module 8: Unified 2D/3D linear & Newton solver
│   ├── experiments.py                               # Module 9: Manifest, diagnostic & conv. runners
│   ├── metrics.py                                   # Module 10: RMS, L2_LGL, L2_norm, Linf & CO
│   └── figures_export.py                            # Module 11: Deterministic 21-figure generator
├── configs/                                         # Declarative JSON configurations
│   ├── experiments_paper.json                       # Tables 3–14 + diagnostic ablation configs
│   ├── convergence_studies.json                     # Decoupled temporal-only & spatial-only studies
│   └── reconstructed_geometries.json                # Documented seeds & blocks for Omega_1..Omega_6
├── scripts/                                         # Reproducible CLI entry points
│   ├── run_experiments.py                           # Run PDE benchmarks, diagnostics & conv. studies
│   ├── generate_figures.py                          # Generate all 21 figures (PNG + PDF + manifest)
│   └── run_all.py                                   # End-to-end pipeline (solves -> figures -> pytest)
├── tests/                                           # 11 automated test modules (126 tests total)
├── results/                                         # 19 CSV/JSON summary tables + 27 .npz fields
├── figures/                                         # 21 PNGs (300 DPI) + 21 vector PDFs + manifest
├── logs/                                            # Timestamped execution & figure-generation logs
└── reports/                                         # Main technical, errata, verification & governance docs
```

> **Note on `paper.pdf` and Licensing:** The publisher PDF (`paper.pdf`) is preserved locally for reference and excluded via [`.gitignore`](.gitignore) from public repository uploads because copyright/redistribution permission from Elsevier is not assumed. No software license file has been added; consult the repository owner before redistributing.

---

## Supported Python Version & Clean Installation

- **Verified Python Version:** `Python 3.14.6` (`requires-python >= 3.11`).
- **Pinned Dependencies:** `numpy==2.5.3`, `scipy==1.18.1`, `matplotlib==3.11.2`, `pytest==9.1.1`, `sympy==1.14.0`, `mpmath==1.3.0`.

### Windows PowerShell
```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt "setuptools>=68"
python -m pip install --no-build-isolation --no-deps -e .
python -m pip check
```

### Linux / macOS
```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt "setuptools>=68"
python -m pip install --no-build-isolation --no-deps -e .
python -m pip check
```

---

## Running Automated Tests, Experiments, and Figure Generation

### 1. Run the Full Automated Test Suite (`126` Tests)
```powershell
python -B -m pytest -p no:cacheprovider -v tests/
```
Expected result: `126 passed` (`0` failed, `0` skipped) in `~70 s`.

### 2. Run Numerical Experiments
To run a fast verification subset (~45 s) into an isolated directory without overwriting committed `results/`:
```powershell
python -B scripts/run_experiments.py `
  --only T1_2D_T3_a05_b05,T2_2D_T7_a03_b03,T3_2D_Omega2_T10_a05_b05,T1_3D_T5_a05_b05,conv_t_2d_rect_t1,conv_t_3d_rect_t1,conv_p_3d_rect_t1 `
  --skip-diagnostics `
  --output-dir results_verify `
  --log-dir logs_verify
```

To regenerate all `305` solver records (`120` primary table rows + `133` diagnostic rows + `52` decoupled temporal/spatial convergence rows, ~45 min wall time):
```powershell
python -B scripts/run_experiments.py --output-dir results --log-dir logs
```

### 3. Regenerate All 21 Figures (`42` PNG/PDF Files + JSON Manifest)
```powershell
# Into a clean verification folder (~36 s):
python -B scripts/generate_figures.py --results-dir results --figures-dir figures_verify --log-dir logs_verify

# Or update figures/ in place:
python -B scripts/generate_figures.py --results-dir results --figures-dir figures --log-dir logs
```

### 4. Full End-to-End Cold Reproduction (`experiments -> figures -> pytest`)
```powershell
python -B scripts/run_all.py
```

---

## Where to Find Numerical Results & GitHub File-Size Summary

- **Per-table CSVs (`Tables 3–14`):** [`results/table_03.csv`](results/table_03.csv) through [`results/table_14.csv`](results/table_14.csv), consolidated in [`results/paper_tables_summary.csv`](results/paper_tables_summary.csv) and [`results/paper_tables_summary.json`](results/paper_tables_summary.json).
- **Diagnostic Ablations (`133` rows):** [`results/diagnostics_summary.csv`](results/diagnostics_summary.csv) and [`results/diagnostics_summary.json`](results/diagnostics_summary.json).
- **Decoupled Convergence Studies (`52` rows):** [`results/convergence_temporal.csv`](results/convergence_temporal.csv), [`results/convergence_spatial.csv`](results/convergence_spatial.csv), and [`results/convergence_studies.json`](results/convergence_studies.json).
- **Raw 2D/3D Solution Snapshots (`27` files):** [`results/fields/`](results/fields/) (`*.npz`, `3.50 MB` total).
- **Repository Size Check for GitHub:** Across all tracked source, config, test, result, figure, log, and report files (excluding `paper.pdf`, virtual environments, and caches), the entire repository totals **`~26.9 MB` across `151` files**, and the single largest tracked file is [`figures/Fig07.pdf`](figures/Fig07.pdf) (`2.18 MB`)—well below GitHub's `50 MB` warning and `100 MB` file limits. All raw `.npz` numerical archives and vector/raster figures can be committed directly without Git LFS or file truncation.

---

## Known Limitations and Blocked Exact-Reproduction Cases

| Benchmark Scope | Status | Summary of Findings & Limitations |
| :--- | :--- | :--- |
| **Tables 3, 4, 7** (2D Rectangular, Figs. 5, 6, 9) | **`calibrated_pass`** | **36 / 36 rows match published tables** (`max_rel_diff <= 3.31e-5`) using plain nodal RMS, `lhs_phi` (`ERR-A01`), and `linear_full_weight` Step 1 (`ERR-B01`). |
| **Decoupled Temporal & Spatial Studies** (`FigS1`, `FigS2`) | **Verified** | Independently confirms $\mathcal{O}(\tau^2)$ temporal convergence (`CO ~ 1.97–2.04`) and exponential spectral spatial $p$-convergence. |
| **Tables 5, 6, 8** (3D Rectangular, Figs. 7, 8, 10) | **`blocked_unresolved`** | Clean $\mathcal{O}(\tau^2)$ convergence achieved, but exact matching of the published `"L^2 error"` numbers is **blocked** by an unspecified 3D discrete norm / node-count convention in the paper (`ERR-E01`). |
| **Tables 9–14** ($\Omega_1$–$\Omega_6$ FBM, Figs. 11–16) | **`reconstructed_blocked`** | Clean $\mathcal{O}(\tau^2)$ convergence on documented reconstructions ([`configs/reconstructed_geometries.json`](configs/reconstructed_geometries.json)), including both hollow (`Fig15`) and solid (`Fig15b`) variants of $\Omega_5$ (`ERR-D04`) and 1-block (`Fig16`) vs. 7-block (`Fig16b`) variants of $\Omega_6$; exact matching is **blocked** because the paper omits seed points, block counts, and interface equations (`ERR-D03`). |
| **7-Block $\Omega_6$ Companion at $M=15, 20$** | **Workstation Limit** | `omega6_7block_cubed_sphere` is solved at $M=5$ (`1,512` DOFs) and $M=10$ (`9,317` DOFs); $M=15, 20$ (`28,672` / `64,827` DOFs) exceed workstation direct-LU memory budgets and are omitted cleanly. |
