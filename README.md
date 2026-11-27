# Independent Numerical Reproduction: BDF2–WSGD Legendre Finite Block Method

An independent, research-grade Python implementation of the numerical scheme in:
> A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains"*, *Engineering Analysis with Boundary Elements* **194** (2027) 107117 (`paper.pdf`).

This repository strictly separates verified paper specifications (`paper.pdf` and `research/`), calibrated inferences (2D rectangular defaults), independent geometric reconstructions, and `BLOCKED` items where essential paper data are absent.

---

## Repository Layout

```text
d:\Fractional_Cable_Research\
├── paper.pdf                   # Reference paper (READ-ONLY)
├── research\                   # Six verified reference specification files (READ-ONLY unless logged)
├── pyproject.toml              # Package metadata (fractional-cable) & pytest configuration
├── requirements.txt            # Pinned runtime & test core dependencies
├── requirements-dev.txt        # Verification/audit dependencies (includes sympy)
├── README.md                   # This file
├── src\fractional_cable\       # 11-module independent numerical package + shared types
├── configs\                    # Experiment, convergence-study, and reconstructed-geometry JSON configs
├── scripts\                    # Reproducible CLI entry points
├── tests\                      # Unit, symbolic, calibration, and integration tests
├── results\                    # Generated CSV tables, raw .npz/.json fields, residuals
├── figures\                    # All 16 figures (PNG + vector PDF/SVG)
├── logs\                       # Timestamped execution & solver run logs
└── reports\                    # Decision log, deviations, geometry status, milestone & audit reports
```

---

## 11-Module Architecture (`src/fractional_cable/`)

| Module # | File | Responsibility |
|---:|---|---|
| Shared | `types.py` | Locked dataclasses, type aliases, parameter enums, and provenance tags |
| 1 | `manufactured.py` | Manufactured solutions, $\Phi/\Phi'$, printed vs. consistent forcing, continuous residuals |
| 2 | `bdf2.py` | BDF2 temporal discretization & separate Step 1 starting schemes |
| 3 | `wsgd.py` | Grünwald–Letnikov & 2nd-order WSGD weights and cached convolution history |
| 4 | `lgl.py` | Descending LGL nodes ($x_0=+1\dots x_M=-1$), quadrature weights, and reference $\mathbf{D}$ |
| 5 | `rectangular.py` | 2D/3D scaled tensor-product $\mathbf{D}_k$, Laplacian $\Delta^{(2)}$, and `SpatialOperator` |
| 6 | `fbm_2d.py` | 2D 8-node serendipity mappings, Jacobians, cofactors, physical operators, $\Omega_1$–$\Omega_4$ |
| 7 | `fbm_3d.py` | 3D 20-node serendipity mappings, Jacobians, cofactors, physical operators, $\Omega_5$–$\Omega_6$ |
| 8 | `solver.py` | Time-stepping loop, Dirichlet BC/interface row enforcement, Newton–Raphson solver |
| 9 | `experiments.py` | Config-driven execution of Tests 1–4 ($N=M$) and separate $t$-only/$p$-only convergence studies |
| 10 | `metrics.py` | Plain RMS, Jacobian-weighted LGL $L^2$, area-normalized $L^2$, $L^\infty$, and CO calculations |
| 11 | `figures_export.py` | Generation of Figs. 1–16 (PNG + PDF/SVG) and CSV/JSON data export |

---

## Permitted Dependencies & Clean-Room Rule

- **Permitted runtime stack:** Python `3.14.6` (`>=3.11`), `numpy==2.5.3`, `scipy==1.18.1` (generic linear algebra, special functions, root finding, quadrature, and sparse operations only), `matplotlib==3.11.2`, and `pytest==9.1.1`.
- **Verification-only stack:** `sympy==1.14.0` (`mpmath==1.3.0`) is permitted **only** in verification/audit scripts and tests, never inside `src/fractional_cable/`.
- **Prohibited dependencies:** No third-party packages implementing BDF2, WSGD, fractional PDE solvers, LGL differentiation matrices, spectral collocation, finite block methods, or mapped Laplacians. All core numerical operators are implemented from first principles.

---

## Scientific Governance & Status Classifications

Every result, geometry, and convention is explicitly tagged with one of four governance categories:

1. **`exact_paper` (`EXACT_PAPER_REPRO`)**: Explicitly defined in `paper.pdf` and verified without ambiguity (e.g., Eq. 1.4, BDF2, WSGD weights, 1D LGL Def. 2.1, Tests 1–4 linear terms, Test 4 Laplacian, 2D 8-node / 3D 20-node shape functions).
2. **`CALIBRATED_INFERENCE`**: Inferred and verified against published tables by independent implementations where the paper contains omissions or internal contradictions, while the authors' own code remains unconfirmed:
   - 2D rectangular defaults: polynomial degree $M$ ($M+1$ descending LGL nodes/axis), physical domain scaling $\frac{2}{b_k-a_k}$, **$\Phi$ on LHS** (`lhs_phi`) with $f_{\text{paper}}$, **linear full-weight Step 1** ($\Phi$ frozen at $V^0$), and **plain RMS** over all $(M+1)^2$ nodes at $t=T$.
   - Diagnostic alternatives (`rhs_phi_printed`, `rhs_phi_consistent`, `implicit_newton_full_weight`, `printed_half_weight_cn_*`) are retained explicitly without silent selection.
3. **`reconstructed_blocked` (`DOCUMENTED_RECONSTRUCTION`)**: Independently reconstructed multi-block/single-block topologies (e.g., $\Omega_1$–$\Omega_6$) used to validate FBM operators and run documented numerical experiments, never misrepresented as the authors' original configuration.
4. **`BLOCKED`**: Exact paper reproduction is blocked due to missing or contradictory specifications in `paper.pdf` (3D rectangular discrete conventions for Tables 5, 6, 8; seed points, block connectivity, interface coupling, and discrete norms for $\Omega_1$–$\Omega_6$; $\Omega_5$ solid-vs-hollow contradiction; missing figure $M$ metadata; Table 9 CPU-column assignment).

See `reports/decision_log.md`, `reports/deviations.md`, and `reports/geometry_status.md` for full details.

---

## Setup & Running Tests

Install in editable mode using the already-provisioned local environment:

```powershell
pip install -e . --no-build-isolation --no-deps
```

Run the test suite:

```powershell
pytest -v
```

Run the Milestone 0 contract test specifically:

```powershell
pytest -v tests/test_milestone0_contract.py
```
