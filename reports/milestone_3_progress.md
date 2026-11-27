# Milestone 3 Progress Report: Nonrectangular Finite Block Geometry

**Status:** **COMPLETE** (Approved by independent read-only Verification 2 `reviewer_verify2` — **`APPROVE`** on all 10 Spatial & Geometry items; Forensic Integrity Audit `auditor_verify2` — **`CLEAN`**; **116/116** full-suite tests passing)  
**Project Root:** `d:\Fractional_Cable_Research`  
**Date:** 2026-11-27

---

## 1. Plain-Language Overview

Milestones 1 and 2 solved the time-fractional cable equation on simple rectangular boxes ($[0, 1]^2$, $[0, \pi]^2$, etc.). However, the second half of `paper.pdf` (Tests 3 and 4, Tables 9–14, Figs. 11–16) solves the equation on **curved and L-shaped nonrectangular domains** ($\Omega_1$–$\Omega_4$ in 2D; $\Omega_5$–$\Omega_6$ in 3D).

To handle nonrectangular shapes, the Finite Block Method (FBM) splits a curved domain into one or more smooth blocks, maps each block from a reference square $[-1, 1]^2$ (or cube $[-1, 1]^3$) using **quadratic serendipity shape functions** (defined by 8 boundary seed points in 2D or 20 edge/corner seed points in 3D), computes curved physical derivatives ($\mathbf{D}_x, \mathbf{D}_y, \mathbf{D}_z$) and Laplacians ($\Delta^{(2)}$) via Jacobian cofactors, and stitches neighboring blocks together along shared interfaces.

**Crucial Governance Finding (Requirement R4):** `paper.pdf` omits the exact block counts, seed-point coordinates, and algebraic interface-coupling equations for all six nonrectangular domains $\Omega_1$–$\Omega_6$—and contradicts itself on $\Omega_5$ (the text and Fig. 4 define a **solid** quarter-cylinder, whereas Fig. 15 renders a **hollow** quarter-annulus with negative solution values). Therefore:
- Exact reproduction of the authors' unpublished FBM geometries is explicitly marked **`BLOCKED`**.
- Milestone 3 builds transparent, documented geometric reconstructions explicitly tagged `geometry_status="reconstructed_blocked"` and `is_reconstructed=True`, never misrepresenting them as the authors' original configurations.

---

## 2. What Was Implemented

Implemented in Milestone 3 (keeping `paper.pdf`, `research/*`, `types.py`, `manufactured.py`, `bdf2.py`, `wsgd.py`, `lgl.py`, `rectangular.py`, and `metrics.py` unmodified):

1. **2D Nonrectangular Finite Block Operators (`src/fractional_cable/fbm_2d.py`, Module 6):**
   - Implemented `REFERENCE_SEEDS_2D` and analytical 8-node quadratic serendipity shape functions `shape_functions_2d(xi, eta)` matching Fig. 1 and Eqs. (3.1)–(3.4) of `paper.pdf`.
   - Implemented `build_fbm_2d_single_block` and `build_fbm_2d_multiblock` with strict Jacobian positivity checks ($\mathcal{J} > 0$ at every collocation node; inverted or tangled blocks immediately raise `ValueError`), analytical cofactors, physical derivatives $\mathbf{D}_x, \mathbf{D}_y$, discrete Laplacian $\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2$, exterior boundary propagation, outward unit normals, and $\ge 3$-block junction tagging.
   - Added explicitly tagged `reconstructed_blocked` presets via `get_domain_2d_presets`:
     - $\Omega_1$ (Trapezoid): `default_reconstructed` (4-block $2\times 2$ split at $(1,1)$ matching Fig. 11) and `single_block` baseline.
     - $\Omega_2$ (Curvilinear Quad): `default_reconstructed` (2-block split at $y=0$ matching Fig. 12) and `single_block` baseline.
     - $\Omega_3$ (L-shaped): `default_reconstructed` (3-block $0.5\times 0.5$ partition matching Fig. 13).
     - $\Omega_4$ (Annular Ring): `default_reconstructed` / `8_block_octant` (8 sectors matching Fig. 14) and `4_block_quadrant` (4 sectors).

2. **3D Nonrectangular Finite Block Operators (`src/fractional_cable/fbm_3d.py`, Module 7):**
   - Implemented `REFERENCE_SEEDS_3D` and analytical 20-node quadratic serendipity shape functions `shape_functions_3d(xi, eta, zeta)` matching Fig. 1 and Eq. (3.5) of `paper.pdf`.
   - Implemented `build_fbm_3d_single_block` and `build_fbm_3d_multiblock` (dense & CSR sparse) with explicit $2\times 2$-minor cofactors, strict $\mathcal{J} > 0$ enforcement, `cKDTree` face/edge matching, cofactor outward normals, and junction detection.
   - Added explicitly tagged `reconstructed_blocked` presets via `get_domain_3d_presets`:
     - $\Omega_5$: **both** `omega5_solid_stated` (3-block non-singular quarter-disk extrusion matching Sec. 3.4 / Fig. 4) **and** `omega5_hollow_fig15_inferred` (2-block hollow quarter-annulus matching Fig. 15's negative colorbar).
     - $\Omega_6$: **both** `omega6_single_block_inferred` (1-block radial projection inferred from Fig. 16) **and** `omega6_7block_cubed_sphere` (independent 7-block cubed-sphere achieving $\approx 0.55\%$ volume error vs. $\pi/6$).

3. **Multi-Block Interface Coupling & Public Exports (`src/fractional_cable/solver.py`, `__init__.py`):**
   - Hardened `_plan_interface_assignments` with root-representative union-find for $C^0$ value continuity across open/closed multi-block junctions plus non-conflicting normal-flux rows (supporting both `c0_value_and_normal_flux` and diagnostic `decoupled_exact_dirichlet`), and added explicit `boundary_mask` shape validation.
   - Re-exported all Module 6 and Module 7 public APIs in `src/fractional_cable/__init__.py`.

4. **Governance & Reconstructed Geometry Registry (`configs/reconstructed_geometries.json`, `reports/geometry_status.md`):**
   - Recorded exact IEEE-754 seed arrays, block counts, DOF counts, Jacobian ranges, measured areas/volumes, unstated assumptions, and explicit `BLOCKED` status for all 12 domain presets (8 2D variants + 4 3D presets).

5. **Unit & Integration Tests (`tests/test_fbm_2d.py`, `tests/test_fbm_3d.py`, `tests/test_m3_integration.py`):**
   - Added comprehensive tests covering serendipity Kronecker delta/partition-of-unity/completeness, Jacobian positivity and bowed/collapsed block rejection, polynomial & curved Laplacian spectral accuracy, 2D/3D Poisson and PDE multi-block continuity jumps, and JSON/governance provenance consistency.

---

## 3. What Was Tested and Verified

1. **Full Repository Test Suite (`reviewer_verify2`):**
   - Command: `python -B -m pytest -p no:cacheprovider -v tests/`
   - Result: **`116 passed in 262.19s`** (`0` failed, `0` skipped).

2. **Independent Verification 2 (`reviewer_verify2`, strictly read-only):**
   - **Overall Verdict: `APPROVE`** across all **10 Spatial & Geometry verification items** plus Governance:
     1. LGL points (`M=1..64`, quadrature exactness $\le 2M-1$ to $\le 6.66\times 10^{-16}$): **PASS**.
     2. Legendre differentiation matrices (Def. 2.1 match $\le 7.92\times 10^{-15}$ rel diff at $M=64$, $O(M^4)$ conditioning): **PASS**.
     3. Tensor-product operators (C-order `ij`/`ijk`, dense/CSR parity `0.00e+00`): **PASS**.
     4. Rectangular Laplacians ($2/(b_k-a_k)$ physical scaling, Prop. 1 non-symmetry + SPD symmetric part): **PASS**.
     5. 2D 8-node mapping functions (Kronecker `0.0`, POU `4.44e-16`, 8-monomial `2.22e-16`): **PASS**.
     6. 3D 20-node mapping functions (Kronecker `0.0`, POU `4.44e-16`, 20-monomial `4.44e-16`): **PASS**.
     7. Jacobians, inverse Jacobians, dense-grid $\mathcal{J}>0$, injectivity/disjointness on all 12 presets, and bowed/tangled rejection: **PASS** (exact paper geometries **`BLOCKED`**).
     8. Physical differentiation matrices (machine-precision quadratic exactness on curved 2D/3D blocks): **PASS**.
     9. Physical Laplacians (spectral convergence on $\Omega_2$ and $\Omega_5$, dense/sparse parity): **PASS**.
     10. Boundary/block-interface handling & junctions ($C^0$ jump $\le 3.58\times 10^{-12}$, interior non-junction flux jump $\le 1.81\times 10^{-11}$): **PASS**.

3. **Forensic Integrity Audit (`auditor_verify2`, strictly read-only):**
   - **Final Forensic Verdict: `CLEAN`**.
   - **AST Clean-Room Scan:** All 11 source modules under `src/fractional_cable/` use strictly stdlib, `numpy`, `scipy`, and relative imports (`0` prohibited packages, `0` dynamic imports, `0` stubs).
   - **Live Provenance Recomputation:** Recomputing all 12 presets from `fbm_2d.py` and `fbm_3d.py` matched `configs/reconstructed_geometries.json` and `reports/geometry_status.md` to IEEE-754 precision.
   - **Target-Scoped Pytest:** `58 passed, 0 failed, 0 skipped` in `181.05s`; `.agents` absent in `d:\Fractional_Cable_Research`.

---

## 4. What Passed vs. What Failed

- **Passed:**
  - All **`116/116`** unit, symbolic, calibration, and integration tests pass with `0` skipped and `0` mocked core tests.
  - All **10/10** Verification 2 spatial & geometry items approved (`APPROVE`).
  - Forensic integrity audit (`auditor_verify2`) returned **`CLEAN`**.
- **Failed:**
  - **0 test failures** and **0 audit defects**.

---

## 5. What Remains Unresolved (`BLOCKED` in `paper.pdf`)

1. **Exact Paper Geometries for $\Omega_1$–$\Omega_6$ (`Tables 9–14`, `Figs. 11–16`):** Block decompositions, seed-point coordinates, and algebraic interface-coupling equations are missing from `paper.pdf` (and $\Omega_5$ has an unresolvable text-vs-Fig. 15 contradiction). Exact paper reproduction remains **`BLOCKED`** per Requirement R4; Milestone 4 runs our documented `reconstructed_blocked` presets transparently alongside diagnostic variants.
2. **3D & FBM Discrete Conventions (`Tables 5, 6, 8–14`):** Unresolved discrete error norm, $M$ vs. $M+1$ node count, Step 1 details, Newton $\mathcal{N}$ conflicts, and Table 9 `CPU(s)` column ownership remain explicitly **`BLOCKED`** for exact reproduction and are logged across all candidate norms and diagnostic variants in Milestone 4.
