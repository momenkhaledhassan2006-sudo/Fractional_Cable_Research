# Computational Domain & Geometry Status Registry

**Governance Rule (Requirement R4):** Exact paper reproduction is marked `BLOCKED` wherever seed points, block counts/connectivity, interface-coupling equations, or 3D/FBM discrete conventions are absent from `paper.pdf`. Independent reconstructions implemented in Milestone 3 (`src/fractional_cable/fbm_2d.py`, `src/fractional_cable/fbm_3d.py`, and `configs/reconstructed_geometries.json`) are explicitly tagged `geometry_status="reconstructed_blocked"` (`is_reconstructed=True`) and must **NEVER** be presented as the authors' original configurations.

---

## 1. Summary Status Table (`exact_paper` vs. `reconstructed_blocked`)

| Domain / Case | Dim | Paper Tests & Tables | `geometry_status` | `is_reconstructed` | Exact Paper Repro Status | Missing / Ambiguous Paper Information | Implemented Configuration / M3 Reconstruction |
|---|---|---|---|---|---|---|---|
| **Rect 2D** ($[0,1]^2$, $[0,\pi]^2$) | 2D | Test 1 (Tables 3, 4), Test 2 (Table 7), Figs. 5, 6, 9 | `exact_paper` | `False` | `CALIBRATED_INFERENCE` (2D rect conventions calibrated; authors' Step 1 code unconfirmed) | Missing domain scaling $2/(b_k-a_k)$ on p. 8; Step 1 CN discrepancy | Exact tensor-product rectangular operator (`rectangular.py`) |
| **Rect 3D** ($[0,1]^3$, $[0,\pi]^3$) | 3D | Test 1 (Tables 5, 6), Test 2 (Table 8), Figs. 7, 8, 10 | `exact_paper` | `False` | **`BLOCKED`** | Unresolved 3D discrete norm, Step 1, and temporal-dominant offset ($\pm 60\%$ RMS / $+204\%$ LGL $L^2$ on Table 5); unstated $M$ in Figs. 7, 8, 10 right; conflicting $\mathcal{N}=7$ vs $10$ | Exact tensor-product rectangular operator (`rectangular.py`) |
| **$\Omega_1$** (Trapezoid: $y/4 \le x \le -y/4+2$, $0 \le y \le 2$) | 2D | Test 3 (Table 9, Fig. 11) | `reconstructed_blocked` | `True` | **`BLOCKED`** | Block count, seed points, interface coupling, FBM norm/$M$, Table 9 CPU-column group; Fig. 11 cross at $(1,1)$ suggests $2\times 2$ split; single block $\approx 17\%$ low ($M\ge 8$) | `default_reconstructed` (4-block $2\times 2$ split at $(1,1)$) + `single_block` (1-block 8-node baseline) |
| **$\Omega_2$** (Curvilinear quad: $y^2/8+1 \le x \le y^2/8+2$, $-1 \le y \le -4x/25+57/50$) | 2D | Test 3 (Table 10, Fig. 12) | `reconstructed_blocked` | `True` | **`BLOCKED`** | Exact corner intersections, block count, seed points, interface coupling, FBM norm/$M$; Fig. 12 dark band at $y\approx 0$ suggests 2-block split | `default_reconstructed` (2-block $y=0$ split) + `single_block` (1-block parabolic baseline) |
| **$\Omega_3$** (L-shaped: $[0,1]^2 \setminus ([0,1/2]\times[1/2,1])$) | 2D | Test 3 (Table 11, Fig. 13) | `reconstructed_blocked` | `True` | **`BLOCKED`** | Seed points, interface coupling (vs. decoupled diagnostic), FBM norm/$M$; Fig. 13 confirms 3-block $0.5\times 0.5$ partition | `default_reconstructed` (3-block $0.5\times 0.5$ squares; `decoupled_exact_dirichlet` available as diagnostic) |
| **$\Omega_4$** (Ring: $1 \le x^2+y^2 \le 2$) | 2D | Test 3 (Table 12, Fig. 14) | `reconstructed_blocked` | `True` | **`BLOCKED`** | Block count (4-block vs 8-block), seed points, interface coupling, FBM norm/$M$, $\mathcal{N}=8$ vs $10$ | `default_reconstructed` / `8_block_octant` (8-block $45^\circ$ sectors) + `4_block_quadrant` (4-block $90^\circ$ sectors) |
| **$\Omega_5$** (Stated solid quarter-cylinder $0\le r\le 1$ vs. Fig. 15 hollow $1\le r^2\le 2$) | 3D | Test 4 (Table 13, Fig. 15) | `reconstructed_blocked` | `True` | **`BLOCKED`** | **Contradiction** between stated solid ($v\in[0,1]$) and Fig. 15 hollow annulus (colorbar $[-0.8, 0.6]$); block topology, seeds, coupling, 3D FBM norm/$M$, Fig. 15 $M$, $\mathcal{N}=5$ vs $10$ | **Both** `omega5_solid_stated` (3-block quarter-disk extrusion) & `omega5_hollow_fig15_inferred` (2-block hollow quarter-annulus extrusion) |
| **$\Omega_6$** (Sphere: $(x-0.5)^2+(y-0.5)^2+(z-0.5)^2 \le 0.25$) | 3D | Test 4 (Table 14, Fig. 16) | `reconstructed_blocked` | `True` | **`BLOCKED`** | Block topology, seed points, coupling, 3D FBM norm/$M$, Fig. 16 $M$, $\mathcal{N}=5$ vs $10$ | `omega6_single_block_inferred` (1-block radial projection) & `omega6_7block_cubed_sphere` (7-block high-fidelity cubed-sphere) |

---

## 2. Coordinate Transformations & Discretization Formulations

All nonrectangular FBM operators (`fbm_2d.py`, `fbm_3d.py`) build on the locked descending LGL grid (`lgl_nodes_weights`, $x_0 = +1 > \dots > x_M = -1$, length $n_{\text{nodes}} = M+1$) and strict C-order (`indexing="ij"`) tensor-product flattening (`types.py`).

### 2.1 2D 8-Node Quadratic Serendipity Mapping (`fbm_2d.py`, Sec. 3.1, Eqs. 3.1–3.4)
- **Reference Seed Ordering (`REFERENCE_SEEDS_2D`, Fig. 1):** Corners $1\text{–}4$ CCW $[(-1,-1), (1,-1), (1,1), (-1,1)]$, mid-edges $5\text{–}8$ CCW $[(0,-1), (1,0), (0,1), (-1,0)]$.
- **Mapping:** $x(\xi,\eta) = \sum_{\rho=1}^8 \psi_\rho(\xi,\eta)x_\rho$, $y(\xi,\eta) = \sum_{\rho=1}^8 \psi_\rho(\xi,\eta)y_\rho$ for $(\xi,\eta)\in[-1,1]^2$:
  - Corners ($i=1\dots 4$): $\psi_i = \frac{1}{4}(1+\xi_i\xi)(1+\eta_i\eta)(\xi_i\xi + \eta_i\eta - 1)$.
  - Mid-edges ($i=5,7$): $\psi_i = \frac{1}{2}(1-\xi^2)(1+\eta_i\eta)$; ($i=6,8$): $\psi_i = \frac{1}{2}(1-\eta^2)(1+\xi_i\xi)$.
- **Jacobian, Cofactors & Physical Operators:**
  $$\mathcal{J} = x_\xi y_\eta - x_\eta y_\xi, \quad \gamma_{11}=y_\eta, \; \gamma_{12}=-y_\xi, \; \gamma_{21}=-x_\eta, \; \gamma_{22}=x_\xi, \quad \mathcal{B}_{ik} = \operatorname{diag}(\gamma_{ik}/\mathcal{J}),$$
  $$\mathbf{D}_x = \mathcal{B}_{11}\mathbf{D}_\xi + \mathcal{B}_{12}\mathbf{D}_\eta, \qquad \mathbf{D}_y = \mathcal{B}_{21}\mathbf{D}_\xi + \mathcal{B}_{22}\mathbf{D}_\eta, \qquad \Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2.$$

### 2.2 3D 20-Node Quadratic Serendipity Mapping (`fbm_3d.py`, Sec. 3.2, Eq. 3.5)
- **Reference Seed Ordering (`REFERENCE_SEEDS_3D`, Fig. 1):** Bottom corners $1\text{–}4$ ($\zeta=-1$), top corners $5\text{–}8$ ($\zeta=+1$), bottom mid-edges $9\text{–}12$, vertical mid-edges $13\text{–}16$, top mid-edges $17\text{–}20$.
- **Mapping:** $x_m(\xi,\eta,\zeta) = \sum_{\rho=1}^{20}\psi_\rho(\xi,\eta,\zeta) x_{m,\rho}$ for $(\xi,\eta,\zeta)\in[-1,1]^3$:
  - Corners ($i=1\dots 8$): $\psi_i = \frac{1}{8}(1+\xi_i\xi)(1+\eta_i\eta)(1+\zeta_i\zeta)(\xi_i\xi+\eta_i\eta+\zeta_i\zeta-2)$.
  - $\xi$-mid-edges ($9,11,17,19$): $\frac{1}{4}(1-\xi^2)(1+\eta_i\eta)(1+\zeta_i\zeta)$; $\eta$-mid-edges ($10,12,18,20$): $\frac{1}{4}(1-\eta^2)(1+\zeta_i\zeta)(1+\xi_i\xi)$; $\zeta$-mid-edges ($13\dots 16$): $\frac{1}{4}(1-\zeta^2)(1+\xi_i\xi)(1+\eta_i\eta)$.
- **Jacobian, Explicit $2\times 2$ Minors & Physical Operators:**
  $$\gamma = \mathcal{J} J^{-T} \text{ via explicit } 2\times 2 \text{ minors}, \qquad \mathbf{D}_m = \sum_{k\in\{\xi,\eta,\zeta\}} \operatorname{diag}(\gamma_{mk}/\mathcal{J})\,\mathbf{D}_k \quad (m\in\{x,y,z\}),$$
  $$\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2 + \mathbf{D}_z^2.$$

### 2.3 Jacobian Positivity Governance
Both `build_fbm_2d_single_block` / `build_fbm_2d_multiblock` and `build_fbm_3d_single_block` / `build_fbm_3d_multiblock` verify `np.all(np.isfinite(jac))` and strict positivity `np.all(jac > 0.0)` at **every** tensor-product LGL collocation node, raising `ValueError` immediately for inverted, tangled, or collapsed blocks.

---

## 3. Interface-Coupling Formulation (`InterfaceSpec` & `solver.py`)

- **Paper Gap (p. 6, Sec. 3.3):** The continuity-order wording on p. 6 is garbled in text extraction and remains uncertain (visually resembling $\mathcal{C}^1$ continuity, per `research/equation_audit.md:233`). Mathematically, quadratic serendipity elements provide only $C^0$ geometric continuity, and discrete algebraic interface equations are omitted from `paper.pdf`.
- **Conforming Multi-Block Pairing (`fbm_2d.py` & `fbm_3d.py`):**
  - Adjacent blocks keep per-block DOFs concatenated in global vectors (`block_ids = 0..n_blocks-1`).
  - Shared edges (2D) or shared faces/edges/corners (3D) are matched within `interface_tol = 1e-11`.
  - Exterior `boundary_mask` is formed from unshared exterior edges/faces and propagated across coincident boundary endpoints/seams, ensuring interior interfaces and interior multi-block junctions are **excluded** from Dirichlet boundary enforcement while shared exterior endpoints remain `boundary_mask=True`.
  - Outward unit normals $\mathbf{n}$ are computed from `block_a`'s positive-$\mathcal{J}$ mapped edge tangents (2D) or cofactor face normals (3D).
  - Nodes shared by $\ge 3$ blocks (or touching the exterior boundary) are tagged `is_junction=True`.
- **Algebraic Coupling Enforcement (`solver.py: _plan_interface_assignments`, `apply_dirichlet_and_interface_rows`):**
  - **Default (`"c0_value_and_normal_flux"`):**
    1. *Pass 1 (Union-Find $C^0$ Value Continuity):* Merges coincident interior interface nodes via root-representative union-find (`V[ra] - V[rb] = 0`), preventing cyclic or dropped equations at open-ended or closed multi-block junctions.
    2. *Pass 2 (Normal Flux Continuity):* For each matched interior pair `(a, b)` with unit normal $\mathbf{n}$, assigns the remaining unassigned node row to $\mathbf{n}\cdot(\nabla V^{(a)} - \nabla V^{(b)}) = 0$, never overwriting an assigned value-continuity or exterior Dirichlet row.
  - **Diagnostic (`"decoupled_exact_dirichlet"`):** Enforces exact Dirichlet values on all interior interface nodes strictly as a diagnostic mode (e.g., to test Fig. 13 decoupled-block hypotheses).

---

## 4. Reconstructed Block Decompositions, Seed Tables & Verified Reference Metrics

Exact programmatic IEEE-754 seed arrays, block counts, assumptions, and measured metrics for all 12 preset configurations (8 two-dimensional variants, 4 three-dimensional presets) are stored in **`configs/reconstructed_geometries.json`**.

### 4.1 2D Reconstructions (`fbm_2d.py`, measured at reference `degree = 8`, `n_nodes_per_axis = 9`)

| Preset (`domain_id / variant`) | Blocks | Total DOF | Ext. Bdry Nodes | Interface Pairs (Junc. Nodes) | $\min \mathcal{J}$ | $\max \mathcal{J}$ | Measured Area (Exact) | Key Seed / Geometry & Unstated Assumptions |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `omega1 / default_reconstructed` | 4 | 324 | 68 | 4 (8) | `1.2500e-01` | `2.5000e-01` | `3.0000000000` (`3.0`) | $2\times 2$ split meeting at `(1,1)` matching Fig. 11 cross; straight mid-edges along `y=0, 1, 2`, `x=y/4, 1, -y/4+2`. |
| `omega1 / single_block` | 1 | 81 | 32 | 0 (0) | `5.0000e-01` | `1.0000e+00` | `3.0000000000` (`3.0`) | Single trapezoid `(0,0)-(2,0)-(1.5,2)-(0.5,2)` with straight mid-edges; baseline showing single-block vs Table 9 discrepancy. |
| `omega2 / default_reconstructed` | 2 | 162 | 50 | 1 (2) | `2.0114e-01` | `2.5000e-01` | `1.8843197697` (`1.8843197697`) | Horizontal split at `y=0` matching Fig. 12 band; exact corners $(1.125,-1)$, $(2.125,-1)$, $(-25+\sqrt{674}\text{ root } x_{\text{left}}, y_{\text{left}})$, $(x_{\text{right}}, y_{\text{right}})$ and parabolic mid-edges $x=y^2/8+\{1,2\}$. |
| `omega2 / single_block` | 1 | 81 | 32 | 0 (0) | `4.5040e-01` | `4.9184e-01` | `1.8843197697` (`1.8843197697`) | Single 8-node block on exact $\Omega_2$ corners and parabolic mid-edges. |
| `omega3 / default_reconstructed` | 3 | 243 | 68 | 2 (4) | `6.2500e-02` | `6.2500e-02` | `0.7500000000` (`0.75`) | Three $0.5\times 0.5$ squares `[0,0.5]^2`, `[0.5,1]x[0,0.5]`, `[0.5,1]^2` matching Fig. 13 interfaces at `x=0.5`, `y=0.5`. |
| `omega4 / default_reconstructed` (`8_block_octant`) | 8 | 648 | 144 | 8 (16) | `7.9256e-02` | `1.2062e-01` | `3.1391475703` ($\pi \approx 3.141593$) | Eight $45^\circ$ annular sectors on $r\in[1,\sqrt{2}]$ matching Fig. 14 8-lobe symmetry; quadratic arc midpoints. |
| `omega4 / 4_block_quadrant` | 4 | 324 | 72 | 4 (8) | `1.4645e-01` | `2.6777e-01` | `3.1045694997` ($\pi \approx 3.141593$) | Four $90^\circ$ annular quadrants along $x=0, y=0$ axes; coarser quadratic arc error ($\approx 1.18\%$) vs 8-block ($\approx 0.078\%$). |

### 4.2 3D Reconstructions (`fbm_3d.py`, measured at reference `degree = 5`, `n_nodes_per_axis = 6`)

| Preset (`domain_id`) | Blocks | Total DOF | Ext. Bdry Nodes | Interface Pairs (Junc. Nodes) | $\min \mathcal{J}$ | $\max \mathcal{J}$ | Measured Vol. (Exact) | Key Seed / Geometry & Unstated Assumptions / Contradictions |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `omega5_solid_stated` | 3 | 648 | 348 | 3 (18) | `1.7944e-02` | `5.1477e-02` | `0.7847868926` ($\pi/4 \approx 0.785398$) | **Paper text/Fig. 4 solid definition** ($0 \le x^2+y^2 \le 1, x,y\ge 0, z\in[0,1]$): 3-block non-singular quarter-disk (inner kite $O(0,0), Q(0.5,0), P(0.42,0.42), R(0,0.5)$ + two $45^\circ$ outer curved blocks with arc midpoints at $\theta=\pi/8, 3\pi/8$) extruded affinely over $z\in[0,1]$. Note: on this domain, Test 4's $v\in[0,1]$ everywhere (cannot match Fig. 15 negative colorbar). |
| `omega5_hollow_fig15_inferred` | 2 | 432 | 272 | 1 (0) | `3.9874e-02` | `6.0309e-02` | `0.7847868926` ($\pi/4 \approx 0.785398$) | **Fig. 15 right visual contradiction** ($1 \le x^2+y^2 \le 2, x,y\ge 0, z\in[0,1]$): 2-block $45^\circ$ hollow quarter-annular split at $\theta=\pi/4$ extruded over $z\in[0,1]$, reproducing Fig. 15's negative solution range ($\approx [-0.839, +0.633]$). |
| `omega6_single_block_inferred` | 1 | 216 | 152 | 0 (0) | `5.1058e-03` | `6.7716e-02` | `0.4092640976` ($\pi/6 \approx 0.523599$) | **Fig. 16 visual inference**: single 20-node block with 8 corners at $0.5 \pm 0.5/\sqrt{3}$ and 12 mid-edges at $0.5 \pm 0.5/\sqrt{2}$. Exhibits an inward quadratic face-center bulge (face-center radius $\approx 0.4184$ vs $R=0.5$, $M=20$ bbox $[0.0816, 0.9184]$, $M=5$ bbox $[0.0921, 0.9079]$, volume $\approx 21.8\%$ below $\pi/6$), matching Fig. 16's 3-edge corner seam and axis ticks `0.2..0.8`. |
| `omega6_7block_cubed_sphere` | 7 | 1512 | 216 | 18 (312) | `1.3879e-03` | `2.0652e-02` | `0.5207160859` ($\pi/6 \approx 0.523599$) | **Independent high-fidelity multi-block reconstruction** (NOT from `paper.pdf`): central cube half-side $s=0.18$ + 6 curved frustum caps with $L^2$-optimal outer face parameters $r_c=0.265674$, $r_m=0.375929$, achieving $\approx 0.55\%$ volume error vs $\pi/6$ across 18 shared interfaces. |
