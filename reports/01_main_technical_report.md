# Independent Computational Reproduction and Scientific Audit of a BDF–WSGD Legendre Finite Block Method for Time-Fractional Cable Equations

**Authors / Audit Context:** Clean-Room Computational Reproduction and Verification Study  
**Target Paper:** A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027. DOI: `10.1016/j.enganabound.2026.107117`.

---

## Abstract

This report presents an independent clean-room software implementation, mathematical audit, and numerical reproducibility investigation of the BDF2–WSGD Legendre spectral collocation and isoparametric finite block method (FBM) proposed by Ghoreyshi, Abbaszadeh, and Dehghan (2027) for two- and three-dimensional nonlinear time-fractional cable equations. In time, the scheme combines the two-step backward differentiation formula (BDF2) for $\partial_t v$ with second-order weighted and shifted Grünwald difference (WSGD) operators for the Riemann–Liouville fractional diffusion and reaction-leakage operators ${}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v$ and ${}_0^{RL}\mathcal{D}_t^{1-\beta}v$. In space, tensor-product Legendre–Gauss–Lobatto (LGL) collocation is coupled across curvilinear 8-node (2D) and 20-node (3D) serendipity blocks.

Our investigation establishes four principal scientific conclusions. First, after resolving two undocumented discrepancies in the published text—an internal sign contradiction between the governing PDE's nonlinear reaction term $+\Phi(v)$ (Eqs. 4.1–4.8) and the printed manufactured forcing functions in Tests 2–4, and an inconsistent half-weight Crank–Nicolson formula printed for the first time step $n=1$ (p. 8 vs. Algorithm 1)—our solver reproduces all **36 benchmark rows** of the 2D rectangular convergence tables (Tables 3, 4, and 7) to a maximum relative discrepancy of **$3.31 \times 10^{-5}$**. Second, because all published tables refine temporal steps and polynomial degree simultaneously ($N = M$), we execute decoupled temporal-only and spatial-only convergence studies that independently verify $\mathcal{O}(\tau^2)$ temporal accuracy ($\mathrm{CO} \in [1.97, 2.04]$) and exponential spectral spatial convergence on both rectangular and curved multi-block domains. Third, on 3D rectangular benchmarks (Tables 5, 6, and 8), although our solver achieves clean $\mathcal{O}(\tau^2)$ convergence, exact numerical agreement with the published table entries is blocked by an unspecified discrete 3D error norm and node-count convention in the original paper. Fourth, for all six nonrectangular domains ($\Omega_1$–$\Omega_6$, Tables 9–14, Figs. 11–16), the paper omits block counts, seed coordinates, and interface equations, and exhibits a mathematical contradiction between the stated solid quarter-cylinder $\Omega_5$ ($v \ge 0$, Sec. 3.4 / Fig. 4) and the negative-valued hollow quarter-annulus rendered in Fig. 15 ($[-0.8, 0.6]$). Reconstructed block decompositions and diagnostic companion topologies confirm second-order convergence across all geometries and explain the geometric features of Figs. 11–16.

**Keywords:** Time-fractional cable equation; Riemann–Liouville fractional derivative; Weighted and shifted Grünwald difference (WSGD); Backward differentiation formula (BDF2); Legendre–Gauss–Lobatto collocation; Isoparametric finite block method; Computational reproducibility; Scientific audit.

---

## 2. Introduction and Research Objective

Time-fractional cable equations model electrotonic potential propagation along neuronal dendrites with anomalous subdiffusive ion transport across spines and membranes [1, Sec. 1, pp. 1–2]. Numerical approximation of nonlinear multi-dimensional fractional cable equations is computationally demanding because two distinct nonlocal Riemann–Liouville operators with independent fractional orders $\alpha, \beta \in (0, 1)$ couple memory-intensive temporal convolutions to high-order spatial operators on potentially irregular geometries.

In *Engineering Analysis with Boundary Elements* **194** (2027) 107117, Ghoreyshi, Abbaszadeh, and Dehghan introduced a hybrid temporal–spatial discretization combining BDF2 and $(p,q)=(1,0)$ WSGD convolutions in time with LGL spectral collocation and quadratic serendipity finite block mappings in 2D and 3D space, reporting numerical benchmarks across four test problems (Tables 3–14, Figs. 5–16). Notably, the published article provides no accompanying source code or mesh coordinate files.

The objective of this study is **not** to propose a new numerical method, but to execute a rigorous, clean-room scientific reproduction and audit of the published paper:
1. Verify every governing equation, manufactured forcing formula, fractional recurrence, spatial operator, shape function, and theoretical proof step directly from `paper.pdf`.
2. Implement the complete 2D/3D BDF2–WSGD Legendre rectangular and multi-block FBM solver in modular, tested Python (`fractional_cable`) using only standard numerical linear algebra (`numpy`, `scipy`).
3. Separate genuinely reproducible published benchmarks from cases requiring calibrated conventions, geometrically reconstructed meshes, or unresolved (`BLOCKED`) paper specifications.
4. Provide independently verifiable numerical tables, raw field archives, deterministic publication-grade figures, and a complete errata register.

---

## 3. Mathematical Formulation of the Fractional Cable Equation

On a bounded spatial domain $\Omega \subset \mathbb{R}^d$ ($d \in \{2, 3\}$) and time interval $(0, T]$, the paper states the nonlinear time-fractional cable problem in Eq. (1.1) (p. 2) and Eq. (4.1) (p. 7) as:

$$\frac{\partial v(\mathbf{x}, t)}{\partial t} = {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v(\mathbf{x}, t) - {}_0^{RL}\mathcal{D}_t^{1-\beta} v(\mathbf{x}, t) + \Phi(v(\mathbf{x}, t)) + f(\mathbf{x}, t), \qquad (\mathbf{x}, t) \in \Omega \times (0, T],$$

subject to initial condition $v(\mathbf{x}, 0) = v_0(\mathbf{x})$ on $\Omega$ (with $v_0 \equiv 0$ in all four benchmark tests, Sec. 6, pp. 14–19) and Dirichlet boundary data $v(\mathbf{x}, t) = g(\mathbf{x}, t)$ on $\partial\Omega \times (0, T]$, where $0 < \alpha, \beta < 1$. For any $\gamma \in (0, 1)$, the left-sided Riemann–Liouville fractional derivative of order $\gamma$ is defined in Definition 2.1 / Eq. (2.1) (p. 3) by:

$${}_0^{RL}\mathcal{D}_t^{\gamma} u(t) := \frac{1}{\Gamma(1 - \gamma)} \frac{d}{dt} \int_0^t (t - s)^{-\gamma} u(s)\,ds.$$

For smooth manufactured power functions $u(t) = t^p$ ($p > 0$), analytical differentiation yields the exact identity:

$${}_0^{RL}\mathcal{D}_t^{1-\alpha}(t^p) = \frac{\Gamma(p + 1)}{\Gamma(p + \alpha)} t^{p - 1 + \alpha}.$$

### Critical Finding on the Nonlinear Term $\Phi(v)$ (`ERR-A01`)

Define the linear cable differential operator:

$$\mathcal{L}[v] := \frac{\partial v}{\partial t} - {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v + {}_0^{RL}\mathcal{D}_t^{1-\beta} v.$$

While Eqs. (4.1)–(4.8) (p. 7) write $\mathcal{L}[v] - \Phi(v) = f$, direct symbolic differentiation of the exact solutions in Section 6 (Test 2, p. 15: $\Phi(v)=v^3-v$; Test 3, p. 18: $\Phi(v)=v^2-v$; Test 4, p. 19: $\Phi(v)=v^3$) proves that every printed forcing function in the paper satisfies:

$$f_{\text{paper}}(\mathbf{x}, t) = \mathcal{L}[v](\mathbf{x}, t) + \Phi(v(\mathbf{x}, t)).$$

Substituting $(v, \Phi(v), f_{\text{paper}})$ literally into Eq. (4.1) leaves a continuous PDE residual $\mathcal{R}_{\text{cont}} = -2\Phi(v) \ne 0$ (reaching $\|\mathcal{R}_{\text{cont}}\|_\infty = 1703.13$ in Test 2 at $t=2$) and renders the cubic reaction $+v^3$ anti-dissipative. Consistently, Remark 4.1 (p. 9), §5.3.1 (p. 13), Remark 5.1 (p. 15), and the Newton linearization in Theorem 1 Eq. (4.13) (p. 9) treat the effective RHS reaction as $\Phi_{\text{eff}}(v) = -\Phi_{\text{test}}(v)$, which is algebraically identical to solving **$\mathcal{L}[v] + \Phi_{\text{test}}(v) = f_{\text{paper}}$** (`forcing_convention = "lhs_phi"`). As shown in Section 7, this calibrated formulation reproduces Table 7 to four significant digits (`max_rel_diff = 3.31e-5`).

---

## 4. Summary of the BDF–WSGD Legendre Finite Block Method

### 4.1 Temporal BDF2–WSGD Discretization

Let $t_n = n\tau$ ($n = 0, 1, \dots, N$, $\tau = T/N$).
1. **WSGD Fractional Convolution (Sec. 2, Eqs. 2.2–2.7, p. 3):** For fractional order $\gamma \in \{1-\alpha, 1-\beta\} \subset (0, 1)$ and shifts $(p, q) = (1, 0)$ (with $v(\cdot, 0) = 0$ eliminating boundary correction terms for $t < 0$), standard Grünwald–Letnikov weights satisfy $g_0^{(\gamma)} = 1$ and $g_k^{(\gamma)} = \left(1 - \frac{\gamma + 1}{k}\right)g_{k-1}^{(\gamma)}$ for $k \ge 1$. The second-order WSGD weights are:
   $$w_0^{(\gamma)} = \frac{\gamma + 2}{2} g_0^{(\gamma)}, \qquad w_k^{(\gamma)} = \frac{\gamma + 2}{2} g_k^{(\gamma)} - \frac{\gamma}{2} g_{k-1}^{(\gamma)} \quad (k \ge 1),$$
   yielding $({}_0^{RL}\mathcal{D}_t^{\gamma} v)(\mathbf{x}, t_n) = \tau^{-\gamma}\sum_{k=0}^n w_k^{(\gamma)} v(\mathbf{x}, t_{n-k}) + \mathcal{O}(\tau^2)$.
2. **BDF2 Time-Stepping for $n \ge 2$ (Sec. 4, Eqs. 4.2–4.8, p. 7):** Approximating $\partial_t v(t_n) \approx \frac{3V^n - 4V^{n-1} + V^{n-2}}{2\tau}$ and separating the $k=0$ implicit level from the $1 \le k \le n$ history terms yields at each collocation node (under the calibrated `lhs_phi` sign):
   $$\left[\left(\frac{3}{2\tau} + \tau^{\beta-1}w_0^{(1-\beta)}\right)I - \tau^{\alpha-1}w_0^{(1-\alpha)}\Delta^{(2)}\right] V^n + \Phi(V^n) = \frac{4V^{n-1} - V^{n-2}}{2\tau} + \tau^{\alpha-1}\sum_{k=1}^n w_k^{(1-\alpha)}\Delta^{(2)}V^{n-k} - \tau^{\beta-1}\sum_{k=1}^n w_k^{(1-\beta)}V^{n-k} + f^n.$$
3. **First Time Step $n = 1$ (`ERR-B01`):** Page 8 prints an unnumbered half-weight Crank–Nicolson equation with undefined $\Phi(V^{1/2})$, whereas Algorithm 1 (p. 10, Line 7) specifies solving a **linear** system for $V^1$ from $V^0$. Numerical calibration on linear Test 1 (Table 3) proves that the p. 8 half-weight formula misses Table 3 by $44\%\text{--}57\%$, whereas the full-weight linear $t_1$ starter (`linear_full_weight`):
   $$\left[\left(\frac{1}{\tau} + \tau^{\beta-1}w_0^{(1-\beta)}\right)I - \tau^{\alpha-1}w_0^{(1-\alpha)}\Delta^{(2)}\right] V^1 = \frac{1}{\tau}V^0 - \Phi(V^0) + \tau^{\alpha-1}w_1^{(1-\alpha)}\Delta^{(2)}V^0 - \tau^{\beta-1}w_1^{(1-\beta)}V^0 + f^1$$
   matches all 36 rows of Tables 3, 4, and 7 to $\le 3.31\times 10^{-5}$ while preserving global $\mathcal{O}(\tau^2)$ convergence.

### 4.2 Spatial LGL Collocation and Isoparametric Finite Block Mapping

On the reference interval $[-1, 1]$, let $\{\xi_i\}_{i=0}^M$ be the $M+1$ roots of $(1 - \xi^2)L_M'(\xi) = 0$ with quadrature weights $w_i = \frac{2}{M(M+1)[L_M(\xi_i)]^2}$ and first-derivative collocation matrix $D^{(1)} \in \mathbb{R}^{(M+1)\times(M+1)}$ (Eqs. 2.8–2.11, p. 4).
- **Rectangular Domains (`ERR-C01`):** On $\prod_{r=1}^d [a_r, b_r]$, physical coordinates are $x_r = \frac{a_r+b_r}{2} + \frac{b_r-a_r}{2}\xi_r$, and physical second-derivative matrices must include the affine Jacobian factor $D_{x_r}^{(2)} = \left(\frac{2}{b_r - a_r}\right)^2 (D_\xi^{(1)})^2$ (omitted in the p. 8 display equation), assembled via Kronecker sums with $I_{M_r+1}$.
- **Curvilinear Finite Blocks (Sec. 3.1–3.3, pp. 4–6):** Each physical block $\Omega^{(b)}$ is mapped from $[-1, 1]^d$ by quadratic serendipity shape functions $\mathbf{x}(\boldsymbol{\xi}) = \sum_{s=1}^{N_{\text{seed}}} \varphi_s(\boldsymbol{\xi})\mathbf{x}_s^{(b)}$ ($N_{\text{seed}} = 8$ in 2D, Eq. 3.2; $N_{\text{seed}} = 20$ in 3D, Eq. 3.3). Using the exact Jacobian matrix $\mathbf{J} = \frac{\partial\mathbf{x}}{\partial\boldsymbol{\xi}}$ ($|J| = \det\mathbf{J} > 0$) and cofactor metric terms $\frac{\partial\xi_m}{\partial x_r}$, physical partial derivatives are constructed at collocation nodes as $D_{x_r} = \sum_{m=1}^d \operatorname{diag}\!\left(\frac{\partial\xi_m}{\partial x_r}\right) D_{\xi_m}$, and the strong block Laplacian is assembled in collocation product form $\Delta^{(2)} = \sum_{r=1}^d D_{x_r} D_{x_r}$ (Eqs. 3.4–3.7, p. 6).
- **Multi-Block Interface Patching (`ERR-D01`, `ERR-D03`):** Contrary to p. 6's statement, quadratic serendipity mappings sharing interface seeds provide only $\mathcal{C}^0$ geometric continuity. Across each shared interior face/edge $\Gamma_{AB}$ with unit normal $\mathbf{n}_{AB}$, duplicate collocation nodes on block $A$ and block $B$ are coupled algebraically by replacing the PDE row on block $B$ with value continuity $V^{(A)} - V^{(B)} = 0$ and replacing the PDE row on block $A$ with normal-flux continuity $(\nabla_{\mathbf{x}}V^{(A)} - \nabla_{\mathbf{x}}V^{(B)})\cdot\mathbf{n}_{AB} = 0$ (using cycle-free spanning-tree chains at $\ge 3$-block junctions).

---

## 5. Independent Software Implementation and Architecture

The clean-room package `fractional_cable` (`src/fractional_cable/`, Python `3.14.6`) enforces strict separation between runtime numerical modules (`stdlib`, `numpy`, `scipy`, `matplotlib` only) and test-only symbolic verification (`sympy`, `mpmath`). In addition to shared type definitions in [`types.py`](../src/fractional_cable/types.py) and public exports in [`__init__.py`](../src/fractional_cable/__init__.py), the numerical workflow is organized into **11 implementation modules**:

| # | Module (`src/fractional_cable/`) | Lines | Primary Numerical Responsibilities |
| :-: | :--- | ---: | :--- |
| 1 | [`manufactured.py`](../src/fractional_cable/manufactured.py) | 412 | Exact analytical solutions $v$, linear cable operators $\mathcal{L}[v]$, nonlinear reactions $\Phi(v),\Phi'(v)$, forcing conventions (`lhs_phi`, `rhs_phi_printed`, `rhs_phi_consistent`), continuous PDE residuals, and Test 4 Laplacian verification. |
| 2 | [`wsgd.py`](../src/fractional_cable/wsgd.py) | 124 | Grünwald–Letnikov recurrence $g_k^{(\gamma)}$, $(p,q)=(1,0)$ WSGD weights $w_k^{(\gamma)}$, and vectorized fractional history convolution $\sum_{k=1}^n w_k^{(\gamma)} U^{n-k}$. |
| 3 | [`bdf2.py`](../src/fractional_cable/bdf2.py) | 253 | Time-invariant BDF2–WSGD implicit LHS operator assembly, $n \ge 2$ history RHS evaluation, all four Step-1 ($n=1$) starter variants, and scalar fractional cable ODE reference solver. |
| 4 | [`lgl.py`](../src/fractional_cable/lgl.py) | 177 | Newton-polished Legendre–Gauss–Lobatto nodes $\xi_i \in [-1,1]$, quadrature weights $w_i$, and barycentric/Legendre spectral differentiation matrix $D^{(1)}$ and $D^{(2)}=(D^{(1)})^2$. |
| 5 | [`rectangular.py`](../src/fractional_cable/rectangular.py) | 232 | 2D and 3D physical interval scaling $h_r^{-1}, h_r^{-2}$, dense (`np.kron`) and sparse (`scipy.sparse.kron`) Kronecker Laplacian/gradient assembly, and optional `n_nodes_per_axis=M` diagnostic grids. |
| 6 | [`fbm_2d.py`](../src/fractional_cable/fbm_2d.py) | 857 | 2D 8-node serendipity shape functions $\varphi_1\dots\varphi_8$, analytic Jacobians/metrics, single- and multi-block collocation Laplacians, interface pair detection, and reconstructed presets for $\Omega_1$–$\Omega_4$. |
| 7 | [`fbm_3d.py`](../src/fractional_cable/fbm_3d.py) | 951 | 3D 20-node serendipity shape functions $\varphi_1\dots\varphi_{20}$, exact $3\times 3$ cofactor metrics, 3D multi-block assembly, face/edge/corner interface pairing, and presets for $\Omega_5$ (hollow & solid) and $\Omega_6$ (1-block & 7-block). |
| 8 | [`solver.py`](../src/fractional_cable/solver.py) | 1,029 | Unified 2D/3D PDE time-stepper: Dirichlet and multi-block $C^0$/normal-flux row replacement, cached linear LHS LU factorization (`lu_factor` / SuperLU `splu`), and Newton–Raphson iteration with cached-LU + GMRES Sherman–Morrison–Woodbury acceleration (and exact direct Jacobian fallback) for large 3D sparse systems. |
| 9 | [`metrics.py`](../src/fractional_cable/metrics.py) | 139 | Simultaneous computation of plain nodal `rms`, quadrature-weighted `l2_lgl`, volume-normalized `l2_area_normalized`, maximum nodal `linf`, domain measure $|\Omega_h|$, and logarithmic convergence orders `CO`. |
| 10 | [`experiments.py`](../src/fractional_cable/experiments.py) | 891 | Config-driven execution of the 120-row paper manifest (`Tables 3–14`), 133-row diagnostic ablation suite, and 52-row decoupled temporal/spatial convergence studies; CSV, JSON, and compressed `.npz` field export. |
| 11 | [`figures_export.py`](../src/fractional_cable/figures_export.py) | 1,828 | Deterministic 300-DPI PNG and vector PDF generation of `Fig01`–`Fig16`, companion figures `Fig15b` & `Fig16b`, supplementary figures `FigS1`–`FigS3`, custom marching-tetrahedra 3D isosurface extraction, and `figures_manifest_report.json`. |

---

## 6. Mathematical Verification and Numerical Validation

In a fresh isolated Python `3.14.6` virtual environment (`numpy==2.5.3`, `scipy==1.18.1`, `matplotlib==3.11.2`, `pytest==9.1.1`, `sympy==1.14.0`, `mpmath==1.3.0`), all **126 automated unit, analytical, and integration tests** across 11 test modules passed in `70.35 s` (`0` failures, `0` skips):
- **Symbolic & High-Precision Analytical Verification (`test_manufactured.py`, `test_bdf2_wsgd.py`):** SymPy and 50-digit `mpmath` confirm exact fractional derivatives of $t^2$ and $t^3$, exactness of Test 4's 3D Laplacian ($\Delta v = -3\pi^2 v$ and $18\pi^2/\Gamma(3+\alpha)$), exactness of WSGD weights and $\mathcal{O}(\tau^2)$ convergence on $t^{2.5}, t^3, t^{3.25}$, positive semi-definiteness of WSGD Toeplitz forms (Lemma 3), and $\mathcal{O}(\tau^2)$ scalar BDF2–WSGD ODE convergence.
- **Spectral & Isoparametric Patch Tests (`test_lgl_rectangular.py`, `test_fbm_2d.py`, `test_fbm_3d.py`):** Machine-precision ($\le 10^{-13}$) Kronecker delta, partition of unity, exact polynomial differentiation up to degree $M$, positive Jacobian determinants $|J| > 0$ across all blocks of $\Omega_1$–$\Omega_6$, and exact multi-block harmonic/quadratic patch tests across non-orthogonal 2D and 3D interfaces.
- **Dense vs. Sparse Solver Parity (`test_solver_2d_calibration.py`):** Verified across 2D and 3D linear and nonlinear problems that dense (`np.linalg.solve` / `lu_factor`) and sparse (`SuperLU` + GMRES) paths agree to $< 10^{-13}$.

---

## 7. Numerical Experiments and Comparison with Published Results

All numerical outputs are archived in [`results/`](../results/) (305 total solver records: 120 primary paper-table rows, 133 diagnostic rows, 22 temporal-only rows, and 30 spatial-only rows, plus 27 raw `.npz` field archives). Independent live re-execution of 35 representative PDE runs during this audit matched the committed `results/` files to **`0.0` absolute floating-point difference**, and recalculation of all 618 convergence order (`CO`) values agreed to `0.0` discrepancy.

### 7.1 Exact Calibrated Reproduction of 2D Rectangular Benchmarks (Tables 3, 4, and 7)

Under plain nodal RMS over all $(M+1)^2$ collocation nodes, `step1_scheme = "linear_full_weight"`, and `forcing_convention = "lhs_phi"`, all **36 rows** of Tables 3, 4, and 7 are reproduced to four printed significant digits (`max_rel_diff = 3.31e-5`):

| Paper Table & Test | $(\alpha, \beta)$ | $M = N$ | Computed RMS Error | Published "$L^2$ Error" | Rel. Diff. | Computed $\mathrm{CO}$ | Published $\mathrm{CO}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Table 3** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.5, 0.5)$ | $4$ | `3.5267e-03` | `3.5267e-03` | `2.30e-06` | — | — |
| **Table 3** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.5, 0.5)$ | $8$ | `8.4949e-04` | `8.4949e-04` | `6.95e-07` | `2.0536` | `2.0536` |
| **Table 3** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.5, 0.5)$ | $16$ | `2.0709e-04` | `2.0709e-04` | `1.19e-05` | `2.0363` | `2.0363` |
| **Table 3** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.5, 0.5)$ | $32$ | `5.0697e-05` | `5.0697e-05` | `4.63e-06` | `2.0303` | `2.0303` |
| **Table 4** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.4, 0.8)$ | $16$ | `5.7075e-05` | `5.7075e-05` | `1.06e-06` | `2.2856` | `2.2856` |
| **Table 4** (Test 1, $[0,1]^2$, $T=1$, p. 16) | $(0.4, 0.8)$ | $32$ | `1.2300e-05` | `1.2300e-05` | `6.97e-07` | `2.2142` | `2.2142` |
| **Table 7** (Test 2 Nonlin., $[0,\pi]^2$, $T=2$, p. 20) | $(0.3, 0.3)$ | $10$ | `3.6828e-03` | `3.6828e-03` | `1.57e-06` | — | — |
| **Table 7** (Test 2 Nonlin., $[0,\pi]^2$, $T=2$, p. 20) | $(0.3, 0.3)$ | $20$ | `9.8295e-04` | `9.8295e-04` | `1.51e-06` | `1.9056` | `1.9056` |
| **Table 7** (Test 2 Nonlin., $[0,\pi]^2$, $T=2$, p. 20) | $(0.3, 0.3)$ | $30$ | `4.4502e-04` | `4.4502e-04` | `7.24e-06` | `1.9544` | `1.9544` |
| **Table 7** (Test 2 Nonlin., $[0,\pi]^2$, $T=2$, p. 20) | $(0.3, 0.3)$ | $40$ | `2.5272e-04` | `2.5272e-04` | `6.23e-06` | `1.9669` | `1.9669` |

### 7.2 3D Rectangular Benchmarks: Clean Second-Order Convergence vs. `BLOCKED` Paper Norm (Tables 5, 6, and 8)

On $[0,1]^3$ (Tables 5–6) and $[0,\pi]^3$ (Table 8), our 3D solver converges cleanly at the theoretical $\mathcal{O}(\tau^2)$ rate, but the published error numbers differ from all standard discrete norms (`ERR-E01`):

| Paper Table & Test | $(\alpha, \beta)$ | $M = N$ | Computed RMS | Computed $L^2_{\text{LGL}}$ | Computed $\mathrm{CO}_{\text{RMS}}$ | Published Error | Published $\mathrm{CO}$ | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Table 5** (Test 1, $[0,1]^3$, p. 17) | $(0.5, 0.5)$ | $10$ | `4.5114e-04` | `7.9399e-04` | `1.9566` | `3.5105e-04` | `1.6412` | `blocked_unresolved` |
| **Table 5** (Test 1, $[0,1]^3$, p. 17) | $(0.5, 0.5)$ | $20$ | `1.1418e-04` | `1.9327e-04` | `1.9870` | `9.9845e-05` | `1.8481` | `blocked_unresolved` |
| **Table 6** (Test 1, $[0,1]^3$, p. 18) | $(0.2, 0.8)$ | $20$ | `3.4519e-04` | `5.8383e-04` | `1.8971` | `3.4156e-04` | `1.8605` | `blocked_unresolved` |
| **Table 8** (Test 2, $[0,\pi]^3$, p. 20) | $(0.75, 0.5)$ | $20$ | `4.0751e-04` | `3.1963e-03` | `1.9254` | `4.0498e-04` | `1.9141` | `blocked_unresolved` |

### 7.3 Nonrectangular Finite Block Domains $\Omega_1$–$\Omega_6$ (Tables 9–14)

Because the paper omits block decompositions, seed coordinates, and interface conditions (`ERR-D03`), all $\Omega_1$–$\Omega_6$ geometries are explicitly tagged `reconstructed_blocked`. Every reconstructed FBM mesh achieves clean asymptotic $\mathcal{O}(\tau^2)$ convergence:

| Paper Table & Domain | $(\alpha, \beta)$ | Finest $M=N$ | Reconstructed Topology | Computed RMS | Computed $\mathrm{CO}_{\text{RMS}}$ | Published Error | Published $\mathrm{CO}$ | Key Diagnostic Insight |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| **Table 9** ($\Omega_1$ trapezoid, p. 21) | $(0.4, 0.8)$ | $32$ | 4-block affine | `2.6810e-04` | `1.9503` | `3.6144e-04` | `1.9469` | 1-block gives `3.0087e-04` ($\mathrm{CO}=1.9493$) |
| **Table 10** ($\Omega_2$ curved quad, p. 21) | $(0.5, 0.5)$ | $32$ | 2-block curved | `2.8410e-04` | `1.9515` | `3.0461e-04` | `1.9488` | 1-block gives `3.0191e-04` ($0.89\%$ from paper) |
| **Table 11** ($\Omega_3$ L-shape, p. 21) | $(0.25, 0.75)$ | $32$ | 3-block $C^0$+flux | `2.6627e-04` | `1.9614` | `9.0304e-05` | `1.9447` | Decoupled exact-cut gives `9.0351e-05` ($0.05\%$ diff!) |
| **Table 12** ($\Omega_4$ annulus, p. 21) | $(0.5, 0.25)$ | $32$ | 8-block octant | `4.2900e-05` | `1.9550` | `4.1717e-05` | `1.9489` | 4-block quadrant gives `4.1580e-05` ($0.33\%$ diff) |
| **Table 13** ($\Omega_5$ 3D cyl., p. 22) | $(0.2, 0.8)$ | $20$ | 2-block hollow | `1.3009e-04` | `1.9200` | `1.2551e-04` | `1.9087` | Stated solid gives `9.0579e-04` & $V^N \ge 0$ (`ERR-D04`) |
| **Table 14** ($\Omega_6$ 3D sphere, p. 22) | $(0.5, 0.8)$ | $20$ | 1-block projected | `3.3090e-04` | `1.9224` | `3.3023e-04` | `1.9166` | `nodes_M` matches $M=5,10$ to $<10^{-5}$; 7-block restores vol. |

### 7.4 Decoupled Temporal-Only and Spatial-Only Convergence Validation

Because the paper's coupled $N=M$ sweeps (`ERR-B04`) conflate $\mathcal{O}(\tau^2)$ temporal error with $\mathcal{O}(M^{-s})$ spectral spatial error (where spatial error is already $<10^{-11}$ by $M=12$), we executed two independent decoupled convergence suites ([`configs/convergence_studies.json`](../configs/convergence_studies.json)):

1. **Temporal-Only Refinement (Fixed High $M$, Varying $N$, [`results/convergence_temporal.csv`](../results/convergence_temporal.csv)):** Fixing spatial polynomial degree high enough that spatial error is $\le 10^{-11}\text{--}10^{-8}$, temporal steps $N$ were doubled successively across five 2D/3D linear/nonlinear rectangular and multi-block FBM cases:

| Study ID | Problem & Domain | Fixed $M$ | $N$ Sweep | Finest $\tau$ | Finest RMS Error | Asymptotic Temporal $\mathrm{CO}_{\text{RMS}}$ |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: |
| `conv_t_2d_rect_t1` | Test 1, $[0,1]^2$, $(0.5,0.5)$ | $12$ | $4 \to 8 \to 16 \to 32 \to 64$ | `0.015625` | `1.2033e-05` | `2.0363` |
| `conv_t_2d_rect_t2` | Test 2, $[0,\pi]^2$, $(0.3,0.3)$ | $16$ | $10 \to 20 \to 40 \to 80$ | `0.025000` | `6.2449e-05` | `1.9882` |
| `conv_t_2d_nonrect_o3` | Test 3, $\Omega_3$ (3-block), $(0.25,0.75)$ | $14$ | $4 \to 8 \to 16 \to 32 \to 64$ | `0.015625` | `4.2276e-05` | `1.9876` |
| `conv_t_3d_rect_t1` | Test 1, $[0,1]^3$, $(0.5,0.5)$ | $10$ | $5 \to 10 \to 20 \to 40$ | `0.025000` | `2.7060e-05` | `2.0209` |
| `conv_t_3d_nonrect_o5h` | Test 4, $\Omega_5$ hollow (2-block), $(0.2,0.8)$ | $10$ | $5 \to 10 \to 20 \to 40$ | `0.025000` | `3.2027e-05` | `1.9729` |

2. **Spatial-Only $p$-Refinement (Fixed Small $\tau$, Varying $M$, [`results/convergence_spatial.csv`](../results/convergence_spatial.csv)):** Holding $\tau \in \{0.005, 0.0125\}$ fixed (`N = 80..400`) so the temporal floor sits near $10^{-6}\text{--}2\times 10^{-5}$, incrementing $M$ from $2$ upward exposes genuine **exponential spectral spatial decay** across both rectangular and curved isoparametric multi-block domains before saturating cleanly at the $\mathcal{O}(\tau^2)$ temporal floor:
   - `conv_p_2d_nonrect_o2` ($\Omega_2$ 2-block curved, $\tau=0.005$): RMS drops from `6.10e-2` ($M=2$) $\to$ `1.07e-3` ($M=4$, rate $5.83$) $\to$ `8.66e-5` ($M=6$, rate $6.20$) $\to$ `7.91e-6` ($M=8$, rate $8.32$), hitting the temporal plateau `7.12e-6` at $M=10$.
   - `conv_p_3d_rect_t1` ($[0,1]^3$, $\tau=0.005$): RMS drops from `2.03e-3` ($M=2$) $\to$ `9.11e-5` ($M=3$, rate $7.65$) $\to$ `3.92e-6` ($M=4$, rate $10.94$) $\to$ `1.00e-6` ($M=5$, temporal floor).
   - `conv_p_3d_nonrect_o5h` ($\Omega_5$ 3D curved 2-block, $\tau=0.0125$): RMS drops from `1.51e-1` ($M=2$) $\to$ `8.21e-5` ($M=6$, local rate $15.49$) $\to$ `1.06e-5` ($M=8$, local rate $7.11$).

---

## 8. Figure Generation and Reproducibility

All 21 project figures (`Fig01`–`Fig16`, companion figures `Fig15b_omega5_solid_stated` and `Fig16b_omega6_7block_M10`, and supplementary figures `FigS1`–`FigS3`) are generated programmatically in 300-DPI PNG and vector PDF formats by [`scripts/generate_figures.py`](../scripts/generate_figures.py) ([`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py)). Detailed data lineage and cryptographic verification are reported in [`reports/figure_provenance_and_verification.md`](figure_provenance_and_verification.md):
- `Fig01`–`Fig04` are deterministic conceptual/geometric schematics rendered from `REFERENCE_SEEDS_2D/3D` and Section 3.4's analytic boundary equations.
- `Fig05`–`Fig16`, `Fig15b`, `Fig16b`, and `FigS1`–`FigS3` are rendered strictly from computed JSON and `.npz` solver outputs with **zero hard-coded benchmark values**.
- Fresh clean-directory regeneration verified **`21 / 21` exact byte-for-byte PNG SHA-256 matches** against the committed `figures/` directory and across back-to-back fresh runs, plus `21 / 21` valid vector PDFs.

---

## 9. Errors, Inconsistencies, and Missing Information Identified in the Paper

Our deep line-by-line audit of `paper.pdf` identified **20 distinct scientific, mathematical, notational, and reproducibility issues**, documented in full with derivations and numerical evidence in [`reports/paper_errata_and_reproducibility_findings.md`](paper_errata_and_reproducibility_findings.md):

1. **Nonlinear Forcing Sign Contradiction (`ERR-A01`, p. 7 Eqs. 4.1–4.8 vs. pp. 15, 18, 19):** Printed forcing functions in Tests 2–4 correspond to $\mathcal{L}[v] + \Phi(v) = f_{\text{paper}}$ (consistent with $\Phi_{\text{eff}} = -\Phi_{\text{test}}$ in Remark 4.1, §5.3.1, Remark 5.1, and Eq. 4.13), leaving residual $-2\Phi(v) \ne 0$ if substituted literally into Eq. (4.1). Test 3's quadratic reaction is also omitted from §5.3.1 and Remark 5.1 (`ERR-A02`), and p. 18 mislabels 2D forcing $f$ as a 3D "nonlinearity $f(x,y,z,t)$" (`ERR-A03`). *(By contrast, Test 4's 3D Laplacian $\Delta v = -3\pi^2 v$ and Gamma factors $18\pi^2/\Gamma(3+\alpha)$, $6/\Gamma(3+\beta)$ on p. 19 were independently verified to be exact.)*
2. **First Time Step $n=1$ Inconsistency (`ERR-B01`, p. 8 vs. p. 10 Algorithm 1 & p. 16 Table 3):** The p. 8 Crank–Nicolson equation leaves $V^{1/2}$ undefined for nonlinear $\Phi$, applies an inconsistent $1/2$ weight to the $t_1$ WSGD sum, contradicts Algorithm 1 Line 7 (linear solve), and misses Table 3 by $>44\%$, whereas full-weight linear $t_1$ discretization reproduces Tables 3, 4, and 7 to $\le 3.31\times 10^{-5}$.
3. **Theoretical Proof Defects in Section 5 (`ERR-B02`, `ERR-B03`, pp. 10–13):** Lemma 4's Grönwall sum includes $j=n$ without $h_n < 1$; Theorem 2 Eqs. (5.13)–(5.15) omit factor $2$ on $C_{\text{frac}}$, drop $\|\mathbf{V}^1\|_H^2$, and reverse the sign of $\nu_R$; Corollary 1 double-counts $|\Omega|$ in $C_R = R^4|\Omega|$ vs. Remark 1 ($C_R = R^4$); and Theorem 3 Eq. (5.35) applies weak Ritz orthogonality pointwise to strong collocation $\Delta^{(2)}$ while dropping the discrete WSGD truncation defect on $z^n$.
4. **Spatial Operator Scaling, Symmetry, and Notation Errors (`ERR-C01`–`ERR-C04`, pp. 4, 6, 8):** Page 8 omits physical interval scaling $(2/(b_k-a_k))^2$ on $\Delta^{(2)}$ and writes $I_{M_k}$ instead of $I_{M_k+1}$; Proposition 1 (p. 8) falsely claims unweighted collocation $-\Delta^{(2)}_{\text{int}}$ is symmetric ($\|A - A^T\|_2 = 31.67$ at $M=6$ on $[0,1]$, though $W_{\text{int}}A$ is SPD); Section 2 (p. 4) calls spectral polynomials "piecewise polynomials"; and Eqs. (3.4)–(3.5) sum up to $(M^2)$ even in 3D.
5. **FBM $\mathcal{C}^1$ Misstatement, Missing Seed Data, and $\Omega_5 / \Omega_6$ Geometry Defects (`ERR-D01`–`ERR-D04`, pp. 5–7, 22):** Page 5 says a cube has "eight edges" instead of 12 (`ERR-D02`); Page 6 falsely claims 8-node and 20-node quadratic mappings provide $\mathcal{C}^1$ continuity at block interfaces (`ERR-D01`); block counts, seed coordinates, and interface equations are omitted for all $\Omega_1$–$\Omega_6$ (`ERR-D03`); $\Omega_5$'s solid quarter-cylinder definition ($v \ge 0$, Sec. 3.4 / Fig. 4) contradicts Fig. 15's negative colorbar $[-0.8, 0.6]$ from a hollow quarter-annulus (`ERR-D04`); and $\Omega_6$'s single-block sphere mapping in Fig. 16 bulges inward to $[0.0816, 0.9184]^3$, losing $21.84\%$ of exact sphere volume (`ERR-D04`).
6. **Undefined 3D Error Norm, Newton Parameter Conflicts, and Figure Omissions (`ERR-E01`–`ERR-E04`, pp. 10, 15–22):** Unspecified discrete "$L^2$ error" norm and 3D node-count ambiguity (`ERR-E01`), conflicting Newton iteration caps $\mathcal{N}\in\{5,7,8,10\}$ (`ERR-E02`), unattributed single `CPU(s)` column in Table 9 (`ERR-E03`), and omitted $M$ / isovalues in Figs. 7, 8, 10, 15, 16 plus misdescribed Fig. 5 panel on p. 15 (`ERR-E04`).

---

## 10. Limitations and Unresolved Reproduction Issues

To uphold strict scientific honesty, we classify the reproduction status of every benchmark family transparently:
1. **Exact Calibrated Reproduction (`Tables 3, 4, 7`, `Figs. 5, 6, 9`):** 36/36 benchmark rows reproduced to $\le 3.31\times 10^{-5}$ under plain nodal RMS, `linear_full_weight`, and `lhs_phi`.
2. **Independent Numerical Validation (`FigS1`, `FigS2`, `FigS3`, 126 automated tests):** Temporal $\mathcal{O}(\tau^2)$ accuracy, spatial spectral $p$-convergence, and multi-block interface patch tests are independently verified without reliance on published tables.
3. **Reconstructed Nonrectangular Geometries (`Tables 9–14`, `Figs. 11–16`, `reconstructed_blocked`):** Because seed coordinates, block counts, and interface conditions are absent from `paper.pdf`, exact point-by-point reproduction of Tables 9–14 is **blocked** by missing specification. Our documented reconstructions (`configs/reconstructed_geometries.json`) achieve theoretical $\mathcal{O}(\tau^2)$ rates and closely match Tables 10, 12, 13 (hollow $\Omega_5$), and 14 (1-block $\Omega_6$, within $0.20\%$ at $M=20$), while diagnostic ablations on $\Omega_3$ (`decoupled_exact_dirichlet` within $0.05\%$ of Table 11) and $\Omega_6$ (`nodes_M` within $10^{-5}$ of Table 14 at $M=5, 10$) pinpoint plausible undocumented conventions in the original authors' code.
4. **Blocked 3D Rectangular Benchmark Norm (`Tables 5, 6, 8`, `blocked_unresolved`):** Exact numerical matching of the published 3D `"L^2 error"` column on $[0,1]^3$ and $[0,\pi]^3$ remains unresolved without access to the authors' post-processing script.
5. **Computational Scaling Limit on 7-Block 3D Companion Mesh:** On the 7-block cubed-sphere companion mesh (`omega6_7block_cubed_sphere`), $M=5$ ($1,512$ DOFs) and $M=10$ ($9,317$ DOFs) were solved directly, whereas $M=15$ ($28,672$ DOFs) and $M=20$ ($64,827$ DOFs) exceed practical workstation RAM/time budgets for 3D multi-block collocation direct LU and are documented as omitted.

---

## 11. Conclusions and Possible Future Research Directions

This reproduction study confirms that the mathematical core of the BDF2–WSGD Legendre spectral / finite block methodology—second-order shifted Grünwald memory discretization coupled with isoparametric LGL block collocation and $C^0$/normal-flux interface patching—is numerically stable, spectrally accurate in space, and second-order accurate in time across 2D and 3D linear and nonlinear fractional cable problems. At the same time, our audit demonstrates why standalone code and mesh publication is essential in computational PDE research: subtle sign conventions in manufactured forcing (`ERR-A01`), start-up discretizations (`ERR-B01`), unstated block decompositions (`ERR-D03`–`D04`), and unstated discrete norm normalizations (`ERR-E01`) prevent exact reproduction from the printed text alone.

Promising directions for future extension include:
1. **Sum-of-Exponentials (SOE) Fast Fractional Convolution:** Reducing WSGD memory cost from $\mathcal{O}(N^2 N_{\text{dof}})$ and $\mathcal{O}(N N_{\text{dof}})$ RAM to $\mathcal{O}(N \log N \cdot N_{\text{dof}})$ time and $\mathcal{O}(N_{\text{dof}} \log N)$ memory for long-time dendritic simulations.
2. **Graded Temporal Meshes or Lubich Starting Corrections:** Restoring $\mathcal{O}(\tau^2)$ accuracy for realistic non-smooth initial potentials $v_0(\mathbf{x}) \ne 0$ exhibiting weak $t^\alpha$ initial singularities at $t \to 0^+$.
3. **Preconditioned Krylov / Schur-Complement Domain Decomposition:** Replacing global 3D SuperLU factorization on multi-block FBM meshes (such as the 7-block cubed sphere at $M \ge 15$) with block-Jacobi or static-condensation Schur-complement preconditioners.
4. **Weak Penalty (SAT / SIPG) Interface Coupling:** Formulating provably energy-stable LGL quadrature-weighted SAT penalties across curved multi-block interfaces to close the collocation-vs-Galerkin gap identified in `ERR-B03` and `ERR-C02`.

---

## 12. References and Project Documentation

### Bibliographic References
1. A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027. DOI: `10.1016/j.enganabound.2026.107117`.
2. W. Tian, H. Zhou, and W. Deng, *"A class of second order difference approximations for solving space fractional diffusion equations,"* *Mathematics of Computation*, vol. 84, no. 294, pp. 1703–1727, 2015 (WSGD operators cited in Section 2 of [1]).
3. C. Canuto, M. Y. Hussaini, A. Quarteroni, and T. A. Zang, *Spectral Methods: Fundamentals in Single Domains*, Springer, 2006 (LGL collocation and quadrature inner products).
4. T. Wen, J. J.SL. Munoz, and P. H. Wen, *Finite Block Method in Elasticity*, / L. Li, P. H. Wen, et al. (isoparametric finite block mappings cited in Section 3 of [1]).

### Project Documentation Map
- **Paper Errata & Reproducibility Issue Register:** [`reports/paper_errata_and_reproducibility_findings.md`](paper_errata_and_reproducibility_findings.md)
- **Consolidated Verification & Reproducibility Evidence:** [`reports/03_verification_and_reproducibility_report.md`](03_verification_and_reproducibility_report.md)
- **21-Figure Provenance & Hash Verification:** [`reports/figure_provenance_and_verification.md`](figure_provenance_and_verification.md)
- **Supporting Milestone Verification & Decision Logs:** [`reports/verification_report.md`](verification_report.md), [`reports/decision_log.md`](decision_log.md), [`reports/deviations.md`](deviations.md), [`reports/geometry_status.md`](geometry_status.md)
- **Original Baseline Research Specifications (Preserved Unmodified):** [`research/reproduction_spec.md`](../research/reproduction_spec.md), [`research/equation_audit.md`](../research/equation_audit.md), [`research/unresolved_questions.md`](../research/unresolved_questions.md), [`research/experiment_manifest.csv`](../research/experiment_manifest.csv), [`research/figure_manifest.csv`](../research/figure_manifest.csv), [`research/reproduction_checklist.md`](../research/reproduction_checklist.md)
