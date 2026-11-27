# Sequential Implementation and Validation Checklist

**Source Paper:** A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *Eng. Anal. Bound. Elem.* **194** (2027) 107117 ([paper.pdf](file:///d:/Fractional_Cable_Research/paper.pdf)).
**Cross-References:** [reproduction_spec.md](file:///d:/Fractional_Cable_Research/research/reproduction_spec.md) | [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md) | [experiment_manifest.csv](file:///d:/Fractional_Cable_Research/research/experiment_manifest.csv) | [figure_manifest.csv](file:///d:/Fractional_Cable_Research/research/figure_manifest.csv) | [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md).

---

## Phase 0: Pre-Coding Decisions & Calibration Protocol

- [ ] **0.1 Confirm software stack & project layout** inside `src/`, `tests/`, `results/`, `figures/`, `reports/` (Python/NumPy/SciPy/Matplotlib + PyVista or Plotly/Matplotlib 3D for isosurfaces, or MATLAB if exact environment parity is desired).
- [ ] **0.2 Lock default sign convention for $\Phi$ (Q1):** Implement the numerically supported default **$\Phi$ on the LHS** with the paper's printed forcing function $f_{\text{paper}}$:
  $$\mathcal{A} V + \tau \Phi(V) = \mathcal{B}, \qquad R(V) = \mathcal{A} V + \tau \Phi(V) - \mathcal{B}, \qquad J(V) = \mathcal{A} + \tau \operatorname{diag}(\Phi'(V)),$$
  where $\mathcal{B}$ excludes $\Phi$. Retain the printed RHS form ($\mathcal{A} V - \tau\Phi(V) = \mathcal{B}$, $J(V) = \mathcal{A} - \tau\operatorname{diag}(\Phi'(V))$) strictly as a clearly labelled diagnostic alternative only (do not treat both as equally valid defaults).
- [ ] **0.3 Apply resolved 2D rectangular conventions and restrict norm/node-count logging to 3D and FBM (Q4, Q5):**
  - **2D rectangular domains (Tables 3, 4, 7 — calibrated by two independent implementations; authors' own code unconfirmed):** Use polynomial degree $M$ ($M+1$ LGL nodes per coordinate direction) and plain RMS error over all $(M+1)^2$ nodes at $t = T$ (not the integral $L^2$ norm).
  - **3D rectangular and FBM domains (Tables 5, 6, 8, 9–14 — unresolved):** Restrict logging all candidate norms (plain RMS, Jacobian-weighted LGL integral, area-normalized LGL, $L^\infty$) and $M$ vs $M+1$ node-count diagnostics strictly to the **3D and FBM cases**.
- [ ] **0.4 Set first time-step default (Q2):**
  - Implement the inferred **LINEAR** full-weight formula ($\Phi$ frozen at $V^0$, consistent with Algorithm 1 lines 6–7 describing a linear solve) as the **default**:
    $$\left(1 + \tau^\beta w_0^{(1-\beta)}\right) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0).$$
    *(Two independent implementations reproduced Tables 3, 4, and 7 to printed precision using $\Phi$ on the LHS and this linear Step 1. Status: calibrated by two independent implementations [2D rectangular]; authors' own code unconfirmed.)*
  - Keep treating $\Phi$ implicitly (Newton) in Step 1 strictly as a **labelled diagnostic** (gives $0.17\%$ error at $M = 10$ for Table 7, $\alpha = \beta = 0.3$).
  - Implement the paper's printed half-weight "Crank–Nicolson" formula (p. 8) **only** as a labelled reference (*"as printed; does not reproduce Table 3"*) to confirm the discrepancy ($1.51\times 10^{-3}$ with $f(\tau/2)$ and $1.96\times 10^{-3}$ with $\frac{1}{2}(f(0)+f(\tau))$ vs $3.5267\times 10^{-3}$ at $M = 4, \alpha=\beta=0.5$; note an earlier $\approx 2.39\times 10^{-3}, \mathrm{CO}\approx 1.8$ figure is unverified).
  - Document clearly that the authors' own code for Step 1 and its treatment of $\Phi$ remain **unconfirmed/unresolved**.
- [ ] **0.5 Document BLOCKED / unresolved 3D & FBM decisions (Q6, Q7, Q8, Q10):**
  - Record that seed points, block topology ($\Omega_1$–$\Omega_6$, with partial visual interface clues in Figs. 11–14), interface-coupling scheme, 3D conventions (Tables 5, 6, 8 — where temporal error dominates), Table 9 CPU-column $(\alpha, \beta)$ assignment, and $M$ for Figs. 7, 8, 10, 15, 16 all remain **BLOCKED / unresolved** and must not be silently assumed as paper facts.

---

## Phase 1: Core Mathematical Building Blocks & Unit Tests

- [ ] **1.1 LGL Nodes, Quadrature Weights, and Differentiation Matrix $\mathbf{D}$:**
  - Implement LGL nodes on $[-1, 1]$ (Def. 2.1, p. 4; descending order $x_0 = +1, x_M = -1$), quadrature weights $w_i^{\text{LGL}} = \frac{2}{M(M+1)[L_M(x_i)]^2}$, and differentiation matrix $\mathbf{D}$.
  - *Unit Test (realistic double-precision tolerances):* Verify polynomial differentiation accuracy $\|\mathbf{D} x^k - k x^{k-1}\|_\infty$ ($k = 0, \dots, M$) against realistic double-precision bounds that account for $\mathcal{O}(M^2)$ round-off growth (verification measurements: **$2 \times 10^{-13}$ at $M = 8$** and **$8 \times 10^{-11}$ at $M = 32$**; e.g., working checks $\le 10^{-12}$ at $M = 8$ and $\le 10^{-9}$ at $M = 32$, noting that the verification report does not prescribe exact replacement thresholds and these working bounds are set from the measured double-precision behaviour). Verify quadrature exactness $\sum w_i^{\text{LGL}} x_i^{2k} = \frac{2}{2k+1}$ for $2k \le 2M-1$, and verify $-W_{\text{int}}\mathbf{D}_{\text{int}}^2$ is symmetric positive definite while 1D $-\mathbf{D}_{\text{int}}^2$ on $[-1, 1]$ is asymmetric ($\|A - A^T\|_2 = 7.92$, $\|A - A^T\|_F = 14.34$ at $M = 6$) with positive eigenvalues and positive-definite symmetric part (1D min eigenvalue $= 2.38$ at $M = 6$).
- [ ] **1.2 Physical Scaling & Tensor-Product Rectangular Laplacian $\Delta^{(2)}$:**
  - Implement 2D and 3D Kronecker Laplacian with explicit affine scaling $\left(\frac{2}{b_k - a_k}\right)^2$ on $[a_x, b_x] \times [a_y, b_y]$ ($\times [a_z, b_z]$).
  - *Unit Test (realistic double-precision tolerances):* Verify spectral convergence of $\Delta^{(2)} u$ on $u = e^{x+y}$ ($[0,1]^2$), $e^{x+y+z}$ ($[0,1]^3$), $\cos x \cos y$ ($[0,\pi]^2$), and $\cos x \cos y \cos z$ ($[0,\pi]^3$) against realistic double-precision tolerances accounting for $\mathcal{O}(M^4)$ amplification of node-finding and round-off error in $\mathbf{D}^2$ (verification measurement: Laplacian of $e^{x+y}$ at $M = 16$ with root-finder nodes produced an error of **$2.7 \times 10^{-8}$**; e.g., working check $\le 10^{-7}$ at $M = 16$ with root-finder nodes, explicitly noting that the report does not prescribe an exact threshold and this criterion is justified by the measured $2.7 \times 10^{-8}$ double-precision error).
- [ ] **1.3 Second-Order WSGD Weights & Positivity:**
  - Implement recursive computation of $g_k^{(\gamma)}$ and $w_k^{(\gamma)}$ (Lemma 2, p. 4; shifts $(0, -1)$) for arbitrary $0 < \gamma < 1$ and $0 \le k \le N$.
  - *Unit Test:* Verify observed order $2.0$ on ${}_0^{RL}\mathcal{D}_t^{\gamma}(t^p)$ for $p \in \{2.1, 2.5, 3, 13/4\}$ and $\gamma \in \{0.1, 0.5, 0.9\}$; verify discrete Toeplitz convolution positivity (Lemma 3) on random vectors.
- [ ] **1.4 BDF2 & First Time-Step Operators:**
  - Implement BDF2 operator (Eq. 2.1; truncation error $\tau^2 v'''/3$), the default linear full-weight Step 1 $(1 + \tau^\beta w_0^{(1-\beta)}) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0)$ (with implicit Newton Step 1 as a labelled diagnostic), and (labelled *"as printed; does not reproduce Table 3"*) the p. 8 half-weight Crank–Nicolson step.
  - *Unit Test:* Verify 0D scalar fractional ODE $\partial_t v + {}_0^{RL}\mathcal{D}_t^{1-\beta} v = f(t)$ achieves $\mathrm{CO} \approx 2.00$ across $\beta \in \{0.1, 0.5, 0.9\}$.
- [ ] **1.5 2D 8-Node & 3D 20-Node FBM Isoparametric Mappings:**
  - Implement $\psi_1, \dots, \psi_8$ (2D, p. 5) and $\psi_1, \dots, \psi_{20}$ (3D, p. 5), analytical partial derivatives, Jacobian $\mathcal{J}$, cofactors $\gamma_{ik}$ (Eqs. 3.1–3.2, pp. 5–6), and physical differentiation matrices $\mathbf{D}_x, \mathbf{D}_y$ (, $\mathbf{D}_z$) and $\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2$ (+ $\mathbf{D}_z^2$).
  - *Unit Test 1 (Shape Functions):* Verify partition of unity $\sum \psi_\rho = 1$ and Kronecker delta $\psi_i(\boldsymbol{\xi}_j) = \delta_{ij}$.
  - *Unit Test 2 (Jacobian Positivity):* Verify $\mathcal{J} > 0$ at every collocation node on each tested block mapping.
  - *Unit Test 3 (Operator Accuracy):* Verify $\mathbf{D}_x u, \mathbf{D}_y u, \Delta^{(2)} u$ achieve realistic double-precision spectral accuracy on polynomials and $\sin(\pi x)\sin(\pi y)(\sin(\pi z))$ on single-block geometries.
- [ ] **1.6 Multi-Block Interface Coupling Module (Unresolved Scheme — for $\Omega_3, \Omega_4$, etc.):**
  - Implement block-connectivity representation, shared-interface node pairing, and standard FBM interface continuity ($V^{(a)} - V^{(b)} = 0$ and normal-derivative/flux continuity $\mathbf{n} \cdot (\nabla V^{(a)} - \nabla V^{(b)}) = 0$), with careful handling of interior junctions.
  - *Unit Test:* Solve a steady Poisson equation $-\Delta u = f$ with exact $u = \sin(\pi x)\sin(\pi y)$ on multi-block $\Omega_3$ and $\Omega_4$ and verify spectral convergence to double-precision limits.

---

## Phase 2: Rectangular Domain Solvers & Validation (Tests 1 & 2)

- [ ] **2.1 Implement Rectangular Linear & Nonlinear BDF2–WSGD Solver (2D & 3D):**
  - Implement Dirichlet boundary elimination (or identity-row enforcement), cached fractional history accumulation ($\sum_{k=1}^n w_k^{(1-\alpha)} \Delta^{(2)} V^{n-k}$ and $\sum_{k=1}^n w_k^{(1-\beta)} V^{n-k}$), and Newton–Raphson iteration (Algorithm 1, p. 10) using the default **LHS $\Phi$** residual $R(V) = \mathcal{A} V + \tau\Phi(V) - \mathcal{B}$ and Jacobian $J(V) = \mathcal{A} + \tau\operatorname{diag}(\Phi'(V))$ (with RHS form available only as a labelled diagnostic alternative).
  - Precompute/cache $\Delta^{(2)} V^{m}$ at each completed step $m$; in 3D, use sparse/LU-factored linear solves.
- [ ] **2.2 Independent Rerun & Validation — Test 1 (2D Linear, Tables 3 & 4):**
  - Independently run all 6 $(\alpha, \beta)$ pairs in **Table 3** and **Table 4** using the 2D rectangular conventions calibrated by two independent implementations (degree $M$, $M+1$ nodes/axis, scaling $4\mathbf{D}^2$, plain RMS over all $(M+1)^2$ nodes at $t = T$, and default linear Step 1 with $\Phi$ frozen at $V^0$; authors' own code unconfirmed). Verify digit-level match to Tables 3 and 4 before promoting status to reproduced.
  - Also run the printed half-weight Step 1 (*as printed; does not reproduce Table 3*) at $M = 4, 8$ ($\alpha = \beta = 0.5$) with both $f(\tau/2)$ ($1.51\times 10^{-3}$ at $M=4$) and $\frac{1}{2}(f(0)+f(\tau))$ ($1.96\times 10^{-3}$ at $M=4$) to confirm the mismatch against $3.5267\times 10^{-3}$.
  - Record wall-clock CPU times at $M \in \{4, 8, 16, 32\}$ for $(\alpha, \beta) = (0.5, 0.5)$ (Fig. 6 data).
- [ ] **2.3 BLOCKED 3D Investigation — Test 1 (3D Linear, Tables 5 & 6):**
  - Run all 6 $(\alpha, \beta)$ pairs at $M \in \{5, 10, 15, 20\}$ on $[0, 1]^3$, $T = 1$, $p = 3$, logging **all candidate discrete norms** (plain RMS, LGL integral, area-normalized LGL, $L^\infty$), $M$ vs $M+1$ nodes, and Step 1 variants.
  - Note temporal-error dominance at $M \ge 5$ (so $M$ vs $M+1$ interior spectral accuracy alone is not the cause): full vs half Step 1 and $M$ vs $M+1$ nodes at $M = 5$ give plain RMS in $[8.24\times 10^{-4}, 1.15\times 10^{-3}]$ (vs $1.0370\times 10^{-3}$ at $\alpha=\beta=0.25$) and $[1.23\times 10^{-3}, 1.75\times 10^{-3}]$ (vs $1.0950\times 10^{-3}$ at $\alpha=\beta=0.50$), while $p = 2+(\alpha+\beta)/2$ gives $2.50\times 10^{-4}, 7.47\times 10^{-4}, 2.52\times 10^{-3}$. Keep Tables 5, 6, and 8 marked **BLOCKED / unresolved** until the authors' 3D conventions are identified.
  - Record wall-clock CPU times and save 3D solution field for $(\alpha, \beta) = (0.6, 0.9)$ (Figs. 7–8 data; note right-panel $M$ is unstated in paper).
- [ ] **2.4 Independent Rerun & Validation — Test 2 (2D Table 7; 3D Table 8 Unresolved):**
  - **2D (Table 7):** Independently run all 3 $(\alpha, \beta)$ pairs at $M \in \{10, 20, 30, 40\}$ on $[0, \pi]^2$, $T = 2$, using the default **LHS $\Phi$** convention with printed $f_{\text{paper}}$, scaling $(4/\pi^2)\mathbf{D}^2$, degree $M$ ($M+1$ nodes/axis), plain RMS over all $(M+1)^2$ nodes at $t = T$, and default linear Step 1 ($\Phi$ frozen at $V^0$; calibrated by two independent implementations, authors' own code unconfirmed; implicit Newton Step 1 diagnostic gives $0.17\%$ error at $M = 10$, $\alpha = \beta = 0.3$). Verify digit-level match against **Table 7** and log Newton iteration counts before promoting status to reproduced. Save $M = 40$ field for $(0.3, 0.3)$ (Fig. 9 data).
  - **3D (Table 8 — UNRESOLVED):** Run with 3D diagnostic norm/node-count logging once 3D conventions from item 2.3 are investigated; keep marked **unresolved** until Table 8 is reproduced. Save 3D field for $(0.1, 0.3)$ (Fig. 10 data; note right-panel $M$ is unstated in paper).

---

## Phase 3: Nonrectangular FBM Solvers & Unresolved Diagnostics (Tests 3 & 4)

> **Status Note:** All 2D and 3D FBM tests (Tables 9–14) are currently **unresolved**. Log all candidate discrete norms and $M$ vs $M+1$ node counts across Phase 3.

- [ ] **3.1 Implement 2D & 3D FBM Nonlinear Time-Stepping Solver:**
  - Integrate single-block and multi-block FBM operators $\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2$ (+ $\mathbf{D}_z^2$) with BDF2–WSGD, default linear Step 1 ($\Phi$ frozen at $V^0$; implicit Step 1 as labelled diagnostic), and default **LHS $\Phi$** Newton solver ($R(V) = \mathcal{A} V + \tau\Phi(V) - \mathcal{B}$, $J(V) = \mathcal{A} + \tau\operatorname{diag}(\Phi'(V))$).
- [ ] **3.2 BLOCKED Investigation — Test 3, $\Omega_1$ (Trapezoid, Table 9 & Fig. 11):**
  - Test **both** a **4-block ($2 \times 2$) decomposition** split across $(x, y) \approx (1, 1)$ (motivated by the dark cross visible in **Fig. 11 left**, alongside the $\sin(\pi x)\sin(\pi y)=0$ nodal lines) and a single natural 8-node block on $\Omega_1$ for $(\alpha,\beta) \in \{(0.2, 0.5), (0.4, 0.8)\}$, $M \in \{4, 8, 16, 32\}$, logging all candidate norms and $M$ vs $M+1$ node counts.
  - Compare against the single-block probe ($\approx 17\%$ too low for $M \ge 8$ and substantially off at $M = 4$ under 2D rectangular settings) and **Table 9**.
  - Inspect pointwise error distribution at $M = 32$ for $(0.4, 0.8)$ against Fig. 11 (dark cross at $(1,1)$; lower lobes brightest on both sides). Note that Table 9's single CPU-time column has an **ambiguous** $(\alpha, \beta)$ assignment.
- [ ] **3.3 BLOCKED Investigation — Test 3, $\Omega_2$ (Curvilinear Quad, Table 10 & Fig. 12):**
  - Test candidate **2-block ($y = 0$ horizontal split, per the dark band in Fig. 12 left)** and single-block 8-node seed-point sets on $\Omega_2$ (corners $(1.125,-1), (2.125,-1), (1.115563, 0.961510), (2.081401, 0.806976)$; area $\approx 1.884$) for $(\alpha,\beta) \in \{(0.5, 0.5), (0.3, 0.6)\}$, $M \in \{4, 8, 16, 32\}$. Compare against **Table 10**; save $M = 32$ fields for $(0.5, 0.5)$ (Fig. 12 data).
- [ ] **3.4 BLOCKED Investigation — Test 3, $\Omega_3$ (L-Shaped, Table 11 & Fig. 13):**
  - Test coupled 3-block ($0.5 \times 0.5$) FBM (and optionally test the unverified decoupled-block hypothesis separately as a diagnostic) for $(\alpha,\beta) \in \{(0.5, 0.75), (0.25, 0.75)\}$, $M \in \{4, 8, 16, 32\}$.
  - Compare against **Table 11** and the confirmed dark interface lines along $x = 0.5, y = 0.5$ in **Fig. 13 left** (where $\sin(\pi x)\sin(\pi y) \ne 0$), clearly distinguishing paper statements from inferences.
- [ ] **3.5 BLOCKED Investigation — Test 3, $\Omega_4$ (Ring, Table 12 & Fig. 14):**
  - Test candidate 4-block (quarter-annuli split along the dark $x = 0, y = 0$ axis spokes in **Fig. 14 left**) and 8-block topologies (seed points and coupling scheme unstated in paper) on $1 \le x^2 + y^2 \le 2$ for $(\alpha,\beta) \in \{(0.15, 0.45), (0.5, 0.25)\}$, $M \in \{4, 8, 16, 32\}$. Compare against **Table 12** and **Fig. 14** (8 error lobes separated by dark axis spokes).
- [ ] **3.6 Unresolved Investigation — Test 4, $\Omega_5$ (Table 13 & Fig. 15):**
  - Test **both** (a) the Fig. 15 **inferred** hollow quarter-annulus $1 \le x^2+y^2 \le 2, x,y \ge 0, 0 \le z \le 1$ (exact annulus min $-0.867$; mapped 20-node block min $-0.8387$) and (b) the paper's **stated** solid quarter-cylinder $0 \le x^2+y^2 \le 1$ ($v \in [0, 1]$) for $(\alpha,\beta) \in \{(0.2, 0.8), (0.75, 0.75)\}$, $M \in \{5, 10, 15, 20\}$.
  - Compare against **Table 13** and **Fig. 15** (isosurface `9.245e-02`, colour bar `-0.8..0.6`; note $M$ is unstated in paper).
- [ ] **3.7 Unresolved Investigation — Test 4, $\Omega_6$ (Sphere, Table 14 & Fig. 16):**
  - Test the Fig. 16 **inferred** single 20-node block (bounding box $\approx [0.0816, 0.9184]$, face-centre radius $\approx 0.4184$, boundary range $\approx [0.197, 0.261]$) for $(\alpha,\beta) \in \{(0.5, 0.8), (0.4, 0.4)\}$, $M \in \{5, 10, 15, 20\}$.
  - Compare against **Table 14** and **Fig. 16** (isosurface `7.879e-01`; note $M$ is unstated in paper).

---

## Phase 4: Reproduction of All 16 Figures (per `figure_manifest.csv`)

- [ ] **4.1 Geometric Schematics (Figs. 1–4):**
  - [ ] `Fig. 1`: 2D 8-node & 3D 20-node reference blocks with exact node numbering 1–8 and 1–20.
  - [ ] `Fig. 2`: Trapezoid $\Omega_1$ and curvilinear quadrilateral $\Omega_2$ with boundary equations.
  - [ ] `Fig. 3`: Nonconvex L-shaped $\Omega_3$ and ring $\Omega_4$ with labels.
  - [ ] `Fig. 4`: Solid quarter-cylinder $\Omega_5$ and sphere $\Omega_6$ 3D schematics (as stated in Sec. 3.4).
- [ ] **4.2 Test 1 Figures (Figs. 5–8):**
  - [ ] `Fig. 5`: Log–log error plot + 2D absolute error heatmap ($M=32$, $\alpha=\beta=0.5$).
  - [ ] `Fig. 6`: CPU time graph + 3D surface plot of $U(x,y,T)$ ($M=32$, $\alpha=\beta=0.5$).
  - [ ] `Fig. 7`: Log–log error plot + 3D scatter plot ($(\alpha,\beta)=(0.6, 0.9)$; right-panel $M$ unstated in paper).
  - [ ] `Fig. 8`: CPU time graph + 3D boundary surface plot ($(\alpha,\beta)=(0.6, 0.9)$; right-panel $M$ unstated in paper).
- [ ] **4.3 Test 2 Figures (Figs. 9–10):**
  - [ ] `Fig. 9`: Log–log error plot + 2D density plot ($M=40$, $(\alpha,\beta)=(0.3, 0.3)$).
  - [ ] `Fig. 10`: Log–log error plot + 3D boundary surface plot ($(\alpha,\beta)=(0.1, 0.3)$; right-panel $M$ unstated in paper).
- [ ] **4.4 Test 3 Figures (Figs. 11–14):**
  - [ ] `Fig. 11`: 2D error (`parula`; lower lobes brightest on both sides) + density (`turbo`) on $\Omega_1$ ($M=32$, $(\alpha,\beta)=(0.4, 0.8)$).
  - [ ] `Fig. 12`: 2D error (`parula`) + density (`turbo`) on $\Omega_2$ ($M=32$, $(\alpha,\beta)=(0.5, 0.5)$).
  - [ ] `Fig. 13`: 2D error (`parula`; note confirmed dark internal interface lines) + density (`turbo`) on $\Omega_3$ ($M=32$, $(\alpha,\beta)=(0.25, 0.75)$).
  - [ ] `Fig. 14`: 2D error (`parula`; **8** error lobes visible) + density (`turbo`) on $\Omega_4$ ($M=32$, $(\alpha,\beta)=(0.5, 0.25)$).
- [ ] **4.5 Test 4 Figures (Figs. 15–16):**
  - [ ] `Fig. 15`: 3D isosurface (`9.245e-02`) + boundary surface plot on $\Omega_5$ ($(\alpha,\beta)=(0.2, 0.8)$; $M$ unstated in paper; clearly label inferred hollow quarter-annulus vs stated solid quarter-cylinder).
  - [ ] `Fig. 16`: 3D isosurface (`7.879e-01`) + boundary surface plot on $\Omega_6$ ($(\alpha,\beta)=(0.5, 0.8)$; $M$ unstated in paper; clearly label inferred single 20-node block vs stated exact sphere).

---

## Phase 5: Final Verification, Automated Tests & Reporting

- [ ] **5.1 Automated Verification Suite (`tests/`):** Pytest suite covering all Phase 1 unit tests (with realistic double-precision tolerances from items 1.1–1.2) plus regression checks on coarse-grid versions of Tests 1–4.
- [ ] **5.2 Quantitative Parity Report (`reports/`):** Side-by-side comparison tables for Tables 3–14 showing paper values, reproduced values, relative differences, CO values, Newton iteration counts, and status of every unresolved item in [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md). Promote 2D rectangular cases to "reproduced" **only after** independent reruns pass.
- [ ] **5.3 Visual Parity Review:** Visually inspect all 16 generated figures in `figures/` side-by-side against `paper.pdf` for axis bounds, ticks, titles, colorbars, and qualitative features.
- [ ] **5.4 Reproducibility Packaging:** Export raw numerical tables to `results/` (CSV/JSON), record Python/package versions and CPU specs, and ensure end-to-end single-command regeneration.
