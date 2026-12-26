# Independent Paper Errata and Reproducibility Findings Register

**Target Publication:**
A. Ghoreyshi, M. Abbaszadeh, and M. Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* *Engineering Analysis with Boundary Elements*, vol. 194, article 107117, pp. 1–24, 2027. DOI: `10.1016/j.enganabound.2026.107117`.

**Document Scope and Scientific Governance Notice:**
This register is the product of an independent clean-room mathematical, algorithmic, and computational audit of the published PDF (`paper.pdf`, 24 pages, SHA-256 `8769238BBAF22296B391D139664D4DF8E33FE071BC1C32BBB1B2F7D580C53E75`) against a verified Python reproduction (`fractional_cable` v0.1.0). The original `paper.pdf` and all six baseline specification documents in [`research/`](../research/) were preserved unmodified. None of the proposed clarifications or corrections below represent errata issued by the paper's authors; rather, they constitute independently derived findings, numerical evidence, and proposed resolutions established during reproduction. Assumptions or calibrated conventions are never elevated to confirmed errors without independent mathematical proof or decisive computational contradiction.

---

## 1. Classification Taxonomy and Summary Matrix

Every finding in Sections 3–7 is assigned one of the seven mandated classifications:

- `CONFIRMED MATHEMATICAL ERROR`
- `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`
- `INTERNAL INCONSISTENCY`
- `AMBIGUOUS NUMERICAL CONVENTION`
- `MISSING IMPLEMENTATION INFORMATION`
- `REPRODUCIBILITY LIMITATION`
- `UNRESOLVED QUESTION`

| Issue ID | Area | Location in `paper.pdf` | Short Title | Classification | Status |
| :--- | :---: | :--- | :--- | :--- | :---: |
| **ERR-A01** | A | p. 2 Eq. (1.1); p. 7 Eqs. (4.1)–(4.3), (4.8); pp. 9–15, 18–19 | Sign/placement contradiction in nonlinear reaction $\Phi(v)$ vs. printed manufactured forcing $f$ | `INTERNAL INCONSISTENCY` | Confirmed |
| **ERR-A02** | A | p. 13 §5.3.1; p. 15 Remark 5.1; p. 18 Test 3 | Omission of Test 3's quadratic reaction $\Phi(v)=v^2-v$ in analytical verification remarks | `INTERNAL INCONSISTENCY` | Confirmed |
| **ERR-A03** | A | p. 18 Sec. 6 Test 3 | Forcing function $f$ mislabeled as "nonlinearity" and printed with 3D argument $f(x,y,z,t)$ on 2D domains | `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR` | Confirmed |
| **ERR-A04** | A | p. 2 Eq. (1.1); p. 7 Eq. (4.1) | Domain vs. closure notation for PDE collocation and homogeneous Dirichlet boundary conditions | `AMBIGUOUS NUMERICAL CONVENTION` | Ambiguous |
| **ERR-B01** | B | p. 8 Sec. 4.1 (unnumbered CN eq.); p. 10 Algorithm 1; p. 16 Table 3 | Undefined $V^{1/2}$, half-weight WSGD scaling, and linear-vs-nonlinear contradiction in first time step ($n=1$) | `INTERNAL INCONSISTENCY` | Confirmed (calibration) / Ambiguous (exact author code) |
| **ERR-B02** | B | pp. 10–12 Lemma 4, Theorem 2 Eqs. (5.8)–(5.15), Corollary 1 | Missing factors, unabsorbed Grönwall index $j=n$, dropped $\|\mathbf{V}^1\|_H^2$, and $C_R$ definition conflict in stability proof | `CONFIRMED MATHEMATICAL ERROR` | Confirmed |
| **ERR-B03** | B | p. 13 Theorem 3 Eq. (5.35) | Omission of WSGD quadrature error on projection defect $z^n$ and Galerkin orthogonality applied to collocation $\Delta^{(2)}$ | `CONFIRMED MATHEMATICAL ERROR` | Confirmed |
| **ERR-B04** | B | p. 7 Eqs. (4.2)–(4.8); p. 16 Table 4 | Coupled $N=M$ refinement masking temporal $\mathcal{O}(\tau^2)$ vs. spectral spatial rates and unexplained $\mathrm{CO}>2$ | `AMBIGUOUS NUMERICAL CONVENTION` | Confirmed |
| **ERR-C01** | C | p. 8 Sec. 4.1 (unnumbered $\Delta^{(2)}$ eq.) vs. p. 4 Def. 2.1 | Omitted physical interval scaling $(2/(b_k-a_k))^2$ and identity matrix dimension $I_{M_k}$ vs. $I_{M_k+1}$ | `CONFIRMED MATHEMATICAL ERROR` | Confirmed |
| **ERR-C02** | C | p. 8 Sec. 4.1 Proposition 1 | False symmetry claim for unweighted LGL collocation Laplacian $-\Delta^{(2)}$ | `CONFIRMED MATHEMATICAL ERROR` | Confirmed |
| **ERR-C03** | C | p. 4 Sec. 2 (below Def. 2.1) | Spectral trial space $\mathcal{P}(\omega_x)$ misstated as piecewise polynomials and garbled 3D space $\mathcal{P}(\lambda)$ | `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR` | Confirmed |
| **ERR-C04** | C | p. 6 Sec. 3.3 Eqs. (3.4)–(3.5) | Summation upper bound printed as $(M^2)$ for 3D mapped differentiation operators instead of $(M+1)^3$ | `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR` | Confirmed |
| **ERR-D01** | D | p. 6 Sec. 3.3 (bottom of left column) | False claim that 8-node (2D) and 20-node (3D) quadratic mappings provide $\mathcal{C}^1$ interface continuity | `CONFIRMED MATHEMATICAL ERROR` | Confirmed |
| **ERR-D02** | D | p. 5 Sec. 3.2 (above Eq. 3.3) | 20-node hexahedral reference block described as having "eight edges" (instead of 12) and missing $\zeta \in [-1,1]$ | `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR` | Confirmed |
| **ERR-D03** | D | pp. 6–7 Sec. 3.3–3.4; pp. 18–22 Tables 9–14 | Complete omission of block counts, seed coordinates, connectivity, and interface equations for $\Omega_1$–$\Omega_6$ | `MISSING IMPLEMENTATION INFORMATION` | Blocked |
| **ERR-D04** | D | p. 7 Sec. 3.4 & Fig. 4 vs. p. 22 Fig. 15 & Fig. 16 | $\Omega_5$ solid quarter-cylinder text vs. hollow quarter-annulus Fig. 15, and $\Omega_6$ single-block sphere distortion | `INTERNAL INCONSISTENCY` | Confirmed (contradiction) / Blocked (benchmark match) |
| **ERR-E01** | E | pp. 16–22 Tables 3–14 (esp. Tables 5, 6, 8) | Unspecified discrete "$\mathcal{L}^2$ error" norm and unresolved 3D rectangular benchmark discrepancy | `UNRESOLVED QUESTION` | Blocked |
| **ERR-E02** | E | p. 10 Algorithm 1 vs. p. 20 Sec. 6 | Conflicting Newton iteration cap $\mathcal{N}\in\{5,7,8,10\}$ and relative vs. absolute stopping criterion | `INTERNAL INCONSISTENCY` | Confirmed |
| **ERR-E03** | E | p. 21 Table 9; pp. 16, 17 Figs. 6, 8 | Single `CPU(s)` column under two $(\alpha,\beta)$ groups in Table 9 and hardware-dependent CPU plots | `REPRODUCIBILITY LIMITATION` | Confirmed |
| **ERR-E04** | E | pp. 15–22 Figs. 5–16 | Misdescribed density/error panel in Fig. 5 and omitted polynomial degrees $M$ and isovalues in Figs. 7, 8, 10, 15, 16 | `MISSING IMPLEMENTATION INFORMATION` | Confirmed |

---

## 2. Summary of Independently Verified Exact Mathematical Elements

Before cataloguing defects and omissions, independent analytical derivation and automated testing (`tests/test_manufactured.py`, `tests/test_bdf2_wsgd.py`, `tests/test_lgl_rectangular.py`, `tests/test_fbm_2d.py`, `tests/test_fbm_3d.py`) confirmed that the following components of `paper.pdf` are **mathematically sound as printed**:

1. **Linear Manufactured Forcing in Test 1 (2D & 3D, p. 14):** For $v = t^{2+(\alpha+\beta)/2} e^{x+y}$ ($\Delta v = 2v$, 2D) and $v = t^3 e^{x+y+z}$ ($\Delta v = 3v$, 3D) with $\Phi(v)=0$, using ${}_0^{RL}\mathcal{D}_t^{1-\gamma}(t^p) = \frac{\Gamma(p+1)}{\Gamma(p+\gamma)} t^{p+\gamma-1}$, both printed forcing formulas match $\partial_t v - {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v + {}_0^{RL}\mathcal{D}_t^{1-\beta} v$ identically to machine precision.
2. **Test 4 Three-Dimensional Laplacian and Fractional Gamma Factors (p. 19):** For $v(x,y,z,t) = t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)$, each second partial derivative satisfies $\partial_{xx}v = \partial_{yy}v = \partial_{zz}v = -\pi^2 v$, so $\Delta v = -3\pi^2 v$. With ${}_0^{RL}\mathcal{D}_t^{1-\gamma}(t^3) = \frac{\Gamma(4)}{\Gamma(3+\gamma)} t^{2+\gamma} = \frac{6}{\Gamma(3+\gamma)} t^{2+\gamma}$, the linear fractional terms are:
   $$-{}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v = -\frac{6}{\Gamma(3+\alpha)} t^{2+\alpha}(-3\pi^2 \sin\pi x \sin\pi y \sin\pi z) = +\frac{18\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha}\sin\pi x\sin\pi y\sin\pi z,$$
   $$+{}_0^{RL}\mathcal{D}_t^{1-\beta} v = +\frac{6}{\Gamma(3+\beta)} t^{2+\beta}\sin\pi x\sin\pi y\sin\pi z.$$
   Both coefficients ($18\pi^2/\Gamma(3+\alpha)$ and $6/\Gamma(3+\beta)$) and $\partial_t v = 3t^2 \sin\pi x\sin\pi y\sin\pi z$ in Test 4 (p. 19) are **exact**; the only discrepancy in Test 4 is the global $\pm\Phi(v)$ sign convention documented in **ERR-A01**.
3. **WSGD Shifted Grünwald Recurrence and Weights (Sec. 2, Eqs. 2.2–2.7, p. 3):** For shifts $(p,q)=(0,-1)$ and fractional order $\gamma = 1-\alpha \in (0,1)$ (or $1-\beta$), the recurrence $g_0^{(\gamma)}=1$, $g_k^{(\gamma)} = \left(1 - \frac{\gamma+1}{k}\right)g_{k-1}^{(\gamma)}$ and WSGD weights $w_0^{(\gamma)} = \frac{\gamma+2}{2}g_0^{(\gamma)}$, $w_k^{(\gamma)} = \frac{\gamma+2}{2}g_k^{(\gamma)} + \frac{-\gamma}{2}g_{k-1}^{(\gamma)}$ ($k\ge 1$) achieve clean $\mathcal{O}(\tau^2)$ accuracy on smooth functions vanishing at $t=0$ (`tests/test_bdf2_wsgd.py`).
4. **BDF2 Coefficients for $n \ge 2$ (Eq. 4.2, p. 7):** $\frac{3V^n - 4V^{n-1} + V^{n-2}}{2\tau}$ is standard, second-order accurate, and A-stable.
5. **1D LGL Differentiation Matrix (Eq. 2.11, p. 4; Sec. 3.3, p. 6):** $D_{ij} = \frac{L_M(\xi_i)}{L_M(\xi_j)(\xi_i-\xi_j)}$ ($i\ne j$), $D_{00} = -\frac{M(M+1)}{4}$, $D_{MM} = +\frac{M(M+1)}{4}$ (for ascending nodes $\xi_0=-1 < \dots < \xi_M=+1$; signs swap cleanly if descending order $\xi_0=+1 > \dots > \xi_M=-1$ is used, leaving $D^{(2)} = D^2$ invariant).
6. **2D 8-Node and 3D 20-Node Serendipity Shape Functions and 3D Cofactors (Eqs. 3.2, 3.3, p. 5; Sec. 3.3, p. 6):** Verified algebraically and numerically (`tests/test_fbm_2d.py`, `tests/test_fbm_3d.py`) to satisfy Kronecker delta $\varphi_i(\boldsymbol{\xi}_j) = \delta_{ij}$, partition of unity $\sum_i \varphi_i \equiv 1$, quadratic polynomial reproduction on $[-1,1]^d$, and exact cofactor identities $J\nabla_{\mathbf{x}}\xi_m = \mathbf{c}_m$.

### Domain Geometry Reproducibility Summary

| Domain | Paper Definition | Boundary Reproducible from Paper? | FBM Mesh / Seeds Reproducible from Paper? | Reproduction Status |
| :--- | :--- | :---: | :---: | :--- |
| $[0,1]^2$, $[0,\pi]^2$ | Exact intervals (Sec. 6, pp. 14–15) | Yes (exact) | Yes (single tensor-product LGL grid) | **Exact** (Tables 3, 4, 7 calibrated to $\le 3.31\times 10^{-5}$) |
| $[0,1]^3$, $[0,\pi]^3$ | Exact intervals (Sec. 6, pp. 14–15) | Yes (exact) | Yes (single tensor-product LGL grid) | **Geometry exact**, discrete norm **BLOCKED** (Tables 5, 6, 8) |
| $\Omega_1$ (2D trapezoid) | $0\le y\le 2$, $y/4 \le x \le 2 - y/4$ (p. 6, Fig. 2) | Yes (exact) | **No** (block count, split lines, coupling omitted) | `reconstructed_blocked` (Table 9) |
| $\Omega_2$ (2D curved quad) | $y\ge -1$, $y\le -\frac{4}{25}x+\frac{57}{50}$, $y^2/8+1\le x\le y^2/8+2$ (p. 6, Fig. 2) | Yes (exact quadratic arcs) | **No** (block count, arc mid-side seeds omitted) | `reconstructed_blocked` (Table 10) |
| $\Omega_3$ (2D L-shape) | $[0,1]^2 \setminus ([0,1/2)\times(1/2,1])$ (p. 7, Fig. 3) | Yes (exact) | **No** (3-block split & re-entrant coupling omitted) | `reconstructed_blocked` (Table 11) |
| $\Omega_4$ (2D annulus) | $1 \le x^2+y^2 \le 2$ (p. 7, Fig. 3) | Yes (exact circles; quadratic FBM approx.) | **No** (4- vs. 8-block split & arc seeds omitted) | `reconstructed_blocked` (Table 12) |
| $\Omega_5$ (3D cylinder) | Text/Fig. 4: $0\le x^2+y^2\le 1$ in $\mathbb{R}_+^3$; Fig. 15: hollow | **Contradictory** (solid vs. hollow) | **No** (block topology & seeds omitted) | `reconstructed_blocked` (Table 13; both variants built) |
| $\Omega_6$ (3D sphere) | $(x-\frac{1}{2})^2+(y-\frac{1}{2})^2+(z-\frac{1}{2})^2 \le \frac{1}{4}$ (p. 7, Fig. 4) | Yes (exact sphere; Fig. 16 distorted) | **No** (1-block vs. 7-block seeds omitted) | `reconstructed_blocked` (Table 14; both variants built) |

---

## 3. Area A: Governing Equation and Manufactured Solutions

### ERR-A01 — Nonlinear Reaction Sign Contradiction Between Governing PDE and Manufactured Forcing

- **Classification:** `INTERNAL INCONSISTENCY`
1. **Unique issue ID:** `ERR-A01`
2. **Exact location in the paper:** Page 2, Eq. (1.1); Page 7, Eqs. (4.1), (4.2), (4.3), and (4.8); Page 9, Theorem 1 Eq. (4.13) and Remark 4.1; Page 10, Lemma 5 Eq. (5.3), Remark 1, and Table 2; Page 11, Eq. (5.6); Page 13, §5.3.1; Page 15, Remark 5.1 and Test 2; Page 18, Test 3; Page 19, Test 4; Page 20, Table 7.
3. **What the paper actually states:**
   - Eqs. (4.1)–(4.3) and (4.8) write the PDE with $+\Phi(v)$ on the **right-hand side**:
     $$\frac{\partial v}{\partial t} = {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v - {}_0^{RL}\mathcal{D}_t^{1-\beta} v + \Phi(v) + f(\mathbf{x},t), \qquad \mathcal{L}[v] - \Phi(v) = f(\mathbf{x},t),$$
     where $\mathcal{L}[v] := \partial_t v - {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v + {}_0^{RL}\mathcal{D}_t^{1-\beta} v$. Section 5's one-sided monotonicity condition $\Phi'(s) \le 0$ (Lemma 5, Remark 1, Table 2 for $\Phi(v)=v-v^3$ and $\Phi(v)=-v^3$) likewise requires $+\Phi(v)$ on the RHS for dissipative stability.
   - However, in Section 6, the printed problem specifications state:
     - **Test 2 (p. 15):** $\Phi(v) = v^3 - v$, $v = t^{13/4}\cos(x)\cos(y)$ (and $t^{13/4}\cos x\cos y\cos z$), with printed forcing $f_{\text{paper}} = \mathcal{L}[v] + (v^3 - v) = \mathcal{L}[v] + \Phi(v)$.
     - **Test 3 (p. 18):** $\Phi(v) = v^2 - v$, $v = t^3\sin(\pi x)\sin(\pi y)$, with printed forcing $f_{\text{paper}} = \mathcal{L}[v] + (v^2 - v) = \mathcal{L}[v] + \Phi(v)$.
     - **Test 4 (p. 19):** $\Phi(v) = v^3$, $v = t^3\sin(\pi x)\sin(\pi y)\sin(\pi z)$, with printed forcing $f_{\text{paper}} = \mathcal{L}[v] + v^3 = \mathcal{L}[v] + \Phi(v)$.
   - Meanwhile, Remark 4.1 (p. 9), §5.3.1 (p. 13), and Remark 5.1 (p. 15) state that the numerical tests use $\Phi(v) = v - v^3$ and $\Phi(v) = -v^3$ (the exact negatives of the Section 6 definitions), and Theorem 1 Eq. (4.13) (p. 9) writes the Newton Jacobian increment with $-\tau \Phi'(V^{(s)})\delta V$ on the RHS (i.e., $+\tau \Phi'(V^{(s)})\delta V$ on the LHS).
4. **What appears to be wrong, ambiguous or missing:** Substituting the printed pairs $(\Phi(v), f_{\text{paper}})$ from Tests 2, 3, and 4 into the printed governing PDE Eq. (4.1) / discrete scheme Eq. (4.8) does **not** satisfy the PDE for the manufactured exact solution $v$, and furthermore destabilizes Test 2 ($\Phi'(v) = 3v^2 - 1 > 0$ for $|v| = 2^{13/4} \approx 9.5137$ at $t=2$).
5. **Independent mathematical or numerical reasoning:** Let $\mathcal{L}[v] = \partial_t v - {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v + {}_0^{RL}\mathcal{D}_t^{1-\beta} v$. Under Eq. (4.1), an exact manufactured solution must satisfy $f_{\text{cons}} = \mathcal{L}[v] - \Phi(v)$. Because the paper prints $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$, substituting $(v, \Phi(v), f_{\text{paper}})$ into Eq. (4.1) leaves a non-vanishing continuous residual:
   $$\mathcal{R}_{\text{cont}}(\mathbf{x}, t) := \mathcal{L}[v] - \Phi(v) - f_{\text{paper}}(\mathbf{x}, t) = -2\Phi(v(\mathbf{x}, t)) \not\equiv 0.$$
   Conversely, placing $+\Phi(v)$ on the **left-hand side** ($\mathcal{L}[v] + \Phi(v) = f_{\text{paper}}$)—which is algebraically identical to keeping Eq. (4.1) with $\Phi_{\text{eff}}(v) = -\Phi_{\text{test}}(v)$ as described in Remark 4.1, §5.3.1, Remark 5.1, and Eq. (4.13)—yields $\mathcal{R}_{\text{cont}} \equiv 0$ and restores $\Phi_{\text{eff}}'(v) \le 0$ for large $|v|$ in Tests 2 and 4.
6. **Supporting computational evidence:**
   - Direct residual evaluation via `eval_continuous_residual` (`tests/test_manufactured.py` and live audit `audit_summary.json`):
     - Under `lhs_phi` ($\mathcal{L}[v] + \Phi(v) = f_{\text{paper}}$): $\|\mathcal{R}_{\text{cont}}\|_\infty = 0.0$ across Tests 2, 3, and 4.
     - Under `rhs_phi_printed` ($\mathcal{L}[v] - \Phi(v) = f_{\text{paper}}$): $\|\mathcal{R}_{\text{cont}}\|_\infty = 1703.13$ on Test 2 at $t=2$ ($M=20$), $3.998$ on Test 3 ($\Omega_1$), $1.292$ on Test 4 ($\Omega_5$ hollow), and $2.000$ on Test 4 ($\Omega_6$).
   - Direct PDE solver comparison on **Table 7** (`T2_2D_T7_a03_b03`, $\alpha=\beta=0.3$, $[0,\pi]^2$, $T=2$, $M=N=20$, published benchmark `9.8295e-4`):
     - `lhs_phi` (`+Phi` on LHS with $f_{\text{paper}}$): RMS error $= 9.829515\times 10^{-4}$ (**relative difference $1.51\times 10^{-6}$ vs. Table 7**; all 12 rows of Table 7 match to $\le 3.31\times 10^{-5}$).
     - `rhs_phi_printed` (`+Phi` on RHS with $f_{\text{paper}}$): RMS error blows up to $3.5290\times 10^{2}$ (`diagnostics_summary.csv`).
     - `rhs_phi_consistent` (`+Phi` on RHS with $f_{\text{cons}} = \mathcal{L}[v]-\Phi(v)$): RMS error $= 3.3143\times 10^{-1}$ due to anti-dissipative reaction growth $+v^3$ on $[0,2]$.
7. **Relevant implementation file and function:** [`src/fractional_cable/manufactured.py`](../src/fractional_cable/manufactured.py) (`get_problem_spec`, `eval_forcing`, `eval_continuous_residual`) and [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`_run_newton_step_prepared`, `solve_fractional_cable`).
8. **How the implementation handled the issue:** Parameterized `ForcingConvention` (`"lhs_phi"`, `"rhs_phi_printed"`, `"rhs_phi_consistent"`). Calibrated `lhs_phi` against Table 7, used `lhs_phi` for primary runs (`results/paper_tables_summary.csv`), and executed both `rhs_phi_printed` and `rhs_phi_consistent` in the diagnostic ablation suite (`results/diagnostics_summary.csv`, `figures/FigS3_forcing_diagnostics.png`).
9. **Status:** **Confirmed** (`INTERNAL INCONSISTENCY`, resolved via calibrated equivalence with Table 7).
10. **Proposed clarification or correction:** Either (a) keep Eq. (4.1) as $\partial_t v = {}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v - {}_0^{RL}\mathcal{D}_t^{1-\beta} v + \Phi(v) + f$ and define $\Phi(v) = v - v^3$ (Test 2), $\Phi(v) = v - v^2$ (Test 3), and $\Phi(v) = -v^3$ (Test 4) consistently with Remark 4.1 and Remark 5.1, or (b) write $-\Phi(v)$ on the RHS of Eqs. (4.1)–(4.8).

---

### ERR-A02 — Omission of Test 3's Quadratic Nonlinearity in Analytical Verification Remarks

- **Classification:** `INTERNAL INCONSISTENCY`
1. **Unique issue ID:** `ERR-A02`
2. **Exact location in the paper:** Page 13, Section 5.3.1 (*Verification of Assumptions for Test Problems*); Page 15, Remark 5.1; Page 18, Section 6, Test 3.
3. **What the paper actually states:** Section 5.3.1 (p. 13) writes: *"The numerical experiments in Section 6 consider two nonlinear source terms: (i) Allen–Cahn / FitzHugh–Nagumo type: $\Phi(v) = v - v^3$ (Test 2)... (ii) Pure cubic damping: $\Phi(v) = -v^3$ (Test 4)."* Remark 5.1 (p. 15) repeats that the numerical tests use $\Phi(v) = v - v^3$ and $\Phi(v) = -v^3$. Yet Section 6, Test 3 (p. 18, Tables 9–12, Figs. 11–14) uses the quadratic Fisher/KPP-type reaction $\Phi(v) = v^2 - v$ (or effectively $v - v^2$ under `lhs_phi`).
4. **What appears to be wrong, ambiguous or missing:** First, Test 3's quadratic nonlinearity is omitted from §5.3.1 and Remark 5.1. Second, unlike $-v^3$ and $v - v^3$, a quadratic polynomial $\pm(v^2 - v)$ does **not** satisfy global one-sided monotonicity $\Phi'(s) \le 0$ for all $s \in \mathbb{R}$ (since $\frac{d}{ds}(s - s^2) = 1 - 2s > 0$ for $s < 1/2$, and $\lim_{s\to -\infty}(s-s^2)s = +\infty$), so it only satisfies Lemma 5 after $L^\infty$ truncation $\Phi_R$ on a bounded solution range $[-R, R]$.
5. **Independent mathematical or numerical reasoning:** For $\Phi_{\text{eff}}(s) = s - s^2$, $\Phi_{\text{eff}}(s)s = s^2 - s^3$ is unbounded above as $s \to -\infty$, violating Eq. (5.3) ($\int_\Omega \Phi(v)v\,d\mathbf{x} \le -\nu_R\|v\|^2 + C_R|\Omega|$) globally unless restricted to $|s| \le R$. On Test 3's manufactured solution $v = t^3\sin(\pi x)\sin(\pi y) \in [-1, 1]$ for $t \in [0,1]$, truncation at $R = \max|v| + 1 = 2$ (as in Eq. 5.18) makes $\Phi_R$ globally Lipschitz with $L_R = \max_{|s|\le 2}|1 - 2s| = 5$.
6. **Supporting computational evidence:** Across all primary and diagnostic Test 3 runs on $\Omega_1$–$\Omega_4$ (`results/table_09.csv`–`table_12.csv`), the numerical solution remains bounded inside $[-1.01, 1.01]$ and Newton's method converges in 3–4 iterations per step to $\|\delta\|_\infty < 10^{-12}$.
7. **Relevant implementation file and function:** [`src/fractional_cable/manufactured.py`](../src/fractional_cable/manufactured.py) (`get_problem_spec("test3_2d")`).
8. **How the implementation handled the issue:** Implemented Test 3's quadratic reaction $\Phi(v) = v^2 - v$ ($\Phi'(v) = 2v - 1$) under the calibrated `lhs_phi` convention ($\mathcal{L}[v] + (v^2-v) = f_{\text{paper}}$).
9. **Status:** **Confirmed** (`INTERNAL INCONSISTENCY`).
10. **Proposed clarification or correction:** Expand §5.3.1 and Remark 5.1 to include case (iii) $\Phi_{\text{eff}}(v) = v - v^2$ (Test 3), noting explicitly that stability and error bounds for Test 3 rely on the truncated nonlinearity $\Phi_R$ of Section 5.3 rather than global cubic damping.

---

### ERR-A03 — Mislabeled Forcing Function and Spurious 3D Coordinate $z$ in 2D Test 3

- **Classification:** `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`
1. **Unique issue ID:** `ERR-A03`
2. **Exact location in the paper:** Page 18, Section 6, Test 3 (lines 3–6 of Test 3).
3. **What the paper actually states:** Test 3 is posed on the four **two-dimensional** domains $\Omega_1, \Omega_2, \Omega_3, \Omega_4 \subset \mathbb{R}^2$ with exact solution $v(x,y,t) = t^3\sin(\pi x)\sin(\pi y)$, yet the text states: *"and the corresponding nonlinearity is $f(x, y, z, t) = \left[3t^2 + \frac{12\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{6}{\Gamma(3+\beta)} t^{2+\beta}\right]\sin(\pi x)\sin(\pi y) + t^6\sin^2(\pi x)\sin^2(\pi y) - t^3\sin(\pi x)\sin(\pi y)$."*
4. **What appears to be wrong, ambiguous or missing:** Two typographical errors occur in one sentence: (a) $f$ is the inhomogeneous **source/forcing term**, not the "nonlinearity" ($\Phi(v)=v^2-v$ was already defined two lines earlier); and (b) $f(x,y,z,t)$ lists a 3D spatial variable $z$ even though the right-hand side and all Test 3 domains $\Omega_1$–$\Omega_4$ depend only on $(x,y) \in \mathbb{R}^2$.
5. **Independent mathematical or numerical reasoning:** For $v(x,y,t) = t^3\sin(\pi x)\sin(\pi y)$ in $\mathbb{R}^2$, $\Delta v = (\partial_{xx}+\partial_{yy})v = -2\pi^2 v$, so $-{}_0^{RL}\mathcal{D}_t^{1-\alpha}\Delta v = \frac{\Gamma(4)}{\Gamma(3+\alpha)}(2\pi^2)t^{2+\alpha}\sin(\pi x)\sin(\pi y) = \frac{12\pi^2}{\Gamma(3+\alpha)}t^{2+\alpha}\sin(\pi x)\sin(\pi y)$, confirming the RHS expression is purely 2D.
6. **Supporting computational evidence:** Verified analytically and in `tests/test_manufactured.py::test_manufactured_exact_residuals`.
7. **Relevant implementation file and function:** [`src/fractional_cable/manufactured.py`](../src/fractional_cable/manufactured.py) (`get_problem_spec("test3_2d")`).
8. **How the implementation handled the issue:** Evaluates Test 3 on 2D coordinates `(x, y)` of shape `(N, 2)` and treats $f(x,y,t)$ as the source term.
9. **Status:** **Confirmed** (`CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`).
10. **Proposed clarification or correction:** Replace *"and the corresponding nonlinearity is $f(x,y,z,t) = \dots$"* with *"and the corresponding source term is $f(x,y,t) = \dots$"*.

---

### ERR-A04 — Open Domain vs. Boundary Closure Notation in Strong Collocation Formulation

- **Classification:** `AMBIGUOUS NUMERICAL CONVENTION`
1. **Unique issue ID:** `ERR-A04`
2. **Exact location in the paper:** Page 2, Eq. (1.1); Page 7, Eq. (4.1); Page 8, Sec. 4.1; Page 14, Sec. 6 Tests 1–2.
3. **What the paper actually states:** Eq. (1.1) writes the PDE on $\Omega \times (0,T]$ with homogeneous Dirichlet condition $v(\mathbf{x},t)=0$ on $\partial\Omega \times (0,T]$, while Section 6 Tests 1 and 2 use non-homogeneous exact solutions ($t^2 e^{x+y}$, $t^3\cos x\cos y$) that are non-zero on $\partial\Omega$, stating that boundary conditions are obtained from the exact solution, and Eq. (4.8) writes the collocation matrix equation over the full node vector $V^n$ without explicitly writing row-replacement boundary projection.
4. **What appears to be wrong, ambiguous or missing:** LGL collocation includes boundary nodes ($\xi_0, \xi_M \in \{-1, +1\}$) in the global vector $V^n \in \mathbb{R}^{N_{\text{dof}}}$. The paper does not explicitly write the row-replacement operator substituting Dirichlet rows $V_i^n = g(\mathbf{x}_i, t_n)$ for $i \in \partial\Omega$ in Eq. (4.8), whereas Section 5 assumes $v|_{\partial\Omega}=0$ so boundary nodes vanish.
5. **Independent mathematical or numerical reasoning:** Strong spectral collocation enforces the PDE at interior LGL nodes $\mathbf{x}_i \in \Omega^\circ$ and enforces Dirichlet data $V_i^n = g(\mathbf{x}_i, t_n)$ at exterior boundary nodes $\mathbf{x}_i \in \partial\Omega$ (with Schur-complement elimination or identity row replacement). Note also that when $g(\mathbf{x}_i, t) \ne 0$, the discrete spatial Laplacian $\Delta^{(2)} V^{n-k}$ at interior nodes acts on the **known boundary values** $V_{\partial\Omega}^{n-k}$ inside the WSGD history sum!
6. **Supporting computational evidence:** Including full boundary values in $V^{n-k}$ before applying $\Delta^{(2)}$ inside the WSGD history sum and enforcing exact Dirichlet rows on $\partial\Omega$ reproduces all 36 rows of Tables 3, 4, and 7 (where $v|_{\partial\Omega} \ne 0$!) to $\le 3.31\times 10^{-5}$ (`tests/test_solver_2d_calibration.py`).
7. **Relevant implementation file and function:** [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`apply_dirichlet_and_interface_rows`, `solve_fractional_cable`).
8. **How the implementation handled the issue:** Retains full boundary-inclusive vectors $V^k \in \mathbb{R}^{N_{\text{dof}}}$ in the WSGD history, evaluates $\Delta^{(2)} V^k$ on the full vector, and enforces exact Dirichlet conditions on `spatial.boundary_mask` rows at every time step.
9. **Status:** **Ambiguous** in notation, **Confirmed** by non-homogeneous boundary calibration on Tables 3, 4, and 7.
10. **Proposed clarification or correction:** State explicitly in Section 4.1 that Eq. (4.8) holds at interior collocation points $\mathbf{x}_i \in \Omega \setminus \partial\Omega$, supplemented by $V_i^n = g(\mathbf{x}_i, t_n)$ on $\partial\Omega$ while retaining boundary values in $\Delta^{(2)} V^{n-k}$.

---

## 4. Area B: Temporal Discretization and Theoretical Analysis

### ERR-B01 — First Time Step ($n=1$) Discretization Contradiction and Undefined $V^{1/2}$

- **Classification:** `INTERNAL INCONSISTENCY`
1. **Unique issue ID:** `ERR-B01`
2. **Exact location in the paper:** Page 8, Section 4.1 (unnumbered equation immediately above Proposition 1); Page 10, Algorithm 1 (Lines 6–7); Page 11, Theorem 2 prose; Page 16, Table 3.
3. **What the paper actually states:**
   - Because BDF2 requires two prior levels ($V^{n-1}, V^{n-2}$), Section 4.1 (p. 8) introduces a separate $n=1$ formula: *"we employ a second-order Crank–Nicolson type discretization... Specifically, for $n=1$, we solve"*
     $$\frac{V^1 - V^0}{\tau} - \frac{1}{2}\tau^{\alpha-1}\sum_{k=0}^1 w_k^{(1-\alpha)}\Delta^{(2)}V^{1-k} + \frac{1}{2}\tau^{\beta-1}\sum_{k=0}^1 w_k^{(1-\beta)}V^{1-k} = \Phi(V^{1/2}) + f^{1/2}.$$
   - Conversely, Algorithm 1 on Page 10 (Lines 6–7) states:
     `6: // Step 1: First time level (n=1)`
     `7: Assemble and solve the linear system for V^1 using V^0.`
4. **What appears to be wrong, ambiguous or missing:** Three distinct contradictions/omissions arise:
   - **Undefined $V^{1/2}$ vs. Linear Step 1:** If $\Phi \ne 0$, $\Phi(V^{1/2})$ is undefined unless $V^{1/2} := \frac{1}{2}(V^0+V^1)$ (which makes Step 1 **nonlinear**, contradicting Algorithm 1 Line 7's "solve the linear system") or an explicit predictor is used.
   - **Spurious factor of $1/2$ on the WSGD sum at $t_1$ vs. midpoint:** The Riemann–Liouville WSGD sum $\tau^{\gamma-1}(w_0^{(\gamma)}V^1 + w_1^{(\gamma)}V^0)$ approximates $({}_0^{RL}\mathcal{D}_t^{1-\gamma} v)(t_1)$, **not** $2({}_0^{RL}\mathcal{D}_t^{1-\gamma} v)(t_{1/2})$. Multiplying the WSGD sum at $t_1$ by $1/2$ makes it approximate $\frac{1}{2}({}_0^{RL}\mathcal{D}_t^{1-\gamma} v)(t_1)$, which for $v(t)=t^p$ differs from $({}_0^{RL}\mathcal{D}_t^{1-\gamma} v)(t_{1/2}) = 2^{\gamma-p}({}_0^{RL}\mathcal{D}_t^{1-\gamma} v)(t_1)$ by an $\mathcal{O}(1)$ factor whenever $p+\gamma \ne 2$!
   - **Empirical mismatch against Table 3:** Even on **linear** Test 1 ($\Phi \equiv 0$, where $V^{1/2}$ plays no role), the printed half-weight formula fails to reproduce Table 3!
5. **Independent mathematical or numerical reasoning:** Let $v(x,y,t) = t^{2+(\alpha+\beta)/2} e^{x+y}$ (Test 1 2D, $p = 2 + (\alpha+\beta)/2 > 2$). At $t_1 = \tau$, $V^0 = 0$.
   - Under the paper's printed $n=1$ formula with $f^{1/2} = f(\mathbf{x}, \tau/2)$, the fractional terms have coefficient $\frac{1}{2}\tau^{\gamma-1}w_0^{(\gamma)} V^1$, whereas the exact midpoint fractional derivative of $t^p$ is $2^{\gamma-p} ({}_0^{RL}\mathcal{D}_t^{1-\gamma} t^p)|_{t=\tau}$.
   - Under a **full-weight backward-Euler / 1-step BDF1–WSGD starter at $t_1$** (evaluating $f^1$ at $t_1$, full WSGD weights $w_0^{(\gamma)}$ without the factor $1/2$, and $\Phi(V^0)$ explicitly so Step 1 is a **linear system** exactly as stated in Algorithm 1 Line 7):
     $$\left(\frac{1}{\tau}I - \tau^{\alpha-1}w_0^{(1-\alpha)}\Delta^{(2)} + \tau^{\beta-1}w_0^{(1-\beta)}I\right)V^1 = \frac{1}{\tau}V^0 \mp \Phi(V^0) + f^1 + \text{history}(V^0).$$
     Remarkably, a single $\mathcal{O}(\tau^2)$ local error at $n=1$ propagates into $n \ge 2$ BDF2 steps as $\mathcal{O}(\tau^2)$ global error, preserving global second-order convergence while keeping Step 1 strictly linear!
6. **Supporting computational evidence:** Live solver calibration on **Table 3** (`test1_2d`, $\alpha=\beta=0.5$, $[0,1]^2$, $T=1$, published $M=N=4$ error `3.5267e-3` and $M=N=8$ error `8.4949e-4`, `audit_summary.json`):
   - `printed_half_weight_cn_midpoint` ($f(\tau/2)$): $M=4$ RMS $= 1.507691\times 10^{-3}$ (**$57.2\%$ discrepancy** vs. `3.5267e-3`), $M=8$ RMS $= 4.703103\times 10^{-4}$ ($\mathrm{CO} = 1.6807$).
   - `printed_half_weight_cn_avg` ($\frac{1}{2}(f(0)+f(\tau))$): $M=4$ RMS $= 1.962927\times 10^{-3}$ (**$44.3\%$ discrepancy** vs. `3.5267e-3`), $M=8$ RMS $= 5.765037\times 10^{-4}$ ($\mathrm{CO} = 1.7676$).
   - `linear_full_weight` (full WSGD weight at $t_1$, linear in $V^1$ per Algorithm 1 Line 7): $M=4$ RMS $= 3.526692\times 10^{-3}$ (**relative difference $2.30\times 10^{-6}$**), $M=8$ RMS $= 8.494906\times 10^{-4}$ (**relative difference $6.95\times 10^{-7}$**). Across all 36 rows of Tables 3, 4, and 7, `linear_full_weight` matches every published error to $\le 3.31\times 10^{-5}$! (Note also that because $V^0 = 0$ and $\Phi(0)=0$ in Tests 2–4, `linear_full_weight` and `implicit_newton_full_weight` differ by $<1\%$ on Table 7, with `linear_full_weight` matching all 4 significant digits of Table 7.)
7. **Relevant implementation file and function:** [`src/fractional_cable/bdf2.py`](../src/fractional_cable/bdf2.py) (`build_step1_system`) and [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`solve_fractional_cable`).
8. **How the implementation handled the issue:** Implemented all four candidate starters (`linear_full_weight`, `implicit_newton_full_weight`, `printed_half_weight_cn_midpoint`, `printed_half_weight_cn_avg`), calibrated `linear_full_weight` against Tables 3, 4, and 7, and recorded comparative Step-1 ablations in `results/diagnostics_summary.csv`.
9. **Status:** **Confirmed** internal inconsistency between p. 8 formula, Algorithm 1 Line 7, and Table 3; exact author Step-1 implementation for $\Phi(V^0)\ne 0$ remains **Ambiguous** (since $V^0=0 \implies \Phi(V^0)=0$ in all paper tests).
10. **Proposed clarification or correction:** Replace the unnumbered p. 8 equation with the full-weight $t_1$ discretization used to generate Tables 3, 4, and 7 (or, if a true Crank–Nicolson step at $t_{1/2}$ is desired, average the full spatial/reaction operators $\frac{1}{2}(L V^1 + L V^0)$ and approximate ${}_0^{RL}\mathcal{D}_t^{1-\gamma}v|_{t_{1/2}}$ consistently rather than multiplying the $t_1$ WSGD sum by $1/2$).

---

### ERR-B02 — Algebraic and Indexing Errors in Discrete Grönwall Lemma 4, Stability Theorem 2, and Corollary 1

- **Classification:** `CONFIRMED MATHEMATICAL ERROR`
1. **Unique issue ID:** `ERR-B02`
2. **Exact location in the paper:** Page 10, Lemma 4 and Remark 1; Page 11, Theorem 2 Eqs. (5.8), (5.13), (5.14), (5.15); Pages 11–12, Corollary 1.
3. **What the paper actually states:**
   - **Lemma 4 (p. 10):** Assumes $v^n \le g^n + \sum_{j=1}^{\mathbf{n}} h_j v^j$ for $n \ge 1$ (without requiring $h_n < 1$) and concludes $v^n \le g^n + \sum_{j=1}^{n-1} g^j h_j \exp(\sum_{k=j+1}^{n-1} h_k)$.
   - **Theorem 2, Eq. (5.8) $\to$ Eq. (5.13) (p. 11):** Eq. (5.8) has $\frac{1}{2}\|\mathbf{V}^m\|_H^2$ on the LHS and $C_R\tau m|\Omega| + \frac{\tau}{2}\sum_{n=2}^m\|V^n\|^2 + \frac{\tau}{2}\sum_{n=2}^m\|f^n\|^2$ on the RHS. After bounding the fractional quadratic forms from below by $-C_{\text{frac}}\tau\sum_{n=0}^m(\|\nabla_h V^n\|^2 + \|V^n\|^2)$, Eq. (5.13) multiplies the LHS by 2 to write $\|\mathbf{V}^m\|_H^2$, **doubles** $C_R\tau m|\Omega| \to 2C_R\tau m|\Omega|$ and $\frac{\tau}{2}\sum \to \tau\sum$, **omits** the factor of 2 on $C_{\text{frac}}$, and **drops** the $n=1$ start-up contributions despite mentioning "separate treatment of $n=0,1$" in prose.
   - **Theorem 2, Eq. (5.14) $\to$ Eq. (5.15) (p. 11):** Sets $\nu_R = 0$ on line 1 of p. 11, then defines $C_4 = 2\nu_R + 1$ in Eq. (5.14) (which has the wrong sign relative to $-\nu_R\|v\|^2$ on the RHS of Eq. 5.3!), sums up to $n=m$ on the RHS without requiring $C_4\tau < 1$, and **drops $\|\mathbf{V}^1\|_H^2$** completely when passing from Eq. (5.14) to Eq. (5.15).
   - **Corollary 1 (pp. 11–12):** States $C_R = R^4|\Omega|$ (for $\Phi(v)=v-v^3$) and $C_R = R^3|\Omega|$ (for $\Phi(v)=-v^3$), directly contradicting Remark 1 (p. 10, $C_R = R^4$) and Lemma 5 Eq. (5.3) ($\int_\Omega\Phi(v)v\,d\mathbf{x} \le -\nu_R\|v\|^2 + C_R|\Omega|$, where $|\Omega|$ already multiplies $C_R$!).
4. **What appears to be wrong, ambiguous or missing:** If $j=n$ is included in Lemma 4 ($v^n \le g^n + \sum_{j=1}^n h_j v^j$), then for $h_n = 1$ and $g^n > 0$ the inequality $v^n \le g^n + v^n$ places **no upper bound whatsoever** on $v^n$! Standard implicit discrete Grönwall requires either summing up to $n-1$ or requiring $h_n \le 1-\delta < 1$ (i.e., $\tau < 1/C_4$) and dividing by $(1 - h_n)$. Dropping $\|\mathbf{V}^1\|_H^2$ from Eq. (5.15) also omits the initial-step norm from the stability constant, and $C_R = R^4|\Omega|$ double-counts $|\Omega|$ in Eq. (5.3).
5. **Independent mathematical or numerical reasoning:** In Eq. (5.14), moving the $n=m$ term $C_4\tau\|\mathbf{V}^m\|_H^2$ to the LHS gives $(1 - C_4\tau)\|\mathbf{V}^m\|_H^2 \le \|\mathbf{V}^1\|_H^2 + 2C_R|\Omega|T + \tau\sum_{n=2}^m\|f^n\|^2 + C_4\tau\sum_{n=2}^{m-1}\|\mathbf{V}^n\|_H^2$. Under the step-size restriction $C_4\tau \le \frac{1}{2}$, dividing by $(1-C_4\tau) \ge \frac{1}{2}$ restores a valid explicit sum up to $m-1$ to which Lemma 4 applies, retaining $2\|\mathbf{V}^1\|_H^2$ in Eq. (5.15).
6. **Supporting computational evidence:** Numerical time-stepping across all 305 runs (`results/`) is unconditionally stable in practice for $\tau \le 0.4$, confirming that the underlying BDF2–WSGD scheme is stable even though the printed proof steps in Eqs. (5.13)–(5.15) contain algebraic slips.
7. **Relevant implementation file and function:** Theoretical audit only (no solver defect; documented in [`reports/paper_errata_and_reproducibility_findings.md`](paper_errata_and_reproducibility_findings.md)).
8. **How the implementation handled the issue:** No code modification required; stability was verified computationally across $\tau \in [0.005, 0.4]$ and $N \in [4, 400]$.
9. **Status:** **Confirmed** (`CONFIRMED MATHEMATICAL ERROR`).
10. **Proposed clarification or correction:** State Lemma 4 with upper sum index $n-1$ (or add hypothesis $h_n < 1$ with factor $(1-h_n)^{-1}$), retain $\|\mathbf{V}^1\|_H^2$ and $2C_{\text{frac}}$ in Eqs. (5.13)–(5.15), set $C_4 = \max(0, 1 - 2\nu_R) + 2C_{\text{frac}}$, and keep $C_R = R^4$ (dimensionless/pointwise density) in Corollary 1 to match Remark 1 and Eq. (5.3).

---

### ERR-B03 — Omitted WSGD Projection Truncation Error and Collocation-vs-Galerkin Mismatch in Theorem 3

- **Classification:** `CONFIRMED MATHEMATICAL ERROR`
1. **Unique issue ID:** `ERR-B03`
2. **Exact location in the paper:** Page 13, Section 5.3, Theorem 3 Proof, Eq. (5.35) and lines preceding it (referencing Ritz projection Eq. 5.17 on p. 12).
3. **What the paper actually states:** Splitting $v^n - V_R^n = z^n + e^n$ where $z^n = v^n - P_M v^n$ (with $P_M$ the $H_0^1$ Ritz projection satisfying $(\nabla(v - P_M v), \nabla\chi) = 0$, Eq. 5.17) and $e^n = P_M v^n - V_R^n$, Eq. (5.35) writes the error equation for $e^n$ with RHS defect terms:
   $$R_{\text{time}}^n - \frac{3z^n - 4z^{n-1} + z^{n-2}}{2\tau} - {}_0^{RL}\mathcal{D}_t^{1-\beta} z^n + \Phi_R(v^n) - \Phi_R(V_R^n).$$
4. **What appears to be wrong, ambiguous or missing:** Two mathematical steps in Eq. (5.35) are invalid as written:
   1. **Collocation $\Delta^{(2)}$ vs. Weak Ritz Projection:** Eq. (4.8) is a **strong pointwise LGL collocation** scheme involving $\Delta^{(2)}$, not a weak $H_0^1$ Galerkin variational form with exact integration. Even in weak form with LGL quadrature $(\cdot,\cdot)_M$, $(\nabla(v - P_M v), \nabla\chi) = 0$ holds in the **exact $L^2(\Omega)$ inner product**, not pointwise for $\Delta^{(2)}(v^{n-k} - P_M v^{n-k})$ (quadrature aliasing error $\mathcal{O}(M^{-s})$ appears unless $P_M$ is the discrete LGL elliptic projection!).
   2. **Discrete WSGD vs. Continuous ${}_0^{RL}\mathcal{D}_t^{1-\beta}$ on $z^n$:** Subtracting the discrete scheme for $P_M v^n$ from the continuous PDE produces the **discrete WSGD operator** $\tau^{\beta-1}\sum_{k=0}^n w_k^{(1-\beta)} z^{n-k}$, not the continuous operator ${}_0^{RL}\mathcal{D}_t^{1-\beta} z^n$; replacing one by the other silently drops the mixed space–time defect $\left({}_0^{RL}\mathcal{D}_t^{1-\beta} z^n - \tau^{\beta-1}\sum_{k=0}^n w_k^{(1-\beta)} z^{n-k}\right) = \mathcal{O}(\tau^2 M^{-s})$.
5. **Independent mathematical or numerical reasoning:** Defining $P_M$ as the **discrete collocation elliptic projection** satisfying $-\Delta^{(2)}(P_M v) = -I_M(\Delta v)$ on interior LGL nodes with $(P_M v)|_{\partial\Omega} = v|_{\partial\Omega}$ eliminates $\Delta^{(2)} z^{n-k}$ up to interpolation defect $I_M \Delta v - \Delta v$, and bounding $\tau^{\beta-1}\sum_{k=0}^n w_k^{(1-\beta)} z^{n-k}$ directly via $\ell^1$-boundedness of WSGD weights (or adding the $\mathcal{O}(\tau^2 \|z\|_{W^{2,\infty}_t})$ defect) makes the proof rigorous while preserving the final $\mathcal{O}(\tau^2 + M^{-s})$ convergence bound of Theorem 3.
6. **Supporting computational evidence:** Separate temporal-only (`results/convergence_temporal.csv`, slope $\approx 2.00$) and spatial-only (`results/convergence_spatial.csv`, spectral exponential decay down to the $\mathcal{O}(\tau^2)$ temporal floor) experiments confirm the asymptotic bound $\mathcal{O}(\tau^2 + M^{-s})$ holds numerically.
7. **Relevant implementation file and function:** Validated empirically via [`src/fractional_cable/experiments.py`](../src/fractional_cable/experiments.py) (`run_convergence_studies`) and [`figures/FigS1_temporal_convergence.png`](../figures/FigS1_temporal_convergence.png), [`figures/FigS2_spatial_convergence.png`](../figures/FigS2_spatial_convergence.png).
8. **How the implementation handled the issue:** No solver change needed; designed decoupled temporal-only and spatial-only studies (`configs/convergence_studies.json`) to test the two error components $\mathcal{O}(\tau^2)$ and $\mathcal{O}(M^{-s})$ independently.
9. **Status:** **Confirmed** (`CONFIRMED MATHEMATICAL ERROR` in proof derivation; asymptotic conclusion remains valid).
10. **Proposed clarification or correction:** Replace the continuous Ritz projection $P_M$ in Eq. (5.17) with the discrete LGL collocation elliptic projection (or include discrete quadrature consistency terms) and retain $\tau^{\beta-1}\sum_{k=0}^n w_k^{(1-\beta)} z^{n-k}$ in Eq. (5.35).

---

### ERR-B04 — Coupled $N = M$ Refinement Masking Spatial Spectral Accuracy and Unexplained $\mathrm{CO} > 2$ in Table 4

- **Classification:** `AMBIGUOUS NUMERICAL CONVENTION`
1. **Unique issue ID:** `ERR-B04`
2. **Exact location in the paper:** Page 12, Theorem 3 ($\mathcal{O}(\tau^2 + M^{1-s})$); Pages 15–22, Section 6, Tables 3–14 (specifically p. 16, Table 4).
3. **What the paper actually states:** Every convergence table in Section 6 (Tables 3–14) refines time steps $N$ and polynomial degree $M$ **simultaneously with $N = M$** ($\tau = T/M$), reporting a single convergence order $\mathrm{CO} = \log(E_1/E_2)/\log(M_2/M_1) \approx 2$. In Table 4 ($\alpha=0.1,\beta=0.3$ and $\alpha=0.4,\beta=0.8$), the reported convergence orders systematically exceed $2.0$ ($\mathrm{CO} \in [2.2142, 2.3682]$), without commentary.
4. **What appears to be wrong, ambiguous or missing:** Because all four manufactured solutions ($e^{x+y}$, $\cos x\cos y$, $\sin\pi x\sin\pi y$, $\sin\pi x\sin\pi y\sin\pi z$) are analytic in space, spatial error at $M \ge 8$ on rectangular domains is $\le 10^{-10}$, whereas temporal error at $N = M \le 40$ is $10^{-5}$–$10^{-3}$. Thus $N=M$ tables measure **almost purely temporal error** and cannot verify spectral spatial convergence! Conversely, the super-quadratic $\mathrm{CO} \approx 2.21\text{--}2.37$ in Table 4 is a pre-asymptotic cancellation between the BDF2 derivative error and the WSGD fractional error for specific $(\alpha,\beta)$ pairs (plus the $n=1$ starter transient), not true $>2$nd-order asymptotic convergence.
5. **Independent mathematical or numerical reasoning:** For Test 1 2D, $v(t) \propto t^p$ with fractional exponent $p = 2 + (\alpha+\beta)/2 \in (2, 3)$ (e.g., $p = 2.2$ for $(0.1, 0.3)$ and $p = 2.6$ for $(0.4, 0.8)$), so $\partial_{ttt} v(t) = p(p-1)(p-2)t^{p-3} \ne 0$ (and has a weak $t^{p-3}$ singularity at $t \to 0^+$). Over coarse grids $N \in \{4, 8, 16, 32\}$, pre-asymptotic cancellation between the BDF2 derivative truncation error, the WSGD fractional quadrature error, and the decaying $n=1$ starter error causes $\mathrm{CO}$ to transiently exceed $2.0$ before decaying back toward the asymptotic rate $2.00$ as $N \to \infty$.
6. **Supporting computational evidence:**
   - **Table 4 exact reproduction (`results/table_04.csv`):** For $(\alpha,\beta)=(0.1,0.3)$, our solver reproduces $\mathrm{CO} = 2.2616, 2.3134, 2.3621$ (paper: `2.2616, 2.3134, 2.3621`); for $(\alpha,\beta)=(0.4,0.8)$, $\mathrm{CO} = 2.3682, 2.2856, 2.2142$ (paper: `2.3682, 2.2856, 2.2142`, already decaying back toward $2.0$!).
   - **Decoupled studies (`results/convergence_temporal.csv`, `results/convergence_spatial.csv`):** Temporal-only refinement at fixed high $M$ yields clean asymptotic $\mathrm{CO} \to 2.00$ (`2.0363`, `1.9882`, `1.9876`, `2.0209`, `1.9729`), while spatial-only $p$-refinement at fixed small $\tau$ demonstrates rapid spectral exponential decay (local rates $5.8\text{--}15.5$) until hitting the $\mathcal{O}(\tau^2)$ floor.
7. **Relevant implementation file and function:** [`src/fractional_cable/experiments.py`](../src/fractional_cable/experiments.py) (`run_convergence_studies`) and [`configs/convergence_studies.json`](../configs/convergence_studies.json).
8. **How the implementation handled the issue:** Executed all published $N=M$ sweeps for direct comparison AND added 5 temporal-only + 5 spatial-only decoupled convergence studies (`FigS1`, `FigS2`).
9. **Status:** **Confirmed** (`AMBIGUOUS NUMERICAL CONVENTION`).
10. **Proposed clarification or correction:** Include separate temporal refinement tables (fixed large $M$, varying $N$) and spatial $p$-refinement tables (fixed small $\tau$, varying $M$), and note that $\mathrm{CO}>2$ in Table 4 reflects pre-asymptotic cancellation between BDF2, WSGD, and $n=1$ starter errors on $t^{2+(\alpha+\beta)/2}$ over coarse grids $N \le 32$.

---

## 5. Area C: Spatial Discretization

### ERR-C01 — Omitted Physical Scaling Factor and Identity Matrix Dimension Mismatch in Discrete Laplacian $\Delta^{(2)}$

- **Classification:** `CONFIRMED MATHEMATICAL ERROR`
1. **Unique issue ID:** `ERR-C01`
2. **Exact location in the paper:** Page 8, Section 4.1 (unnumbered display equation for $\Delta^{(2)}$) vs. Page 4, Definition 2.1 and Eq. (2.11).
3. **What the paper actually states:** On Page 4 (Def. 2.1, Eq. 2.11), $D^{(1)} \in \mathbb{R}^{(M+1)\times(M+1)}$ and $D^{(2)} = (D^{(1)})^2 \in \mathbb{R}^{(M+1)\times(M+1)}$ are defined on the **reference interval $[-1, 1]$**. On Page 8 (Sec. 4.1), for a physical box $[a,b]\times[c,d]\times[e,f]$, the paper writes:
   $$\Delta^{(2)} = D_x^{(2)} \otimes I_{M_y} \otimes I_{M_z} + I_{M_x} \otimes D_y^{(2)} \otimes I_{M_z} + I_{M_x} \otimes I_{M_y} \otimes D_z^{(2)}$$
   without defining $D_x^{(2)}$ relative to the reference $D^{(2)}$, and writing $I_{M_x}, I_{M_y}, I_{M_z}$ of order $M_k$ rather than $M_k + 1$.
4. **What appears to be wrong, ambiguous or missing:**
   1. **Missing affine Jacobian factor:** Under $x = \frac{a_k+b_k}{2} + \frac{b_k-a_k}{2}\xi$ ($\xi \in [-1,1]$), $\frac{\partial}{\partial x} = \frac{2}{b_k-a_k}\frac{\partial}{\partial\xi}$ and $\frac{\partial^2}{\partial x^2} = \left(\frac{2}{b_k-a_k}\right)^2 \frac{\partial^2}{\partial\xi^2}$. Using the unscaled reference matrix $D^{(2)}$ directly produces an operator wrong by a factor of $4$ on $[0,1]^d$ (since $(2/1)^2 = 4$) and $(2/\pi)^2 \approx 0.4053$ on $[0,\pi]^d$!
   2. **Dimension mismatch $M_k$ vs. $M_k+1$:** By Definition 2.1, degree $M_k$ uses $M_k+1$ LGL nodes, so identity factors in the Kronecker product must be $I_{M_k+1} \in \mathbb{R}^{(M_k+1)\times(M_k+1)}$, not $I_{M_k}$.
5. **Independent mathematical or numerical reasoning:** Let $h_k = (b_k - a_k)/2$ be the half-length of $[a_k, b_k]$. Then $D_{x_k}^{(1)} = h_k^{-1} D_{\xi}^{(1)}$ and $D_{x_k}^{(2)} = h_k^{-2} (D_{\xi}^{(1)})^2 \in \mathbb{R}^{(M_k+1)\times(M_k+1)}$. Only with $h_k^{-2}$ included does $D_{x_k}^{(2)} (x_k^2) = 2\mathbf{1}$ hold on $[a_k, b_k]$.
6. **Supporting computational evidence:** Verified in `tests/test_lgl_rectangular.py` (exact polynomial differentiation on $[0,1]^2$ and $[0,\pi]^3$) and confirmed against Tables 3, 4 (`[0,1]^2`, $h_k^{-2}=4$) and Table 7 (`[0,\pi]^2`, $h_k^{-2}=4/\pi^2$), all matching to $\le 3.31\times 10^{-5}$.
7. **Relevant implementation file and function:** [`src/fractional_cable/rectangular.py`](../src/fractional_cable/rectangular.py) (`build_rectangular_operator`, lines 104–110).
8. **How the implementation handled the issue:** Explicitly scales `d1_k = (2.0 / (b_k - a_k)) * d_ref`, `d2_k = d1_k @ d1_k`, and uses `eye(n_nodes)` with `n_nodes = M + 1` (plus optional `n_nodes_per_axis=M` diagnostic mode; see **ERR-E01**).
9. **Status:** **Confirmed** (`CONFIRMED MATHEMATICAL ERROR` / omitted scaling + index typo).
10. **Proposed clarification or correction:** Define $D_{x_k}^{(2)} := \left(\frac{2}{b_k-a_k}\right)^2 (D_{\xi, M_k}^{(1)})^2 \in \mathbb{R}^{(M_k+1)\times(M_k+1)}$ and replace $I_{M_x}, I_{M_y}, I_{M_z}$ by $I_{M_x+1}, I_{M_y+1}, I_{M_z+1}$.

---

### ERR-C02 — False Symmetry Claim for Strong Collocation Operator $-\Delta^{(2)}$ in Proposition 1

- **Classification:** `CONFIRMED MATHEMATICAL ERROR`
1. **Unique issue ID:** `ERR-C02`
2. **Exact location in the paper:** Page 8, Section 4.1, Proposition 1.
3. **What the paper actually states:** Proposition 1 states: *"Under homogeneous Dirichlet boundary conditions, the discrete operator $-\Delta^{(2)}$ restricted to interior LGL nodes is **symmetric** positive definite."*
4. **What appears to be wrong, ambiguous or missing:** While the weak spectral-element stiffness matrix $K_{ij} = \sum_k w_k D_{ki} D_{kj} = (D^T W D)_{ij}$ is symmetric positive definite, the **unweighted strong collocation matrix** $A = -(D^2)_{\text{int},\text{int}}$ is **not symmetric** in Euclidean $\mathbb{R}^{M-1}$ for any $M \ge 3$, because LGL quadrature weights $w_i$ are non-uniform! Instead, $W_{\text{int}} A$ is symmetric ($W_{\text{int}} A = (W_{\text{int}} A)^T$, i.e., $A$ is self-adjoint with respect to the weighted discrete LGL inner product $\langle u, v\rangle_W = u^T W_{\text{int}} v$, where exact integration by parts $(-\phi_j'', \phi_i)_{L^2} = (\phi_j', \phi_i')_{L^2}$ holds because $\phi_j'' \phi_i \in \mathbb{P}_{2M-2}$ is integrated **exactly** by $(M+1)$-point LGL quadrature!).
5. **Independent mathematical or numerical reasoning:** For $u, v \in \mathbb{P}_M([-1,1])$ vanishing at $\pm 1$, $(D^2 u)(\xi_i)$ equals $u''(\xi_i)$ plus at most a degree-$M$ aliasing term? Even simpler: $u \in \mathbb{P}_M \implies u'' \in \mathbb{P}_{M-2}$, so $D^2 u = u''$ **identically** at all nodes! Hence for any polynomials $u, v \in \mathbb{P}_M^0([-1,1])$, $\deg(u'' v) \le (M-2) + M = 2M - 2 \le 2M - 1$, which is integrated **exactly** by $(M+1)$-point LGL quadrature:
   $$v_{\text{int}}^T W_{\text{int}} (-D^2)_{\text{int},\text{int}} u_{\text{int}} = -\sum_{i=0}^M w_i v(\xi_i) u''(\xi_i) = -\int_{-1}^1 v(\xi)u''(\xi)\,d\xi = \int_{-1}^1 v'(\xi)u'(\xi)\,d\xi > 0.$$
   Therefore, $S := W_{\text{int}} A$ is symmetric positive definite! Consequently, $A = W_{\text{int}}^{-1} S$ is **similar** to the SPD matrix $W_{\text{int}}^{-1/2} S W_{\text{int}}^{-1/2}$ (so all eigenvalues of $A$ are real and strictly positive!), **and** for $M \ge 3$ where interior weights $w_1 \ne w_2$ are unequal, $A^T = S W_{\text{int}}^{-1} \ne W_{\text{int}}^{-1} S = A$ in the unweighted Euclidean norm!
6. **Supporting computational evidence:** Live computation (`audit_summary.json` and `tests/test_lgl_rectangular.py`) on $[0,1]$ and $[0,1]^2$:
   - $M=4$: $\|A_{1\text{D}} - A_{1\text{D}}^T\|_2 = 7.0711$ ($1.7678$ on $[-1,1]$), $\|A_{2\text{D}} - A_{2\text{D}}^T\|_2 = 14.1421$, $\lambda_{\min}(A_{1\text{D}}) = 9.8624 \approx \pi^2 > 0$, $\max|\operatorname{Im}\lambda| = 0$.
   - $M=6$: $\|A_{1\text{D}} - A_{1\text{D}}^T\|_2 = 31.6651$ ($7.9163$ on $[-1,1]$), $\|A_{2\text{D}} - A_{2\text{D}}^T\|_2 = 63.3302$, $\lambda_{\min}(A_{1\text{D}}) = 9.869601 > 0$, $\max|\operatorname{Im}\lambda| = 0$.
   - $M=8$: $\|A_{1\text{D}} - A_{1\text{D}}^T\|_2 = 91.2623$ ($22.8156$ on $[-1,1]$), $\|A_{2\text{D}} - A_{2\text{D}}^T\|_2 = 182.5246$, $\lambda_{\min}(A_{1\text{D}}) = 9.8696044 > 0$, while $\|W_{\text{int}}A - (W_{\text{int}}A)^T\|_2 < 10^{-13}$.
7. **Relevant implementation file and function:** [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`_prepare_linear_operator` uses general nonsymmetric LU via `scipy.linalg.lu_factor` / `scipy.sparse.linalg.splu`, never Cholesky!).
8. **How the implementation handled the issue:** Uses general nonsymmetric dense/sparse LU factorizations rather than assuming Euclidean symmetry.
9. **Status:** **Confirmed** (`CONFIRMED MATHEMATICAL ERROR`).
10. **Proposed clarification or correction:** Restate Proposition 1 as: *"Restricted to interior LGL nodes under homogeneous Dirichlet conditions, $-\Delta^{(2)}$ is **self-adjoint and positive definite with respect to the discrete LGL quadrature inner product $\langle \cdot, \cdot \rangle_W$** (i.e., $W_{\text{int}}(-\Delta_{\text{int}}^{(2)})$ is symmetric positive definite, and $-\Delta_{\text{int}}^{(2)}$ has strictly real positive eigenvalues), though $-\Delta_{\text{int}}^{(2)}$ itself is non-symmetric in the unweighted Euclidean inner product for $M \ge 3$."*

---

### ERR-C03 — Misstatement of Spectral Space $\mathcal{P}(\omega_x)$ as Piecewise Polynomials and Garbled 3D Space $\mathcal{P}(\lambda)$

- **Classification:** `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`
1. **Unique issue ID:** `ERR-C03`
2. **Exact location in the paper:** Page 4, Section 2 (*Legendre–Gauss–Lobatto spectral collocation*), lines immediately following Definition 2.1.
3. **What the paper actually states:** On Page 4, the paper writes: *"Let $\mathcal{P}(\omega_x)$ be the space of piecewise polynomials of degree at most $M_x$ on $\omega_x$..."* and then defines the 3D space $\mathcal{P}(\lambda)$ with garbled subscript/product notation instead of $\mathbb{P}_{M_x}(\omega_x) \otimes \mathbb{P}_{M_y}(\omega_y) \otimes \mathbb{P}_{M_z}(\omega_z)$.
4. **What appears to be wrong, ambiguous or missing:** Single-domain LGL spectral collocation on $\omega_x = [-1, 1]$ uses **global algebraic polynomials** $\mathbb{P}_{M_x}([-1,1])$ of degree $\le M_x$, not piecewise polynomials on subintervals of $\omega_x$ (which would be finite elements!). Piecewise polynomial structure only arises across multiple blocks in Section 3.
5. **Independent mathematical or numerical reasoning:** Lagrange basis functions $\ell_j(\xi) \in \mathbb{P}_{M_x}([-1,1])$ in Eq. (2.10) are global polynomials of degree $M_x$, which is why spectral collocation achieves $\mathcal{O}(M^{-s})$ spectral accuracy on smooth functions.
6. **Supporting computational evidence:** Confirmed by Eq. (2.10)–(2.11) and verified in `tests/test_lgl_rectangular.py`.
7. **Relevant implementation file and function:** [`src/fractional_cable/lgl.py`](../src/fractional_cable/lgl.py) (`lgl_nodes_weights`, `legendre_diff_matrix`).
8. **How the implementation handled the issue:** Implements standard global polynomial LGL collocation on each block $[-1,1]^d$.
9. **Status:** **Confirmed** (`CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`).
10. **Proposed clarification or correction:** Replace *"space of piecewise polynomials"* with *"space of algebraic polynomials $\mathbb{P}_{M_x}(\omega_x)$ of degree at most $M_x$"* and write the 3D tensor-product space as $\mathbb{P}_{M_x}(\omega_x)\otimes \mathbb{P}_{M_y}(\omega_y)\otimes \mathbb{P}_{M_z}(\omega_z)$.

---

### ERR-C04 — Incorrect Summation Upper Bound $(M^2)$ in 3D Mapped Differentiation Formulas

- **Classification:** `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`
1. **Unique issue ID:** `ERR-C04`
2. **Exact location in the paper:** Page 6, Section 3.3, Eqs. (3.4) and (3.5).
3. **What the paper actually states:** Section 3.3 introduces mapped differentiation for **both 2D and 3D** blocks (`m = 1, 2` or `1, 2, 3`) and writes in Eqs. (3.4) and (3.5):
   $$\mathbf{u}_x = \mathbf{B}_x \mathbf{u}, \qquad (\mathbf{u}_x)_i = \sum_{k=1}^{(M^2)} (\mathcal{B}_x)_{ik} u_k.$$
4. **What appears to be wrong, ambiguous or missing:** Even in 2D with degree $M$ along each axis, there are $(M+1)^2$ LGL collocation nodes per block (or $M^2$ only if $M$ denotes node count rather than degree, contradicting Def. 2.1!). More critically, in **3D** (which Section 3.3 explicitly covers right alongside 3D cofactors $J\nabla\xi, J\nabla\eta, J\nabla\zeta$!), a block has $(M+1)^3$ collocation nodes, never $M^2$.
5. **Independent mathematical or numerical reasoning:** By tensor-product construction on $[-1,1]^d$ ($d \in \{2, 3\}$) with $M_r + 1$ nodes along axis $r$, the block vector $\mathbf{u}$ has length $N_{\text{blk}} = \prod_{r=1}^d (M_r + 1)$ ($(M+1)^2$ in 2D, $(M+1)^3$ in 3D for isotropic degree $M$).
6. **Supporting computational evidence:** Verified in `tests/test_fbm_2d.py` (`(M+1)^2` block size) and `tests/test_fbm_3d.py` (`(M+1)^3` block size, exact linear/quadratic polynomial gradient and Laplacian reproduction on curvilinear 3D blocks).
7. **Relevant implementation file and function:** [`src/fractional_cable/fbm_2d.py`](../src/fractional_cable/fbm_2d.py) (`build_fbm_2d_single_block`) and [`src/fractional_cable/fbm_3d.py`](../src/fractional_cable/fbm_3d.py) (`build_fbm_3d_single_block`).
8. **How the implementation handled the issue:** Uses `n_dof_block = n_nodes ** dim` (`(M+1)^2` in 2D, $(M+1)^3$ in 3D).
9. **Status:** **Confirmed** (`CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`).
10. **Proposed clarification or correction:** Replace the upper summation limit $(M^2)$ in Eqs. (3.4)–(3.5) with $(M+1)^d$ (i.e., $(M_x+1)(M_y+1)$ in 2D and $(M_x+1)(M_y+1)(M_z+1)$ in 3D).

---

## 6. Area D: Finite Block Method and Domain Geometry

### ERR-D01 — False Claim That 8-Node (2D) and 20-Node (3D) Serendipity Mappings Provide $\mathcal{C}^1$ Interface Continuity

- **Classification:** `CONFIRMED MATHEMATICAL ERROR`
1. **Unique issue ID:** `ERR-D01`
2. **Exact location in the paper:** Page 6, Section 3.3, bottom of left column (final paragraph before mapped derivative formulas).
3. **What the paper actually states:** Direct visual inspection of `paper.pdf` Page 6, left column bottom, reads verbatim:
   > *"In this work, we use quadratic (8-node) mappings for 2D domains and 20-node mappings for 3D domains. These provide $\mathcal{C}^1$ continuity at block interfaces..."*
4. **What appears to be wrong, ambiguous or missing:** Standard 8-node quadrilateral and 20-node hexahedral serendipity mappings sharing seed points along an interface edge ($\eta_A = +1$ vs. $\eta_B = -1$) or face guarantee **only $\mathcal{C}^0$ positional continuity** ($\mathbf{x}^{(A)}(\xi, +1) = \mathbf{x}^{(B)}(\xi, -1)$), **not** $\mathcal{C}^1$ metric/Jacobian continuity ($\partial_\eta \mathbf{x}^{(A)} \ne \partial_\eta \mathbf{x}^{(B)}$ whenever adjacent blocks have unequal widths, angles, or kinks, as in L-shaped $\Omega_3$, trapezoidal $\Omega_1$, or multi-block cylinders/spheres!). Furthermore, collocation polynomials defined independently on adjacent blocks have no automatic $\mathcal{C}^0$ or $\mathcal{C}^1$ coupling unless algebraic interface conditions ($u^{(A)} = u^{(B)}$ and $\nabla u^{(A)}\cdot\mathbf{n} = \nabla u^{(B)}\cdot\mathbf{n}$) are explicitly imposed!
5. **Independent mathematical or numerical reasoning:** Consider two 1D/2D affine blocks $[0, h_1]$ and $[h_1, h_1 + h_2]$ with $h_1 \ne h_2$. On block 1, $\frac{\partial x}{\partial\xi} = \frac{h_1}{2}$; on block 2, $\frac{\partial x}{\partial\xi} = \frac{h_2}{2} \ne \frac{h_1}{2}$. Thus the mapping is $\mathcal{C}^0$ Lipschitz, **not** $\mathcal{C}^1$! Physical $\mathcal{C}^1$ flux continuity across $\Gamma_{AB}$ must be enforced explicitly in physical coordinates via $\nabla_{\mathbf{x}} V^{(A)}\cdot\mathbf{n}_{AB} - \nabla_{\mathbf{x}} V^{(B)}\cdot\mathbf{n}_{AB} = 0$ paired with $V^{(A)} - V^{(B)} = 0$ on duplicate interface nodes.
6. **Supporting computational evidence:** Tested directly in `tests/test_fbm_2d.py`, `tests/test_fbm_3d.py`, and `tests/test_solver_2d_calibration.py::test_multiblock_c0_value_normal_flux_and_corner_junction`: enforcing physical $C^0$ value + normal-derivative continuity across non-smoothly parameterized multi-block interfaces achieves machine-precision patch tests and clean $\mathcal{O}(\tau^2)$ PDE convergence across $\Omega_1$–$\Omega_6$.
7. **Relevant implementation file and function:** [`src/fractional_cable/fbm_2d.py`](../src/fractional_cable/fbm_2d.py), [`src/fractional_cable/fbm_3d.py`](../src/fractional_cable/fbm_3d.py), and [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`apply_dirichlet_and_interface_rows`).
8. **How the implementation handled the issue:** Allocates independent collocation DOFs per block, detects shared physical interface nodes, and enforces $V^{(A)} - V^{(B)} = 0$ (row on block B) and $(\nabla_{\mathbf{x}} V^{(A)} - \nabla_{\mathbf{x}} V^{(B)})\cdot\mathbf{n} = 0$ (row on block A, with cycle-free spanning-tree chains at $\ge 3$-block junctions).
9. **Status:** **Confirmed** (`CONFIRMED MATHEMATICAL ERROR`).
10. **Proposed clarification or correction:** Replace *"These provide $\mathcal{C}^1$ continuity at block interfaces"* with *"Sharing boundary seed nodes provides $\mathcal{C}^0$ geometric continuity across conforming block interfaces, while inter-block solution and normal-flux ($\mathcal{C}^1$) patching conditions $V^{(A)} = V^{(B)}$ and $\nabla V^{(A)}\cdot\mathbf{n} = \nabla V^{(B)}\cdot\mathbf{n}$ are enforced algebraically at interface collocation nodes."*

---

### ERR-D02 — 3D 20-Node Hexahedron Described as Having "Eight Edges" and Missing $\zeta \in [-1,1]$

- **Classification:** `CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`
1. **Unique issue ID:** `ERR-D02`
2. **Exact location in the paper:** Page 5, Section 3.2 (*3D Transformations*), first paragraph above Eq. (3.3).
3. **What the paper actually states:** Page 5 states: *"In 3D, a cubic block $-1 \le \xi, \eta \le 1$ is defined with twenty nodes and eight edges (Fig. 1, right)."*
4. **What appears to be wrong, ambiguous or missing:** A cube $[-1, 1]^3$ has **8 vertices (corners) and 12 edges** ($8 \text{ corners} + 12 \text{ mid-edge nodes} = 20 \text{ serendipity nodes}$, matching nodes $1\dots 8$ at corners and $9\dots 20$ on the 12 edges in Fig. 1 right and Eq. 3.3!). In addition, $-1 \le \xi, \eta \le 1$ omits the third reference coordinate $\zeta$ ($-1 \le \xi, \eta, \zeta \le 1$).
5. **Independent mathematical or numerical reasoning:** Euler's polyhedral formula $V - E + F = 2$ for a hexahedron with $V=8$ vertices and $F=6$ faces yields $E = V + F - 2 = 12$ edges. Placing one mid-side node per edge gives $8 + 12 = 20$ nodes.
6. **Supporting computational evidence:** Eq. (3.3) immediately below lists 8 corner shape functions ($i=1\dots 8$) and 12 mid-edge shape functions ($i=9\dots 20$), verified in `tests/test_fbm_3d.py` and rendered accurately in `figures/Fig01.png`.
7. **Relevant implementation file and function:** [`src/fractional_cable/fbm_3d.py`](../src/fractional_cable/fbm_3d.py) (`REFERENCE_SEEDS_3D`, `shape_functions_3d`) and [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) (`_render_fig01`).
8. **How the implementation handled the issue:** Uses the exact 20 seed nodes (`8 corners + 12 mid-edges`) on $[-1, 1]^3$.
9. **Status:** **Confirmed** (`CONFIRMED NOTATIONAL OR TYPOGRAPHICAL ERROR`).
10. **Proposed clarification or correction:** Replace *"-1 \le \xi, \eta \le 1 is defined with twenty nodes and eight edges"* with *"-1 \le \xi, \eta, \zeta \le 1 is defined with twenty nodes (eight corner vertices and twelve mid-edge nodes; Fig. 1, right)"*.

---

### ERR-D03 — Omission of Block Counts, Seed Coordinates, Connectivity, and Interface Conditions for $\Omega_1$–$\Omega_6$

- **Classification:** `MISSING IMPLEMENTATION INFORMATION`
1. **Unique issue ID:** `ERR-D03`
2. **Exact location in the paper:** Pages 6–7, Sections 3.3–3.4, Figs. 2–4; Pages 18–22, Section 6, Tests 3–4, Tables 9–14, Figs. 11–16.
3. **What the paper actually states:** Section 3.4 specifies only the **outer point-set inequalities** of $\Omega_1$–$\Omega_6$ (e.g., $\Omega_3 = [0,1]^2 \setminus ([0,1/2)\times(1/2,1])$, $\Omega_4 = \{1 \le x^2+y^2 \le 2\}$, $\Omega_6 = \{(x-\frac{1}{2})^2+(y-\frac{1}{2})^2+(z-\frac{1}{2})^2 \le \frac{1}{4}\}$). Nowhere in the 24-page paper are the number of blocks $N_B$, the 8-node / 20-node physical seed coordinates $\{\mathbf{x}_i^{(b)}\}$, block-to-block connectivity, or the discrete collocation interface equations specified.
4. **What appears to be wrong, ambiguous or missing:** Without $N_B$, seed coordinates, and interface equations, the discrete spatial operator $\Delta^{(2)}$ is **not uniquely determined** on any of $\Omega_1$–$\Omega_6$:
   - $\Omega_3$ (L-shape) cannot even be mapped smoothly by a single quadrilateral block without a $180^\circ$ corner Jacobian singularity; it requires at least 3 blocks, and interface coupling vs. exact internal data alters errors by $3\times$.
   - $\Omega_4$ (annulus) cannot be represented by a single non-periodic quadrilateral block without a slit cut, and quadratic 8-node arcs approximate circles with different geometric errors on 4-block ($90^\circ$/block) vs. 8-block ($45^\circ$/block) meshes.
   - $\Omega_1$ and $\Omega_2$ admit both 1-block and multi-block decompositions with measurably different discrete RMS errors.
5. **Independent mathematical or numerical reasoning:** Because 8-node / 20-node serendipity mappings are quadratic polynomials in $(\xi,\eta,\zeta)$, circular/spherical arcs ($\Omega_4, \Omega_5, \Omega_6$) are approximated rather than exact, so changing $N_B$ changes both the physical domain $\Omega_h$, the Jacobian determinants $|J|$, and the collocation node distribution!
6. **Supporting computational evidence:** Multi-topology diagnostic runs (`results/paper_tables_summary.csv` and `results/diagnostics_summary.csv`):
   - **$\Omega_1$ (Table 9, $M=32$, $(0.4,0.8)$):** 4-block RMS $= 2.6810\times 10^{-4}$, 1-block RMS $= 3.0087\times 10^{-4}$ (paper: `3.6144e-4`).
   - **$\Omega_2$ (Table 10, $M=32$, $(0.5,0.5)$):** 2-block RMS $= 2.8410\times 10^{-4}$, 1-block RMS $= 3.0191\times 10^{-4}$ (paper: `3.0461e-4`, within $0.89\%$ of 1-block and $6.7\%$ of 2-block!).
   - **$\Omega_3$ (Table 11, $M=32$, $(0.25,0.75)$):** True $C^0$+normal-flux 3-block FBM gives RMS $= 2.6627\times 10^{-4}$ vs. paper `9.0304e-5`, whereas `decoupled_exact_dirichlet` across internal cuts gives **$9.0351\times 10^{-5}$ ($0.052\%$ from Table 11!)**—strongly suggesting the paper's $\Omega_3$ run may have imposed exact analytical values or an undocumented interface treatment along block cuts!
   - **$\Omega_4$ (Table 12, $M=32$, $(0.5,0.25)$):** 8-block octant RMS $= 4.2900\times 10^{-5}$ ($2.8\%$ from paper `4.1717e-5`) and 4-block quadrant RMS $= 4.1580\times 10^{-5}$ ($0.33\%$ from paper `4.1717e-5`!).
7. **Relevant implementation file and function:** [`src/fractional_cable/fbm_2d.py`](../src/fractional_cable/fbm_2d.py) (`get_domain_2d_presets`), [`src/fractional_cable/fbm_3d.py`](../src/fractional_cable/fbm_3d.py) (`get_domain_3d_presets`), and [`configs/reconstructed_geometries.json`](../configs/reconstructed_geometries.json).
8. **How the implementation handled the issue:** Documented complete seed tables, block counts, and interface pairs in `configs/reconstructed_geometries.json`, tagged every $\Omega_1$–$\Omega_6$ preset `geometry_status = "reconstructed_blocked"` (`is_reconstructed = True`), and ran sensitivity comparisons across alternative block topologies.
9. **Status:** **Blocked** (`MISSING IMPLEMENTATION INFORMATION`).
10. **Proposed clarification or correction:** Publish a complete geometry table specifying block count $N_B$, seed coordinates $\mathbf{x}_1^{(b)},\dots,\mathbf{x}_{8\text{ or }20}^{(b)}$, and the algebraic interface equations used for $\Omega_1$–$\Omega_6$.

---

### ERR-D04 — $\Omega_5$ Text-vs-Figure Contradiction (Solid Quarter-Cylinder vs. Hollow Quarter-Annulus) and $\Omega_6$ Single-Block Sphere Distortion

- **Classification:** `INTERNAL INCONSISTENCY`
1. **Unique issue ID:** `ERR-D04`
2. **Exact location in the paper:** Page 7, Section 3.4 and Fig. 4 (left & right) vs. Page 22, Table 13, Fig. 15, Table 14, and Fig. 16.
3. **What the paper actually states:**
   - **$\Omega_5$:** Section 3.4 (p. 7) defines $\Omega_5 = \{(x,y,z) \in \mathbb{R}_+^3 \mid 0 \le x^2 + y^2 \le 1,\; 0 \le z \le 1\}$, and Fig. 4 (left, p. 7) depicts this **solid unit quarter-cylinder** in the first octant $[0,1]^3$. Yet Fig. 15 (right, p. 22, Test 4 on $\Omega_5$) renders a **hollow curved quarter-annular shell** extending past $x, y > 1$ up to $\approx 1.414 = \sqrt{2}$ with colorbar spanning **$[-0.8, +0.6]$**!
   - **$\Omega_6$:** Section 3.4 (p. 7) defines the sphere $\Omega_6 = \{(x-\frac{1}{2})^2 + (y-\frac{1}{2})^2 + (z-\frac{1}{2})^2 \le \frac{1}{4}\}$ (bounding box $[0, 1]^3$, exact volume $\frac{4}{3}\pi(\frac{1}{2})^3 = \frac{\pi}{6} \approx 0.523599$). Yet Fig. 16 (right, p. 22) displays a **rounded hexahedron** with 6 visible flat-ish faces and 12 rounded edges spanning only $[0.1, 0.9]^3$!
4. **What appears to be wrong, ambiguous or missing:**
   - **Mathematical proof of the $\Omega_5$ contradiction:** In Test 4 (p. 19), the exact solution at $t = 1$ is $v(x,y,z,1) = \sin(\pi x)\sin(\pi y)\sin(\pi z)$. On the stated solid quarter-cylinder $\Omega_5 \subset [0,1]^3$, every coordinate satisfies $0 \le x, y, z \le 1$, so $\sin(\pi x) \ge 0$, $\sin(\pi y) \ge 0$, $\sin(\pi z) \ge 0$, proving rigorously that:
     $$v(x,y,z,1) \ge 0 \quad \forall (x,y,z) \in \Omega_{5,\text{solid}}!$$
     Negative values down to $-0.8$ (as printed in Fig. 15 right!) are **mathematically impossible** unless $x > 1$ or $y > 1$ (where $\sin(\pi x) < 0$). On the extruded quarter-annulus $1 \le x^2 + y^2 \le 2$, $x, y \ge 0$, $z \in [0,1]$ (the 3D extrusion of $\Omega_4$!), coordinates reach $\sqrt{2} \approx 1.414$, where $\sin(\pi\sqrt{2}) \approx -0.964$, producing negative lobes on the two flat radial cuts $\theta=0$ and $\theta=\pi/2$ matching Fig. 15!
   - **$\Omega_6$ single-block radial projection distortion:** Mapping $[-1,1]^3$ to a sphere with a **single** 20-node serendipity block by radially projecting the 8 cube corners $(\pm 1,\pm 1,\pm 1) \mapsto (\frac{1}{2}\pm \frac{1}{2\sqrt{3}}, \dots)$ and 12 mid-edges $(\pm 1,\pm 1, 0) \mapsto (\frac{1}{2}\pm \frac{1}{2\sqrt{2}}, \dots)$ forces the 6 face centers (which have no serendipity seed node!) to bulge inward to $\frac{1}{2} \pm 0.4184$ (bounding box $[0.0816, 0.9184]^3$), losing **$21.84\%$** of the sphere's volume!
5. **Independent mathematical or numerical reasoning:**
   - Evaluating $\sum_i \varphi_i(0,0,\pm 1)\mathbf{x}_i$ on the single-block radially projected sphere gives $z_{\text{face}} = \frac{1}{2} \pm \left(\frac{1}{\sqrt{2}} - \frac{1}{2\sqrt{3}}\right) = 0.5 \pm 0.41843 = \{0.08157, 0.91843\}$, matching the visual $[0.1, 0.9]^3$ axis ticks of Fig. 16 right!
6. **Supporting computational evidence:** Live geometry & solver verification (`audit_summary.json`, `results/table_13.csv`, `results/table_14.csv`, `results/diagnostics_summary.csv`):
   - **$\Omega_5$ (`T4_3D_Omega5_T13_a02_b08`, $M=20$, Table 13 benchmark `1.2551e-4`):**
     - `omega5_solid_stated` (3-block solid quarter-cylinder): exact $v \in [0.0, 1.0]$ (numerical $V^N \in [-1.15\times 10^{-15}, 1.0029]$, `Fig15b_omega5_solid_stated.png`), RMS $= 9.0579\times 10^{-4}$ ($7.2\times$ larger than Table 13).
     - `omega5_hollow_fig15_inferred` (2-block hollow quarter-annulus $1 \le r^2 \le 2$): exact $v \in [-0.99999, +0.99999]$ (boundary range $[-0.86, +0.64]$, matching Fig. 15's $[-0.8, +0.6]$ colorbar in `Fig15.png`!), RMS $= 1.3009\times 10^{-4}$ (**within $3.65\%$ of Table 13's `1.2551e-4`!**).
   - **$\Omega_6$ (`T4_3D_Omega6_T14_a05_b08`, Table 14):**
     - `omega6_single_block_inferred`: volume $= 0.409264$ ($-21.84\%$ vs. $\pi/6 = 0.523599$), yet RMS at $M=20$ is $3.3090\times 10^{-4}$ (**within $0.203\%$ of Table 14's `3.3023e-4`!**; and see **ERR-E01** for the `nodes_M` diagnostic matching Table 14 at $M=5, 10$ to $<0.01\%$!).
     - `omega6_7block_cubed_sphere` (`Fig16b_omega6_7block_M10.png`): volume $= 0.520716$ ($-0.55\%$ vs. $\pi/6$), RMS at $M=10$ is $3.1567\times 10^{-3}$ vs. Table 14's `1.2265e-3`—confirming the authors used a single 20-node block in Table 14 and Fig. 16!
7. **Relevant implementation file and function:** [`src/fractional_cable/fbm_3d.py`](../src/fractional_cable/fbm_3d.py) (`get_domain_3d_presets`), [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) (`_render_3d_fbm_pair`), [`figures/Fig15.png`](../figures/Fig15.png), [`figures/Fig15b_omega5_solid_stated.png`](../figures/Fig15b_omega5_solid_stated.png), [`figures/Fig16.png`](../figures/Fig16.png), [`figures/Fig16b_omega6_7block_M10.png`](../figures/Fig16b_omega6_7block_M10.png).
8. **How the implementation handled the issue:** Built and solved **both** $\Omega_5$ geometries (hollow quarter-annulus for primary Table 13 / `Fig15`, stated solid quarter-cylinder in diagnostics / companion `Fig15b`) and **both** $\Omega_6$ topologies (single-block inferred for primary Table 14 / `Fig16`, 7-block cubed-sphere in diagnostics / companion `Fig16b`).
9. **Status:** **Confirmed** (`INTERNAL INCONSISTENCY` on $\Omega_5$ and geometric distortion on $\Omega_6$; exact seed coordinates remain `reconstructed_blocked`).
10. **Proposed clarification or correction:** Correct Section 3.4 and Fig. 4 to state $\Omega_5 = \{(x,y,z)\in\mathbb{R}_+^3 \mid 1 \le x^2+y^2 \le 2,\; 0 \le z \le 1\}$ if Table 13 and Fig. 15 were computed on the hollow quarter-annulus, and note explicitly that $\Omega_6$ in Table 14 / Fig. 16 uses a single 20-node serendipity block (or adopt a 7-block cubed-sphere decomposition to represent the true sphere volume $\pi/6$ accurately).

---

## 7. Area E: Numerical Experiments, Tables, and Figures

### ERR-E01 — Unspecified Discrete "$\mathcal{L}^2$ Error" Norm and Unresolved 3D Benchmark Offset (Tables 5, 6, 8)

- **Classification:** `UNRESOLVED QUESTION`
1. **Unique issue ID:** `ERR-E01`
2. **Exact location in the paper:** Pages 14–22, Section 6, Tables 3–14 (specifically 2D rectangular Tables 3, 4, 7 vs. 3D rectangular Tables 5, 6, 8 and 3D $\Omega_6$ Table 14).
3. **What the paper actually states:** Section 6 defines convergence order $\mathrm{CO}$ (p. 14) and reports a column titled `"L^2 error"` in Tables 3–14, without ever writing the discrete formula used to compute `"L^2 error"` from the nodal collocation vector $V^N - v(\cdot, T)$.
4. **What appears to be wrong, ambiguous or missing:** At least three distinct discrete norms are called "$L^2$ error" in spectral literature:
   1. **Plain nodal RMS:** $\|e\|_{\text{RMS}} = \left(\frac{1}{N_{\text{dof}}}\sum_{i=1}^{N_{\text{dof}}} |e_i|^2\right)^{1/2}$ (or interior-only RMS dividing by $N_{\text{int}}$ or $M^d$).
   2. **LGL quadrature $L^2(\Omega)$:** $\|e\|_{L^2_{\text{LGL}}} = \left(\sum_{i=1}^{N_{\text{dof}}} w_i |J_i| |e_i|^2\right)^{1/2}$.
   3. **Volume-normalized LGL $L^2$:** $\|e\|_{L^2_{\text{LGL}}} / \sqrt{|\Omega|}$.
   On **3D rectangular Tables 5, 6, and 8**, where the domains $[0,1]^3$ and $[0,\pi]^3$ have zero geometric ambiguity and spatial spectral error is $<10^{-10}$, the published errors differ systematically from plain nodal RMS (e.g., on Table 5 at $(\alpha,\beta)=(0.25,0.25)$ our RMS `8.5418e-4` is $17.6\%$ *smaller* than published `1.0370e-3`, whereas at $(\alpha,\beta)=(0.5,0.5)$ our RMS `1.7510e-3` is $59.9\%$ *larger* than published `1.0950e-3`!), and **none** of the standard norm candidates (`rms`, `l2_lgl`, `l2_area_normalized`, interior-only RMS, $(M+1)^{-3/2}$, $M^{-3/2}$) reproduces Tables 5, 6, and 8 uniformly!
5. **Independent mathematical or numerical reasoning:** At $M=N=10$ on Test 1 3D ($[0,1]^3$, $\alpha=\beta=0.5$, Table 5), the spatial collocation error of $e^{x+y+z}$ is $\sim 10^{-12}$, so the error vector $e_i$ at every interior point is completely determined by the temporal BDF2–WSGD ODE system. Changing the number of LGL nodes per axis from $M+1$ to $M$ (`nodes_M` diagnostic, i.e., polynomial degree $M-1$ with $M^3$ nodes) only alters the boundary-to-interior node ratio on smooth rectangular problems (`1.6931e-3` vs. `1.0950e-3` on Table 5), **yet** on curved 3D single-block $\Omega_6$ (`Table 14`, `T4_3D_Omega6_T14_a05_b08`, where coarse spatial error is non-negligible), `nodes_M` produces:
   - $M=5$ (`5^3=125` nodes): `rms = 4.229324e-03` vs. Table 14 `4.2293e-3` (**relative diff $5.58\times 10^{-6}$!**)
   - $M=10$ (`10^3=1000` nodes): `rms = 1.226510e-03` vs. Table 14 `1.2265e-3` (**relative diff $8.15\times 10^{-6}$!**)
   This empirical clue (`audit_summary.json`, `nodes_m_clue`) strongly suggests the authors' 3D scripts may have mixed node-count $M$ vs. degree $M$ AND used an additional undocumented 3D scaling or starter convention in Tables 5, 6, and 8! Because no single unforced convention reconciles Tables 5, 6, and 8 simultaneously without per-table tuning, exact benchmark matching on Tables 5, 6, and 8 must remain `BLOCKED`.
6. **Supporting computational evidence:**
   - **Tables 3, 4, 7 (36 rows):** Plain nodal RMS over $(M+1)^2$ nodes gives `max_rel_diff = 3.306e-05` (`audit_summary.json`).
   - **Tables 5, 6, 8 (36 rows):** Solver converges cleanly with asymptotic $\mathrm{CO}_{\text{RMS}} \to 1.90\text{--}2.01$ (`results/table_05.csv`, `table_06.csv`, `table_08.csv`), while `diagnostics_summary.csv` records `nodes_M`, `step1_cn_midpoint`, and `rhs_phi_*` probes.
7. **Relevant implementation file and function:** [`src/fractional_cable/metrics.py`](../src/fractional_cable/metrics.py) (`compute_error_metrics`) and [`src/fractional_cable/experiments.py`](../src/fractional_cable/experiments.py) (`run_paper_manifest`).
8. **How the implementation handled the issue:** Computes and exports all four well-defined metrics (`rms`, `l2_lgl`, `l2_area_normalized`, `linf`) for every run, uses `rms` as the calibrated 2D primary metric, and marks 3D benchmark comparisons `blocked_unresolved` rather than fabricating an unverified 3D normalization factor.
9. **Status:** **Blocked** (`UNRESOLVED QUESTION`).
10. **Proposed clarification or correction:** Explicitly state the discrete error formula (e.g., $\|e\|_{\ell^2_h} = N_{\text{dof}}^{-1/2}\|V^N - v^N\|_2$ vs. quadrature $\|e\|_{L^2_M}$) and clarify whether $M$ in 3D Tables 5, 6, 8, 13, and 14 denotes polynomial degree ($M+1$ nodes/axis) or node count ($M$ nodes/axis).

---

### ERR-E02 — Conflicting Newton Iteration Cap $\mathcal{N}$ and Relative vs. Absolute Stopping Criterion

- **Classification:** `INTERNAL INCONSISTENCY`
1. **Unique issue ID:** `ERR-E02`
2. **Exact location in the paper:** Page 10, Algorithm 1 (Input header and Line 18) vs. Page 20, Section 6 (text above Table 7 / Test 3–4 discussions).
3. **What the paper actually states:**
   - **Algorithm 1 (p. 10):** Lists `"Newton tolerance \varepsilon (e.g. 10^{-12}), max iterations \mathcal{N} (e.g. 10)"` and tests the **absolute** correction norm `if ||\delta V^{(s)}||_\infty < \varepsilon then break` on Line 18.
   - **Section 6 prose (p. 20):** States that Newton iteration stops at a **relative** correction threshold `< 10^{-12}` and cites conflicting iteration counts/caps ($\mathcal{N} = 5$, $7$, or $8$ across Test 2–4 descriptions).
4. **What appears to be wrong, ambiguous or missing:** The stopping norm (`inf_abs`: $\|\delta V\|_\infty < \varepsilon$ vs. `inf_rel`: $\|\delta V\|_\infty / \max(1,\|V\|_\infty) < \varepsilon$) and maximum iteration cap $\mathcal{N} \in \{5, 7, 8, 10\}$ are stated inconsistently between Algorithm 1 and Section 6.
5. **Independent mathematical or numerical reasoning:** Because Newton's method converges quadratically near the root ($\|\delta^{(s+1)}\| \sim C\|\delta^{(s)}\|^2$), once $\|\delta^{(s)}\|_\infty \lesssim 10^{-7}$, the next iterate reaches $\sim 10^{-14}$, satisfying both `inf_abs < 1e-12` and `inf_rel < 1e-12` in at most 1 extra iteration, provided $\mathcal{N}$ is not truncated prematurely! In our runs, Test 2 requires up to **6–7** Newton iterations on the coarsest time step ($\tau = 0.2$ or $0.4$), whereas Tests 3 and 4 require **3–4** iterations—explaining why Section 6 prose mentions $5$–$8$ iterations empirically while Algorithm 1 sets the cap $\mathcal{N}=10$.
6. **Supporting computational evidence:** Diagnostic runs (`results/diagnostics_summary.csv`, `newton_inf_rel`) confirm that `inf_abs` and `inf_rel` with `tol = 1e-12` and `max_iter = 10` yield identical converged solutions to $< 10^{-14}$ across all nonlinear tests (`newton_iters_max` $= 6$ in Table 7, $7$ in Table 8, $4$ in Tables 9–14).
7. **Relevant implementation file and function:** [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`_run_newton_step_prepared`) and [`src/fractional_cable/types.py`](../src/fractional_cable/types.py) (`SolverConfig`).
8. **How the implementation handled the issue:** Defaults to Algorithm 1's `newton_tol = 1e-12`, `newton_max_iter = 10`, `newton_norm = "inf_abs"`, while supporting `"inf_rel"` and verifying their equivalence in `diagnostics_summary.csv`.
9. **Status:** **Confirmed** (`INTERNAL INCONSISTENCY`, numerically benign at `tol = 1e-12` with $\mathcal{N}=10$).
10. **Proposed clarification or correction:** Distinguish clearly between the safety cap $\mathcal{N}_{\max} = 10$ (Algorithm 1) and the observed iteration count $3 \le s \le 7$ per step (Section 6), and standardize the stopping criterion to $\|\delta V^{(s)}\|_\infty \le \varepsilon (1 + \|V^{(s+1)}\|_\infty)$.

---

### ERR-E03 — Ambiguous Single `CPU(s)` Column in Table 9 and Hardware-Dependent Timing Plots

- **Classification:** `REPRODUCIBILITY LIMITATION`
1. **Unique issue ID:** `ERR-E03`
2. **Exact location in the paper:** Page 21, Table 9; Page 16, Fig. 6 (left); Page 17, Fig. 8 (left).
3. **What the paper actually states:** Unlike Tables 3–8 and 10–14 (which either print a `CPU(s)` column per $(\alpha,\beta)$ group or omit `CPU(s)`), Table 9 (p. 21, Test 3 on $\Omega_1$) prints two $(\alpha,\beta)$ parameter groups (`(0.2, 0.5)` and `(0.4, 0.8)`) side-by-side followed by a **single** trailing `CPU(s)` column (`1.1940e-2`, `7.8738e-3`, `5.6040e-2`, `1.2845`), without stating whether those times belong to `(0.2, 0.5)`, `(0.4, 0.8)`, their average, or their sum. Similarly, Figs. 6 (left) and 8 (left) plot `CPU(s)` wall times depending on the authors' hardware/MATLAB/compiler environment.
4. **What appears to be wrong, ambiguous or missing:** Wall-clock CPU times cannot be reproduced identically across different hardware/software stacks, and Table 9's single `CPU(s)` column lacks group attribution.
5. **Independent mathematical or numerical reasoning:** Asymptotic complexity per run scales with $N_{\text{dof}}^\gamma$ (LU factorization once per run for linear LHS + $O(N^2 N_{\text{dof}})$ WSGD history sum), which increases monotonically with $M=N$, matching the qualitative upward trend of Figs. 6 and 8.
6. **Supporting computational evidence:** Our solver records actual measured wall-clock `cpu_seconds` (`time.perf_counter()`) separately for **every** $(\alpha,\beta)$ run in `results/table_09.csv` and plots actual local measurements in `figures/Fig06.png` and `figures/Fig08.png` (explicitly labeled `[local hardware]`).
7. **Relevant implementation file and function:** [`src/fractional_cable/solver.py`](../src/fractional_cable/solver.py) (`solve_fractional_cable`) and [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) (`_render_fig06`, `_render_fig08`).
8. **How the implementation handled the issue:** Records genuine local wall-clock runtime per $(M, N, \alpha, \beta)$ row without hardcoding paper timings.
9. **Status:** **Confirmed** (`REPRODUCIBILITY LIMITATION`).
10. **Proposed clarification or correction:** Report `CPU(s)` separately for each $(\alpha,\beta)$ column in Table 9 (matching Tables 10–14) and document the CPU model, RAM, and software version in Section 6.

---

### ERR-E04 — Misdescribed Density/Error Plot in Fig. 5 and Omitted Resolutions $M$ / Isovalues in Figs. 7, 8, 10, 15, 16

- **Classification:** `MISSING IMPLEMENTATION INFORMATION`
1. **Unique issue ID:** `ERR-E04`
2. **Exact location in the paper:** Page 15, Section 6 prose vs. Page 16, Fig. 5 (right); Page 17, Figs. 7 and 8; Page 19, Fig. 10 (right); Page 22, Figs. 15 and 16.
3. **What the paper actually states:**
   - **Fig. 5 (pp. 15–16):** Section 6 prose on p. 15 states that Figs. 5 and 6 show *"convergence curve, solution density plot, CPU time, and 3D surface plot"*, whereas Fig. 5's caption and right panel actually plot **Absolute Error $|v - V^N|$** at $M=32$ (not solution density!).
   - **Figs. 7 & 8 (p. 17, Test 1 3D, $(\alpha,\beta)=(0.6,0.9)$):** Right panels show 3D scatter and boundary surface plots of $V^N$, omitting which $M \in \{5, 10, 15, 20\}$ from Table 6 was plotted.
   - **Fig. 10 (p. 19, Test 2 3D, $(\alpha,\beta)=(0.1,0.3)$):** Right panel plots $V^N$ at $T=2$, omitting which $M \in \{5, 10, 15, 20\}$ from Table 8 was plotted.
   - **Figs. 15 & 16 (p. 22, Test 4 3D on $\Omega_5$ and $\Omega_6$):** Left panels plot 3D **isosurfaces** of $V^N$ and right panels plot boundary surfaces, omitting **both** the polynomial degree $M \in \{5, 10, 15, 20\}$ AND the scalar isovalue $V^N = c$ (though axis/title annotations in the printed raster indicate $c \approx 9.245\times 10^{-2}$ in Fig. 15 and $c \approx 7.879\times 10^{-1}$ in Fig. 16!).
4. **What appears to be wrong, ambiguous or missing:** Without the resolution $M$ and isosurface level $c$, a reader cannot recreate Figs. 7, 8, 10, 15, and 16 from the text/captions alone, and following the p. 15 prose literally for Fig. 5 right would plot $V^N$ instead of $|v - V^N|$.
5. **Independent mathematical or numerical reasoning:** Visual grid-cell counting on the boundary facets of Figs. 8, 10, 15, and 16 ($\sim 20$ subdivisions per block edge) indicates the finest table resolution $M=20$ was plotted, and reading the printed subplot headers of Figs. 15 and 16 recovers the isovalues $9.245\times 10^{-2}$ and $7.879\times 10^{-1}$ (which lie cleanly inside $V^N \in [-0.864, 0.633]$ on $\Omega_5$ hollow and $V^N \in [0.197, 1.002]$ on $\Omega_6$, enclosing `6,304` and `1,344` marching-tetrahedra triangles at $M=20$, respectively).
6. **Supporting computational evidence:** Saved `.npz` fields at $M=5, 10, 15, 20$ and verified marching-tetrahedra extractions (`figures/figures_manifest_report.json` and `tests/test_figures_export.py`).
7. **Relevant implementation file and function:** [`src/fractional_cable/figures_export.py`](../src/fractional_cable/figures_export.py) (`FIGURE_SPECS`, `_render_fig05`, `_render_fig07`, `_render_fig08`, `_render_fig10`, `_render_3d_fbm_pair`, `marching_tetrahedra_isosurface`).
8. **How the implementation handled the issue:** Plots $|v - V^N|$ in `Fig05` right (matching Fig. 5's caption and colorbar), uses $M=20$ (with explicit title disclosure `M=20; unstated in paper`) for `Fig07`, `Fig08`, `Fig10`, `Fig15`, and `Fig16`, and records exact isovalues and triangle counts in `figures_manifest_report.json`.
9. **Status:** **Confirmed** (`MISSING IMPLEMENTATION INFORMATION` / prose slip on Fig. 5).
10. **Proposed clarification or correction:** Correct p. 15 prose from *"solution density plot"* to *"absolute error distribution plot"* for Fig. 5 (right), and state $M=20$ and the exact isovalues $V^N = 9.245\times 10^{-2}$ (Fig. 15) and $V^N = 7.879\times 10^{-1}$ (Fig. 16) in the figure captions.
