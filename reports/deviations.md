# Documented Deviations, Mathematical Inconsistencies, and Paper Typos

**Reference Paper:** A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *Eng. Anal. Bound. Elem.* **194** (2027) 107117 (`paper.pdf`)  
**Cross-Reference:** `research/equation_audit.md`, `research/unresolved_questions.md`, `research/reproduction_spec.md`

---

## 1. Critical & High-Severity Discrepancies Affecting Numerical Implementation

### DEV-01 [CRITICAL]: Sign / Placement of Nonlinear Reaction $\Phi(v)$ (Q1)
- **Paper Printed Equations:** Eqs. (4.1)–(4.3), (4.8) (pp. 6, 8) and Section 5 stability proofs (Lemma 5, Remark 1, Table 2, Eq. 5.6, pp. 10–12) place $+\Phi(v)$ on the **RHS**: $\mathcal{L}[v] = \Phi(v) + f$ and $\mathcal{A} V^n - \tau\Phi(V^n) = \mathcal{G}^{(n)}$.
- **Paper Printed Manufactured Forcing (Tests 2–4, pp. 15, 18–19):** Every $f_{\text{paper}}$ adds $+\Phi(v)$ to $\mathcal{L}[v]$, i.e. $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$. Substituting $f_{\text{paper}}$ into the printed RHS equation yields continuous residual **$-2\Phi(v) \ne 0$**.
- **Corroborating Internal Split:** Remark 4.1 (p. 9), §5.3.1 (p. 13), Remark 5.1 (p. 15), and Theorem 1 Eq. (4.13) analyze $\Phi_{\text{eff}}(v) = -\Phi_{\text{test}}(v)$ ($v - v^3$ for Test 2, $-v^3$ for Test 4). Literal RHS $\Phi$ violates Eq. (4.13) by $6.6\times\text{–}31\times$ (Table 7) and $12.4\times\text{–}49.4\times$ (Table 8) and diverges on Test 2 2D (RMS $\approx 26.01$ or $58.22$).
- **Implementation Policy (R3):** Default is calibrated `lhs_phi` ($\mathcal{A} V + \tau\Phi(V) = \mathcal{B}$ with $f_{\text{paper}}$); `rhs_phi_printed` and `rhs_phi_consistent` are retained as labelled diagnostics, and continuous residuals are evaluated and reported for both conventions.

### DEV-02 [HIGH]: First Time-Step ($n=1$) Crank–Nicolson Discrepancy (Q2)
- **Paper Printed Formula (p. 8, unnumbered):** Prints a half-weight Crank–Nicolson system with undefined $V^{1/2}$ and reused symbol $\mathcal{A}$, whereas Algorithm 1 (p. 10, Lines 6–7) describes Step 1 as a **linear** system solve.
- **Empirical Failure of Printed Formula:** Neither $f(\tau/2)$ ($1.5077\times 10^{-3}$) nor $\frac{1}{2}(f(0)+f(\tau))$ ($1.9629\times 10^{-3}$) reproduces Table 3 ($3.5267\times 10^{-3}$ at $M=4, \alpha=\beta=0.5$).
- **Implementation Policy:** Default for 2D rectangular domains is the calibrated inference `linear_full_weight` ($\Phi$ frozen at $V^0$): $(1+\tau^\beta w_0^{(1-\beta)})V^1 - \tau^\alpha w_0^{(1-\alpha)}\Delta^{(2)} V^1 = \tau f(t_1) - \tau\Phi(V^0)$ (authors' own code unconfirmed). Diagnostic options `implicit_newton_full_weight` ($0.17\%$ diff on Table 7 at $M=10$) and `printed_half_weight_cn_*` are retained explicitly labelled.

### DEV-03 [HIGH]: Missing Physical Domain Scaling and Dimension Notation in Rectangular $\Delta^{(2)}$ (Q3, Q4)
- **Paper Printed Formula (p. 8, Sec. 4):** Writes $\Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y}) + (I_{M_x} \otimes \mathbf{D}^2)$ (2D) and 3D analogue without domain scaling $\left(\frac{2}{b_k - a_k}\right)^2$, and writes $I_{M_x}, I_{M_y}, I_{M_z}$ despite Definition 2.1 defining $\mathbf{D}$ of size $(M+1)\times(M+1)$.
- **Implementation Policy:** Apply exact affine scaling $\mathbf{D}_k = \frac{2}{b_k - a_k}\mathbf{D}$ ($4\mathbf{D}^2$ on $[0,1]^d$, $(4/\pi^2)\mathbf{D}^2$ on $[0,\pi]^d$). Use `n_nodes_per_axis = degree + 1` ($M+1$) for calibrated 2D rectangular runs while allowing `n_nodes_per_axis = M` strictly for 3D/FBM diagnostic logging.

### DEV-04 [CRITICAL]: $\Omega_5$ Geometric Contradiction (Sec. 3.4 & Fig. 4 vs. Fig. 15) (Q7)
- **Paper Text & Fig. 4 (pp. 6–7):** Defines $\Omega_5$ as the **solid** quarter-cylinder $0 \le x^2 + y^2 \le 1$, $x, y \ge 0$, $0 \le z \le 1$, on which Test 4's $v = t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z) \in [0, 1]$ everywhere.
- **Fig. 15 Right (p. 21):** Renders a **hollow quarter-annular cylinder** ($1 \le x^2 + y^2 \le 2$, $x, y \ge 0$, $0 \le z \le 1$) with negative colorbar $[-0.8, +0.6]$.
- **Implementation Policy:** Exact paper reproduction of Table 13 / Fig. 15 is `BLOCKED`; Milestone 3 will implement and label both the stated solid quarter-cylinder and the Fig. 15 inferred hollow quarter-annulus separately under `reconstructed_blocked`.

---

## 2. Medium & Low-Severity Mathematical, Geometric, and Notational Deviations

### DEV-05 [MEDIUM]: Proposition 1 Symmetry Claim for $-\Delta^{(2)}$ (p. 8)
- **Paper Statement:** Asserts $-\Delta^{(2)}$ is symmetric positive definite under Dirichlet BCs.
- **Audit Finding:** Euclidean symmetry is **false** ($\|A - A^T\|_2 = 7.9163$, $\|A - A^T\|_F = 14.3358$ for 1D interior $-\mathbf{D}_{\text{int}}^2$ at $M=6$; $\|A_{2\text{D}} - A_{2\text{D}}^T\|_2 = 15.8325$). However, all eigenvalues are real and strictly positive and the symmetric part is positive definite ($\lambda_{\min} = 2.3781$ at $M=6$ in 1D), so the quadratic-form positivity conclusion survives on rectangles.

### DEV-06 [MEDIUM]: Section 3.3 Continuity Wording ($\mathcal{C}^1$ vs. $C^0$, p. 6)
- **Paper Statement (uncertain / garbled extraction on p. 6):** The continuity-order wording in Section 3.3 on p. 6 is garbled in text extraction and remains uncertain, visually resembling a claim of $\mathcal{C}^1$ continuity at block interfaces (see `research/equation_audit.md:233`).
- **Audit Finding:** Mathematically, quadratic 8-node and 20-node isoparametric serendipity mappings provide only **$C^0$ geometric continuity** across block interfaces; derivative/flux continuity must be enforced algebraically at interface nodes.

### DEV-07 [MEDIUM]: Newton Stopping Criterion, Max Iterations $\mathcal{N}$, and BC Imposition (Q9)
- **Stopping Criterion:** Algorithm 1 (p. 10, Line 17) checks absolute $\|\delta\|_\infty < \varepsilon$, whereas p. 20 (bottom right) describes $\|\delta\|_\infty < \varepsilon$ as the *"relative correction"*.
- **Max Iterations $\mathcal{N}$:** Conflicting values printed: $\mathcal{N} = 10$ (p. 15 Test 2 2D & p. 20 general), $\mathcal{N} = 7$ (p. 18 Test 2 3D), $\mathcal{N} = 8$ (p. 19 Test 3), $\mathcal{N} = 5$ (p. 20 Test 4).
- **Tolerance Wording:** Page 20 refers to *"the stricter tolerance $\varepsilon = 10^{-12}$"* even though $\varepsilon = 10^{-12}$ is already specified for every nonlinear test.
- **BC Placement:** Algorithm 1 places boundary-condition imposition outside the Newton loop without specifying boundary-row Jacobian modification ($\delta|_{\partial\Omega} = 0$). Our solver enforces Dirichlet and interface rows inside the residual/Jacobian system so Newton corrections vanish on Dirichlet boundaries.

### DEV-08 [MEDIUM]: Section 3 & Section 5 Notational Typos and Proof Slips
- **Section 2 (p. 4):** $\mathcal{P}(\omega_x)$ defined as piecewise polynomials on $[x_{j-1}, x_j]$ (inconsistent with global degree-$M$ spectral space per block); 3D polynomial space misprinted as $\mathcal{P}(\lambda)$ instead of $\mathcal{P}(\omega)$.
- **Section 3.2 (p. 5):** States 3D blocks have *"twenty nodes and eight edges"* (a hexahedron has 12 edges and 8 vertices); prints *"$-1 \le \xi, \eta \le 1$"* omitting $\zeta$.
- **Eqs. (3.4)–(3.5) (pp. 5–6):** $\mathcal{B}_{ik}$ indexed up to $(M^2)$ instead of $(M+1)^2$, and Eq. (3.5) reuses the 2D $(M^2)$ notation verbatim for 3D; Kronecker flattening order is unstated.
- **Notation Overload of $\Phi$:** $\Phi$ denotes the geometric block mapping in Sec. 3.3 / Lemma 7 / Thm. 3 and the nonlinear reaction in Secs. 4–6.
- **§5.3.1 (p. 13) & Remark 5.1 (p. 15):** List $\Phi(v) = v^3, v - v^3, v^3 - v$, omitting Test 3's quadratic $v^2 - v$ (or $v - v^2$).
- **Section 5 Proof Slips (pp. 10–13):** Lemma 4 discrete Grönwall includes $j = n$ in $\sum_{j=1}^n h_j v^j$; Eq. (5.8)$\to$(5.13) misses a factor of 2 on RHS terms; Eq. (5.14)$\to$(5.15) drops $\|V^1\|_H^2$; Corollary 1 clashes on $C_R = R^4|\Omega|$ vs $2R^4|\Omega|T$; Eq. (5.35) replaces discrete WSGD on $z^n$ with continuous RL derivative (proof algebra beyond Lemma 4 not independently re-verified).
- **Homogeneous vs. Nonhomogeneous BCs:** Sections 4.1 and 5 proofs assume homogeneous BCs while all Section 6 tests use nonhomogeneous Dirichlet BCs $g_2(\mathbf{x}, t) = v_{\text{exact}}|_{\partial\Omega}$.

### DEV-09 [MEDIUM]: Table 9 CPU Column & Missing Figure Metadata (Q10)
- **Table 9 (p. 19):** Prints a single `CPU(s)` column (`1.1940e-2`, `7.8738e-3`, `5.6040e-2`, `1.2845`) under two $(\alpha, \beta)$ groups ($(0.2, 0.5)$ and $(0.4, 0.8)$); group ownership is unresolved.
- **Unstated Figure Parameters:** Spatial resolution $M$ is unstated for Figs. 7 (right), 8 (right), 10 (right), 15, and 16; isosurface selection formulas for `9.245e-02` (Fig. 15) and `7.879e-01` (Fig. 16) are unstated; CPU times plotted in Figs. 6 left & 8 left are not tabulated.
- **Text / Label Mismatches:** Page 15 describes Figs. 5–6 as including a *"solution density plot"* whereas Fig. 5 right is an absolute error heatmap; Figs. 6, 15, 16 label solutions $U(x,y,T)$ / $U^n$ instead of $V^n$; p. 15 writes *"computational rate of convergence (CR)"* vs `CO`; p. 18 Test 2 3D calls $f(x,y,z,t)$ *"the corresponding nonlinearity"*.

### DEV-10 [LOW]: Unexplained Table 4 Convergence Orders $> 2$ (Q11)
- In Table 4 (Test 1 2D), $(\alpha,\beta) = (0.1, 0.3)$ and $(0.4, 0.8)$ exhibit $\mathrm{CO} \in [2.2142, 2.3682] > 2$ when $\alpha < \beta$; the paper offers no theoretical explanation.

---

## 3. Verified Exact Items (Explicitly Confirmed No Deviation)
- **Test 4 Laplacian & Forcing (p. 19):** $\Delta(t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)) = -3\pi^2 v$ and ${}_0^{RL}\mathcal{D}_t^{1-\alpha}(t^3) = \frac{6}{\Gamma(3+\alpha)}t^{2+\alpha}$ yield $+\frac{18\pi^2}{\Gamma(3+\alpha)}t^{2+\alpha}$ and $+\frac{6}{\Gamma(3+\beta)}t^{2+\beta}$ — **verified exact (zero discrepancy)**.
- **All Tests 1–4 Linear Forcing Terms:** Verified exact against Eq. (1.4)/(1.6).
- **BDF2 (Eq. 2.1), WSGD (Eq. 2.2, Lemmas 2–3), 1D LGL Def. 2.1, and 2D 8-node / 3D 20-node Shape Functions & Cofactors (Eqs. 3.1–3.5):** All formulas verified exact.
