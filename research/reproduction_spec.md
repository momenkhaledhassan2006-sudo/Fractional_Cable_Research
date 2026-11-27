# Research-Grade Reproduction Specification

**Source Paper:** Amin Ghoreyshi, Mostafa Abbaszadeh\*, and Mehdi Dehghan, *"A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains,"* Engineering Analysis with Boundary Elements **194** (2027) 107117, DOI: `10.1016/j.enganabound.2026.107117` (pp. 1–24; [paper.pdf](file:///d:/Fractional_Cable_Research/paper.pdf)).

> **Purpose & Scope:** This specification documents the exact mathematical model, discretizations, algorithms, theoretical results, geometric domains, numerical experiments, benchmark tables (Tables 1–14), and visual outputs (Figs. 1–16) needed to independently reproduce the paper. Where discrepancies, missing details, or ambiguities exist, the paper's exact printed expressions are preserved verbatim and cross-referenced to [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md) and [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md).

---

## 1. Mathematical Problem Formulation

### 1.1 Governing Equation (p. 2, Eq. 1.4; p. 6–8, Eqs. 4.1–4.2)

The paper considers linear and nonlinear two- and three-dimensional multi-term time-fractional cable (FC) equations with two distinct left-sided Riemann–Liouville (RL) fractional memory operators:

$$\partial_t v(\mathbf{x}, t) - {}_{0}^{RL}\mathcal{D}_t^{1-\alpha} \Delta v(\mathbf{x}, t) + {}_{0}^{RL}\mathcal{D}_t^{1-\beta} v(\mathbf{x}, t) = f(\mathbf{x}, t, v), \qquad \mathbf{x} \in \Omega, \quad 0 < t \le T, \tag{1.4}$$

where:
- $\mathbf{x} = (x, y) \in \Omega \subset \mathbb{R}^2$ (2D) or $\mathbf{x} = (x, y, z) \in \Omega \subset \mathbb{R}^3$ (3D),
- $\Delta$ is the spatial Laplace operator ($\partial_{xx} + \partial_{yy}$ in 2D; $\partial_{xx} + \partial_{yy} + \partial_{zz}$ in 3D),
- $0 < \alpha, \beta < 1$ are the fractional orders characterizing memory in spatial electrodiffusion ($1-\alpha$) and transmembrane leakage ($1-\beta$), respectively (p. 2, Section 1.1; p. 12, Remark 3),
- $T > 0$ is the final time horizon.

In Section 4 (p. 6, Eq. 4.1; p. 8, Eqs. 4.2–4.3, 4.8), the paper splits the right-hand side as $f(\mathbf{x}, t, v) = \Phi(v) + f(\mathbf{x}, t)$, giving the printed PDE form used in Sections 4–5:

$$\partial_t v(\mathbf{x}, t) - {}_{0}^{RL}\mathcal{D}_t^{1-\alpha} \Delta v(\mathbf{x}, t) + {}_{0}^{RL}\mathcal{D}_t^{1-\beta} v(\mathbf{x}, t) = \Phi(v) + f(\mathbf{x}, t). \tag{1.4 / 4.1 — as printed}$$

> **Critical Internal Inconsistency & Default Sign Convention for $\Phi$:** The paper is **internally inconsistent** regarding the placement of $\Phi$:
> - Equations (4.1)–(4.3) and (4.8) (pp. 6, 8) place $\Phi$ on the **right-hand side**, whereas every printed manufactured forcing function in Tests 2–4 (pp. 15, 18, 19) contains **$+\Phi(v)$** rather than $-\Phi(v)$. Substituting the printed $f$ into Eq. (4.1)–(4.2) leaves a nonzero residual discrepancy of exactly **$-2\Phi(v)$**.
> - Numerical and structural evidence strongly favours placing $\Phi$ on the **left-hand side** of the PDE with the paper's printed forcing function:
>   $$\partial_t v(\mathbf{x}, t) - {}_{0}^{RL}\mathcal{D}_t^{1-\alpha} \Delta v(\mathbf{x}, t) + {}_{0}^{RL}\mathcal{D}_t^{1-\beta} v(\mathbf{x}, t) + \Phi(v) = f_{\text{paper}}(\mathbf{x}, t). \tag{Default — LHS $\Phi$}$$
>   With this LHS convention, full-weight linear Step 1, and the printed $f$, independent solvers reproduce Table 7 to all printed digits (within $0.003\%$ across $M = 10, 20, 30$ for all three $(\alpha, \beta)$ pairs). Moreover, rewriting $\mathcal{L}[v] + \Phi_{\text{test}}(v) = f_{\text{paper}}$ in the RHS form $\mathcal{L}[v] = \Phi_{\text{eff}}(v) + f_{\text{paper}}$ gives $\Phi_{\text{eff}} = -\Phi_{\text{test}}$ ($v - v^3$ for Test 2 and $-v^3$ for Test 4), matching Remark 4.1 (p. 9) and satisfying Theorem 1's condition Eq. (4.13) ($L = 1$ and $L = 0$), whereas Lemma 5 / Remark 1 / Table 2 / Eq. (5.6) analyze $+\Phi_{\text{test}}$ on the RHS (a genuine theory-vs-numerics split). Empirically, on Test 2 2D ($\alpha=\beta=0.3, M=10$, Newton initialized from $V^{n-1}$), placing $\Phi$ on the RHS yields spurious large-amplitude solutions (RMS error $\approx 26.01$ with printed $f$, and $\approx 58.22$ at $M=10$ / $\approx 104.11$ at $M=20$ with $f = \mathcal{L}[v] - \Phi(v)$).
> - Accordingly, this specification adopts **$\Phi$ on the LHS** as the default convention. The printed RHS convention (Eq. 4.8) is retained **only as a clearly labelled diagnostic alternative**. See [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md#2-manufactured-solutions-and-forcing-functions-audit) and [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md#q1-placement--sign-of-the-nonlinear-reaction-term-phiv-critical--internal-paper-inconsistency-default-resolved-to-lhs).

### 1.2 Initial and Boundary Conditions (p. 2, Eq. 1.5; p. 15, Remark 6.1)

Dirichlet boundary conditions and an initial condition are imposed:

$$\begin{aligned} v(\mathbf{x}, 0) &= g_1(\mathbf{x}), && \mathbf{x} \in \Omega, \\ v(\mathbf{x}, t) &= g_2(\mathbf{x}, t), && \mathbf{x} \in \partial\Omega \times (0, T]. \end{aligned} \tag{1.5}$$

- **Initial-data compatibility (p. 2, Section 1.1; p. 15, Remark 6.1):** Because the fractional operators are Riemann–Liouville derivatives, all analytical proofs and numerical experiments are restricted to homogeneous initial data $g_1(\mathbf{x}) \equiv 0$ (all manufactured solutions satisfy $v(\mathbf{x}, 0) = 0$ with $v \sim t^p$, $p > 2$), avoiding initial-time RL singularities.
- **Boundary conditions in Section 6:** All manufactured solutions in Tests 1–4 are nonhomogeneous on at least part of $\partial\Omega$ (e.g., $e^{x+y}$, $\cos(x)\cos(y)$, and $\sin(\pi x)\sin(\pi y)$ on nonrectangular boundaries $\Omega_1, \Omega_2, \Omega_4, \Omega_5, \Omega_6$). Thus $g_2(\mathbf{x}, t) = v_{\text{exact}}(\mathbf{x}, t)|_{\partial\Omega}$ is generally **nonhomogeneous Dirichlet**, even though the theoretical well-posedness and stability proofs in Sections 4.1 and 5 assume homogeneous Dirichlet boundary conditions (p. 8, Section 4.1.2; p. 12, Eq. 5.17).

### 1.3 Fractional Derivative Definition (p. 2, Eq. 1.6)

For $0 < \gamma < 1$, the left-sided Riemann–Liouville (RL) fractional derivative is defined by [12]:

$${}_{0}^{RL}\mathcal{D}_t^{\gamma} v(\mathbf{x}, t) = \frac{1}{\Gamma(1 - \gamma)} \partial_t \left( \int_0^t (t - \zeta)^{-\gamma} v(\mathbf{x}, \zeta)\, d\zeta \right), \qquad 0 < \gamma < 1. \tag{1.6}$$

For monomials $t^p$ ($p > -1$), this yields ${}_{0}^{RL}\mathcal{D}_t^{\gamma}(t^p) = \frac{\Gamma(p+1)}{\Gamma(p+1-\gamma)} t^{p-\gamma}$ (numerically verified to 10 digits). Setting $\gamma = 1 - \alpha$ gives $\frac{\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1}$; setting $\gamma = 1 - \beta$ gives $\frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1}$.

### 1.4 Notation Summary (p. 4, Table 1)

| Notation | Description (Paper Table 1, p. 4) | Notes / Audit Cross-Reference |
| :--- | :--- | :--- |
| $\Omega$ | Spatial computational domain | Rectangular $[0,1]^d, [0,\pi]^d$ or nonrectangular $\Omega_1, \dots, \Omega_6$ |
| $T$ | Final time | $T = 1$ (Tests 1, 3, 4) or $T = 2$ (Test 2) |
| $t_n = n\tau$ | Time level, $0 \le n \le N$ | Uniform grid on $[0, T]$ |
| $\tau = T/N$ | Step size of temporal direction | $N = M$ in all reported tests unless otherwise stated (p. 15) |
| $v^n$ | Exact solution at $t = t_n$ | $v(\mathbf{x}, t_n)$ |
| $V^n$ | Numerical approximation at $t = t_n$ | Also denoted $U^n$ in Figs. 6, 15, 16 titles |
| $\alpha, \beta$ | Fractional orders in diffusion and leakage memory terms | $0 < \alpha, \beta < 1$; RL orders are $1-\alpha$ and $1-\beta$ |
| $w_k^{(1-\alpha)}, w_k^{(1-\beta)}$ | WSGD coefficients for the two RL fractional derivatives | Lemma 2, Eq. (2.2) |
| $M, M_x, M_y, M_z$ | Spatial discretization parameters | **Resolved for 2D rectangular domains only:** polynomial degree $M$ with $M+1$ nodes per direction. **Unresolved for 3D and FBM**; see [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md#q4-interpretation-of-m-polynomial-degree-vs-node-count) |
| $\mathbf{D}, \mathbf{D}_x, \mathbf{D}_y, \mathbf{D}_z$ | Legendre differentiation matrices | Reference $[-1, 1]$ matrix $\mathbf{D}$ (Def. 2.1); physical matrices $\mathbf{D}_x, \mathbf{D}_y, \mathbf{D}_z$ (Eqs. 3.3, 3.5) |
| $\Delta^{(2)}$ | Discrete Laplace operator | Section 4, p. 8 |
| $\Phi(\cdot)$ | Nonlinear reaction | $0$, $v^3 - v$, $v^2 - v$, or $v^3$ (Table 2, p. 12) |
| $f(\cdot)$ | Source term | Manufactured forcing function |
| $\|\cdot\|$ | $\mathcal{L}^2(\Omega)$ norm, unless otherwise stated | **Resolved for 2D rectangular domains only:** plain RMS over all $(M+1)^2$ nodes at $t = T$ (not integral $L^2$). **Unresolved for 3D and FBM**; see [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md#q5-exact-discrete-definition-of-the-reported-l2-error-norm) |

---

## 2. Numerical Discretization

### 2.1 Temporal Discretization (p. 4, Lemmas 1–2; p. 6–8, Section 4)

The time interval $[0, T]$ is uniformly partitioned into $N$ subintervals with $\tau = T/N$ and $t_n = n\tau$, $n = 0, 1, \dots, N$.

#### 2.1.1 First-Order Time Derivative: BDF2 (p. 4, Lemma 1, Eq. 2.1)

For $n \ge 2$:

$$\partial_t v^n = \frac{1}{\tau} D_t v^n + \mathcal{R}_n^{(\tau)}, \qquad D_t v^n = \frac{3 v^n - 4 v^{n-1} + v^{n-2}}{2}, \tag{2.1}$$

with $|\mathcal{R}_n^{(\tau)}| \le C\tau^2$ provided $v(\cdot, t) \in C^3[0, T]$ (truncation error $\mathcal{R}_n^{(\tau)} = \frac{\tau^2}{3} v'''(t_n) + \mathcal{O}(\tau^3)$).

#### 2.1.2 RL Fractional Derivatives: Second-Order WSGD (p. 4, Lemma 2, Eq. 2.2)

For $0 < \gamma < 1$ and $n \ge 1$, the second-order weighted and shifted Grünwald–Letnikov difference (WSGD) formula with shifts $(p, q) = (0, -1)$ ([57, 62]) is:

$${}_{0}^{RL}\mathcal{D}_t^{\gamma} v^n = \tau^{-\gamma} \sum_{k=0}^{n} w_k^{(\gamma)} v^{n-k} + \mathcal{R}_n^{(\gamma)}, \tag{2.2}$$

with weights defined recursively by:

$$\begin{aligned} g_k^{(\gamma)} &= (-1)^k \binom{\gamma}{k}, \quad k \ge 0 \qquad \left(\text{recursively: } g_0^{(\gamma)} = 1,\; g_k^{(\gamma)} = \frac{k - 1 - \gamma}{k} g_{k-1}^{(\gamma)}\right), \\ \theta_1 &= \frac{1}{2}\gamma + 1, \qquad \theta_2 = \frac{1}{2}\gamma, \\ w_0^{(\gamma)} &= \theta_1 g_0^{(\gamma)} = 1 + \frac{\gamma}{2}, \qquad w_k^{(\gamma)} = \theta_1 g_k^{(\gamma)} - \theta_2 g_{k-1}^{(\gamma)}, \quad k \ge 1. \end{aligned}$$

If $v(\cdot, t)$ (extended by zero for $t < 0$) belongs to $\mathcal{S}^{\gamma+2}(\mathbb{R})$, then $|\mathcal{R}_n^{(\gamma)}| \le C_\gamma \tau^2$. Lemma 3 (pp. 9–10) proves the Toeplitz convolution positivity property $\sum_{n=0}^N \sum_{k=0}^n w_k^{(\gamma)} (\mathcal{G}^{n-k}, \mathcal{G}^n) \ge 0$ for all $0 < \gamma < 1$. Applied with $\gamma = 1 - \alpha$ and $\gamma = 1 - \beta$ (Remark 3, p. 12).

#### 2.1.3 Compact Fully-Discrete System for $n \ge 2$ (p. 6–8, Eqs. 4.1–4.3, 4.8)

**As printed in the paper (pp. 6, 8):** Substituting Eqs. (2.1)–(2.2) into Eq. (4.1), dropping the truncation error $\mathcal{R}^n = \mathcal{R}_n^{(\tau)} - \mathcal{R}_n^{(1-\alpha)} + \mathcal{R}_n^{(1-\beta)}$, and multiplying by $\tau$ yields Eq. (4.3):

$$\mathcal{A} V^n = \mathcal{F}^{(n)}, \qquad 2 \le n \le N, \tag{4.3 — as printed}$$

where:

$$\mathcal{A} = \left( \frac{3}{2} + \tau^\beta w_0^{(1-\beta)} \right) I - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)}, \tag{4.5 / 4.9}$$

$$\mathcal{F}^{(n)} = \mathcal{B}^{(n)} + \tau \Phi(V^n),$$

with the history-plus-forcing vector (excluding $\Phi$) defined as:

$$\mathcal{B}^{(n)} := 2 V^{n-1} - \frac{1}{2} V^{n-2} + \tau^\alpha \sum_{k=1}^{n} w_k^{(1-\alpha)} \Delta^{(2)} V^{n-k} - \tau^\beta \sum_{k=1}^{n} w_k^{(1-\beta)} V^{n-k} + \tau f^n.$$

*(The paper writes $\mathcal{G}^{(n)}$ for $\mathcal{B}^{(n)}$ in Eq. 4.8.)*

- **Default Convention for Reproduction ($\Phi$ on the LHS):** Because the paper is internally inconsistent between Eqs. (4.1)–(4.3), (4.8) ($\Phi$ on RHS) and Tests 2–4's printed forcing functions ($+\Phi(v)$), and numerical evidence favours $\Phi$ on the left-hand side (reproducing Table 7 to within $0.003\%$ at $M = 10, 20, 30$ for all three $(\alpha, \beta)$ pairs), the default nonlinear system at each time step $n \ge 2$ is:

  $$\mathcal{A} V^n + \tau \Phi(V^n) = \mathcal{B}^{(n)}, \tag{Default — LHS $\Phi$}$$

  where $\mathcal{B}^{(n)}$ excludes $\Phi$ and uses the paper's printed forcing function $f_{\text{paper}}^n$.

- **Diagnostic Alternative Only (Printed Eq. 4.8 — $\Phi$ on the RHS):**

  $$\mathcal{A} V^n - \tau \Phi(V^n) = \mathcal{B}^{(n)}. \tag{4.8 — Diagnostic Alternative Only}$$

  Empirically, this printed RHS convention is **not** a viable default: in the independent solver on Test 2 ($\alpha=\beta=0.3, M=10$, Newton initialized from $V^{n-1}$), using it literally with $f_{\text{paper}}$ yields RMS error $\approx 26.01$, and using it with $f = \mathcal{L}[v] - \Phi(v)$ yields RMS error $\approx 58.22$ ($\approx 104.11$ at $M=20$), converging to a wrong branch or non-dissipative instability.

#### 2.1.4 Starting Procedure for $n = 1$ (p. 8, Section 4 unnumbered system; p. 10, Algorithm 1)

Because BDF2 requires $V^0$ and $V^1$, a single-step starting scheme is needed at $n = 1$.

1. **Paper's printed half-weight "Crank–Nicolson" step (p. 8, left column, bottom) — *as printed; does not reproduce Table 3*:**
   $$\begin{cases} \mathcal{A}_{\text{CN}} = \left( 1 + \frac{1}{2} \tau^\beta w_0^{(1-\beta)} \right) I - \frac{1}{2} \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)}, \\ \mathcal{F}^{(1/2)} = V^0 + \frac{1}{2} \tau^\alpha w_1^{(1-\alpha)} \Delta^{(2)} V^0 - \frac{1}{2} \tau^\beta w_1^{(1-\beta)} V^0 + \tau \Phi\!\left(V^{1/2}\right) + \tau f^{1/2}. \end{cases}$$
   *(The paper reuses $\mathcal{A}$ without a subscript, omits writing $\mathcal{A}_{\text{CN}} V^1 = \mathcal{F}^{(1/2)}$, never defines $V^{1/2}$, and calls Step 1 a linear solve in Algorithm 1.)* Independent testing confirms that this printed half-weight formula **does not reproduce Table 3**: at $M = 4$ ($\alpha = \beta = 0.5$, where Table 3 reports $3.5267 \times 10^{-3}$), evaluating $f^{1/2} = f(\tau/2)$ yields $1.5077 \times 10^{-3}$ and evaluating $f^{1/2} = \frac{1}{2}(f(0) + f(\tau))$ yields $1.9629 \times 10^{-3}$ *(an earlier note quoting $\approx 2.39 \times 10^{-3}$ and $\mathrm{CO} \approx 1.8$ did not specify its $f^{1/2}$/BC variant and is marked unverified)*.

2. **Default Step 1 for Reproduction (Inferred LINEAR Full-Weight Step — $\Phi$ Frozen at $V^0$):**
   $$\left(1 + \tau^\beta w_0^{(1-\beta)}\right) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0). \tag{Default — Inferred Linear Step 1}$$
   This is consistent with Algorithm 1 (p. 10, Lines 6–7) describing Step 1 as a linear solve. Using $\Phi$ on the LHS and this linear Step 1, **two independent implementations** reproduced **Tables 3, 4, and 7 to printed precision**.

3. **Labelled Diagnostic Alternative (Implicit Newton Step 1):** Treating $\Phi$ implicitly (via Newton's method) in Step 1 gives a **$0.17\%$ error** at $M = 10$ for Table 7 ($\alpha = \beta = 0.3$). Retain this implicit variant strictly as a labelled diagnostic.

> **Explicit Status & Limitation (Paper Fact vs. Inference):** **Calibrated by two independent implementations (2D rectangular); authors' own code unconfirmed.** The paper states the half-weight "Crank–Nicolson" formula on p. 8 (which does not reproduce Table 3); the linear full-weight step above is an inferred default, and the authors' actual Step 1 code remains unconfirmed. See [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md#33-first-time-step-starting-scheme-n--1) and [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md#q2-first-time-step-formula-and-treatment-of-phi-high--authors-actual-formula-unresolved).

---

### 2.2 Spatial Discretization on Rectangular Domains (p. 4, Def. 2.1; p. 8, Section 4)

#### 2.2.1 Legendre–Gauss–Lobatto (LGL) Nodes and Differentiation Matrix (p. 4, Def. 2.1)

For $M \in \mathbb{N}$, the $M+1$ LGL points $\{x_i\}_{i=0}^M \subset [-1, 1]$ are ordered in **descending** order:

$$x_0 = 1, \qquad x_M = -1, \qquad (1 - x_i^2) L_M'(x_i) = 0 \quad (i = 1, \dots, M-1),$$

where $L_M(x)$ is the Legendre polynomial of degree $M$. The $(M+1) \times (M+1)$ first-order Legendre spectral differentiation matrix $\mathbf{D}$ (indexed $0, \dots, M$) is:

$$\mathbf{D}_{ij} := \begin{cases} \dfrac{M(M+1)}{4}, & i = j = 0, \\[6pt] -\dfrac{M(M+1)}{4}, & i = j = M, \\[6pt] 0, & i = j = 1, 2, \dots, M-1, \\[6pt] \dfrac{L_M(x_i)}{L_M(x_j)} \dfrac{1}{x_i - x_j}, & i \ne j, \quad i, j = 0, 1, \dots, M. \end{cases}$$

*(Ascending node order flips the signs of $\mathbf{D}_{00}$ and $\mathbf{D}_{MM}$.)*

#### 2.2.2 Discrete Laplacian on Rectangular Domains (p. 8, Section 4)

The paper prints:

$$\Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y}) + (I_{M_x} \otimes \mathbf{D}^2) \quad \text{(2D)},$$

$$\Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y} \otimes I_{M_z}) + (I_{M_x} \otimes \mathbf{D}^2 \otimes I_{M_z}) + (I_{M_x} \otimes I_{M_y} \otimes \mathbf{D}^2) \quad \text{(3D)}.$$

> **Audit Notes:** (1) On a general box $[a_x, b_x] \times [a_y, b_y]$ (or $[a_x, b_x] \times [a_y, b_y] \times [a_z, b_z]$), the reference matrix $\mathbf{D}$ on $[-1, 1]$ must be scaled by $2/(b_k - a_k)$ so that $\mathbf{D}_k^2 = \left(\frac{2}{b_k - a_k}\right)^2 \mathbf{D}^2$ (factor $4$ on $[0, 1]$; factor $4/\pi^2$ on $[0, \pi]$); this domain scaling factor is omitted in the printed formulas on p. 8. (2) Identity matrix dimensions $I_{M_x}, I_{M_y}, I_{M_z}$ conflict with $(M+1) \times (M+1)$ from Definition 2.1. For **2D rectangular domains only**, $M$ is confirmed to be the polynomial degree with **$M+1$ nodes per coordinate direction** (giving $(M+1)^2$ total nodes); for **3D rectangular domains**, the conventions remain **unresolved**. See [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md#4-legendregausslobatto-differentiation-and-spatial-operators).

---

### 2.3 Spatial Discretization on Nonrectangular Domains: Legendre FBM (pp. 4–7, Section 3; p. 8, Section 4)

#### 2.3.1 2D Isoparametric 8-Node Mapping (p. 5, Section 3.1, Fig. 1, Eqs. 3.1–3.4)

Each 2D block maps the reference square $(\xi, \eta) \in [-1, 1]^2$ to physical coordinates $(x, y)$ using 8 seed points $\{(x_\rho, y_\rho)\}_{\rho=1}^8$ (numbered per Fig. 1, p. 5: corners 1–4 at $(-1,-1), (1,-1), (1,1), (-1,1)$; mid-edges 5–8 at $(0,-1), (1,0), (0,1), (-1,0)$):

$$x(\xi, \eta) = \sum_{\rho=1}^{8} \psi_\rho(\xi, \eta) x_\rho, \qquad y(\xi, \eta) = \sum_{\rho=1}^{8} \psi_\rho(\xi, \eta) y_\rho, \qquad -1 \le \xi, \eta \le 1,$$

with serendipity quadratic Lagrange shape functions:

$$\begin{aligned} \psi_i(\xi, \eta) &= \frac{1}{4}(1 + \xi_i \xi)(1 + \eta_i \eta)(\xi_i \xi + \eta_i \eta - 1), & i &= 1, 2, 3, 4, \\ \psi_i(\xi, \eta) &= \frac{1}{2}(1 - \xi^2)(1 + \eta_i \eta), & i &= 5, 7, \\ \psi_i(\xi, \eta) &= \frac{1}{2}(1 - \eta^2)(1 + \xi_i \xi), & i &= 6, 8. \end{aligned}$$

The physical first derivatives follow from the chain rule:

$$\partial_x u = \frac{\gamma_{11}}{\mathcal{J}} \partial_\xi u + \frac{\gamma_{12}}{\mathcal{J}} \partial_\eta u, \qquad \partial_y u = \frac{\gamma_{21}}{\mathcal{J}} \partial_\xi u + \frac{\gamma_{22}}{\mathcal{J}} \partial_\eta u,$$

$$\mathcal{J} = \begin{vmatrix} \partial_\xi x & \partial_\eta x \\ \partial_\xi y & \partial_\eta y \end{vmatrix} = \partial_\xi x\, \partial_\eta y - \partial_\eta x\, \partial_\xi y, \tag{3.1}$$

$$\gamma_{11} = \partial_\eta y, \qquad \gamma_{12} = -\partial_\xi y, \qquad \gamma_{21} = -\partial_\eta x, \qquad \gamma_{22} = \partial_\xi x. \tag{3.2}$$

In matrix form over the block's collocation grid:

$$\mathbf{U}_x = (\mathcal{B}_{11} \mathbf{D}_\xi + \mathcal{B}_{12} \mathbf{D}_\eta)\mathbf{u} = \mathbf{D}_x \mathbf{u}, \qquad \mathbf{U}_y = (\mathcal{B}_{21} \mathbf{D}_\xi + \mathcal{B}_{22} \mathbf{D}_\eta)\mathbf{u} = \mathbf{D}_y \mathbf{u}, \tag{3.3}$$

where $\mathcal{B}_{ik} = \operatorname{diag}\!\left(\gamma_{ik}^{(j)} / \mathcal{J}^{(j)}\right)$ evaluated at each collocation point $(\xi_j, \eta_j)$ (Eq. 3.4, p. 5; printed with index up to $M^2$ rather than $(M+1)^2$). The discrete Laplacian is then formed by matrix squaring (p. 8):

$$\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2.$$

#### 2.3.2 3D Isoparametric 20-Node Mapping (pp. 5–6, Section 3.2, Fig. 1, Eq. 3.5)

Each 3D block maps $(\xi, \eta, \zeta) \in [-1, 1]^3$ (p. 5 omits $\zeta$ in the printed range $-1 \le \xi, \eta \le 1$) using 20 seed points $\{(x_\rho, y_\rho, z_\rho)\}_{\rho=1}^{20}$ (numbered per Fig. 1, p. 5: bottom corners 1–4 at $\zeta=-1$, top corners 5–8 at $\zeta=+1$, bottom mid-edges 9–12, vertical mid-edges 13–16, top mid-edges 17–20):

$$x = \sum_{\rho=1}^{20} \psi_\rho x_\rho, \qquad y = \sum_{\rho=1}^{20} \psi_\rho y_\rho, \qquad z = \sum_{\rho=1}^{20} \psi_\rho z_\rho,$$

$$\begin{aligned} \psi_i &= \frac{1}{8}(1 + \xi_i \xi)(1 + \eta_i \eta)(1 + \zeta_i \zeta)(\xi_i \xi + \eta_i \eta + \zeta_i \zeta - 2), & i &= 1, \dots, 8, \\ \psi_i &= \frac{1}{4}(1 - \xi^2)(1 + \eta_i \eta)(1 + \zeta_i \zeta), & i &= 9, 11, 17, 19, \\ \psi_i &= \frac{1}{4}(1 - \eta^2)(1 + \zeta_i \zeta)(1 + \xi_i \xi), & i &= 10, 12, 18, 20, \\ \psi_i &= \frac{1}{4}(1 - \zeta^2)(1 + \xi_i \xi)(1 + \eta_i \eta), & i &= 13, 14, 15, 16. \end{aligned}$$

The physical first derivatives use the $3 \times 3$ Jacobian determinant $\mathcal{J} = \det[\partial(\mathbf{x})/\partial(\xi,\eta,\zeta)]$ and its nine cofactors $\gamma_{ik}$ (p. 6):

$$\begin{aligned} \gamma_{11} &= \partial_\eta y\,\partial_\zeta z - \partial_\zeta y\,\partial_\eta z, & \gamma_{12} &= -\partial_\xi y\,\partial_\zeta z + \partial_\zeta y\,\partial_\xi z, & \gamma_{13} &= \partial_\xi y\,\partial_\eta z - \partial_\eta y\,\partial_\xi z, \\ \gamma_{21} &= -\partial_\eta x\,\partial_\zeta z + \partial_\zeta x\,\partial_\eta z, & \gamma_{22} &= \partial_\xi x\,\partial_\zeta z - \partial_\zeta x\,\partial_\xi z, & \gamma_{23} &= -\partial_\xi x\,\partial_\eta z + \partial_\eta x\,\partial_\xi z, \\ \gamma_{31} &= \partial_\eta x\,\partial_\zeta y - \partial_\zeta x\,\partial_\eta y, & \gamma_{32} &= -\partial_\xi x\,\partial_\zeta y + \partial_\zeta x\,\partial_\xi y, & \gamma_{33} &= \partial_\xi x\,\partial_\eta y - \partial_\eta x\,\partial_\xi y, \end{aligned}$$

producing physical differentiation matrices (Eq. 3.5, p. 6):

$$\begin{aligned} \mathbf{D}_x &= \mathcal{B}_{11}\mathbf{D}_\xi + \mathcal{B}_{12}\mathbf{D}_\eta + \mathcal{B}_{13}\mathbf{D}_\zeta, \\ \mathbf{D}_y &= \mathcal{B}_{21}\mathbf{D}_\xi + \mathcal{B}_{22}\mathbf{D}_\eta + \mathcal{B}_{23}\mathbf{D}_\zeta, \\ \mathbf{D}_z &= \mathcal{B}_{31}\mathbf{D}_\xi + \mathcal{B}_{32}\mathbf{D}_\eta + \mathcal{B}_{33}\mathbf{D}_\zeta, \end{aligned} \tag{3.5}$$

and discrete Laplacian (p. 8): $\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2 + \mathbf{D}_z^2$.

#### 2.3.3 Multi-Block Assembly and Interface Continuity (Missing from Paper — Unresolved)

Although Sections 1.3 (p. 3), 3.3 (p. 6), and 6.5 / Remark 6.2 (p. 22) discuss multi-block decompositions and $p$-refinement with fixed block topology, **the paper never states**:
1. The number of blocks or seed-point coordinates for any of $\Omega_1, \dots, \Omega_6$.
2. The algebraic interface-coupling scheme between adjacent blocks ($V^+ = V^-$ and normal-derivative/flux continuity, or treatment of duplicate interface nodes and corners).

*(Note: The continuity-order symbol in Section 3.3 on p. 6 — read as $C^1$ in visual inspection — is garbled in text extraction and remains uncertain.)* See [unresolved_questions.md](file:///d:/Fractional_Cable_Research/research/unresolved_questions.md#q6-missing-block-decompositions-seed-points-and-interface-coupling-for-omega_1-dots-omega_6) for full details.

---

### 2.4 Nonrectangular Test Domains $\Omega_1$–$\Omega_6$ (p. 6, Section 3.4; p. 7, Figs. 2–4)

The table below explicitly separates **what the paper states** from **inferences drawn from the figures or independent reconstruction**.

| Domain | Dim | Explicitly Stated by Paper (p. 6, Sec. 3.4 & Figs. 2–4) | Independent Calculations & Figure-Based Inferences (NOT Stated by Paper) |
| :--- | :---: | :--- | :--- |
| $\Omega_1$ | 2D | $\left\{(x,y)\in\mathbb{R}^2 \mid \frac{y}{4} \le x \le -\frac{y}{4}+2,\; 0 \le y \le 2\right\}$; Fig. 2 (left). Block count & seed points unstated. | Vertices $(0,0), (2,0), (1.5,2), (0.5,2)$; area $= 3$. **Fig. 11 (left)** shows a dark near-zero cross at $(x,y)\approx(1,1)$ ($2\times 2$ 4-block interface candidate and/or $\sin(\pi x)\sin(\pi y)=0$ nodal lines). A single natural 8-node block yields errors $\approx 17\%$ too low for $M \ge 8$ and substantially off at $M = 4$ (BLOCKED / unresolved). |
| $\Omega_2$ | 2D | $\left\{(x,y)\in\mathbb{R}^2 : \frac{y^2}{8}+1 \le x \le \frac{y^2}{8}+2,\; -1 \le y \le -\frac{4x}{25}+\frac{57}{50}\right\}$; Fig. 2 (right). Corner intersections, block count & seed points unstated. | Computed boundary intersections: $(1.125,-1)$, $(2.125,-1)$, $(1.115563, 0.961510)$, $(2.081401, 0.806976)$; area $\approx \mathbf{1.884}$. **Fig. 12 (left)** shows a dark horizontal band at $y \approx 0$ (2-block split candidate and/or $\sin(\pi y)=0$ nodal line). Seed points & block topology unresolved. |
| $\Omega_3$ | 2D | $[0,1]^2 \setminus \left([0, \tfrac{1}{2}] \times [\tfrac{1}{2}, 1]\right)$; Fig. 3 (left). Reentrant corner at $(0.5, 0.5)$ with interior angle $3\pi/2$ (p. 12, p. 22). Block count, seed points & interface coupling unstated. | Area $= 0.75$. **Fig. 13 (left, p. 20):** dark (near-zero) error bands appear along $x = 0.5$ ($0 \le y \le 0.5$) and $y = 0.5$ ($0.5 \le x \le 1$), where $\sin(\pi x)\sin(\pi y) \ne 0$, confirming a **3-block ($0.5\times 0.5$) partition** (whether coupled or decoupled across interfaces remains unverified). |
| $\Omega_4$ | 2D | $\left\{(x,y)\in\mathbb{R}^2 \mid 1 \le x^2 + y^2 \le 2\right\}$; Fig. 3 (right). Block count, seed points & interface coupling unstated. | Area $= \pi$. **Fig. 14 (left, p. 21):** dark spokes appear along the coordinate axes $x = 0$ and $y = 0$ separating 8 lobes (4-block quarter-annulus or 8-block candidate alongside $\sin(\pi x)\sin(\pi y)=0$ axis lines). Block topology & seed points unresolved. |
| $\Omega_5$ | 3D | **Paper explicitly states:** $\left\{(x,y,z)\in\mathbb{R}_+^3 \mid 0 \le x^2 + y^2 \le 1,\; 0 \le z \le 1\right\}$ (solid quarter-cylinder); Fig. 4 (left). Seed points & block topology unstated. | **Figure-based inference (Fig. 15, p. 21):** Fig. 15 appears to show a **hollow quarter-annular cylinder** ($1 \le x^2+y^2 \le 2$, $x, y \ge 0$, $0 \le z \le 1$). On the paper's stated solid domain, $v \in [0, 1]$ everywhere, whereas Fig. 15's colour bar extends into negative values ($[-0.8, 0.6]$). Exact annulus minimum is $-0.867$; a mapped 20-node block yields minimum $-0.8387$. This contradiction is unresolved. |
| $\Omega_6$ | 3D | **Paper explicitly states:** sphere $\left\{(x,y,z)\in\mathbb{R}^3 \mid \left(x-\tfrac{1}{2}\right)^2+\left(y-\tfrac{1}{2}\right)^2+\left(z-\tfrac{1}{2}\right)^2 \le \tfrac{1}{4}\right\}$ (radius $1/2$, centre $(1/2,1/2,1/2)$); Fig. 4 (right). Seed points & block topology unstated. | **Figure-based inference (Fig. 16, p. 21):** Appears to be a **single 20-node block** mapped to the sphere (visible 3-edge corner seam). Independent reconstruction reproduces bounding box $\approx [0.0816, 0.9184]$ per axis, face-centre radius $\approx 0.4184$, and boundary $v$ range $\approx [0.197, 0.261]$ (matching Fig. 16's axes `0.2..0.8` and colour bar minimum `0.2`). |

---

## 3. Nonlinear Solver Algorithm (p. 10, Algorithm 1; p. 20)

Algorithm 1 outlines the procedure for nonlinear Eq. (1.4) on 2D nonrectangular domains (analogously applied in 3D and on rectangular domains):

1. Generate LGL nodes $\{x_i\}_{i=0}^M$ on $[-1, 1]$ and construct reference differentiation matrices $\mathbf{D}_\xi, \mathbf{D}_\eta$ (and $\mathbf{D}_\zeta$ in 3D).
2. Build isoparametric mapping functions $\psi_\rho$, compute physical coordinates, Jacobian $\mathcal{J}$, cofactors $\gamma_{ik}$, and diagonal metric matrices $\mathcal{B}_{ik}$.
3. Assemble physical first-order matrices $\mathbf{D}_x, \mathbf{D}_y$ (and $\mathbf{D}_z$) and discrete Laplacian $\Delta^{(2)} = \mathbf{D}_x^2 + \mathbf{D}_y^2$ (+ $\mathbf{D}_z^2$).
4. Initialize $V^0 = g_1(\mathbf{x})$ from the initial condition.
5. Precompute WSGD weights $\{w_k^{(1-\alpha)}\}_{k=0}^N$ and $\{w_k^{(1-\beta)}\}_{k=0}^N$.
6. **Step 1 ($n = 1$):**
   - *Paper's Algorithm 1 (Lines 6–7):* Form linear Crank–Nicolson system (p. 8 half-weight formula — *as printed; does not reproduce Table 3*), impose Dirichlet boundary conditions, solve for $V^1$.
   - *Default for Reproduction (Inferred Linear Step 1):* Solve the linear system $(1 + \tau^\beta w_0^{(1-\beta)}) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0)$ ($\Phi$ frozen at $V^0$, consistent with Algorithm 1 Lines 6–7) with Dirichlet boundary conditions imposed. *(Calibrated by two independent implementations [2D rectangular]; authors' own code unconfirmed. Implicit Newton Step 1 retained only as a labelled diagnostic: gives $0.17\%$ error at $M=10$ for Table 7, $\alpha=\beta=0.3$.)*
7. **Step 2 ($n = 2, \dots, N$, BDF2–WSGD + Newton):**
   - Compute fractional history convolutions $\sum_{k=1}^n w_k^{(1-\alpha)} \Delta^{(2)} V^{n-k}$ and $\sum_{k=1}^n w_k^{(1-\beta)} V^{n-k}$.
   - Assemble the known right-hand side vector $\mathcal{B}^{(n)}$ (excluding $\Phi$; denoted $\mathcal{F}^{(n)}$ in Algorithm 1, Line 10, and $\mathcal{G}^{(n)}$ in Eq. 4.8).
   - Impose Dirichlet boundary conditions $V^n|_{\partial\Omega} = g_2(\mathbf{x}, t_n)$.
   - Initialize Newton iterate: $V^{(0)} \leftarrow V^{n-1}$.
   - For $i = 1, \dots, \mathcal{N}$:
     - **Default convention ($\Phi$ on LHS, $\mathcal{A} V + \tau \Phi(V) = \mathcal{B}$):** Evaluate the Newton residual and Jacobian:
       $$R\!\left(V^{(i-1)}\right) = \mathcal{A} V^{(i-1)} + \tau \Phi\!\left(V^{(i-1)}\right) - \mathcal{B}^{(n)}, \qquad J\!\left(V^{(i-1)}\right) = \mathcal{A} + \tau \operatorname{diag}\!\left(\Phi'\!\left(V^{(i-1)}\right)\right)$$
       *(Diagnostic alternative only — printed Eq. 4.8 with $\Phi$ on RHS: $R_{\text{RHS}}(V) = \mathcal{A} V - \tau \Phi(V) - \mathcal{B}^{(n)}$, $J_{\text{RHS}}(V) = \mathcal{A} - \tau\operatorname{diag}(\Phi'(V))$; empirically on Test 2 this RHS convention converges to spurious large-amplitude solutions and must not be used as the default.)*
       Modify boundary rows for Dirichlet conditions so $\delta|_{\partial\Omega} = 0$ once $V^{(0)}$ satisfies BCs (exact BC imposition order is unspecified in Algorithm 1).
     - Solve $J(V^{(i-1)}) \delta = -R(V^{(i-1)})$ for correction $\delta$.
     - Update $V^{(i)} \leftarrow V^{(i-1)} + \delta$.
     - Stop if $\|\delta\|_\infty < \varepsilon$ (note: Line 17 uses absolute norm $\|\delta\|_\infty < \varepsilon$, whereas p. 20 calls it the *relative* correction).
   - Set $V^n \leftarrow V^{(i)}$.

**Software & Hardware Environment (p. 15, Section 6):** MATLAB R2024b, Windows 11 Pro 64-bit, Intel Core i5 11th-gen @ 2.40 GHz, 8.00 GB RAM.

**Convergence Order Formula (p. 15, Section 6; p. 22, Remark 6.2):**

$$\mathrm{CO} = \frac{\log(\mathcal{E}_1 / \mathcal{E}_2)}{\log(M_2 / M_1)},$$

where $\mathcal{E}_1, \mathcal{E}_2$ are the numerical $\mathcal{L}^2(\Omega)$ errors at spatial resolutions $M_1, M_2$, with $N = M$ (hence $\tau = T/M$) throughout all tests. Because $N = M$, $\log(M_2/M_1) = \log(\tau_1/\tau_2)$, so $\mathrm{CO} \to 2$ reflects second-order temporal accuracy when spatial spectral error is subdominant.

---

## 4. Theoretical Results Summary (pp. 8–15, Sections 4.1 & 5)

- **Proposition 1 (p. 8):** Existence and uniqueness for the linear system ($\Phi \equiv 0$) for all $\tau > 0$, $M > 0$. Its symmetry claim for $-\Delta^{(2)}$ is false for Euclidean LGL collocation on $[-1, 1]$ (at $M = 6$: 1D interior $\|A - A^T\|_2 = 7.92$, $\|A - A^T\|_F = 14.34$), but the conclusion survives on rectangles because the eigenvalues are real and positive and the symmetric part is positive definite (1D min eigenvalue $= 2.38$ at $M = 6$; 2D min eigenvalue $= 4.76$).
- **Theorem 1 & Remark 4.1 (pp. 8–9):** Under one-sided Lipschitz condition $(\Phi(U)-\Phi(V), U-V) \le L\|U-V\|^2$, $\tau L < \frac{3}{2} + \tau^\beta w_0^{(1-\beta)}$ (Eq. 4.13) guarantees existence and uniqueness. Under the calibrated LHS placement ($\Phi_{\text{eff}} = -\Phi_{\text{test}}$), Eq. (4.13) **holds for every $\tau$ in Tables 7–8 and 13–14** ($L = 1$ for Test 2's $\Phi_{\text{eff}} = v - v^3$; $L = 0$ for Test 4's $\Phi_{\text{eff}} = -v^3$, matching Remark 4.1). Under the literal RHS placement ($\Phi = v^3 - v$), Eq. (4.13) is violated by $6.6\times\text{–}31\times$ in Table 7 and $12.4\times\text{–}49.4\times$ in Table 8.
- **Theorem 2, Corollary 1, Lemma 5, Remark 1 (pp. 10–12) & Table 2 (p. 12) — Theory-vs-Numerics Split:** Section 5's stability analysis and Table 2 treat $+\Phi_{\text{test}}(v)$ on the RHS ($v^3 - v, v^2 - v, v^3$) as locally dissipative only (Remark 1 calls $v^3 - v$ *"the negative of the Allen–Cahn nonlinearity… not globally dissipative"*), obtaining conditional $\mathcal{L}^2$ stability under $\|V^n\|_{\mathcal{L}^\infty} \le R$; this conflicts with the LHS $+\Phi_{\text{test}}$ (RHS $-\Phi_{\text{test}}$) convention used in Remark 4.1 and required to reproduce Tables 7–14.
- **Theorems 3 & 4 (pp. 13–15) & Nonlinearity List (§5.3.1, Remark 5.1):** Convergence via cut-off argument $\Phi_R(s) = \Phi(\mathcal{T}_R(s))$:

  $$\|v^n - V^n\|_{\mathcal{L}^2(\Omega)} \le C\left(M^{-r} + \tau^2\right), \qquad 1 \le n \le N, \quad r = \min\{\sigma, m\}, \tag{5.61}$$

  provided $r > d/2$ and $M^{d/2 - r} + M^{d/2}\tau^2 \to 0$. Note that §5.3.1 (p. 13) and Remark 5.1 (p. 15) list $v^3$, $v - v^3$, and $v^3 - v$: here $v - v^3$ is Test 2's effective RHS reaction $\Phi_{\text{eff}} = -(v^3 - v)$ (corroborating Remark 4.1 and the LHS placement, not an "unused" function), whereas **Test 3's quadratic nonlinearity ($v^2 - v$, or $v - v^2$) is genuinely omitted**.

*(Verification limitation: Section 5 proof algebra beyond Lemma 4's indexing bug was not independently checked by the verification report.)*

---

## 5. Detailed Specification of All Four Numerical Experiments

Unless otherwise stated, $N = M$ ($\tau = T/M$), $V^0 = v(\mathbf{x}, 0) = 0$, and $g_2(\mathbf{x}, t) = v(\mathbf{x}, t)|_{\partial\Omega}$.

### 5.1 Test 1: Linear Fractional Cable Equation on Rectangular Domains (pp. 15–17, Section 6.1)

#### Case 1A — 2D Linear (pp. 15–16, Tables 3–4, Figs. 5–6)
- **Domain & Time:** $\Omega = [0, 1]^2$, $T = 1$, $\Phi(v) \equiv 0$.
- **Exact Solution:** $v(x, y, t) = t^p e^{x+y}$, where $p = 2 + \frac{\alpha+\beta}{2}$.
- **Printed Source Term (p. 15) [VERIFIED EXACT]:**
  $$f(x, y, t) = e^{x+y}\left[ p t^{p-1} - \frac{2\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1} + \frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1} \right].$$
- **Resolutions:** $M = N \in \{4, 8, 16, 32\}$ ($\tau \in \{1/4, 1/8, 1/16, 1/32\}$).
- **2D Rectangular Conventions (Resolved for 2D Rectangular Domains Only):** Polynomial degree $M$ ($M+1$ LGL nodes per coordinate direction), physical domain scaling $\mathbf{D}_k = 2\mathbf{D}$, plain RMS error over all $(M+1)^2$ nodes at $t = T$, and default linear Step 1 $(1 + \tau^\beta w_0^{(1-\beta)}) V^1 - \tau^\alpha w_0^{(1-\alpha)}\Delta^{(2)} V^1 = \tau f(t_1) - \tau\Phi(V^0)$ (calibrated by two independent implementations [2D rectangular]; authors' own code unconfirmed).
- **Exact Benchmark Table 3 (p. 16) — Equal Fractional Orders:**

| $M$ | $\alpha=\beta=0.1$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.5$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.9$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4 | $1.9966 \times 10^{-3}$ | — | $3.5267 \times 10^{-3}$ | — | $7.5133 \times 10^{-3}$ | — |
| 8 | $4.8453 \times 10^{-4}$ | 2.0429 | $8.4949 \times 10^{-4}$ | 2.0536 | $1.9665 \times 10^{-3}$ | 1.9338 |
| 16 | $1.1542 \times 10^{-4}$ | 2.0697 | $2.0709 \times 10^{-4}$ | 2.0363 | $5.0525 \times 10^{-4}$ | 1.9606 |
| 32 | $2.7302 \times 10^{-5}$ | 2.0798 | $5.0697 \times 10^{-5}$ | 2.0303 | $1.2800 \times 10^{-4}$ | 1.9808 |

- **Exact Benchmark Table 4 (p. 16) — Unequal Fractional Orders:**

| $M$ | $(\alpha,\beta)=(0.1,0.3)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.9,0.5)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.4,0.8)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4 | $1.1439 \times 10^{-3}$ | — | $7.7434 \times 10^{-3}$ | — | $1.4367 \times 10^{-3}$ | — |
| 8 | $2.3856 \times 10^{-4}$ | 2.2616 | $2.0020 \times 10^{-3}$ | 1.9515 | $2.7828 \times 10^{-4}$ | 2.3682 |
| 16 | $4.7996 \times 10^{-5}$ | 2.3134 | $5.1189 \times 10^{-4}$ | 1.9676 | $5.7075 \times 10^{-5}$ | 2.2856 |
| 32 | $9.3358 \times 10^{-6}$ | 2.3621 | $1.2935 \times 10^{-4}$ | 1.9846 | $1.2300 \times 10^{-5}$ | 2.2142 |

- **Associated Figures:** Fig. 5 (log–log error plot + absolute error plot at $M=32$) and Fig. 6 (CPU time graph + surface plot at $M=32$), both for $\alpha = \beta = 0.5$ (p. 16). Note: CPU times for Fig. 6 are not tabulated in the paper (visual curve reaches $\sim 2.1\text{ s}$ at $M=32$).

#### Case 1B — 3D Linear (pp. 15–17, Tables 5–6, Figs. 7–8) — **UNRESOLVED**
- **Domain & Time:** $\Omega = [0, 1]^3$, $T = 1$, $\Phi(v) \equiv 0$.
- **Exact Solution:** $v(x, y, z, t) = t^p e^{x+y+z}$, where $p = 3$.
- **Printed Source Term (p. 15) [VERIFIED EXACT]:**
  $$f(x, y, z, t) = e^{x+y+z}\left[ p t^{p-1} - \frac{3\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1} + \frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1} \right], \qquad p = 3.$$
- **Resolutions:** $M = N \in \{5, 10, 15, 20\}$ ($\tau \in \{1/5, 1/10, 1/15, 1/20\}$).
- **3D Calibration Status (BLOCKED / UNRESOLVED):** Because spatial spectral error for $e^{x+y+z}$ is negligible at $M \ge 5$, temporal error dominates and $M$ vs $M+1$ interior accuracy alone is not the cause. Under 2D settings (degree $M$, $M+1$ nodes per axis, linear Step 1, $p = 3$): at $\alpha = \beta = 0.25$ ($M = 5, 10, 15$), plain RMS is $8.5418\times 10^{-4}$ ($-17.63\%$), $2.9081\times 10^{-4}$ ($-14.71\%$), $1.4227\times 10^{-4}$ ($-11.94\%$) and LGL-weighted integral $L^2$ is $1.6185\times 10^{-3}$ ($+56.07\%$), $5.1085\times 10^{-4}$ ($+49.83\%$), $2.4351\times 10^{-4}$ ($+50.72\%$) vs. Table 5; at $\alpha = \beta = 0.50, M = 5$, plain RMS is $1.7510\times 10^{-3}$ ($+59.91\%$). Varying full vs half Step 1 and $M$ vs $M+1$ nodes at $M = 5$ gives plain RMS in $[8.24\times 10^{-4}, 1.15\times 10^{-3}]$ ($\alpha=\beta=0.25$) and $[1.23\times 10^{-3}, 1.75\times 10^{-3}]$ ($\alpha=\beta=0.50$), and substituting $p = 2 + (\alpha+\beta)/2$ gives $2.50\times 10^{-4}, 7.47\times 10^{-4}, 2.52\times 10^{-3}$. Tables 5 and 6 remain **BLOCKED / unresolved**.
- **Exact Benchmark Table 5 (p. 16) — Equal Fractional Orders:**

| $M$ | $\alpha=\beta=0.25$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.5$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.75$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | $1.0370 \times 10^{-3}$ | — | $1.0950 \times 10^{-3}$ | — | $3.2726 \times 10^{-3}$ | — |
| 10 | $3.4096 \times 10^{-4}$ | 1.6048 | $3.5105 \times 10^{-4}$ | 1.6412 | $9.4283 \times 10^{-4}$ | 1.7954 |
| 15 | $1.6156 \times 10^{-4}$ | 1.8421 | $1.6991 \times 10^{-4}$ | 1.7897 | $4.3941 \times 10^{-4}$ | 1.8829 |
| 20 | $9.3221 \times 10^{-5}$ | 1.9115 | $9.9845 \times 10^{-5}$ | 1.8481 | $2.5303 \times 10^{-4}$ | 1.9186 |

- **Exact Benchmark Table 6 (p. 17) — Unequal Fractional Orders:**

| $M$ | $(\alpha,\beta)=(0.2,0.8)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.7,0.3)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.6,0.9)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | $3.4696 \times 10^{-3}$ | — | $4.7872 \times 10^{-3}$ | — | $1.0156 \times 10^{-3}$ | — |
| 10 | $1.2018 \times 10^{-3}$ | 1.5296 | $1.4261 \times 10^{-3}$ | 1.7471 | $2.9903 \times 10^{-4}$ | 1.7640 |
| 15 | $5.8334 \times 10^{-4}$ | 1.7827 | $6.6957 \times 10^{-4}$ | 1.8647 | $1.4203 \times 10^{-4}$ | 1.8363 |
| 20 | $3.4156 \times 10^{-4}$ | 1.8605 | $3.8679 \times 10^{-4}$ | 1.9075 | $8.2776 \times 10^{-5}$ | 1.8766 |

- **Associated Figures:** Fig. 7 (log–log error plot + 3D scatter plot) and Fig. 8 (CPU time graph + 3D boundary surface plot), both for $(\alpha, \beta) = (0.6, 0.9)$ (p. 17). Note: spatial resolution $M$ is unstated in Fig. 7–8 captions/titles (unresolved), and CPU times are not tabulated (visual curve reaches $\sim 185\text{ s}$ at $M = 20$).

---

### 5.2 Test 2: Nonlinear Fractional Cable Equation on Rectangular Domains (pp. 15, 17–18, Section 6.2)

#### Case 2A — 2D Nonlinear (pp. 15, 17–18, Table 7, Fig. 9)
- **Domain & Time:** $\Omega = [0, \pi]^2$, $T = 2$.
- **Nonlinearity:** $\Phi(v) = v^3 - v$.
- **Newton Parameters (p. 15):** $\varepsilon = 10^{-12}$, $\mathcal{N} = 10$.
- **Exact Solution:** $v(x, y, t) = t^{13/4} \cos(x)\cos(y)$.
- **Printed Source Term (p. 15) [LINEAR TERMS EXACT; INTERNALLY INCONSISTENT WITH PRINTED RHS $\Phi$ IN EQS. (4.1)–(4.3), (4.8)]:**
  $$f_{\text{paper}}(x, y, t) = \cos(x)\cos(y)\left[ \frac{13}{4} t^{\frac{13}{4}-1} + \frac{2\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\alpha\right)} t^{\frac{13}{4}+\alpha-1} + \frac{\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\beta\right)} t^{\frac{13}{4}+\beta-1} \right] + \Phi(v).$$
- **Default Convention & 2D Calibration Findings:** Using the printed forcing function $f_{\text{paper}}$ with **$\Phi$ on the LHS** ($\mathcal{A} V + \tau \Phi(V) = \mathcal{B}$), degree $M$ ($M+1$ nodes per direction), physical scaling $\mathbf{D}_k = (2/\pi)\mathbf{D}$, plain RMS over all $(M+1)^2$ nodes at $t = T$, and default **linear Step 1** ($\Phi$ frozen at $V^0$), **independent implementations** reproduce Table 7 to printed precision (status: *calibrated by independent implementations [2D rectangular]; authors' own code unconfirmed*). Treating $\Phi$ implicitly (Newton) in Step 1 is kept strictly as a labelled diagnostic ($0.17\%$ error at $M = 10$, $\alpha = \beta = 0.3$). Empirically, placing $\Phi$ on the RHS at $M = 10, \alpha=\beta=0.3$ yields spurious large-amplitude solutions ($\approx 26.01$ with $f_{\text{paper}}$, $\approx 58.22$ with $f = \mathcal{L}[v] - \Phi(v)$).
- **Resolutions:** $M = N \in \{10, 20, 30, 40\}$ ($\tau = 2/M \in \{1/5, 1/10, 1/15, 1/20\}$).
- **Exact Benchmark Table 7 (p. 17):**

| $M$ | $\alpha=\beta=0.3$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.6$: $\mathcal{L}^2$ | CO | $\alpha=\beta=0.9$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 10 | $3.6828 \times 10^{-3}$ | — | $2.0043 \times 10^{-3}$ | — | $8.8947 \times 10^{-4}$ | — |
| 20 | $9.8295 \times 10^{-4}$ | 1.9056 | $5.3869 \times 10^{-4}$ | 1.8956 | $2.3928 \times 10^{-4}$ | 1.8943 |
| 30 | $4.4502 \times 10^{-4}$ | 1.9544 | $2.4370 \times 10^{-4}$ | 1.9562 | $1.0790 \times 10^{-4}$ | 1.9641 |
| 40 | $2.5272 \times 10^{-4}$ | 1.9669 | $1.3831 \times 10^{-4}$ | 1.9690 | $6.1133 \times 10^{-5}$ | 1.9750 |

- **Associated Figure:** Fig. 9 (p. 18): log–log error plot + 2D density plot at $M = 40$ for $(\alpha, \beta) = (0.3, 0.3)$.

#### Case 2B — 3D Nonlinear (pp. 17–18, Table 8, Fig. 10) — **UNRESOLVED**
- **Domain & Time:** $\Omega = [0, \pi]^3$, $T = 2$.
- **Nonlinearity:** $\Phi(v) = v^3 - v$.
- **Newton Parameters (p. 18):** $\varepsilon = 10^{-12}$, $\mathcal{N} = 7$ (contradicts $\mathcal{N} = 10$ on p. 20).
- **Exact Solution:** $v(x, y, z, t) = t^{13/4} \cos(x)\cos(y)\cos(z)$.
- **Printed Source Term (p. 18) [LINEAR TERMS EXACT; INTERNALLY INCONSISTENT WITH PRINTED RHS $\Phi$ IN EQS. (4.1)–(4.3), (4.8)]:**
  $$f_{\text{paper}}(x, y, z, t) = \cos(x)\cos(y)\cos(z)\left[ \frac{13}{4} t^{\frac{13}{4}-1} + \frac{3\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\alpha\right)} t^{\frac{13}{4}+\alpha-1} + \frac{\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\beta\right)} t^{\frac{13}{4}+\beta-1} \right] + \Phi(v).$$
  *(Text typo on p. 18: introduces $f$ as "and the corresponding nonlinearity is given by" instead of "source term".)*
- **Resolutions:** $M = N \in \{5, 10, 15, 20\}$ ($\tau = 2/M \in \{2/5, 1/5, 2/15, 1/10\}$).
- **3D Calibration Status (UNRESOLVED):** 3D conventions for Table 8 (as for Tables 5–6) remain **unresolved**; this case is **not** reproduced.
- **Exact Benchmark Table 8 (p. 17):**

| $M$ | $(\alpha,\beta)=(0.1,0.3)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.5,0.6)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.75,0.5)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5 | $1.5445 \times 10^{-2}$ | — | $8.8048 \times 10^{-3}$ | — | $6.2557 \times 10^{-3}$ | — |
| 10 | $4.7361 \times 10^{-3}$ | 1.7054 | $2.2890 \times 10^{-3}$ | 1.9436 | $1.4885 \times 10^{-3}$ | 2.0713 |
| 15 | $2.3150 \times 10^{-3}$ | 1.7654 | $1.0894 \times 10^{-3}$ | 1.8312 | $7.0240 \times 10^{-4}$ | 1.8522 |
| 20 | $1.3587 \times 10^{-3}$ | 1.8523 | $6.3141 \times 10^{-4}$ | 1.8959 | $4.0498 \times 10^{-4}$ | 1.9141 |

- **Associated Figure:** Fig. 10 (p. 18): log–log error plot + 3D boundary surface plot (resolution $M$ unstated in caption/title; unresolved) for $(\alpha, \beta) = (0.1, 0.3)$.

---

### 5.3 Test 3: 2D Nonlinear Fractional Cable Equation on Nonrectangular Domains $\Omega_1$–$\Omega_4$ (pp. 18–21, Section 6.3) — **UNRESOLVED**

- **Domains & Time:** $\Omega_1, \Omega_2, \Omega_3, \Omega_4$ (Section 3.4, p. 6; Figs. 2–3, p. 7), $T = 1$.
- **Nonlinearity:** $\Phi(v) = v^2 - v$.
- **Newton Parameters (p. 19):** $\varepsilon = 10^{-12}$, $\mathcal{N} = 8$ (contradicts $\mathcal{N} = 10$ on p. 20).
- **Exact Solution:** $v(x, y, t) = t^3 \sin(\pi x)\sin(\pi y)$.
- **Printed Source Term (p. 18) [LINEAR TERMS EXACT; INTERNALLY INCONSISTENT WITH PRINTED RHS $\Phi$ IN EQS. (4.1)–(4.3), (4.8)]:**
  $$\begin{aligned} f_{\text{paper}}(x, y, t) &= \sin(\pi x)\sin(\pi y)\left[ 3 t^2 + \frac{2\pi^2 \Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \right] + \Phi(v) \\ &= \sin(\pi x)\sin(\pi y)\left[ 3 t^2 + \frac{2\pi^2 \Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \right] + \left(t^3 \sin(\pi x)\sin(\pi y)\right)^2 - t^3 \sin(\pi x)\sin(\pi y). \end{aligned}$$
  *(Default convention: $\Phi$ on LHS with $f_{\text{paper}}$.)*
- **Resolutions:** $M = N \in \{4, 8, 16, 32\}$ ($\tau = 1/M \in \{1/4, 1/8, 1/16, 1/32\}$).
- **FBM Calibration Status (BLOCKED / UNRESOLVED):**
  - On $\Omega_1$, a single natural 8-node block using the 2D rectangular settings gives errors approximately **17% too low for $M \ge 8$** and is **substantially off at $M = 4$**; moreover, **Fig. 11 left** displays a dark cross at $(x,y)\approx(1,1)$ suggestive of a $2\times 2$ 4-block split (and/or $\sin(\pi x)\sin(\pi y)=0$ nodal lines), so a single-block $\Omega_1$ hypothesis may use the wrong topology alongside open $M$ vs $M+1$, norm, and seed-point conventions.
  - For $\Omega_2$–$\Omega_4$, the paper omits block counts, seed-point coordinates, and interface-coupling equations, although **Figs. 12–14 (left)** display dark near-zero bands ($y \approx 0$ on $\Omega_2$; $x = 0.5, y = 0.5$ confirming 3 blocks on $\Omega_3$; axis spokes $x = 0, y = 0$ on $\Omega_4$). All Test 3 FBM cases are **BLOCKED / unresolved**.

- **Exact Benchmark Table 9 (p. 19) — Trapezoid $\Omega_1$ (Fig. 11 for $(0.4, 0.8)$):**

| $M$ | $(\alpha,\beta)=(0.2,0.5)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.4,0.8)$: $\mathcal{L}^2$ | CO | CPU(s)* |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 4 | $1.4834 \times 10^{-1}$ | — | $1.3663 \times 10^{-1}$ | — | $1.1940 \times 10^{-2}$ |
| 8 | $7.1879 \times 10^{-3}$ | 4.3671 | $5.1503 \times 10^{-3}$ | 4.7294 | $7.8738 \times 10^{-3}$ |
| 16 | $1.9557 \times 10^{-3}$ | 1.8779 | $1.3935 \times 10^{-3}$ | 1.8860 | $5.6040 \times 10^{-2}$ |
| 32 | $5.0857 \times 10^{-4}$ | 1.9431 | $3.6144 \times 10^{-4}$ | 1.9469 | $1.2845$ |

  *\*CPU-column ambiguity: Table 9 presents a single `CPU(s)` column alongside two $(\alpha, \beta)$ groups ($(0.2, 0.5)$ and $(0.4, 0.8)$); the paper does not establish which $(\alpha, \beta)$ group these CPU times belong to.*

- **Exact Benchmark Table 10 (p. 19) — Curvilinear Quadrilateral $\Omega_2$ (Fig. 12 for $(0.5, 0.5)$):**

| $M$ | $(\alpha,\beta)=(0.5,0.5)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.3,0.6)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: |
| 4 | $5.6529 \times 10^{-2}$ | — | $6.5336 \times 10^{-2}$ | — |
| 8 | $4.3533 \times 10^{-3}$ | 3.6988 | $6.1629 \times 10^{-3}$ | 3.4062 |
| 16 | $1.1759 \times 10^{-3}$ | 1.8883 | $1.6732 \times 10^{-3}$ | 1.8810 |
| 32 | $3.0461 \times 10^{-4}$ | 1.9488 | $4.3449 \times 10^{-4}$ | 1.9452 |

- **Exact Benchmark Table 11 (p. 19) — Nonconvex L-Shaped Domain $\Omega_3$ (Fig. 13 for $(0.25, 0.75)$):**

| $M$ | $(\alpha,\beta)=(0.5,0.75)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.25,0.75)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: |
| 4 | $2.7972 \times 10^{-3}$ | — | $4.2874 \times 10^{-3}$ | — |
| 8 | $8.2357 \times 10^{-4}$ | 1.7640 | $1.2807 \times 10^{-3}$ | 1.7432 |
| 16 | $2.2199 \times 10^{-4}$ | 1.8914 | $3.4764 \times 10^{-4}$ | 1.8812 |
| 32 | $5.7473 \times 10^{-5}$ | 1.9495 | $9.0304 \times 10^{-5}$ | 1.9447 |

- **Exact Benchmark Table 12 (p. 20) — Ring Domain $\Omega_4$ (Fig. 14 for $(0.5, 0.25)$):**

| $M$ | $(\alpha,\beta)=(0.15,0.45)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.5,0.25)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: |
| 4 | $2.5718 \times 10^{-2}$ | — | $2.4095 \times 10^{-2}$ | — |
| 8 | $1.0486 \times 10^{-3}$ | 4.6163 | $6.2705 \times 10^{-4}$ | 5.2640 |
| 16 | $2.7871 \times 10^{-4}$ | 1.9116 | $1.6106 \times 10^{-4}$ | 1.9610 |
| 32 | $7.2530 \times 10^{-5}$ | 1.9421 | $4.1717 \times 10^{-5}$ | 1.9489 |

---

### 5.4 Test 4: 3D Nonlinear Fractional Cable Equation on Nonrectangular Domains $\Omega_5$–$\Omega_6$ (pp. 19–21, Section 6.4) — **UNRESOLVED**

- **Domains & Time:** $\Omega_5$ (stated as solid quarter-cylinder; see Fig. 15 inference below) and $\Omega_6$ (sphere) (Section 3.4, p. 6; Fig. 4, p. 7), $T = 1$.
- **Nonlinearity:** $\Phi(v) = v^3$.
- **Newton Parameters (p. 20, left):** $\varepsilon = 10^{-12}$, $\mathcal{N} = 5$ (contradicts $\mathcal{N} = 10$ on p. 20, right).
- **Exact Solution:** $v(x, y, z, t) = t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)$.
- **Printed Source Term (p. 19) [LINEAR TERMS VERIFIED EXACT; INTERNALLY INCONSISTENT WITH PRINTED RHS $\Phi$ IN EQS. (4.1)–(4.3), (4.8)]:**
  $$f_{\text{paper}}(x, y, z, t) = \sin(\pi x)\sin(\pi y)\sin(\pi z)\left[ 3 t^2 + \frac{18\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{6}{\Gamma(3+\beta)} t^{2+\beta} \right] + \Phi(v).$$
  *(Note: The Test 4 Laplacian has no discrepancy: $\Delta(\sin(\pi x)\sin(\pi y)\sin(\pi z)) = -3\pi^2 v$, $18\pi^2 = 3\pi^2 \cdot \Gamma(4) = 3\pi^2 \cdot 6$, and $6 = \Gamma(4)$ are all exact. Default convention: $\Phi$ on LHS with $f_{\text{paper}}$.)*
- **Resolutions:** $M = N \in \{5, 10, 15, 20\}$ ($\tau = 1/M \in \{1/5, 1/10, 1/15, 1/20\}$).
- **3D FBM Status (UNRESOLVED):** Seed points, block topology, and 3D conventions are unstated for both $\Omega_5$ and $\Omega_6$; $\Omega_5$ has an unresolved contradiction between the paper's stated solid quarter-cylinder ($0 \le x^2 + y^2 \le 1$, where $v \in [0, 1]$) and the hollow quarter-annulus inferred from Fig. 15 (where the colour bar extends into negative values); $\Omega_6$ appears from Fig. 16 to be a single 20-node block (inferred, not stated by paper); $M$ for Figs. 15 and 16 is unstated. All Test 4 cases are **unresolved**, not reproduced.

- **Exact Benchmark Table 13 (p. 20) — Domain $\Omega_5$ (Fig. 15 for $(0.2, 0.8)$):**

| $M$ | $(\alpha,\beta)=(0.2,0.8)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.75,0.75)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: |
| 5 | $7.6163 \times 10^{-3}$ | — | $6.2954 \times 10^{-3}$ | — |
| 10 | $4.6317 \times 10^{-4}$ | 4.0395 | $1.3545 \times 10^{-4}$ | 5.5385 |
| 15 | $2.1735 \times 10^{-4}$ | 1.8660 | $6.2932 \times 10^{-5}$ | 1.8905 |
| 20 | $1.2551 \times 10^{-4}$ | 1.9087 | $3.6192 \times 10^{-5}$ | 1.9230 |

- **Exact Benchmark Table 14 (p. 21) — Spherical Domain $\Omega_6$ (Fig. 16 for $(0.5, 0.8)$):**

| $M$ | $(\alpha,\beta)=(0.5,0.8)$: $\mathcal{L}^2$ | CO | $(\alpha,\beta)=(0.4,0.4)$: $\mathcal{L}^2$ | CO |
| :---: | :---: | :---: | :---: | :---: |
| 5 | $4.2293 \times 10^{-3}$ | — | $5.2536 \times 10^{-3}$ | — |
| 10 | $1.2265 \times 10^{-3}$ | 1.7859 | $1.5376 \times 10^{-3}$ | 1.7726 |
| 15 | $5.7316 \times 10^{-4}$ | 1.8762 | $7.1967 \times 10^{-4}$ | 1.8725 |
| 20 | $3.3023 \times 10^{-4}$ | 1.9166 | $4.1495 \times 10^{-4}$ | 1.9140 |

---

## 6. Reproducibility Assessment by Experiment

| Experiment | Status | Resolved Conventions vs. Remaining Unresolved Gaps |
| :--- | :--- | :--- |
| **Test 1 — 2D (Tables 3–4)** | **PASS (2D rectangular calibrated; authors' own Step 1 code unconfirmed)** | Resolved for 2D rectangles: degree $M$ ($M+1$ nodes/axis), scaling $\mathbf{D}_k = 2\mathbf{D}$, plain RMS over all $(M+1)^2$ nodes at $t = T$, and default linear Step 1 ($\Phi$ frozen at $V^0$; reproduced Tables 3–4 to printed precision across independent implementations). Authors' own Step 1 code remains unconfirmed. |
| **Test 1 — 3D (Tables 5–6)** | **BLOCKED (Unresolved)** | Temporal error dominates at $M \ge 5$; neither 2D settings, full vs half Step 1, $M$ vs $M+1$ nodes ($[8.24\times 10^{-4}, 1.15\times 10^{-3}]$ vs $1.037\times 10^{-3}$ at $\alpha=\beta=0.25$; $[1.23\times 10^{-3}, 1.75\times 10^{-3}]$ vs $1.095\times 10^{-3}$ at $\alpha=\beta=0.50$), LGL-weighted $L^2$, nor $p = 2+(\alpha+\beta)/2$ reproduces Table 5. Right-panel $M$ for Figs. 7–8 is also unstated. |
| **Test 2 — 2D (Table 7)** | **PASS (2D rectangular calibrated; authors' own code unconfirmed)** | Default LHS $\Phi$ ($\mathcal{A} V + \tau\Phi(V) = \mathcal{B}$) with $f_{\text{paper}}$, degree $M$ ($M+1$ nodes/axis), scaling $\mathbf{D}_k = (2/\pi)\mathbf{D}$, plain RMS at $t = T$, and default linear Step 1 ($\Phi$ frozen at $V^0$) reproduced Table 7 to printed precision across independent implementations (implicit Newton Step 1 diagnostic gives $0.17\%$ error at $M=10$, $\alpha=\beta=0.3$). |
| **Test 2 — 3D (Table 8)** | **BLOCKED (Unresolved)** | 3D conventions for Table 8 unresolved (temporal error dominates, as in Tables 5–6); conflicting Newton $\mathcal{N}$ (7 vs 10); right-panel $M$ for Fig. 10 unstated. |
| **Test 3 — $\Omega_1$–$\Omega_4$ (Tables 9–12)** | **BLOCKED (Unresolved)** | Seed points, block counts, interface-coupling scheme, FBM $M$ vs $M+1$ / norm conventions, and Table 9 CPU-column $(\alpha,\beta)$ assignment are all unstated. Figs. 11–14 show dark bands suggestive of multi-block splits ($2\times 2$ cross at $(1,1)$ on $\Omega_1$; $y\approx 0$ on $\Omega_2$; confirmed 3-block $x=0.5, y=0.5$ split on $\Omega_3$; axis spokes on $\Omega_4$); single-block $\Omega_1$ is $\approx 17\%$ low for $M\ge 8$. |
| **Test 4 — $\Omega_5$–$\Omega_6$ (Tables 13–14)** | **BLOCKED (Unresolved)** | 3D conventions, seed points, block topology, and $M$ for Figs. 15–16 are all unstated. $\Omega_5$ has an unresolved contradiction between stated solid quarter-cylinder ($v \in [0,1]$) and Fig. 15's inferred hollow quarter-annulus (negative colour bar). $\Omega_6$ is inferred (not stated) to be a single 20-node block. Conflicting Newton $\mathcal{N}$ (5 vs 10). |
