# Independent Mathematical & Equation Audit

**Source Paper:** A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *Eng. Anal. Bound. Elem.* **194** (2027) 107117 ([paper.pdf](file:///d:/Fractional_Cable_Research/paper.pdf)).

> **Audit Policy:** Every formula below was derived and verified independently (analytically and via symbolic/numeric checks in SymPy/NumPy) and cross-checked against an independent verification report (including an independent prototype solver on 2D rectangular, 3D rectangular, and $\Omega_1$ cases). No expression in the paper is silently corrected: for every discrepancy, we present **(i) the paper's exact expression**, **(ii) our independent derivation**, and **(iii) the result of substituting the paper's expression back into the governing equation**.

---

## 1. Executive Summary of Audit Verdicts

| Audit Area | Paper Location | Status | Severity |
| :--- | :--- | :--- | :--- |
| Governing PDE & RL fractional derivative | p. 2, Eqs. (1.4)–(1.6) | **Verified Exact** ($\Gamma$-formula checked to 10 digits) | Pass |
| Test 1 (2D & 3D) manufactured forcing $f$ | p. 15, Section 6.1 | **Verified Exact** | Pass |
| Placement of $\Phi$ in Tests 2–4 vs Eqs. (4.1)–(4.3), (4.8) & Sec. 5 | pp. 6, 8–12, 15, 18–19 | **INTERNAL INCONSISTENCY (residual $-2\Phi(v)$; Remark 4.1 & numerics use LHS $\Phi$, Sec. 5 stability uses RHS $\Phi$)** | **Critical** |
| Tests 2–4 linear terms & Test 4 Laplacian ($18\pi^2 = 3\pi^2\Gamma(4)$) | pp. 15, 18–19, Secs. 6.2–6.4 | **Verified Exact** (no Test 4 Laplacian discrepancy) | Pass |
| BDF2 formula & truncation error ($\tau^2 v'''/3$) | p. 4, Lemma 1, Eq. (2.1) | **Verified Exact** | Pass |
| WSGD weights, shifts $(0,-1)$, order $2.0$ & positivity | p. 4, Lemma 2; pp. 9–10, Lemma 3 | **Verified Exact** | Pass |
| BDF2–WSGD matrix form (4.3) from (4.1) | p. 8, Eqs. (4.2)–(4.3) | **Verified Algebraically** (given Eq. 4.1) | Pass |
| First time step ($n = 1$) — printed half-weight CN step | p. 8 (unnumbered); p. 10, Alg. 1 | **As printed: does NOT reproduce Table 3** ($1.51\times 10^{-3}$ with $f(\tau/2)$, $1.96\times 10^{-3}$ with avg $f$, vs $3.53\times 10^{-3}$); default linear Step 1 ($\Phi$ frozen at $V^0$) calibrated by independent implementations (2D rectangular); authors' own code **unconfirmed** | **High** |
| LGL nodes & differentiation matrix $\mathbf{D}$ | p. 4, Def. 2.1 | **Verified Exact on $[-1, 1]$** (descending order; ascending flips corner signs) | Pass |
| Rectangular discrete Laplacian $\Delta^{(2)}$ | p. 8, Section 4 | **DISCREPANCY: missing domain scaling & $I_{M_x}$ size mismatch** | **High** |
| Proposition 1 symmetry claim for $-\Delta^{(2)}$ | p. 8, Section 4.1.1 | **Symmetry FALSE** (1D $\|A-A^T\|_2=7.92$, $\|A-A^T\|_F=14.34$ at $M=6$), **conclusion survives on rectangles** (1D sym-part min eig $= 2.38$) | Medium |
| 2D 8-node & 3D 20-node FBM mappings & cofactors | pp. 5–6, Secs. 3.1–3.2, Eqs. (3.1)–(3.5) | **Formulas Verified Exact**; minor text/range/size typos; p. 6 "$C^1$" wording **uncertain** (garbled text extraction) | Low–Med |
| Theorem 1 sufficient condition (Eq. 4.13) on Tests 2 & 4 | pp. 8–9, 15, 17–19 | **Holds under default LHS $\Phi$** ($\Phi_{\text{eff}} = -\Phi_{\text{test}}$: $L=1$ in Test 2, $L=0$ in Test 4); violated $6.6\times\text{–}31\times$ (Table 7) and $12.4\times\text{–}49.4\times$ (Table 8) under literal RHS $\Phi$ | Medium |
| Nonlinearity list in Remark 4.1, §5.3.1 & Remark 5.1 | pp. 9, 13, 15 | **Corroborates $\Phi_{\text{eff}} = -\Phi_{\text{test}}$** ($v-v^3$ for Test 2, $-v^3$ in Rem. 4.1 for Test 4), **but omits Test 3's quadratic $v^2-v$ / $v-v^2$** | Low–Med |
| Lemma 4 indexing & Section 5 proof algebra | pp. 10–13, Section 5 | **Lemma 4 indexing bug & Sec. 5 RHS-$\Phi$ sign split verified**; remaining Section 5 proof algebra **not independently re-verified** | Medium |
| Tables 3–14 transcription & Convergence Orders (CO) | pp. 16–21, Tables 3–14 | **Verified Exact** (all 30 columns match; CO agreement $\le 1.4 \times 10^{-4}$) | Pass |
| Domain $\Omega_5$ stated definition vs Fig. 15 | p. 6, Fig. 4 vs p. 21, Fig. 15 | **UNRESOLVED CONTRADICTION** (stated solid $r\le 1$ has $v\in[0,1]$; Fig. 15 inferred hollow annulus has negative colour bar) | **Critical** |

---

## 2. Manufactured Solutions and Forcing Functions Audit

Define the linear fractional cable differential operator on the LHS of Eq. (1.4):

$$\mathcal{L}[v] := \partial_t v - {}_{0}^{RL}\mathcal{D}_t^{1-\alpha} \Delta v + {}_{0}^{RL}\mathcal{D}_t^{1-\beta} v.$$

From Eq. (1.4) (p. 2) combined with Eqs. (4.1)–(4.3) and (4.8) (pp. 6, 8), the paper's printed PDE form places $\Phi$ on the **right-hand side**:

$$\mathcal{L}[v] = \Phi(v) + f(\mathbf{x}, t). \tag{PDE-Printed-RHS}$$

If **(PDE-Printed-RHS)** is solved for $f$, it requires $f = \mathcal{L}[v] - \Phi(v)$. Conversely, placing $\Phi$ on the **left-hand side**:

$$\mathcal{L}[v] + \Phi(v) = f(\mathbf{x}, t) \tag{PDE-Default-LHS}$$

requires $f = \mathcal{L}[v] + \Phi(v)$.

For any separable solution $v(\mathbf{x}, t) = t^p \phi(\mathbf{x})$ with $p > 0$ (so $v(\mathbf{x}, 0) = 0$) and $\Delta \phi = \mu \phi$, using Eq. (1.6) (numerically verified to 10 digits):

$${}_{0}^{RL}\mathcal{D}_t^{\gamma}(t^p) = \frac{1}{\Gamma(1-\gamma)} \frac{d}{dt} \int_0^t (t-\zeta)^{-\gamma} \zeta^p\, d\zeta = \frac{\Gamma(p+1)}{\Gamma(p+1-\gamma)} t^{p-\gamma}.$$

Hence, with $\gamma = 1 - \alpha$ ($p+1-\gamma = p+\alpha$, $p-\gamma = p+\alpha-1$) and $\gamma = 1 - \beta$:

$$\mathcal{L}\left[t^p \phi(\mathbf{x})\right] = \phi(\mathbf{x}) \left[ p t^{p-1} - \mu \frac{\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1} + \frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1} \right]. \tag{A.1}$$

We now audit every test problem against **(PDE-Printed-RHS)**, **(PDE-Default-LHS)**, and Eq. (A.1).

---

### 2.1 Test 1 (2D Linear) — p. 15, Section 6.1

- **Exact solution:** $v(x,y,t) = t^p e^{x+y}$, $p = 2 + \frac{\alpha+\beta}{2}$, $\Phi(v) \equiv 0$.
- **Paper's printed forcing function (p. 15):**
  $$f_{\text{paper}}(x, y, t) = e^{x+y} \left[ p t^{p-1} - \frac{2\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1} + \frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1} \right].$$
- **Independent derivation:** $\partial_{xx}(e^{x+y}) + \partial_{yy}(e^{x+y}) = 2 e^{x+y}$ ($\mu = +2$). Substituting $\mu = +2$ and $\Phi \equiv 0$ into (A.1) reproduces $f_{\text{paper}}$ identically.
- **Substitution check:** $\mathcal{L}[v] - f_{\text{paper}} = 0$ identically.
- **Verdict:** **EXACT MATCH.**

---

### 2.2 Test 1 (3D Linear) — p. 15, Section 6.1

- **Exact solution:** $v(x,y,z,t) = t^p e^{x+y+z}$, $p = 3$, $\Phi(v) \equiv 0$.
- **Paper's printed forcing function (p. 15):**
  $$f_{\text{paper}}(x, y, z, t) = e^{x+y+z} \left[ p t^{p-1} - \frac{3\Gamma(p+1)}{\Gamma(p+\alpha)} t^{p+\alpha-1} + \frac{\Gamma(p+1)}{\Gamma(p+\beta)} t^{p+\beta-1} \right], \quad p = 3.$$
- **Independent derivation:** $\Delta(e^{x+y+z}) = 3 e^{x+y+z}$ ($\mu = +3$), $\Phi \equiv 0$. Substituting into (A.1) reproduces $f_{\text{paper}}$ identically.
- **Substitution check:** $\mathcal{L}[v] - f_{\text{paper}} = 0$ identically.
- **Verdict:** **EXACT MATCH.**

---

### 2.3 Test 2 (2D Nonlinear) — p. 15, Section 6.2

- **Exact solution & nonlinearity:** $v(x,y,t) = t^{13/4} \cos(x)\cos(y)$, $p = \frac{13}{4}$, $\Phi(v) = v^3 - v$.
- **Paper's printed forcing function (p. 15):**
  $$f_{\text{paper}}(x, y, t) = \cos(x)\cos(y)\left[ \frac{13}{4} t^{\frac{13}{4}-1} + \frac{2\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\alpha\right)} t^{\frac{13}{4}+\alpha-1} + \frac{\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\beta\right)} t^{\frac{13}{4}+\beta-1} \right] + \Phi(v).$$
- **Independent derivation:** $\Delta(\cos x \cos y) = -2\cos x \cos y$ ($\mu = -2 \implies -\mu = +2$). The linear bracket equals $\mathcal{L}[v]$ identically, so $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$.
- **Substitution checks:**
  - Into **(PDE-Printed-RHS)** (Eqs. 4.1–4.3, 4.8):
    $$\text{LHS} - \text{RHS} = \mathcal{L}[v] - \bigl(\Phi(v) + f_{\text{paper}}\bigr) = \mathcal{L}[v] - \bigl(\Phi(v) + \mathcal{L}[v] + \Phi(v)\bigr) = -2\Phi(v) = -2(v^3 - v) \ne 0.$$
  - Into **(PDE-Default-LHS)** ($\mathcal{L}[v] + \Phi(v) = f$):
    $$\text{LHS} - \text{RHS} = \bigl(\mathcal{L}[v] + \Phi(v)\bigr) - f_{\text{paper}} = 0 \quad \text{identically}.$$
- **Numerical Evidence, Theory-vs-Numerics Split & Resolution of Default Convention:**
  - The paper is internally inconsistent between the placement of $\Phi$ on the RHS in Eqs. (4.1)–(4.3), (4.8) and $+\Phi(v)$ in $f_{\text{paper}}$ (residual $-2\Phi(v)$).
  - In independent verification solvers, **$\Phi$ on the LHS** ($\mathcal{A} V + \tau\Phi(V) = \mathcal{B}$, residual $R(V) = \mathcal{A} V + \tau\Phi(V) - \mathcal{B}$, Jacobian $J(V) = \mathcal{A} + \tau\operatorname{diag}(\Phi'(V))$) with the printed $f_{\text{paper}}$ and full-weight linear Step 1 reproduces **Table 7 to all printed digits** (e.g., $3.68281\times 10^{-3}$ vs $3.6828\times 10^{-3}$ at $M = 10$ and $9.82951\times 10^{-4}$ vs $9.8295\times 10^{-4}$ at $M = 20$ for $\alpha=\beta=0.3$; within $0.003\%$ across $M = 10, 20, 30$ for all three $(\alpha, \beta)$ pairs).
  - *Empirical observation on RHS variants:* In the independent solver on Test 2 2D ($\alpha = \beta = 0.3, M = 10$, initialized from $V^{n-1}$ with up to 30 Newton iterations), placing $\Phi$ on the RHS with the printed $f_{\text{paper}}$ converges to a spurious large-amplitude branch (RMS error $\approx 26.01$), and placing $\Phi$ on the RHS with $f = \mathcal{L}[v] - \Phi(v)$ yields RMS error $\approx 58.22$ at $M = 10$ ($\approx 104.11$ at $M = 20$), consistent with landing on a wrong cubic root or non-dissipative instability rather than reproducing $3.6828\times 10^{-3}$.
  - *Corroboration from Remark 4.1, §5.3.1 & Remark 5.1 vs. Section 5 Stability Split:* Rewriting the LHS equation $\mathcal{L}[v] + \Phi_{\text{test}}(v) = f_{\text{paper}}$ in the RHS form $\mathcal{L}[v] = \Phi_{\text{eff}}(v) + f_{\text{paper}}$ gives $\Phi_{\text{eff}}(v) = -\Phi_{\text{test}}(v)$, which equals $v - v^3$ for Test 2 ($\Phi_{\text{test}} = v^3 - v$) and $-v^3$ for Test 4 ($\Phi_{\text{test}} = v^3$). These are **precisely** the globally one-sided Lipschitz nonlinearities analyzed in Remark 4.1 (p. 9: $\Phi(v) = -v^3$ with $L = 0$ and $\Phi(v) = v - v^3$ with $L = 1$), explaining why `v - v^3` appears in §5.3.1 (p. 13) and Remark 5.1 (p. 15) (only Test 3's quadratic $v^2 - v$ / $v - v^2$ is genuinely omitted there). Conversely, Lemma 5 & Remark 1 (pp. 10–11), Table 2 (p. 12), and the stability proof Eq. (5.6) (p. 11) treat $+\Phi_{\text{test}}(v)$ on the RHS as locally dissipative only (Remark 1 explicitly calls $v^3 - v$ *"the negative of the Allen–Cahn nonlinearity… not globally dissipative"*). Thus there is a genuine split inside the paper between its stability analysis (RHS $+\Phi_{\text{test}}$) and its Remark 4.1 / numerical solver (LHS $+\Phi_{\text{test}}$, i.e., RHS $-\Phi_{\text{test}}$).
- **Theorem 1 Check:** Under the calibrated LHS reading ($\Phi_{\text{eff}} = v - v^3$, $L = 1$), Theorem 1's condition Eq. (4.13) ($\tau L < \frac{3}{2} + \tau^\beta w_0^{(1-\beta)}$) **holds for every $\tau \le 0.4$ in Tables 7 and 8** (and holds unconditionally with $L = 0$ for Test 4, $\Phi_{\text{eff}} = -v^3$). Under the literal RHS reading ($\Phi = v^3 - v$, $\max|v| = 2^{13/4} \approx 9.5137$, $L_R = 3 R_0^2 - 1 \approx 270.53$), Eq. (4.13) is violated by **$6.6\times\text{–}31\times$** in Table 7 (2D).
- **Verdict:** **Linear terms VERIFIED EXACT; CRITICAL INTERNAL INCONSISTENCY on $\Phi$ placement (theory-vs-numerics split; default: $\Phi$ on LHS with printed $f$).**

---

### 2.4 Test 2 (3D Nonlinear) — p. 18, Section 6.2

- **Exact solution & nonlinearity:** $v(x,y,z,t) = t^{13/4} \cos(x)\cos(y)\cos(z)$, $p = \frac{13}{4}$, $\Phi(v) = v^3 - v$.
- **Paper's printed forcing function (p. 18):**
  $$f_{\text{paper}}(x, y, z, t) = \cos(x)\cos(y)\cos(z)\left[ \frac{13}{4} t^{\frac{13}{4}-1} + \frac{3\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\alpha\right)} t^{\frac{13}{4}+\alpha-1} + \frac{\Gamma\!\left(\frac{13}{4}+1\right)}{\Gamma\!\left(\frac{13}{4}+\beta\right)} t^{\frac{13}{4}+\beta-1} \right] + \Phi(v).$$
- **Independent derivation:** $\Delta(\cos x \cos y \cos z) = -3\cos x \cos y \cos z$ ($\mu = -3 \implies -\mu = +3$). Linear bracket equals $\mathcal{L}[v]$ identically; $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$.
- **Substitution checks:** Residual in **(PDE-Printed-RHS)** is $-2\Phi(v) = -2(v^3 - v) \ne 0$; residual in **(PDE-Default-LHS)** is $0$ identically.
- **Theorem 1 note:** Under the calibrated LHS convention ($\Phi_{\text{eff}} = v - v^3$, $L = 1$), Eq. (4.13) holds across Table 8 (3D); under the literal RHS convention, Eq. (4.13) is violated by **$12.4\times\text{–}49.4\times$** across Table 8.
- **Minor text error (p. 18):** Introduces $f(x,y,z,t)$ as *"and the corresponding nonlinearity is given by"* instead of *"source term"*.
- **Verdict:** **Linear terms VERIFIED EXACT; CRITICAL INTERNAL INCONSISTENCY on $\Phi$ placement (default: $\Phi$ on LHS with printed $f$).**

---

### 2.5 Test 3 (2D Nonlinear on $\Omega_1$–$\Omega_4$) — p. 18, Section 6.3

- **Exact solution & nonlinearity:** $v(x,y,t) = t^3 \sin(\pi x)\sin(\pi y)$, $p = 3$, $\Phi(v) = v^2 - v$.
- **Paper's printed forcing function (p. 18, both compact and explicitly expanded):**
  $$\begin{aligned} f_{\text{paper}}(x, y, t) &= \sin(\pi x)\sin(\pi y)\left[ 3 t^2 + \frac{2\pi^2 \Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \right] + \Phi(v) \\ &= \sin(\pi x)\sin(\pi y)\left[ 3 t^2 + \frac{2\pi^2 \Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \right] + \left(t^3\sin(\pi x)\sin(\pi y)\right)^2 - t^3\sin(\pi x)\sin(\pi y). \end{aligned}$$
- **Independent derivation:**
  - $\partial_t v = 3 t^2 \sin(\pi x)\sin(\pi y)$.
  - $\Delta(\sin(\pi x)\sin(\pi y)) = -2\pi^2 \sin(\pi x)\sin(\pi y)$ ($\mu = -2\pi^2$).
  - $-{}_{0}^{RL}\mathcal{D}_t^{1-\alpha}\Delta v = +2\pi^2 \frac{\Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} \sin(\pi x)\sin(\pi y) = \frac{12\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha} \sin(\pi x)\sin(\pi y)$.
  - $+{}_{0}^{RL}\mathcal{D}_t^{1-\beta} v = +\frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \sin(\pi x)\sin(\pi y) = \frac{6}{\Gamma(3+\beta)} t^{2+\beta} \sin(\pi x)\sin(\pi y)$.
  - Linear bracket equals $\mathcal{L}[v]$ identically; $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$.
- **Substitution checks:** Residual in **(PDE-Printed-RHS)** is $-2\Phi(v) = -2(v^2 - v) \ne 0$; residual in **(PDE-Default-LHS)** is $0$ identically.
- **Verdict:** **Linear terms VERIFIED EXACT; CRITICAL INTERNAL INCONSISTENCY on $\Phi$ placement (default: $\Phi$ on LHS with printed $f$).**

---

### 2.6 Test 4 (3D Nonlinear on $\Omega_5$–$\Omega_6$) — p. 19, Section 6.4

- **Exact solution & nonlinearity:** $v(x,y,z,t) = t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)$, $p = 3$, $\Phi(v) = v^3$.
- **Paper's printed forcing function (p. 19):**
  $$f_{\text{paper}}(x, y, z, t) = \sin(\pi x)\sin(\pi y)\sin(\pi z)\left[ 3 t^2 + \frac{18\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha} + \frac{6}{\Gamma(3+\beta)} t^{2+\beta} \right] + \Phi(v).$$
- **Independent step-by-step derivation (special attention to Laplacian and coefficients):**
  1. Time derivative: $\partial_t v = 3 t^2 \sin(\pi x)\sin(\pi y)\sin(\pi z)$.
  2. Spatial Laplacian in 3D:
     $$\partial_{xx} v = -\pi^2 v, \quad \partial_{yy} v = -\pi^2 v, \quad \partial_{zz} v = -\pi^2 v \implies \Delta v = -3\pi^2 t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z).$$
  3. Fractional diffusion term:
     $${}_{0}^{RL}\mathcal{D}_t^{1-\alpha}(t^3) = \frac{\Gamma(4)}{\Gamma(3+\alpha)} t^{2+\alpha} = \frac{6}{\Gamma(3+\alpha)} t^{2+\alpha},$$
     $$-{}_{0}^{RL}\mathcal{D}_t^{1-\alpha} \Delta v = 3\pi^2 \cdot \frac{6}{\Gamma(3+\alpha)} t^{2+\alpha} \sin(\pi x)\sin(\pi y)\sin(\pi z) = \frac{18\pi^2}{\Gamma(3+\alpha)} t^{2+\alpha} \sin(\pi x)\sin(\pi y)\sin(\pi z).$$
     **Result:** **No Laplacian or coefficient discrepancy:** $18\pi^2 = 3\pi^2 \cdot \Gamma(4) = 3\pi^2 \cdot 6$ is exact.
  4. Fractional leakage term:
     $$+{}_{0}^{RL}\mathcal{D}_t^{1-\beta} v = \frac{\Gamma(4)}{\Gamma(3+\beta)} t^{2+\beta} \sin(\pi x)\sin(\pi y)\sin(\pi z) = \frac{6}{\Gamma(3+\beta)} t^{2+\beta} \sin(\pi x)\sin(\pi y)\sin(\pi z).$$
     **Result:** The coefficient $6 = \Gamma(4)$ is exact.
- **Substitution checks:** Residual in **(PDE-Printed-RHS)** is $-2\Phi(v) = -2 v^3 \ne 0$; residual in **(PDE-Default-LHS)** is $0$ identically.
- **Verdict:** **Linear terms ($3t^2$, $18\pi^2/\Gamma(3+\alpha)$, $6/\Gamma(3+\beta)$) and Test 4 Laplacian VERIFIED EXACT; CRITICAL INTERNAL INCONSISTENCY on $\Phi$ placement (default: $\Phi$ on LHS with printed $f$).**

---

## 3. Temporal Discretization Audit (BDF2, WSGD, History Terms, First Time Step)

### 3.1 BDF2 Formula (p. 4, Lemma 1, Eq. 2.1)

- **Paper's expression:** $\partial_t v^n = \frac{3 v^n - 4 v^{n-1} + v^{n-2}}{2\tau} + \mathcal{R}_n^{(\tau)}$, $n \ge 2$.
- **Independent derivation:** Expanding $v^{n-1}$ and $v^{n-2}$ around $t_n$:
  $$\frac{3 v(t_n) - 4\left(v - \tau v' + \frac{\tau^2}{2} v'' - \frac{\tau^3}{6} v'''\right) + \left(v - 2\tau v' + 2\tau^2 v'' - \frac{4\tau^3}{3} v'''\right)}{2\tau} = v'(t_n) - \frac{\tau^2}{3} v'''(t_n) + \mathcal{O}(\tau^3).$$
  Thus $\mathcal{R}_n^{(\tau)} = +\frac{\tau^2}{3} v'''(t_n) + \mathcal{O}(\tau^3) = \mathcal{O}(\tau^2)$ for $v \in C^3[0, T]$.
- **Verdict:** **VERIFIED EXACT.**

### 3.2 Second-Order WSGD Weights, Indexing, and History Terms (p. 4, Lemma 2; p. 8, Eq. 4.3; pp. 9–10, Lemma 3)

- **Paper's expression (Eq. 2.2):**
  $${}_{0}^{RL}\mathcal{D}_t^\gamma v^n = \tau^{-\gamma} \sum_{k=0}^{n} w_k^{(\gamma)} v^{n-k} + \mathcal{R}_n^{(\gamma)}, \qquad w_0^{(\gamma)} = \theta_1 g_0^{(\gamma)}, \quad w_k^{(\gamma)} = \theta_1 g_k^{(\gamma)} - \theta_2 g_{k-1}^{(\gamma)} \; (k \ge 1),$$
  with $\theta_1 = 1 + \frac{\gamma}{2}$, $\theta_2 = \frac{\gamma}{2}$, $g_k^{(\gamma)} = (-1)^k \binom{\gamma}{k}$.
- **Independent derivation:** Combining the shifted Grünwald–Letnikov operators with shifts $(p, q) = (0, -1)$:
  $$\lambda_1 \mathcal{A}_{\tau, 0}^\gamma v(t_n) + \lambda_2 \mathcal{A}_{\tau, -1}^\gamma v(t_n) = \tau^{-\gamma} \left[ \lambda_1 \sum_{k=0}^{n} g_k^{(\gamma)} v^{n-k} + \lambda_2 \sum_{k=0}^{n-1} g_k^{(\gamma)} v^{n-1-k} \right].$$
  In Fourier space, setting $\lambda_1 + \lambda_2 = 1$ and eliminating the $\mathcal{O}(s)$ term yields $\lambda_1 = 1 + \frac{\gamma}{2} = \theta_1$, $\lambda_2 = -\frac{\gamma}{2} = -\theta_2$, and:
  $$\left(\frac{1 - e^{-s}}{s}\right)^\gamma \left(1 + \frac{\gamma}{2} - \frac{\gamma}{2} e^{-s}\right) = 1 + \left(-\frac{\gamma^2}{8} - \frac{5\gamma}{24}\right) s^2 + \mathcal{O}(s^3).$$
  Shifting the second sum gives $w_0^{(\gamma)} = \theta_1 g_0^{(\gamma)}$ and $w_k^{(\gamma)} = \theta_1 g_k^{(\gamma)} - \theta_2 g_{k-1}^{(\gamma)}$ for $k \ge 1$.
- **Matrix form (Eq. 4.3, p. 8):** Separating $k = 0$ from $k = 1, \dots, n$ in Eq. (4.2) and multiplying by $\tau$ yields $\mathcal{A}$ and the history RHS $\mathcal{B}^{(n)}$ algebraically from Eq. (4.1) (verified). Since $V^0 = 0$ in all four tests, the $k = n$ history term vanishes.
- **Positivity (Lemma 3, pp. 9–10):** Independently verified in SymPy/NumPy ($h_\gamma'(x) \ge 0$, $h_\gamma(0) = \cos(\gamma\pi/2) > 0$, $f_\gamma(x) \ge 0$).
- **Empirical order verification:** Observed WSGD convergence order is **2.0** for $p \in \{2.1, 2.5, 3, 13/4\}$ and $\gamma \in \{0.1, 0.5, 0.9\}$.
- **Verdict:** **VERIFIED EXACT.**

### 3.3 First Time-Step Starting Scheme ($n = 1$) — p. 8 (unnumbered) & p. 10 (Algorithm 1)

- **Paper's printed half-weight "Crank–Nicolson" expression (p. 8, left column, bottom) — *as printed; does not reproduce Table 3*:**
  $$\begin{cases} \mathcal{A} = \left( 1 + \frac{1}{2} \tau^\beta w_0^{(1-\beta)} \right) I - \frac{1}{2} \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)}, \\[4pt] \mathcal{F}^{(1/2)} = V^0 + \frac{1}{2} \tau^\alpha w_1^{(1-\alpha)} \Delta^{(2)} V^0 - \frac{1}{2} \tau^\beta w_1^{(1-\beta)} V^0 + \tau \Phi\!\left(V^{1/2}\right) + \tau f^{1/2}. \end{cases}$$
- **Independent derivation & numerical audit:**
  1. **Failure of the printed half-weight formula to reproduce Table 3:** In independent verification solvers, the printed half-weight scheme **does not reproduce Table 3** whether $f^{1/2}$ is evaluated at $t_{1/2} = \tau/2$ or as the endpoint average $\frac{1}{2}(f(0) + f(\tau))$. Specifically, for Test 1 2D ($\alpha = \beta = 0.5$) at $M = 4$ (where Table 3 reports $3.5267 \times 10^{-3}$ and $\mathrm{CO} = 2.0536$ at $M = 8$):
     - Evaluating $f^{1/2} = f(\tau/2)$ yields $1.5077 \times 10^{-3}$, and evaluating $f^{1/2} = \frac{1}{2}(f(0) + f(\tau))$ yields $1.9629 \times 10^{-3}$. *(Note: an earlier note quoting $\approx 2.39 \times 10^{-3}$ and $\mathrm{CO} \approx 1.8$ did not specify its $f^{1/2}$/BC variant and is marked unverified; all tested half-weight variants fail to match $3.5267 \times 10^{-3}$.)*
  2. **Default Step 1 (inferred LINEAR full-weight step — $\Phi$ frozen at $V^0$):**
     $$\left(1 + \tau^\beta w_0^{(1-\beta)}\right) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0),$$
     consistent with Algorithm 1 (p. 10, Lines 6–7) describing Step 1 as a linear solve. Independent implementations reproduced **Tables 3, 4, and 7 to printed precision** (e.g., $3.52669\times 10^{-3}$ at $M=4$ and $8.49491\times 10^{-4}$ at $M=8$ for Table 3, $\alpha=\beta=0.5$) using $\Phi$ on the LHS and this linear Step 1.
  3. **Labelled diagnostic alternative (implicit Newton Step 1):** Treating $\Phi$ implicitly via Newton's method in Step 1 yields a **$0.17\%$ error** at $M = 10$ for Table 7 ($\alpha = \beta = 0.3$). This implicit variant is retained strictly as a labelled diagnostic.
  4. **Structural ambiguities in the printed Step 1:** $V^{1/2}$ is never defined in the paper, while Algorithm 1 (p. 10, Lines 6–7) describes Step 1 as a *linear* system solve; for $V^0 \ne 0$, averaging WSGD at $n=0$ and $n=1$ would also omit $+\frac{1}{2}\tau^\alpha w_0^{(1-\alpha)}\Delta^{(2)} V^0 - \frac{1}{2}\tau^\beta w_0^{(1-\beta)} V^0$.
  5. **Status & explicit limitation (Inference vs. Paper Fact):** **Calibrated by two independent implementations (2D rectangular); authors' own code unconfirmed.** The paper states the half-weight "Crank–Nicolson" step on p. 8 (which does not reproduce Table 3); the linear full-weight step is an inferred default whose match to the authors' own code remains unconfirmed.
- **Verdict:** **HIGH-SEVERITY DISCREPANCY (printed half-weight step does not reproduce Table 3; linear full-weight Step 1 default calibrated by two independent implementations for 2D rectangular domains, implicit Step 1 retained as diagnostic; authors' own code unconfirmed).**

---

## 4. Legendre–Gauss–Lobatto Differentiation and Spatial Operators Audit

### 4.1 LGL Nodes and Reference Matrix $\mathbf{D}$ (p. 4, Def. 2.1)

- **Paper's expression:** $x_0 = 1$, $x_M = -1$, interior nodes $x_1, \dots, x_{M-1}$ are roots of $L_M'(x) = 0$; $(M+1)\times(M+1)$ matrix $\mathbf{D}$ with $\mathbf{D}_{00} = +\frac{M(M+1)}{4}$, $\mathbf{D}_{MM} = -\frac{M(M+1)}{4}$, $\mathbf{D}_{ii} = 0$ ($1 \le i \le M-1$), $\mathbf{D}_{ij} = \frac{L_M(x_i)}{L_M(x_j)}\frac{1}{x_i - x_j}$ ($i \ne j$).
- **Independent verification:** Exact for polynomials of degree $\le M$ under descending node ordering ($x_0 = +1, x_M = -1$). Ascending node order ($x_0 = -1, x_M = +1$) flips the corner signs ($\mathbf{D}_{00} = -\frac{M(M+1)}{4}, \mathbf{D}_{MM} = +\frac{M(M+1)}{4}$). In double precision, the measured polynomial derivative check $\|\mathbf{D} x^k - k x^{k-1}\|_\infty$ is $2 \times 10^{-13}$ at $M = 8$ and $8 \times 10^{-11}$ at $M = 32$.
- **Verdict:** **VERIFIED EXACT on $[-1, 1]$.**

### 4.2 Rectangular Discrete Laplacian $\Delta^{(2)}$ (p. 8, Section 4)

- **Paper's printed expression (p. 8):**
  $$\Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y}) + (I_{M_x} \otimes \mathbf{D}^2), \qquad \Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y} \otimes I_{M_z}) + (I_{M_x} \otimes \mathbf{D}^2 \otimes I_{M_z}) + (I_{M_x} \otimes I_{M_y} \otimes \mathbf{D}^2).$$
- **Discrepancy 1 (Missing physical domain scaling):**
  On $[a_x, b_x] \times [a_y, b_y]$, $\mathbf{D}_x = \frac{2}{b_x - a_x} \mathbf{D}$ and $\mathbf{D}_x^2 = \left(\frac{2}{b_x - a_x}\right)^2 \mathbf{D}^2$ (factor $4$ on $[0, 1]^d$; factor $4/\pi^2$ on $[0, \pi]^d$). Substituting the unscaled $\Delta^{(2)}$ solves on $[-1, 1]^d$ rather than the stated domain.
- **Discrepancy 2 (Matrix dimension mismatch in notation):**
  Definition 2.1 defines $\mathbf{D}$ of size $(M+1)\times(M+1)$, whereas p. 8 writes $I_{M_x}, I_{M_y}, I_{M_z}$ (size $M$). For **2D rectangular domains only**, $M$ is resolved as polynomial degree ($M+1$ nodes per axis); for 3D and FBM domains, $M$ vs $M+1$ remains unresolved.
- **Verdict:** **HIGH-SEVERITY NOTATIONAL OMISSION / DIMENSION MISMATCH.**

### 4.3 Non-Symmetry of $-\Delta^{(2)}$ in Proposition 1 (p. 8, Section 4.1.1)

- **Paper's statement (p. 8):** *"Under Dirichlet boundary conditions, the discrete Laplace operator $-\Delta^{(2)}$ is symmetric positive definite. Therefore, for any nonzero vector $V \in \mathbb{R}^{N_{\text{dof}}}$, $(-V^T \Delta^{(2)} V) > 0$."*
- **Independent verification:**
  - The symmetry claim is **FALSE** for Euclidean LGL collocation on $[-1, 1]$: at $M = 6$ ($5 \times 5$ interior matrix $A = -\mathbf{D}_{\text{int}}^2$), $\|A - A^T\|_2 = 7.9163$ and $\|A - A^T\|_F = 14.3358$ (in 2D on $[-1,1]^2$, $\|A_{2\text{D}} - A_{2\text{D}}^T\|_2 = 15.8325$). *(An earlier unverified figure of $6.86$ at $M = 6$ has been replaced by these exact values.)*
  - However, **Proposition 1's conclusion survives on rectangles**:
    1. All eigenvalues of $-\mathbf{D}_{\text{int}}^2$ are real and strictly positive (at $M = 6$: $\{2.4674, 9.8754, 21.4709, 50.1246, 56.0617\}$);
    2. Its symmetric part $\frac{1}{2}(-\mathbf{D}_{\text{int}}^2 - (\mathbf{D}_{\text{int}}^2)^T)$ is positive definite (minimum eigenvalue $= 2.3781$ at $M = 6$ in 1D, $2.3626$ at $M = 8$; $4.7562$ at $M = 6$ in 2D);
    3. Hence the quadratic-form argument $(-V^T \Delta^{(2)} V) > 0$ still holds on rectangles (and $-W_{\text{int}} \mathbf{D}_{\text{int}}^2$ is SPD under LGL quadrature weighting $W_{\text{int}}$).
- **Verdict:** **FALSE SYMMETRY CLAIM; CONCLUSION SURVIVES ON RECTANGLES.**

### 4.4 2D & 3D FBM Shape Functions, Jacobians, and Cofactors (pp. 5–6, Sections 3.1–3.2)

- **2D 8-node serendipity shape functions $\psi_1, \dots, \psi_8$ (p. 5), Jacobian $\mathcal{J}$, and cofactors $\gamma_{11}, \dots, \gamma_{22}$ (Eqs. 3.1–3.2):** Partition of unity, Kronecker delta property, and exact adjugate match **VERIFIED EXACT** via SymPy.
- **3D 20-node serendipity shape functions $\psi_1, \dots, \psi_{20}$ (p. 5), Jacobian $\mathcal{J}$, and cofactors $\gamma_{11}, \dots, \gamma_{33}$ (p. 6):** Partition of unity, Kronecker delta property, and exact $3\times 3$ adjugate match **VERIFIED EXACT** via SymPy.
- **Minor errors, omissions & uncertain text in Section 3:**
  1. **p. 5, Section 3.2 text:** Says 3D blocks have *"twenty nodes and **eight edges**"* (a hexahedron has **12 edges** and **8 vertices**).
  2. **p. 5, Section 3.2 range:** Prints *"$-1 \le \xi, \eta \le 1$"* — omits $\zeta$ (should be $-1 \le \xi, \eta, \zeta \le 1$).
  3. **p. 5, Eq. (3.4) & p. 6, Eq. (3.5):** Diagonal matrix $\mathcal{B}_{ik}$ is indexed $(1), \dots, (M^2)$ (reused verbatim in 3D Eq. 3.5).
  4. **p. 6, Section 3.3 continuity wording [UNCERTAIN]:** The continuity-order wording on p. 6 (visually resembling $C^1$ continuity at block interfaces) is **garbled in text extraction and remains uncertain** (not independently verified). Mathematically, 8-node and 20-node isoparametric serendipity mappings provide $C^0$ geometric continuity.
  5. **pp. 5–6, Eqs. (3.3), (3.5):** Kronecker-product definitions of $\mathbf{D}_\xi, \mathbf{D}_\eta, \mathbf{D}_\zeta$ and nodal flattening order are never explicitly written.

---

## 5. Audit of Theoretical Proofs (Section 4.1 & Section 5)

> **Verification Scope Limitation:** In the independent verification report, the Section 5 proof algebra was **not independently checked beyond the Lemma 4 indexing bug**, which was accepted by inspection. The remaining Section 5 entries below (Eqs. 5.8–5.16, Corollary 1, Eq. 5.35) are from the initial manuscript audit and remain unverified by the independent checker.

| Location | Paper Statement / Equation | Audit Finding | Independent Check Status |
| :--- | :--- | :--- | :--- |
| p. 4, Sec. 2 | $\mathcal{P}(\omega_x)$ defined as piecewise polynomials on $[x_{j-1}, x_j]$; 3D space written $\mathcal{P}(\lambda)$ | Inconsistent with global degree-$M$ spectral polynomials on $[-1, 1]$ per block; $\mathcal{P}(\lambda)$ is a typo for $\mathcal{P}(\omega)$. | Initial audit |
| pp. 8–9, Thm. 1 & Rem. 4.1 | $\tau L_R < \frac{3}{2} + \tau^\beta w_0^{(1-\beta)}$ (Eq. 4.13); analyzes $\Phi = -v^3$ ($L=0$) & $v-v^3$ ($L=1$) | **Holds under default LHS $\Phi$** ($\Phi_{\text{eff}} = -\Phi_{\text{test}}$: $L=1$ in Test 2, $L=0$ in Test 4, matching Rem. 4.1). Violated by **$6.6\times\text{–}31\times$** (Table 7) and **$12.4\times\text{–}49.4\times$** (Table 8) under literal RHS $\Phi(v)=v^3-v$. | **Verified** |
| pp. 10–12, Lem. 5, Rem. 1, Table 2, Eq. (5.6) | Stability proof treats $+\Phi_{\text{test}}(v)$ on RHS ($v^3-v, v^2-v, v^3$) as locally dissipative only | **Theory-vs-numerics split:** Section 5 stability analyzes RHS $+\Phi_{\text{test}}$, whereas Remark 4.1 and Tables 7–14 correspond to LHS $+\Phi_{\text{test}}$ (i.e., RHS $-\Phi_{\text{test}}$). | **Verified** |
| p. 13, §5.3.1 & p. 15, Rem. 5.1 | Lists nonlinearities considered in the work as $\Phi(v) = v^3,\; v - v^3,\; v^3 - v$ | **Corroborates $\Phi_{\text{eff}} = -\Phi_{\text{test}}$:** $v - v^3$ is Test 2's effective RHS reaction ($-(v^3 - v)$), not an "unused" function; **genuinely omits** Test 3's quadratic $v^2 - v$ (or $v - v^2$). | **Verified** |
| p. 10, Lemma 4 | Discrete Grönwall: $v^n \le \mathfrak{C} + \sum_{j=1}^n \nu_j + \sum_{j=1}^n h_j v^j \implies v^n \le (\mathfrak{C}+\sum_{j=1}^n \nu_j)\exp(\sum_{j=1}^{n-1} h_j)$ | **Indexing bug:** RHS sum includes $j = n$ ($h_n v^n$) without absorbing it; standard form sums to $n-1$ (as used in Eq. 5.52, but not in Eq. 5.14). | **Accepted by inspection** |
| p. 11, Eq. (5.7) & p. 13, Eq. (5.37) | BDF2 energy identities | Algebraically exact via SymPy. | Not independently re-checked |
| p. 11, Eq. (5.8) $\to$ (5.13) | Clearing $\frac{1}{2}$ on LHS of (5.8) without doubling RHS in (5.13) | Initial audit notes missing factor of 2 on RHS terms of (5.13). | **Not independently checked** |
| p. 11, Eq. (5.14) $\to$ (5.15) | $\|\mathbf{V}^1\|_H^2$ dropped in (5.15); $C_4 = 2\nu_R + 1$; $\sum_{n=2}^m$ includes $n=m$ | Initial audit notes three algebraic slips between (5.14) and (5.15). | **Not independently checked** |
| pp. 11–12, Cor. 1 | Writes $C_R = R^4|\Omega|$ (and $R^3|\Omega|$) then also multiplies by $|\Omega|$ as $2R^4|\Omega|T$ | Initial audit notes notation clash with Lemma 5 / Remark 1 ($C_R = R^4$). | **Not independently checked** |
| p. 13, Eq. (5.35) | Error equation puts ${}_0^{RL}\mathcal{D}_t^{1-\beta} z^n$ on RHS | Initial audit notes discrete WSGD operator on $z^n$ is replaced by continuous operator. | **Not independently checked** |

---

## 6. Geometric & Numerical Data Consistency Audit (Tables 3–14 & Figs. 5–16)

1. **Table 3–14 Transcription & Convergence Orders (CO) [VERIFIED]:** All 30 $(\alpha, \beta)$ columns across Tables 3–14 match independent re-extraction. Recomputing all 84 CO entries via $\log(\mathcal{E}_1/\mathcal{E}_2)/\log(M_2/M_1)$ agrees with the printed CO values to within **$1.4 \times 10^{-4}$** (4-significant-digit rounding).
2. **2D Rectangular Conventions [RESOLVED FOR 2D RECTANGULAR DOMAINS ONLY] vs. 3D & FBM [UNRESOLVED]:**
   - For **2D rectangular domains** (Tables 3, 4, 7): $M$ is the polynomial degree ($M+1$ LGL nodes per coordinate direction), the reported error is the **plain RMS over all $(M+1)^2$ nodes at $t = T$** (not the integral $L^2$ norm; on $[0,\pi]^2$, an integral norm would be $\approx \pi$ times larger), $\Phi$ is on the LHS (Table 7), and the default linear Step 1 ($\Phi$ frozen at $V^0$) reproduces Tables 3, 4, and 7 to printed precision across **two independent implementations** (*calibrated by two independent implementations [2D rectangular]; authors' own code unconfirmed*; implicit Newton Step 1 diagnostic gives $0.17\%$ error at $M=10$ for Table 7, $\alpha=\beta=0.3$).
   - For **3D rectangular domains** (Tables 5, 6, 8): independent probe on $[0, 1]^3$, $p = 3$, degree $M$ ($M+1$ nodes/axis), linear Step 1 gives:
     - $\alpha = \beta = 0.25$: at $M = 5, 10, 15$, plain RMS $= 8.5418\times 10^{-4}$ ($-17.63\%$), $2.9081\times 10^{-4}$ ($-14.71\%$), $1.4227\times 10^{-4}$ ($-11.94\%$) and LGL-weighted integral $L^2 = 1.6185\times 10^{-3}$ ($+56.07\%$), $5.1085\times 10^{-4}$ ($+49.83\%$), $2.4351\times 10^{-4}$ ($+50.72\%$) vs. Table 5 ($1.0370\times 10^{-3}$, $3.4096\times 10^{-4}$, $1.6156\times 10^{-4}$).
     - $\alpha = \beta = 0.50$ (*exact setting producing the previously stated "$\approx 60\%$ too high" entry*): at $M = 5, 10, 15$, plain RMS $= 1.7510\times 10^{-3}$ ($+59.91\% \approx +60\%$), $4.5114\times 10^{-4}$ ($+28.51\%$), $2.0223\times 10^{-4}$ ($+19.02\%$) and LGL-weighted integral $L^2 = 3.3249\times 10^{-3}$ ($+203.65\%$), $7.9399\times 10^{-4}$ ($+126.17\%$), $3.4677\times 10^{-4}$ ($+104.09\%$) vs. Table 5 ($1.0950\times 10^{-3}$, $3.5105\times 10^{-4}$, $1.6991\times 10^{-4}$).
     - Because spatial spectral error on smooth solutions ($e^{x+y+z}$) is negligible at $M \ge 5$ relative to the $\mathcal{O}(\tau^2)$ temporal error, $M$ vs $M+1$ interior accuracy alone is not the cause: testing full vs half Step 1 with $M$ vs $M+1$ nodes at $M = 5$ gives plain RMS in $[8.24\times 10^{-4}, 1.15\times 10^{-3}]$ (vs $1.0370\times 10^{-3}$ at $\alpha=\beta=0.25$) and $[1.23\times 10^{-3}, 1.75\times 10^{-3}]$ (vs $1.0950\times 10^{-3}$ at $\alpha=\beta=0.50$), while testing $p = 2 + (\alpha+\beta)/2$ gives $2.50\times 10^{-4}, 7.47\times 10^{-4}, 2.52\times 10^{-3}$ (vs $1.0370\times 10^{-3}, 1.0950\times 10^{-3}, 3.2726\times 10^{-3}$). 3D conventions remain **BLOCKED / unresolved** (not reproduced).
   - For **FBM domains** (Tables 9–14): on $\Omega_1$, a single natural 8-node block using the 2D settings gives results approximately **17% too low for $M \ge 8$** and substantially off at $M = 4$; moreover, **Fig. 11 left** displays a dark cross at $(x, y) \approx (1, 1)$ (and **Fig. 12 left** a dark band at $y \approx 0$, **Fig. 13 left** dark lines at $x = 0.5, y = 0.5$, **Fig. 14 left** dark spokes along the axes), indicating multi-block decompositions (and/or $\sin(\pi x)\sin(\pi y) = 0$ nodal lines on $\Omega_1, \Omega_2, \Omega_4$), so a single-block $\Omega_1$ test may also use the wrong block topology. All FBM cases remain **BLOCKED / unresolved** (not reproduced).
3. **$\Omega_2$ Geometry Check:** Exact boundary intersections are $(1.125, -1)$, $(2.125, -1)$, $(1.115563, 0.961510)$, and $(2.081401, 0.806976)$, with area $\approx \mathbf{1.884}$.
4. **$\Omega_5$ Stated Definition vs. Fig. 15 Inference (p. 6, Fig. 4 vs. p. 21, Fig. 15):**
   - **Paper explicitly states:** solid quarter-cylinder $\Omega_5 = \{(x,y,z) \in \mathbb{R}_+^3 \mid 0 \le x^2 + y^2 \le 1,\; 0 \le z \le 1\}$ (Fig. 4 left), on which $v(x,y,z,1) = \sin(\pi x)\sin(\pi y)\sin(\pi z) \in [0, 1]$ everywhere (strictly non-negative).
   - **Figure-based inference (NOT stated by paper):** Fig. 15 appears to plot a **hollow quarter-annular cylinder** ($1 \le x^2 + y^2 \le 2$, $x, y \ge 0$, $0 \le z \le 1$), whose colour bar extends into negative values ($[-0.8, +0.6]$). The **exact annulus** gives a minimum of **$-0.867$**; a **mapped 20-node block** gives a minimum of **$-0.8387$** (range $[-0.8387, +0.6331]$).
5. **$\Omega_6$ Stated Definition vs. Fig. 16 Inference (p. 6, Fig. 4 vs. p. 21, Fig. 16):**
   - **Paper explicitly states:** sphere $(x-\frac{1}{2})^2+(y-\frac{1}{2})^2+(z-\frac{1}{2})^2 \le \frac{1}{4}$ (radius $0.5$, centre $(0.5, 0.5, 0.5)$).
   - **Figure-based inference (NOT stated by paper):** Fig. 16 appears to be a **single 20-node block** mapped to the sphere; independent reconstruction reproduces bounding box $\approx [0.0816, 0.9184]$, face-centre radius $\approx 0.4184$, and boundary range $\approx [0.197, 0.261]$.
6. **Error Norm Scaling Observation on Nonrectangular 2D Domains ($\Omega_1$–$\Omega_4$):**
   - Comparing Table 9–12 errors at $M = 32$ against visual peak errors in Figs. 11–14 ($\Omega_1$ area $3.00$: $3.61\times 10^{-4}/1.0\times 10^{-3} \approx 0.361$; $\Omega_2$ area $\mathbf{1.884}$: $3.05\times 10^{-4}/8.5\times 10^{-4} \approx 0.359$; $\Omega_3$ area $0.75$: $9.03\times 10^{-5}/2.5\times 10^{-4} \approx 0.361$; $\Omega_4$ area $3.14$: $4.17\times 10^{-5}/1.2\times 10^{-4} \approx 0.348$) suggests an area-independent norm, but the exact FBM error norm and node-count convention remain **unresolved** (e.g., $\Omega_1$ is still $\approx 17\%$ off under 2D rectangular settings).
7. **Table 9 CPU-Column Ambiguity (p. 19):** Table 9 lists a single `CPU(s)` column under two $(\alpha, \beta)$ groups ($(0.2, 0.5)$ and $(0.4, 0.8)$); the paper does not establish which group it belongs to.
