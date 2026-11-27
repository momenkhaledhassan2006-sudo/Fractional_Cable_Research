# Unresolved Questions, Ambiguities, and Inconsistencies

**Source Paper:** A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *Eng. Anal. Bound. Elem.* **194** (2027) 107117 ([paper.pdf](file:///d:/Fractional_Cable_Research/paper.pdf)).

> **Discipline Note:** Every item below strictly separates **Facts stated in the paper** from **Analytical observations / inferences** and **Independent verification findings**. Items resolved for **2D rectangular domains only** are kept strictly distinct from **3D and FBM** items that remain unresolved.

---

## Summary of Remaining Unresolved Items & Verification Limitations

**Unresolved implementation information (must NOT be silently filled in):**
1. Seed points and exact block topology for $\Omega_1$–$\Omega_6$ (though Figs. 11–14 show visual dark bands suggestive of multi-block interfaces and/or nodal zero-lines; see Q6).
2. The inter-block interface-coupling scheme.
3. The authors' actual first-step formula and its treatment of $\Phi$ (linear Step 1 with $\Phi$ frozen at $V^0$ is calibrated by independent implementations for 2D rectangular domains, while the authors' own code remains unconfirmed).
4. The 3D conventions used for Tables 5, 6, and 8 — **BLOCKED** (spatial spectral error is negligible at $M \ge 5$ so temporal error dominates; neither $M$ vs $M+1$ nodes, full vs half Step 1, plain RMS vs LGL-weighted $L^2$, nor $p = 2+(\alpha+\beta)/2$ reproduces Table 5; see Q4/Q5).
5. The cause of the $\Omega_1$ discrepancy ($\approx 17\%$ too low for $M \ge 8$ and substantially off at $M = 4$ under a single natural 8-node block) — Fig. 11 left shows a dark cross at $(1, 1)$ consistent with a $2\times 2$ 4-block split (and/or $\sin(\pi x)\sin(\pi y)=0$ nodal lines), alongside open norm, node-count ($M$ vs $M+1$), and seed-point conventions.
6. Which $(\alpha, \beta)$ group is associated with the single `CPU(s)` column in Table 9.
7. The spatial resolutions $M$ used for Figures 7, 8, 10, 15, and 16.

**Verification scope limitations (NOT independently verified):**
- Section 5 proof algebra was **not** independently checked beyond the Lemma 4 indexing issue, which was accepted by inspection.
- The decoupled-block explanation for Figure 13 was **not** independently verified; only the dark interface lines were confirmed.
- The $C^1$-continuity wording on page 6 is garbled in text extraction and remains **uncertain**.

---

## Q1. Placement / Sign of the Nonlinear Reaction Term $\Phi(v)$ [CRITICAL — INTERNAL PAPER INCONSISTENCY; DEFAULT RESOLVED TO LHS]

### Facts Stated in the Paper
1. Eq. (1.4) (p. 2) states $\partial_t v - {}_{0}^{RL}\mathcal{D}_t^{1-\alpha}\Delta v + {}_{0}^{RL}\mathcal{D}_t^{1-\beta} v = f(\mathbf{x}, t, v)$.
2. Eqs. (4.1)–(4.3) and (4.8) (pp. 6, 8) place $\Phi$ on the **right-hand side**, splitting the RHS as $\Phi(v^n) + f^n$ and writing $\mathcal{A} V^n - \tau\Phi(V^n) = \mathcal{G}^{(n)}$.
3. In Test 2 2D (p. 15), Test 2 3D (p. 18), Test 3 (p. 18, both compact and explicitly expanded as $+v^2 - v$), and Test 4 (p. 19), every printed forcing function has **$+\Phi(v)$** added to the linear operator $\mathcal{L}[v]$.
- **Actual nonlinearity-list & sign split across Sections 4–6 (Remark 4.1, p. 9; Lemma 5 & Remark 1, pp. 10–11; Table 2, p. 12; §5.3.1, p. 13; Remark 5.1, p. 15):**
  - Remark 4.1 (p. 9) analyzes $\Phi(v) = -v^3$ ($L = 0$) and $\Phi(v) = v - v^3$ ($L = 1$), alongside $\Phi(v) = v^3 - v$; §5.3.1 (p. 13) and Remark 5.1 (p. 15) list $\Phi(v) = v^3,\; v - v^3,\; v^3 - v$, **omitting Test 3's quadratic nonlinearity** ($v^2 - v$, or $v - v^2$).
  - Under the numerically supported LHS placement $\mathcal{L}[v] + \Phi_{\text{test}}(v) = f_{\text{paper}}$, the effective RHS reaction in Eq. (4.1)/(4.8) is $\Phi_{\text{eff}}(v) = -\Phi_{\text{test}}(v)$, which equals **$v - v^3$ for Test 2** and **$-v^3$ for Test 4** — explaining why Remark 4.1, §5.3.1, and Remark 5.1 include $v - v^3$ and $-v^3$.
  - Conversely, Lemma 5 & Remark 1 (pp. 10–11), Table 2 (p. 12), and the stability proof Eq. (5.6) (p. 11) treat $+\Phi_{\text{test}}(v)$ on the RHS ($v^3 - v$, $v^2 - v$, $v^3$) as locally dissipative only (Remark 1 calls $v^3 - v$ *"the negative of the Allen–Cahn nonlinearity… not globally dissipative"*), revealing a genuine **theory-vs-numerics sign split** in the paper.

### Independent Verification & Analytical Findings
- The paper is **internally inconsistent** regarding the placement of $\Phi$: substituting $f_{\text{paper}} = \mathcal{L}[v] + \Phi(v)$ into Eqs. (4.1)–(4.3) and (4.8) produces a residual discrepancy of exactly **$-2\Phi(v) \ne 0$**.
- **Numerical evidence favours $\Phi$ on the left-hand side:**
  - In independent verification solvers, using the printed forcing function $f_{\text{paper}}$ with **$\Phi$ on the LHS** and full-weight linear Step 1 reproduces Table 7 to all printed digits (e.g., $3.68281\times 10^{-3}$ at $M=10$, $9.82951\times 10^{-4}$ at $M=20$ for $\alpha=\beta=0.3$; within $0.003\%$ across $M = 10, 20, 30$ for all three $(\alpha, \beta)$ pairs).
  - *Empirical observations on RHS variants (Test 2 2D, $\alpha=\beta=0.3$, initialized from $V^{n-1}$, up to 30 Newton iterations):* Placing $\Phi$ on the RHS with the printed $f_{\text{paper}}$ converges to a spurious large-amplitude solution (RMS error $\approx 26.01$ at $M = 10$), and placing $\Phi$ on the RHS with $f = \mathcal{L}[v] - \Phi(v)$ yields RMS error $\approx 58.22$ at $M = 10$ ($\approx 104.11$ at $M = 20$), consistent with converging to a wrong cubic root or non-dissipative instability rather than reproducing Table 7.
- **Theorem 1 check:** Under the calibrated LHS placement ($\Phi_{\text{eff}} = -\Phi_{\text{test}}$), Theorem 1's condition Eq. (4.13) **holds for every $\tau$ in Tables 7–8 and 13–14** ($L = 1$ for Test 2 since $\tau \le 0.4 < \frac{3}{2} + \tau^\beta w_0^{(1-\beta)}$; $L = 0$ unconditionally for Test 4). Under the literal RHS placement for Test 2 ($\Phi(v) = v^3 - v$), Eq. (4.13) is violated by **$6.6\times\text{–}31\times$** in Table 7 (2D) and **$12.4\times\text{–}49.4\times$** in Table 8 (3D).

### Adopted Default Convention
- **Default:** Place $\Phi$ on the **left-hand side** with the paper's printed forcing function:
  $$\mathcal{A} V + \tau \Phi(V) = \mathcal{B}, \qquad R(V) = \mathcal{A} V + \tau \Phi(V) - \mathcal{B}, \qquad J(V) = \mathcal{A} + \tau \operatorname{diag}(\Phi'(V)),$$
  where $\mathcal{B}$ excludes $\Phi$.
- **Diagnostic alternative only:** Retain the printed RHS form ($\mathcal{A} V - \tau\Phi(V) = \mathcal{B}$, $J(V) = \mathcal{A} - \tau\operatorname{diag}(\Phi'(V))$) strictly as a clearly labelled diagnostic alternative (not as a default or equally valid implementation).

---

## Q2. First Time-Step Formula and Treatment of $\Phi$ [HIGH — AUTHORS' ACTUAL FORMULA UNRESOLVED]

### Facts Stated in the Paper
1. The unnumbered half-weight "Crank–Nicolson" system on p. 8 prints:
   $$\mathcal{A} = \left(1 + \frac{1}{2}\tau^\beta w_0^{(1-\beta)}\right) I - \frac{1}{2}\tau^\alpha w_0^{(1-\alpha)}\Delta^{(2)}, \quad \mathcal{F}^{(1/2)} = V^0 + \frac{1}{2}\tau^\alpha w_1^{(1-\alpha)}\Delta^{(2)} V^0 - \frac{1}{2}\tau^\beta w_1^{(1-\beta)} V^0 + \tau \Phi\!\left(V^{1/2}\right) + \tau f^{1/2}.$$
2. $V^{1/2}$ is never defined anywhere in the paper.
3. Algorithm 1 (p. 10, Lines 6–7) describes Step 1 as forming and solving a **linear** system (no Newton loop).

### Independent Verification & Analytical Findings
- **The printed half-weight step (*as printed; does not reproduce Table 3*):** Independent testing confirms that neither $f(\tau/2)$ nor $\frac{1}{2}(f(0) + f(\tau))$ in the printed half-weight formula reproduces Table 3. At $M = 4$ ($\alpha = \beta = 0.5$, where Table 3 reports **$3.5267 \times 10^{-3}$** and $\mathrm{CO} = 2.0536$ at $M = 8$), evaluating $f^{1/2} = f(\tau/2)$ gives **$1.5077 \times 10^{-3}$** and evaluating $f^{1/2} = \frac{1}{2}(f(0) + f(\tau))$ gives **$1.9629 \times 10^{-3}$**. *(An earlier note quoting $\approx 2.39 \times 10^{-3}$ and $\mathrm{CO} \approx 1.8$ did not specify its $f^{1/2}$/BC variant and is marked unverified.)*
- **Default Step 1 (inferred LINEAR full-weight step — $\Phi$ frozen at $V^0$):**
  $$\left(1 + \tau^\beta w_0^{(1-\beta)}\right) V^1 - \tau^\alpha w_0^{(1-\alpha)} \Delta^{(2)} V^1 = \tau f(t_1) - \tau \Phi(V^0),$$
  consistent with Algorithm 1 (Lines 6–7) describing Step 1 as a linear solve (and reducing to $\tau f(t_1)$ on the RHS when $V^0 = 0$ and $\Phi(0) = 0$). Independent implementations reproduced **Tables 3, 4, and 7 to printed precision** ($3.52669\times 10^{-3}$ at $M=4$ and $8.49491\times 10^{-4}$ at $M=8$ for Table 3, $\alpha=\beta=0.5$) using $\Phi$ on the LHS and this linear Step 1.
- **Labelled diagnostic alternative (implicit Newton Step 1):** Treating $\Phi(V^1)$ implicitly via Newton's method in Step 1 produces a **$0.17\%$ error** at $M = 10$ for Table 7 ($\alpha = \beta = 0.3$). Keep this implicit variant strictly as a labelled diagnostic.
- **Status (Inference vs. Paper Fact):** **Calibrated by two independent implementations (2D rectangular); authors' own code unconfirmed.** Because the linear full-weight step was inferred from digit matching rather than explicitly printed in the paper (the paper states the half-weight "Crank–Nicolson" formula on p. 8, which does not reproduce Table 3), the authors' actual first-step formula and its treatment of $\Phi$ remain unconfirmed/unresolved.

---

## Q3. Missing Domain Scaling and Kronecker Ordering in Rectangular $\Delta^{(2)}$ [HIGH]

### Facts Stated in the Paper
1. Definition 2.1 (p. 4) constructs $\mathbf{D}$ on $[-1, 1]$ with descending nodes $x_0 = 1, \dots, x_M = -1$.
2. Section 4 (p. 8) prints $\Delta^{(2)} = (\mathbf{D}^2 \otimes I_{M_y}) + (I_{M_x} \otimes \mathbf{D}^2)$ (2D) and the analogous 3D formula, omitting scaling factors for $[0, 1]^d$ or $[0, \pi]^d$.
3. Sections 3.1–3.2 (pp. 5–6) write $\mathbf{D}_\xi, \mathbf{D}_\eta, \mathbf{D}_\zeta$ without stating the tensor-flattening order.

### Analytical Observations
- Physical domain scaling $\mathbf{D}_k = \frac{2}{b_k - a_k} \mathbf{D}$ (factor $4$ for $\mathbf{D}^2$ on $[0, 1]$; factor $4/\pi^2$ on $[0, \pi]$) is mathematically required and confirmed in 2D rectangular calibration.
- Any consistent flattening convention shared by coordinates, differentiation matrices, and $\mathcal{B}_{ik}$ yields the same discrete solution up to permutation.

---

## Q4. Interpretation of $M$: Polynomial Degree vs. Node Count [RESOLVED FOR 2D RECTANGULAR ONLY; UNRESOLVED FOR 3D & FBM]

### Facts Stated in the Paper
1. Definition 2.1 (p. 4) and Section 2 (p. 4) define $\{x_i\}_{i=0}^M$ (**$M+1$ nodes**, polynomial degree $M$) and $(M+1)\times(M+1)$ matrix $\mathbf{D}$.
2. Eq. (3.4) (p. 5) indexes $\mathcal{B}_{ik}$ up to $(M^2)$ (**$M$ nodes per axis**); Section 4 (p. 8) writes $I_{M_x}, I_{M_y}, I_{M_z}$; Section 6 (p. 15) refers to "$M_1$ and $M_2$ spatial discretization points" and "the number of spatial nodes, namely $N = M$."

### Status by Geometry Class & Temporal-Dominance Disclosure
- **Temporal-error dominance at table resolutions:** Because the smooth exact solutions ($e^{x+y}$, $e^{x+y+z}$, $\cos x \cos y$, $\cos x \cos y \cos z$) are resolved spectrally to tiny errors at $M \ge 5$ (and $M \ge 10$ on $[0,\pi]^d$), the $\mathcal{O}(\tau^2)$ temporal error completely dominates in rectangular tests. Consequently:
  1. Digit-level matching in 2D simultaneously validates the full-weight linear Step 1, LHS $\Phi$ placement, and plain-RMS error norm over $(M+1)^2$ nodes (using $M$ nodes shifts boundary-zero dilution enough to break digit agreement: $3.4280\times 10^{-3}$ vs $3.5267\times 10^{-3}$ at Table 3, $M=4$, and $3.8271\times 10^{-3}$ vs $3.6828\times 10^{-3}$ at Table 7, $M=10$).
  2. Conversely, in **3D rectangular domains**, $M$ vs $M+1$ interior accuracy alone **cannot** explain the large discrepancies in Tables 5, 6, and 8 — do not frame 3D as merely an $M$-vs-$M+1$ question.
- **Resolved for 2D rectangular domains ONLY (Tables 3, 4, 7):** $M$ is the **polynomial degree**, with **$M+1$ LGL nodes** in each coordinate direction ($(M+1)^2$ total nodes).
- **BLOCKED / Unresolved for 3D rectangular domains (Tables 5, 6, 8):** Independent probes on $[0, 1]^3$ fail to match Table 5 across all tested combinations:
  - *Degree $M$ ($M+1$ nodes/axis), linear Step 1, $p = 3$:* at $\alpha = \beta = 0.25$ ($M = 5, 10, 15$), plain RMS is $-17.63\%$, $-14.71\%$, $-11.94\%$ (low) while LGL-weighted $L^2$ is $+56.07\%$, $+49.83\%$, $+50.72\%$ (high); at $\alpha = \beta = 0.50, M = 5$, plain RMS is $1.7510 \times 10^{-3}$ vs. $1.0950 \times 10^{-3}$ ($+59.91\%$).
  - *Full vs half Step 1 and $M$ vs $M+1$ nodes at $M = 5$ ($p = 3$):* plain RMS spans $[8.244\times 10^{-4},\; 1.148\times 10^{-3}]$ vs. Table 5's $1.0370\times 10^{-3}$ ($\alpha=\beta=0.25$), and $[1.228\times 10^{-3},\; 1.751\times 10^{-3}]$ vs. $1.0950\times 10^{-3}$ ($\alpha=\beta=0.50$).
  - *Substituting 2D's $p = 2 + (\alpha+\beta)/2$ at $M = 5$:* plain RMS gives $2.496\times 10^{-4}$, $7.467\times 10^{-4}$, $2.517\times 10^{-3}$ vs. Table 5's $1.0370\times 10^{-3}$, $1.0950\times 10^{-3}$, $3.2726\times 10^{-3}$.
  The 3D convention remains **BLOCKED / unresolved**.
- **BLOCKED / Unresolved for FBM domains (Tables 9–14):** Eq. (3.4) (p. 5) indexes $\mathcal{B}_{ik}$ up to $(M^2)$ while Def. 2.1 uses $M+1$; on $\Omega_1$, a single natural 8-node block using degree $M$ ($M+1$ nodes) is $\approx 17\%$ too low for $M \ge 8$ and substantially off at $M = 4$, and Fig. 11 left also suggests a possible $2\times 2$ multi-block decomposition (see Q6). The FBM convention remains **BLOCKED / unresolved**.

---

## Q5. Exact Discrete Definition of the Reported $\mathcal{L}^2$ Error Norm [RESOLVED FOR 2D RECTANGULAR ONLY; UNRESOLVED FOR 3D & FBM]

### Facts Stated in the Paper
1. Section 5 (p. 9) defines the continuous integral norm $\|v\|_{\mathcal{L}^2(\Omega)} = \left(\int_\Omega |v(\mathbf{x})|^2\, d\mathbf{x}\right)^{1/2}$.
2. Section 6 (pp. 15–21) reports "$\mathcal{L}^2$" errors in Tables 3–14 without giving the discrete evaluation formula or explicitly stating $t = T$ vs $\max_n$.

### Status by Geometry Class
- **Resolved for 2D rectangular domains ONLY (Tables 3, 4, 7):** The reported error is the **plain RMS over all $(M+1)^2$ nodes at $t = T$**, NOT the integral $L^2$ norm (on $[0, \pi]^2$, an integral norm would be $\approx \pi$ times larger).
- **Unresolved for 3D rectangular and FBM domains (Tables 5, 6, 8, 9–14):** The discrete error norm used in 3D and FBM tables remains **unresolved**.
  - *3D Test 1 probe log ($[0, 1]^3$, $p = 3$, degree $M$ [$M+1$ LGL nodes/axis], linear Step 1):*
    - $\alpha = \beta = 0.25$ (Table 5: $1.0370\times 10^{-3}$, $3.4096\times 10^{-4}$, $1.6156\times 10^{-4}$ at $M = 5, 10, 15$):
      - $M = 5$: plain RMS $= 8.5418 \times 10^{-4}$ ($-17.63\%$), LGL-weighted $L^2 = 1.6185 \times 10^{-3}$ ($+56.07\%$);
      - $M = 10$: plain RMS $= 2.9081 \times 10^{-4}$ ($-14.71\%$), LGL-weighted $L^2 = 5.1085 \times 10^{-4}$ ($+49.83\%$);
      - $M = 15$: plain RMS $= 1.4227 \times 10^{-4}$ ($-11.94\%$), LGL-weighted $L^2 = 2.4351 \times 10^{-4}$ ($+50.72\%$).
    - $\alpha = \beta = 0.50$ (Table 5: $1.0950\times 10^{-3}$, $3.5105\times 10^{-4}$, $1.6991\times 10^{-4}$ at $M = 5, 10, 15$ — *exact setting that produced the "$\approx 60\%$ too high" entry*):
      - $M = 5$: plain RMS $= 1.7510 \times 10^{-3}$ ($+59.91\% \approx +60\%$), LGL-weighted $L^2 = 3.3249 \times 10^{-3}$ ($+203.65\%$);
      - $M = 10$: plain RMS $= 4.5114 \times 10^{-4}$ ($+28.51\%$), LGL-weighted $L^2 = 7.9399 \times 10^{-4}$ ($+126.17\%$);
      - $M = 15$: plain RMS $= 2.0223 \times 10^{-4}$ ($+19.02\%$), LGL-weighted $L^2 = 3.4677 \times 10^{-4}$ ($+104.09\%$).
  - *2D FBM reference:* On $\Omega_1$–$\Omega_4$, the Table/Figure peak ratios at $M = 32$ are $0.361$ on $\Omega_1$ [area $3.00$], $0.359$ on $\Omega_2$ [area $\mathbf{1.884}$], $0.361$ on $\Omega_3$ [area $0.75$], and $0.348$ on $\Omega_4$ [area $3.14$], while the $\approx 17\%$ offset on $\Omega_1$ remains unexplained.
- **Diagnostic plan:** Restrict logging all candidate discrete norms (plain RMS, Jacobian-weighted LGL integral, area-normalized LGL, $L^\infty$) to the **3D and FBM cases** where the norm remains unresolved.

---

## Q6. Missing Block Decompositions, Seed Points, Interface Coupling, and $\Omega_1$ Discrepancy [CRITICAL — UNRESOLVED]

### Facts Stated in the Paper
1. Sections 1.3 (p. 3), 3.3 (p. 6), and Remark 6.2 (p. 22) state that nonrectangular domains are partitioned into a fixed number of 8-node (2D) or 20-node (3D) blocks with fixed seed-point coordinates and continuity conditions across interfaces.
2. **Nowhere in the paper** are the block count, block connectivity, seed-point coordinates $(x_\rho, y_\rho)$ / $(x_\rho, y_\rho, z_\rho)$, or algebraic interface-coupling equations given for any of $\Omega_1, \dots, \Omega_6$.
3. The continuity-order wording on p. 6 (Section 3.3, visually resembling $C^1$) is **garbled in text extraction and remains uncertain**.

### Independent Findings & Figure-Based Inferences (Clearly Distinguished from Paper Facts)
- **$\Omega_1$ (Trapezoid — BLOCKED / UNRESOLVED):**
  - *Visual evidence in Fig. 11 left (p. 19):* A thin dark (near-zero) cross appears at $x \approx 1$ and $y \approx 1$, dividing $\Omega_1$ into 4 sub-quadrilaterals ($2 \times 2$ split). Note that $x = 1$ and $y = 1$ are also zero-lines of $v = t^3 \sin(\pi x)\sin(\pi y)$, so this pattern is consistent with a **4-block ($2 \times 2$) decomposition** and/or nodal zero-lines.
  - *Single-block probe:* Applying a single natural 8-node block with the 2D rectangular settings gives errors approximately **17% too low for $M \ge 8$** and **substantially off at $M = 4$** — testing $\Omega_1$ only as a single block may be testing the wrong block topology, alongside open norm, node-count ($M$ vs $M+1$), and seed-point conventions.
- **$\Omega_2$ (Curvilinear quad — BLOCKED / UNRESOLVED):**
  - Exact boundary intersections (not printed in paper) are $(1.125, -1)$, $(2.125, -1)$, $(1.115563, 0.961510)$, and $(2.081401, 0.806976)$; area $\approx \mathbf{1.884}$.
  - *Visual evidence in Fig. 12 left (p. 20):* A horizontal dark (near-zero) band appears along $y \approx 0$ between the upper and lower error lobes (suggestive of a **2-block upper/lower split** at $y = 0$ and/or the $\sin(\pi y) = 0$ nodal line). Seed points and block topology remain unstated.
- **$\Omega_3$ (L-shaped — BLOCKED / UNRESOLVED):**
  - *Paper explicitly states:* $\Omega_3 = [0,1]^2 \setminus ([0,1/2]\times[1/2,1])$ (p. 6, Fig. 3), fixed block topology (Remark 6.2). No block count, seed points, or interface equations stated.
  - *Visual evidence in Fig. 13 left (p. 20):* Dark (near-zero) error bands are visually confirmed along the internal lines $x = 0.5$ ($0 \le y \le 0.5$) and $y = 0.5$ ($0.5 \le x \le 1$), where $\sin(\pi x)\sin(\pi y) \ne 0$ ($v(0.5, 0.5, 1) = 1$), confirming a **3-block ($0.5 \times 0.5$) partition**.
  - *Unverified inference:* Whether these dark lines reflect standard coupled FBM interfaces or decoupled blocks with exact Dirichlet data on internal boundaries was **not independently verified** and remains open.
- **$\Omega_4$ (Ring — BLOCKED / UNRESOLVED):**
  - *Visual evidence in Fig. 14 left (p. 21):* Dark (near-zero) radial spokes appear along the coordinate axes $x = 0$ and $y = 0$ separating 8 interior error lobes (2 per quadrant), consistent with a **4-block quarter-annulus (or 8-block) decomposition** alongside the $\sin(\pi x)\sin(\pi y) = 0$ axis nodal lines. Exact block count, seed points, and interface-coupling scheme remain unstated.
- **$\Omega_5$ and $\Omega_6$:** See Q7 and Q8 below.

---

## Q7. Geometric Contradiction for $\Omega_5$ (Stated Solid Quarter-Cylinder vs. Inferred Hollow Quarter-Annulus in Fig. 15) [CRITICAL — UNRESOLVED]

### Facts Stated in the Paper
1. Section 3.4 (p. 6) explicitly defines $\Omega_5 := \{(x,y,z) \in \mathbb{R}_+^3 \mid 0 \le x^2 + y^2 \le 1,\; 0 \le z \le 1\}$ (a **solid** quarter-cylinder of radius $1$).
2. Fig. 4 left (p. 7) draws a **solid** quarter-cylinder touching the $z$-axis ($0 \le r \le 1$).
3. Section 6.4 (p. 19) prescribes $v(x,y,z,t) = t^3 \sin(\pi x)\sin(\pi y)\sin(\pi z)$ on $\Omega_5$ (Table 13, Fig. 15).
4. Fig. 15 right (p. 21) shows a colour bar extending into **negative values** ($[-0.8, +0.6]$), and Fig. 15 left shows an isosurface at `9.245e-02`.

### Figure-Based Inference & Independent Calculations (NOT Stated by Paper)
- On the paper's stated solid domain $0 \le x^2 + y^2 \le 1$, $x, y, z \in [0, 1]$, the exact solution satisfies **$v \in [0, 1]$** everywhere (strictly non-negative; cannot produce negative colour-bar values).
- **Inference from Fig. 15:** $\Omega_5$ in Fig. 15 appears to be a **hollow quarter-annular cylinder** ($1 \le x^2 + y^2 \le 2$, $x, y \ge 0$, $0 \le z \le 1$).
  - On the **exact annulus**, $v$ has a minimum of **$-0.867$** (range $[-0.867, +0.633]$).
  - On a **mapped 20-node block** approximating that hollow quarter-annulus, $v$ has a minimum of **$-0.8387$** (range $[-0.8387, +0.6331]$).
- Seed points, block topology, and which geometry produced Table 13 remain **unresolved**.

---

## Q8. Single-Block 20-Node Sphere Inference for $\Omega_6$ [HIGH — UNRESOLVED]

### Facts Stated in the Paper
1. Section 3.4 (p. 6) explicitly defines $\Omega_6 := \{(x,y,z)\in\mathbb{R}^3 \mid (x-\frac{1}{2})^2 + (y-\frac{1}{2})^2 + (z-\frac{1}{2})^2 \le \frac{1}{4}\}$ (radius $R = 0.5$, centre $(0.5, 0.5, 0.5)$); Fig. 4 right (p. 7).
2. Neither block count nor seed points are stated in the paper.

### Figure-Based Inference & Independent Reconstruction (NOT Stated by Paper)
- **Inference from Fig. 16 (p. 21):** $\Omega_6$ appears to be mapped by a **single 20-node block** (visible 3-edge corner seam on the surface, axis ticks `0.2..0.8`, colour bar bottom `0.2`).
- Independent reconstruction of a single 20-node serendipity block with 8 corners on the sphere ($0.5 \pm R/\sqrt{3}$) and 12 edge midpoints on the sphere ($0.5 \pm R/\sqrt{2}$) reproduces:
  - Bounding box $\approx \mathbf{[0.0816, 0.9184]}$ per axis,
  - Face-centre radius $\approx \mathbf{0.4184}$ (inward bulge relative to $R = 0.5$),
  - Boundary $v$ range $\approx \mathbf{[0.197, 0.261]}$ (compared with $[0, 0.234]$ on the exact radius-$0.5$ sphere).
- Seed points and 3D FBM conventions for Table 14 remain **unresolved**.

---

## Q9. Contradictions in Newton Stopping Criterion, Max Iterations $\mathcal{N}$, and BC Imposition [MEDIUM]

### Facts Stated in the Paper
1. Algorithm 1 (p. 10, Line 17) stops when $\|\delta\|_\infty < \varepsilon$ (an **absolute** correction norm).
2. Page 20 (bottom right) states: *"the Newton iteration was stopped when the **relative correction** satisfied $\|\delta\|_\infty < \varepsilon$."*
3. Stated $\mathcal{N}$ values conflict across pages: Test 2 2D (p. 15) $\mathcal{N} = 10$; Test 2 3D (p. 18) $\mathcal{N} = 7$; Test 3 (p. 19) $\mathcal{N} = 8$; Test 4 (p. 20, left) $\mathcal{N} = 5$; general statement (p. 20, right) $\mathcal{N} = 10$.
4. Page 20 (right) states computations were repeated with the *"stricter tolerance $\varepsilon = 10^{-12}$"*, even though $\varepsilon = 10^{-12}$ was already stated for every test on pp. 15, 18, 19, 20.
5. Algorithm 1 places *"11: Impose boundary conditions"* outside the Newton loop without specifying Jacobian/residual boundary-row treatment inside Lines 14–16.

---

## Q10. Missing Figure Metadata and Table 9 CPU-Column Ambiguity [MEDIUM — UNRESOLVED]

### Facts Stated in the Paper
1. **Unstated figure resolutions $M$:** The values of $M$ used for **Figures 7 (right), 8 (right), 10 (right), 15, and 16** are not stated in the titles, captions, or text (remains **unresolved**).
2. **Table 9 CPU-column ambiguity (p. 19):** Table 9 displays **one** `CPU(s)` column (`1.1940e-2`, `7.8738e-3`, `5.6040e-2`, `1.2845`) under **two** $(\alpha, \beta)$ groups ($(0.2, 0.5)$ and $(0.4, 0.8)$). The paper does **not** establish which $(\alpha, \beta)$ group the CPU-time column belongs to (remains **unresolved**).
3. **Un-tabulated CPU times:** Exact CPU times plotted in Fig. 6 left (Test 1 2D) and Fig. 8 left (Test 1 3D) are not tabulated anywhere in the paper.
4. **Isosurface values:** Selection formulas for `9.245e-02` (Fig. 15) and `7.879e-01` (Fig. 16) are not stated.
5. **Text–figure mismatch (p. 15):** Text states Figs. 5–6 include a *"solution density plot"*, whereas Fig. 5 right shows an absolute error heatmap (no solution density plot appears for Test 1 2D).

---

## Q11. Unexplained Convergence Orders $> 2$ in Table 4 [LOW]

### Facts Stated in the Paper
- In Table 4 (p. 16, Test 1 2D), for $(\alpha, \beta) = (0.1, 0.3)$, $\mathrm{CO} = 2.2616, 2.3134, 2.3621$; for $(\alpha, \beta) = (0.4, 0.8)$, $\mathrm{CO} = 2.3682, 2.2856, 2.2142$. The paper does not explain why $\mathrm{CO} > 2$ when $\alpha < \beta$.

*(Note: An earlier note claiming left-only bright error lobes and $(x,y)\mapsto(2-x,2-y)$ symmetry for Fig. 11 has been removed: pixel inspection confirms the lower lobes are brightest on both sides, and $(x,y)\mapsto(2-x,2-y)$ does not preserve the trapezoid $\Omega_1$.)*

---

## Q12. Theoretical Proof Inconsistencies & Verification Scope [LOW]

### Facts Stated in the Paper
1. Proposition 1 (p. 8) asserts $-\Delta^{(2)}$ is symmetric positive definite under Dirichlet BCs. *(Verified false for symmetry on $[-1, 1]$ at $M = 6$: 1D interior $\|A - A^T\|_2 = 7.92$, $\|A - A^T\|_F = 14.34$; conclusion survives on rectangles since eigenvalues are real/positive and symmetric part has min eigenvalue $2.38$ in 1D [$4.76$ in 2D].)*
2. Lemma 4 (p. 10) includes $j = n$ in $\sum_{j=1}^n h_j v^j$. *(Accepted by inspection.)*
3. Remark 4.1 (p. 9), §5.3.1 (p. 13), and Remark 5.1 (p. 15) analyze/list $\Phi(v) = -v^3$, $v - v^3$, $v^3$, $v^3 - v$: this corroborates $\Phi_{\text{eff}} = -\Phi_{\text{test}}$ ($v - v^3$ for Test 2, $-v^3$ for Test 4) while **genuinely omitting Test 3's quadratic $v^2 - v$ / $v - v^2$**, and conflicts with Lemma 5 / Remark 1 / Table 2 / Eq. (5.6) which analyze $+\Phi_{\text{test}}$ on the RHS. *(Verified.)*
4. Other Section 5 proof-algebra slips flagged in [equation_audit.md](file:///d:/Fractional_Cable_Research/research/equation_audit.md#5-audit-of-theoretical-proofs-section-41--section-5) (Eqs. 5.8–5.16, Corollary 1, Eq. 5.35) were **not independently checked** by the verification report.
5. The continuity-order wording in Section 3.3 (p. 6) is garbled in text extraction and remains **uncertain**.
