# Computational Domain & Geometry Status Registry

**Governance Rule (Requirement R4):** Exact paper reproduction is marked `BLOCKED` wherever seed points, block counts/connectivity, interface-coupling equations, or 3D/FBM discrete conventions are absent from `paper.pdf`. Independent reconstructions implemented in Milestone 3 are tagged `reconstructed_blocked` (`is_reconstructed=True`) and must NEVER be presented as the authors' original configuration.

---

## Summary Status Table

| Domain / Case | Dim | Paper Tests & Tables | Geometry Status | Exact Paper Repro Status | Missing / Ambiguous Paper Information | Planned Milestone 3 Reconstruction (`reconstructed_blocked`) |
|---|---|---|---|---|---|---|
| **Rect 2D** ($[0,1]^2$, $[0,\pi]^2$) | 2D | Test 1 (Tables 3, 4), Test 2 (Table 7), Figs. 5, 6, 9 | `exact_paper` | `CALIBRATED_INFERENCE` (2D rect conventions calibrated; authors' Step 1 code unconfirmed) | Missing domain scaling $2/(b_k-a_k)$ on p. 8; Step 1 CN discrepancy | N/A (exact rectangular tensor-product domain) |
| **Rect 3D** ($[0,1]^3$, $[0,\pi]^3$) | 3D | Test 1 (Tables 5, 6), Test 2 (Table 8), Figs. 7, 8, 10 | `exact_paper` | **`BLOCKED`** | Unresolved 3D discrete norm, Step 1, and temporal-dominant offset ($\pm 60\%$ RMS / $+204\%$ LGL $L^2$ on Table 5); unstated $M$ in Figs. 7, 8, 10 right; conflicting $\mathcal{N}=7$ vs $10$ | N/A (exact rectangular domain; diagnostic norms/Step-1 logging in M2/M4) |
| **$\Omega_1$** (Trapezoid: $y/4 \le x \le -y/4+2$, $0 \le y \le 2$) | 2D | Test 3 (Table 9, Fig. 11) | `reconstructed_blocked` | **`BLOCKED`** | Block count, seed points, interface coupling, FBM norm/$M$, Table 9 CPU-column group; Fig. 11 cross at $(1,1)$ suggests $2\times 2$ split; single block $\approx 17\%$ low ($M\ge 8$) | 4-block ($2\times 2$ split through $(1,1)$) + 1-block 8-node baseline |
| **$\Omega_2$** (Curvilinear quad: $y^2/8+1 \le x \le y^2/8+2$, $-1 \le y \le -4x/25+57/50$) | 2D | Test 3 (Table 10, Fig. 12) | `reconstructed_blocked` | **`BLOCKED`** | Block count, seed points, interface coupling, FBM norm/$M$; Fig. 12 dark band at $y\approx 0$ suggests 2-block split | 2-block ($y=0$ horizontal split) + 1-block 8-node baseline (verified corners, area $\approx 1.884$) |
| **$\Omega_3$** (L-shaped: $[0,1]^2 \setminus ([0,1/2]\times[1/2,1])$) | 2D | Test 3 (Table 11, Fig. 13) | `reconstructed_blocked` | **`BLOCKED`** | Seed points, interface coupling (vs. decoupled diagnostic), FBM norm/$M$; Fig. 13 confirms 3-block $0.5\times 0.5$ partition | 3-block ($0.5\times 0.5$ squares) coupled FBM + diagnostic decoupled internal-Dirichlet variant |
| **$\Omega_4$** (Ring: $1 \le x^2+y^2 \le 2$) | 2D | Test 3 (Table 12, Fig. 14) | `reconstructed_blocked` | **`BLOCKED`** | Block count (4-block quarter-annuli vs 8-block), seed points, interface coupling, FBM norm/$M$, $\mathcal{N}=8$ vs $10$ | 4-block quarter-annuli + 8-block refinement candidate |
| **$\Omega_5$** (Stated solid quarter-cylinder $0\le r\le 1$ vs. Fig. 15 hollow $1\le r^2\le 2$) | 3D | Test 4 (Table 13, Fig. 15) | `reconstructed_blocked` | **`BLOCKED`** | **Contradiction** between stated solid ($v\in[0,1]$) and Fig. 15 hollow annulus (colorbar $[-0.8, 0.6]$); block topology, seeds, coupling, 3D FBM norm/$M$, Fig. 15 $M$, $\mathcal{N}=5$ vs $10$ | **Both** (a) stated solid quarter-cylinder and (b) Fig. 15 inferred hollow quarter-annulus 20-node block(s) |
| **$\Omega_6$** (Sphere: $(x-0.5)^2+(y-0.5)^2+(z-0.5)^2 \le 0.25$) | 3D | Test 4 (Table 14, Fig. 16) | `reconstructed_blocked` | **`BLOCKED`** | Block topology, seed points, coupling, 3D FBM norm/$M$, Fig. 16 $M$, $\mathcal{N}=5$ vs $10$ | Single 20-node serendipity sphere block (Fig. 16 inferred bbox $\approx [0.0816, 0.9184]$) |

---

## Interface-Coupling Status
- **Paper Statement (p. 6, Sec. 3.3):** The continuity-order wording on p. 6 is garbled in text extraction and remains uncertain (only visually resembling $\mathcal{C}^1$ continuity at block interfaces, per `research/equation_audit.md:233`); mathematically, quadratic serendipity elements provide only $C^0$ geometric continuity, and discrete algebraic interface equations are omitted from the paper.
- **Implementation Contract (`InterfaceSpec`):**
  - Default reconstruction mode: `"c0_value_and_normal_flux"` ($V^{(a)} - V^{(b)} = 0$ and $\mathbf{n}\cdot(\nabla V^{(a)} - \nabla V^{(b)}) = 0$ at paired interior interface nodes, with $C^0$ matching at multi-block corner junctions).
  - Diagnostic mode: `"decoupled_exact_dirichlet"` (explicitly flagged diagnostic for testing Fig. 13 hypotheses).
