# `p2_w18` — Pyramid-Cap Cross-Graph Pinch Explorer (`exp104`–`exp105b`)

**Pod:** `pod2_vrana`  
**Candidate status:** Not a candidate (`is_candidate: false`, `gate_passed: false`). Exact structural/obstruction map extending `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 Target (b).  
**Closest obstruction buckets:** Buckets 3 (`TH` / Hilbert-space PSD), 13 (Schatten-$p$ pinching, `exp102`–`exp103`), 14 (clique 3-tensor), 16 (fractional Haemers).  
**Run command:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

---

## 1. Cross-Graph Pinch Leaderboard (Exact Enumeration of All Maximal Realizable $m_I$ in $C_7 \boxtimes H$)

For $r_0 \mathbf{1}_7 \in C(C_7)$ and $b \in C(H)$, Kronecker closure forces $\langle b, m_I \rangle \le 1/r_0$ for all $I \in \mathcal{I}(C_7 \boxtimes H)$, where $m_I(v) = |\{u : (u,v) \in I\}|$. Against $C(H) = \operatorname{TH}(\overline{H})$, this forces $1/r_0 \ge \max_I \vartheta(\overline{H}, m_I)$ (always $\le \vartheta(C_7) = 3.3176672073940954$).

| Cross-graph $H$ | $\alpha(C_7 \boxtimes H)$ | Uniform $\frac{\alpha}{\vartheta(H)}$ | # Max Realizable Orbits | $\max_I \vartheta(\overline{H}, m_I)$ | Tightest $m_I$ | Gap vs $\Theta_{\text{LB}}=3.258840$ | Gap vs $\vartheta(C_7)$ |
|---|---:|---:|---:|---:|---|---:|---:|
| **`Cbar7`** | 7 | **`3.317667`** | 8 | **`3.317667209`** | `[1,1,1,1,1,1,1]` ($\Delta$) | **`+0.058827`** | **`0.000000`** |
| **`CbarPet`** | 7 | `2.800000` | 9 | **`3.236067978`** ($1+\sqrt{5}$) | `[0,0,1,1,2,0,1,1,0,1]` | **`-0.022772`** | `-0.081599` |
| **`Pet`** | 12 | `3.000000` | 12 | `3.223716673` | `[0,1,1,1,1,1,2,1,2,2]` | `-0.035123` | `-0.093951` |
| `C5` | 7 | `3.130495` | 3 | `3.196557593` | `[1,1,2,1,2]` | `-0.062282` | `-0.121110` |
| `C7` | 10 | `3.014166` | 5 | `3.083872374` | `[1,1,2,1,2,1,2]` | `-0.174968` | `-0.233795` |
| `C9` | 13 | `2.981590` | 12 | `3.046519653` | `[1,1,2,1,2,1,2,1,2]` | `-0.212320` | `-0.271148` |
| `Cbar9` | 6 | `2.906726` | 12 | `3.000000031` | all 12 orbits $= 3$ | `-0.258840` | `-0.317667` |

*(For `C7` itself, replacing $c = \frac{1}{\vartheta(C_7)}\mathbf{1}_7$ with $r_0 \mathbf{1}_7$ gives $\sqrt{10} = 3.162278$.)*

---

## 2. What Is Proved vs Only Numerical vs Killed

### Proved (written proof / exact arithmetic & closed-form matrices)
1. **Exact pyramid-cap base theorem on $C_7$:** $\operatorname{STAB}(C_7)^\circ = \{b \ge 0 : b_i + b_{i+2} + b_{i+4} \le 1\}$, and $\operatorname{CLIQUE}(C_7)^\downarrow = \operatorname{STAB}(C_7)^\circ \cap \{\sum b_i \le 2\}$. On the base $\sum b_i = 2$, $y_i := 1 - (b_{i+2} + b_{i+4} + b_{i+6}) \ge 0$ satisfies $\sum y_i = 1$ and $y_i + y_{i-1} = b_i$, so $b = \sum y_i(e_i + e_{i+1})$ identically (verified in exact `fractions.Fraction`).
2. **Exact self-power survival of $K(r_0)$:** $K(r_0)^{\otimes d} \subseteq \operatorname{STAB}(C_7^{\boxtimes d})^\circ$ for all $d \ge 1 \iff r_0 \le 1/\Theta(C_7)$, where $r_\vartheta = (5 + 2\rho - 2\rho^2)/7 = 0.30141660916782026$ ($\rho = 2\cos(\pi/7)$, $\rho^3 - \rho^2 - 2\rho + 1 = 0$) and $r_{\Theta,\text{LB}} = 1/3.258840066218353 = 0.306857648914394$.
3. **New runner-up exact pinch on $\overline{\text{Pet}}$:** $\vartheta(\text{Pet}, [0,0,1,1,2,0,1,1,0,1]) = 1 + \sqrt{5} = 3.236067977499790$ on the 6-vertex induced subgraph $C_5$ (`4-2-6-7-3-4`) + pendant vertex `9` attached to `4` (weights `[2,1,1,1,1,1]`). Closed-form dual matrix $Y$ with $Y_{0,1}=Y_{0,4}=0$, $Y_{1,2}=Y_{2,3}=Y_{3,4}=-1$, $Y_{0,5}=-(\sqrt{5}-1)/\sqrt{2}$ splits into a $2\times 2$ antisymmetric block (eigs $1 \pm \sqrt{5}$) and a $4\times 4$ symmetric block with $\lambda_{\max}(Y) = 1+\sqrt{5}$ (`dual_gap = 4.44e-16`), beating `C5` (`3.196558`) by `+0.039510` while still sitting `-0.022772` below $\Theta_{\text{LB}}(C_7)$.
4. **Exact minimal dual-corner theorem on $C(\overline{C_7})$:**
   $$P_{\overline{C_7}}(r_0) = \operatorname{QSTAB}(C_7) \cap \Big\{b \in \mathbb{R}_+^7 : \sum_{i=0}^6 b_i \le \frac{1}{r_0}\Big\}.$$
   All 7 off-diagonal maximal orbits of $C_7 \boxtimes \overline{C_7}$ have $\operatorname{QSTAB}(C_7, m) = 3 \le 1/r_0$, all 8 pushforwards $f_* m_I$ through the unique (mod $D_9 \times D_7$) co-homomorphism $\overline{C_9} \le \overline{C_7}$ (`f = [0,1,0,1,2,3,4,5,6]`) have $\operatorname{QSTAB}(C_7, f_* m_I) = 3$, and all 7 edge vertices $e_i + e_{i+1}$ of $K(r_0)$ add 0 extra cuts beyond $\operatorname{QSTAB}(C_7)$. For $r_0 \in (2/7, 1/3]$, $P_{\overline{C_7}}(r_0)$ is a 14-vertex truncated-pyramid frustum with 7 base vertices $1_{I_k}$ (sum 3) and 7 top vertices $(\frac{1}{r_0}-3)\mathbf{1}_7 + (7 - \frac{2}{r_0})1_{I_k}$ (sum $1/r_0$).
5. **Exact $C_7 \boxtimes \overline{C_7}$ diagonal-orbit classification & slice collapse:**
   - Exactly **14** size-7 independent sets ($= |D_7|$): 7 shifted diagonals $\Delta_k$ (profiles `(7,0,0,0)`, `(0,7,0,0)`×2, `(0,0,7,0)`×2, `(0,0,0,7)`×2) and 7 reflected diagonals $\Delta_k^-$ (profile `(1,2,2,2)`×7).
   - Across all 8 maximal realizable `Cbar7` $m$-orbits: **980** fixed-$m$ realizations, **79** distinct $d$-profiles $(n_0, n_1, n_2, n_3)$, **74** undominated profiles (all with $\sum n_d \le 7$).
   - Exact collapse: under diagonal $D_7$ symmetry, $\operatorname{TH}(\overline{C_7 \boxtimes \overline{C_7}})_{D_7} = \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ_{D_7} = [0, 1/7]^4$ identically (zero gap); under $\mathbb{Z}_7$ shift symmetry, identically $[0, 1/7]^7$.
6. **Co-homomorphism poset (verified with explicit homomorphism witnesses):**
   `Cbar9 <= Cbar7 <= C5 <= CbarPet <= C7 <= {C9, Pet}` (with all transitive edges checked).
7. **Two-copy pinch threshold ($C_7^{\boxtimes 2} \boxtimes \overline{C_7}$):**
   Explicit verified size-21 IS ($\Delta_0 \times \{0,2,4\}$, $m=[3,3,3,3,3,3,3]$, $\vartheta = 9.953002$). A uniform size-$M$ IS beats $\Delta$ on $C(\overline{C_7})$ iff $M > 7/r_0$, i.e., $M \ge 23$ whenever $r_0 > 7/23 = 0.304347826$ ($\phi(C_7) < 23/7 = 3.285714286$).

### Numerical (primal-dual SDP verified, gap `< 1e-6`)
- Weighted $\vartheta(\overline{H}, m_I)$ across all 61 maximal realizable orbits of the 7 graphs (`output.json`), with candidate minimal polynomials recorded as `numerical` (`C5`: $x^3-5x^2-8x+44$; `C7`: $x^3+x^2-10x-8$; `Pet_top1`: $3x^3-19x^2+40x-32$).

### Killed / Obstructed
- **Edge-capped `Pet` pseudo-pinches killed by $C_7$-IS packing:** the two maximal edge-capped vectors on `Pet` — `[1,1,1,2,1,1,2,1,2,2]` (sum 14, $\vartheta = 3.500000$) and `[1,1,1,1,1,1,1,2,2,2]` (sum 13, $\vartheta = 3.366025$) — are **unrealizable** in $C_7 \boxtimes \text{Pet}$, dropping $\alpha(C_7 \boxtimes \text{Pet})$ from 14 to 12 and $\max \vartheta(\overline{\text{Pet}}, m_I)$ to `3.223717`.
- **Cross-graph pinches vs $\Theta_{\text{LB}}(C_7)$:** **Killed** as a way to force $r_0 \le 1/\Theta_{\text{LB}}$ from `C5, C7, C9, Cbar9, Pet, CbarPet` against $\operatorname{TH}(\overline{H})$. Only `Cbar7`'s diagonal $\Delta$ pins `3.317667` inside this 7-graph family.
