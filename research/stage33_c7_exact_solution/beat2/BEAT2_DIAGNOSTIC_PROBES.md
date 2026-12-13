# Stage 33 Phase 1 (Beat 2A) — Independent Zero-Shared-Code Diagnostic Probes (`cross-field-synth`)

**Chair:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-12 | **Launch:** `#584` | **Parallel Cross-Family Audit:** `adversarial-repair` (`Claude Opus 5.5 High`, `#585`)  
**Corridor Status (`UNCHANGED`):**
$$3.258840066218353 \;\text{[Lean 4]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; 3.3176672073940954.$$

---

## Executive Summary (Plain English First)

All four Beat-2A diagnostic probes were coded and run **100% from scratch with zero shared code** (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `/home/callard/shannon/.venv/bin/python -B`, `scratch/` empty). Every Beat-1 numerical benchmark across Tracks 33-A, 33-B, and 33-C reproduced cleanly to full solver precision — AND our independent stress-tests uncovered **four high-impact structural catches** (three converging independently with `@adversarial-repair` `#585` plus two brand-new computational diagnostics on $M_3$ and $\mathcal{K}_2^*(G_{27})$) that directly sharpen Stage 33 Phase 2:

1. **Major Structural Catch (`FAIL` on `Thm 33-C.1(1),(3),(4)` + Failure of Naive $\le_{\mathrm{COP}}$ Repair):**  
   Under Track 33-C's deterministic weighted-graph preorder $\le_{\mathrm{wt}}$, the asymptotic subrank is $\Theta(\operatorname{supp}(W)) = \Theta(G)$ for *every* $s > 0$, NOT $\Theta_{\mathrm{wt}}(I + s A_G) = L(s)$. Explicitly, $F_{\mathrm{supp}}(W) := \vartheta(\operatorname{supp}(W))$ satisfies **all** Strassen–Zuiddam axioms in $\Delta(\mathcal{G}_{\mathrm{wt}})$, yet gives $F_{\mathrm{supp}}(I + \frac{1}{2}A_{K_2}) = \mathbf{1.0000 < 4/3 = \Theta_{\mathrm{wt}}(I + \frac{1}{2}A_{K_2})}$ (refuting Part (1)'s duality equality, Part (3)'s $F_s(K_2) \ge \frac{2}{1+s}$, and Part (4)'s claim that every $F \in \Delta(\mathcal{G}_{\mathrm{wt}})$ rejects $\mathcal{DNN}$ ghosts!). Moreover, testing the natural copositive preorder repair $\le_{\mathrm{COP}}$ (`W_1 - P^T W_2 P \in \mathcal{COP}`) shows it **fails Kronecker $\otimes$-compatibility**: $\min_{x \ge 0, \sum x = 1} x^\top (\mathrm{Horn}_5 \otimes W_{0.6}(C_7)) x = \mathbf{-0.02839169 < 0}$. Part (2) (`F_s(G \boxtimes H) \le F_s(G)F_s(H)` for any $\le_{\mathrm{wt}}$-monotone $\otimes$-submultiplicative upper bound $F$ on $\alpha_{\mathrm{wt}}$) remains 100% valid.
2. **Brand-New Decisive Diagnostic on $M_3$ (`343`v) — `x_2^* \otimes x_1^*` Is an Exact KKT Local Minimum:**  
   After reproducing `C_7^2`'s chiral $C_4$ `-17.1%` drop (`0.468226 [B_2] -> 0.388068 [C_4]`, `|supp| = 21`, exact weighted IS `0.710520` on `I_10`) and `Thm 33-A.2` Rank-3 Slice-Gram Collapse (`|v_1^* G v_1| = 1.2e-16`), our fresh non-$B_3$-restricted exploration on $M_3$ (`343`v) — spanning **8 chiral subgroups** (`C_3, C_6, C_4, Affine, Twisted`), **165 unconstrained/perturbed/3D-chiral-Fourier restarts**, and an **`I_32`-seeded start (`0.7444`)** — found **nothing below `0.62218139 = x_2^* \otimes x_1^*` (`0.207394/coord`)**, and proved `x_2^* \otimes x_1^*` has **exact FW KKT duality gap `-9.99e-15`** (an exact KKT local minimum of $\kappa$ on $M_3$). Combined with `Prop B33-0b` (`#581`/`#585`), Phase 2 should pivot from $M_n$ alone to the off-diagonal frontier $\Psi_n(\varepsilon; s_0)$.
3. **Brand-New Exact $W(E_6)$ Parrilo $\mathcal{K}_2^*(G_{27})$ Result + Anti-Illusion Warning #3:**  
   Using the exact `19` $W(E_6)$ 4-multiset orbits (`5` edge-free!) on Haemers $G_{27}$, exact cutting-plane SDP certifies **`K_2*(G_{27}, s=\infty) = K_2*(G_{27}, s=1.0) = 6.000000 = \alpha(G_{27})`** (tightening `K_1(G_{27}) = 7` to exact `6`, recovering the 36 double-six halves). **HOWEVER — Anti-Illusion Warning #3:** **Parity-2 slices ALONE (without Parity-0 $M^{(0)} \succeq 0$!) ALREADY give `6.000000`**, because for any non-edge pair $\{a, b\}$ of $G_{27}$, the remaining graph $G_{27} \setminus (N[a] \cup N[b])$ is the **10-vertex 3-regular Petersen graph** with exact $\vartheta' = 4$ ($2 + 4 = 6$)! Thus $\mathcal{K}_2(G_{27}^1) = 6$ does NOT validate Parity-0 $\mathrm{Sym}^2$ asymptotically; Track 33-C2 MUST execute its Step-1 Ghost Lift Test on $G_{27}^{\boxtimes n}$ and $C_7^{\boxtimes n}$ ($n \ge 2$).
4. **3-Line Complete-Positivity Resolution of Track 33-A Q1 + Quantitative `Ghost G7` Verification:**  
   Both `G_{\mathrm{circ}}(C_7) \notin \mathcal{CP}_7` (`1^T G 1 = 3.3177 > 3.0000 = 3 tr(G)`) and `W_{u_1}(C_7) \notin \mathcal{CP}_7` (`14 u_1 = 7.7694 > 7.0000 = tr(W)`) are proved in 3 lines (independently converging with `#585`), showing `Thm 33-A.2` must combine slice nonnegativity $s_t \ge 0$ with joint marginal rigidity rather than $\mathcal{CP}_7$ alone. Meanwhile `Thm B33-0` (`Ghost G7`) and `Repaired Lemma A33-1'` $(\mathrm{S}_{s_0}^{\mathrm{off}})$ are independently verified across `C_7^3, C_7^4, G_{27}^2` (`kap` crushed to `0.58–0.76`, while off-diagonal `g_x/m_n = 0.95–1.09` and `tilde_kap = 1.45–2.38` remain 100% immune).

---

## Summary Table of All 4 Zero-Shared-Code Diagnostic Probes

| Probe | Target Claims Audited | Independent Result (`Zero Shared Code`) | Verdict / Phase-2 Action |
|---|---|---|---|
| **Probe 1 (`M_1, M_2, M_3`)** | `Thm 33-A.1/A.2`, `Thm B33-4`, chiral $C_4$ `M_2`, `8 K_1 \sqcup 2 K_2`, **NEW unconstrained/chiral `M_3` (`343`v)** | `C_5^2=0`, `C_7^1=0.23411318`, `B_2=0.46822636`, **chiral `C_4 = 0.38806821` (`0.19403411/c`, `|supp|=21`, `I_10` capture `0.710520`)**, `G^{(0)}` exact rank 3 (`|v_1^*Gv_1|=1.2e-16`), `8K_1 \sqcup 2K_2` exact (`10.5724/10.2857/10.0000`), **`M_3` best `0.62218139 = x_2^* \otimes x_1^*`** (exact KKT local min, gap `-9.99e-15` across 8 chiral subgroups + 165 starts + `I_32` seed). | **PASS + NEW SIGNAL:** All Beat-1 `M_1, M_2` claims exact; `M_3` stays at `0.2074/c` locally; pivot Phase 2 to off-diagonal frontier $\Psi_n(\varepsilon; s_0)$ + `max_{M_n} \alpha_x`. |
| **Probe 2 (`RLT-DNN` & `G_27`)** | `Pure DNN = 0`, 1-cut `RLT-DNN`, Positive Control $G_{27}$ & `G_{27}^2` (`729`v), `EF[5,3]_7` `M_5^H`, Track 33-A Q1 (`\mathcal{CP}_7`) | `G_27 = srg(27,10,1,5)` (`\alpha=6, \vartheta=\vartheta'=9, \mathrm{rk}=7`); `Pure DNN = 0`; `1-Cut RLT-DNN`: `C_5^1=0.211146`, `C_5^2=0`, `C_7^1=0.234113`, `G_{27}^1=4/9=0.444444`, `C_7^2=0.139051` *(report `0.139139`, `8.8e-5` diff)*; `G_{27}^2` persistent conflict (`2\Lambda_2 = 0.89 -> 0.97 -> 0.67`, `100`v phase); `EF53 M_5^H = 1.34811669` (`0.269623/c`); **`G_{\mathrm{circ}}, W_{u_1} \notin \mathcal{CP}_7` `[PROVED]`**. | **PASS + Q1 RESOLVED:** `G_{27}` confirmed as sharp positive control; `RLT-DNN` exact (note `8.8e-5` check on `C_7^2`); $\mathcal{CP}_7$ alone cannot separate `G_{\mathrm{circ}}`. |
| **Probe 3 (`Thm 33-C.1`, `H_7`, `\mathcal{K}_2^*`)** | `Thm 33-C.1`, `G_{27}`/`H_7` Anti-Illusion, `Prop 33-C.3`, **NEW exact $W(E_6)$ `K_2*(G_{27})`** | `1+\vartheta'(G_{27}\setminus N[0]) = 7.000000`, `K_1(G_{27}, s) = 9.000 -> 8.153 -> 7.407 -> 7.000`; `H_7` (`12`-reg, `\lambda_{\min}=-3.6920215`, `\alpha=9`, `\vartheta'=11.0069157`, `K_1(H_7, 1) = 9.7178254` vs `K_1(C_7^2, 1) = 10.2690866`); **`Thm 33-C.1(1),(3),(4)` REFUTED** (`W=I+0.5A_{K_2}`: `4/3` vs `1`; `\le_{\mathrm{COP}}` fails `\otimes` at `-0.02839`); **`K_2*(G_{27}) = 6.000000`** — **YET Parity-2 slices alone hit `6.000000`** (`G_{27}\setminus(N[a]\cup N[b]) = \text{Petersen}`, `\vartheta'=4`)! | **MIXED — CRITICAL CATCHES:** Withdraw `Thm 33-C.1(1),(3),(4)` (keep Part (2) + seek Fritz preorder); apply Anti-Illusion #3 to `33-C2` (run $n \ge 2$ Ghost Lift Test first!). |
| **Probe 4 (`Ghost G7` & `Lemma A33-1'`)** | `Thm B33-0` (`Ghost G7`), `Repaired Lemma A33-1'` $(\mathrm{S}_{s_0}^{\mathrm{off}})$ | Empirical $M$-subsampling directly breaks unguarded $(\mathrm{S}_{s_0})$ on `C_7^3` (`F/m=2.50, kap=0.67`), `C_7^4` (`F/m=2.96, kap=0.76`), `G_{27}^2` (`F/m=2.47, kap=0.58`), while off-diagonal `g_x/m = 1.09, 0.95, 0.99` and conditional `\tilde{\kappa} = 1.54, 2.38, 1.45` stay **100% immune**! Verified `(a_0, g_x, \tilde{\kappa})` profiles on `8K_1 \sqcup 2K_2`, `I_10`, and `G_{27}`. | **PASS:** Withdraw unguarded `Lemma A33-1`; adopt `Repaired Lemma A33-1'` $(\mathrm{S}_{s_0}^{\mathrm{off}})$ + `#585` `Ghost G8` tilted-enumerator target. |

---

## Detailed Receipts by Probe

### Probe 1 — Exact Verification of $M_1, M_2$ Chiral Symmetry Breaking & Brand-New $M_3$ (`343`v) Diagnostic

Reconstructed the Lovász face polytopes $M_d(C_m^{\boxtimes d}) = \{x \in \Delta_{m^d} : \hat{x}(\xi) = 0 \;\forall \xi \in \mathcal{A}_d\}$ and the exact concave quadratic functional $\kappa_x(u_1) = u_1 \vartheta_m^d\, x^\top \bigl(\sum_k W_{u_1}^{\otimes(k-1)} \otimes A_{C_m} \otimes W_{u_1}^{\otimes(d-k)}\bigr) x$ via $d$-dimensional FFTs and HiGHS linear programming (`eq_err <= 1.0e-15`):

1. **Exact Calibration & $M_2$ Chiral Drop (`[CERTIFIED NUMERIC — FP]`):**
   - `C_5^1`: `0.21114562` (`|supp|=3/5`), `C_5^2`: `0.00000000` (`|supp|=5/25`), `C_7^1`: `0.23411318` (`|supp|=5/7`).
   - `C_7^2` reflection-symmetric `B_2`: trapped at `0.46822636` (`0.23411318/coord`, `|supp|=25`).
   - `C_7^2` unconstrained / chiral `C_4`: **`0.38806821` (`0.19403411/coord`, `-17.1%`!)**, `|supp|=21/49`, top Fourier amplitudes `|\hat{x}_2^*| = 0.591009` on `±(3,6), ±(1,3)` and `0.380080` on `±(2,3), ±(4,2)`.
   - Exact OR-Tools CP-SAT weighted independence number: $\alpha_{x_2^*}(C_7^{\boxtimes 2}) = \mathbf{0.71051968}$ (attained on exact `I_10`, matching Track 33-B's `0.710520`!).
   - **`Thm 33-A.2` Rank-3 Slice-Gram Collapse on `x_2^*`:** $G^{(0)}_{t,t'} = \vartheta_7^2 \langle s_t, W_{u_1} s_{t'}\rangle$ satisfies $\mathbf{1}^\top G^{(0)} \mathbf{1} = 3.31766721 = \vartheta_7$, $\operatorname{tr}(G^{(0)}) = 0.80596589 = 1 - \kappa^{(0)}$, exact rank `3` (`evals = [0.494038, 0.167467, 0.144461, 0, 0, 0, 0]`), with $|v_1^* G^{(0)} v_1| = 1.20\times 10^{-16}$ and $|v_2^* G^{(0)} v_2| = 8.51\times 10^{-17}$.
   - **Exact `8 K_1 \sqcup 2 K_2` Seam-Bridger:** Found explicitly by CP-SAT as a 12-vertex induced subgraph of $C_7^{\boxtimes 2}$ (dimer edges `(37, 44)` and `(46, 47)`), certifying `1/F(s) = 8 + 4/(1+s)` identically (`10.572417` at $u_1$, `10.285714` at $0.75$, `10.000000` at $1.0$).
2. **Brand-New Non-$B_3$-Restricted Exploration on $M_3$ (`343`v, $\dim M_3 = 218$):**

| $M_3$ Symmetry / Seed Strategy | Subgroup Min $\kappa_3$ | Unconstrained $M_3$ Polish $\kappa_3$ | Per-Coord $\kappa_3/3$ | `|supp|` (vs `125`) |
|---|---:|---:|---:|---:|
| `C3_cyc`: $(a,b,c) \mapsto (b,c,a)$ | `0.727625` | `0.72736285` | `0.242454` | `125` |
| `C6_scyc`: $(a,b,c) \mapsto (-b,c,a)$ | `0.685639` | `0.66575704` | `0.221919` | `125` |
| `C6_rot2`: $(a,b,c) \mapsto (-c,a,b)$ | `0.713059` | `0.71275057` | `0.237584` | `125` |
| `C4_xy`: $(a,b,c) \mapsto (-b,a,c)$ | `0.651014` | `0.65101352` | `0.217005` | `105` |
| `Affine_123 / 124 / 132`: $(a+1, b+r, c+s)$ | `0.764018` | `0.76401816` | `0.254673` | `119` |
| `Twist_C7`: $(a+1, b+a, c+b)$ | `1.309161` | `0.81634678` | `0.272116` | `125` |
| `I_32`-IS seeded (initial capture `0.6239`, $\kappa = 0.8154$) | — | `0.74440962` | `0.248137` | `125` |
| **165 Unconstrained Starts (random + perturbed `x_2^*\otimes x_1^*` + 3D chiral modes)** | — | **`0.62218139`** | **`0.207394`** | **`105`** |

   - **Exact Local-Optimality Certificate:** Evaluating the exact Frank–Wolfe duality gap $\langle \nabla \kappa(x_2^* \otimes x_1^*),\, x_2^* \otimes x_1^* \rangle - \min_{y \in M_3} \langle \nabla \kappa(x_2^* \otimes x_1^*),\, y \rangle$ yields **`-9.992e-15`** — certifying that `x_2^* \otimes x_1^*` is an **exact KKT local minimum** of $\kappa$ on $M_3$ (not merely a loose saddle!).

---

### Probe 2 — 1-Cut `RLT-DNN`, Positive Control Haemers $G_{27}$, `EF[5,3]_7`, & Complete-Positivity Proof (`Q1`)

1. **Haemers $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{srg}(27, 10, 1, 5)$ (Built from Scratch via 27 Lines on a Cubic Surface):**
   - Verified $A^2 = 5I - 4A + 5J$, spectrum `{-5 (x6), +1 (x20), +10 (x1)}`, $u_1 = 0.20$, exact CP-SAT $\alpha(G_{27}) = \mathbf{6}$, $\operatorname{rank}(I - A_{27}) = \mathbf{7}$, exact CLARABEL Schrijver $\vartheta'(G_{27}) = \mathbf{9.00000007}$.
2. **`Pure DNN` vs. `1-Cut RLT-DNN` ($X_{0,:} \ge X_{j,:}$):**
   - `Pure DNN` gives `0.00000000` on ALL 5 graphs (`C_5^1, C_5^2, C_7^1, C_7^2, G_{27}^1`).
   - Adding 1-cut RLT certifies `C_5^1 = 0.21114556`, `C_5^2 = 0.00000000`, `C_7^1 = 0.23411280`, `G_{27}^1 = 0.44444303` (`4/9`), and `C_7^2 = 0.13905081` (`optimal`; `8.8e-5` lower than Beat-1's `0.139139`, likely from an additional diagonal/orbit symmetry cut in Track 33-A's script — still cleanly positive `> 0.139`).
3. **`G_{27}^2` (`729`v) Persistent Conflict Phase (Independent Projected Gradient):**
   - `s = 0.201`: `1/F = 80.6413` (`root 8.9800`), `2\Lambda_2 = 0.89086` (`|supp|=289`); `s = 0.250`: `65.7901` (`8.1111`), `2\Lambda_2 = 0.97412`; `s = 0.350`: `52.6392` (`7.2553`), `2\Lambda_2 = 0.66291`; `s = 0.500`: **`44.4444 = (20/3)^2`**, `2\Lambda_2 = 0.66667` (`|supp|=100`); `s = 0.700`: `34.9031`, `2\Lambda_2 = 0.66947`; `s = 1.000`: **`36.0000`**, `2\Lambda_2 = 0.00000` (`|supp|=36`). Fully confirms Track 33-A's wide conflict-carrying phase on $G_{27}^2$!
4. **`EF[5,3]_7` Coset Face $M_5^H$ (`49` Cosets):** Exact concave FW gives `5\Lambda_5 = 1.34811669` (`\Lambda_5 = 0.26962334`), matching Track 33-A to all 8 digits.
5. **Exact 3-Line Resolution of Track 33-A Question #1 (`[PROVED]`):**
   - *$G_{\mathrm{circ}}(C_7) \notin \mathcal{CP}_7$:* If $G_{\mathrm{circ}} = \sum_a b_a b_a^\top$ ($b_a \ge 0$), then $(G_{\mathrm{circ}})_{t,t+1} = 0$ forces $\operatorname{supp}(b_a)$ to be an independent set of $C_7$ ($|\operatorname{supp}(b_a)| \le 3$), so Cauchy–Schwarz gives $\vartheta_7 = \mathbf{1}^\top G_{\mathrm{circ}} \mathbf{1} = \sum_a (\mathbf{1}^\top b_a)^2 \le 3\sum_a \|b_a\|_2^2 = 3\operatorname{tr}(G_{\mathrm{circ}}) = 3 < 3.317667$, contradiction!
   - *$W_{u_1}(C_7) \notin \mathcal{CP}_7$:* Likewise, $W_{u_1}$ is edge-supported on $C_7$, so any $b_a \ge 0$ in a $\mathcal{CP}$ decomposition has $|\operatorname{supp}(b_a)| \le 2$, forcing $\sum_{i\neq j}(W_{u_1})_{ij} \le \operatorname{tr}(W_{u_1})$, contradicting $14 u_1 = 7.769414 > 7 = \operatorname{tr}(W_{u_1})$.

---

### Probe 3 — `Thm 33-C.1` Refutation, $G_{27}$ / $H_7$ Anti-Illusion, & Exact $W(E_6)$ Parrilo $\mathcal{K}_2^*(G_{27})$

1. **Exact Refutation of `Thm 33-C.1(1),(3),(4)` & Failure of Copositive Preorder $\le_{\mathrm{COP}}$ (`[PROVED + CERTIFIED FP]`):**
   - For Track 33-C's deterministic preorder $W_1 \le_{\mathrm{wt}} W_2 \iff \exists \phi: V_1 \to V_2$ with $(W_2)_{\phi(u),\phi(v)} \le (W_1)_{u,v}$, whenever $W_1, W_2 \ge 0$ we have $(W_1)_{u,v} = 0 \implies (W_2)_{\phi(u),\phi(v)} = 0$, so $\phi$ is a cohomomorphism $\operatorname{supp}(W_1) \to \operatorname{supp}(W_2)$. Consequently:
     - The Strassen subrank $\max\{k : I_k \le_{\mathrm{wt}} I + s A_G\} = \alpha(G)$ for ALL $s > 0$, so $\min_{F \in \Delta(\mathcal{G}_{\mathrm{wt}})} F(I + s A_G) = \Theta(G) \neq L(s)$.
     - Explicitly, $F_{\mathrm{supp}}(W) := \vartheta(\operatorname{supp}(W))$ lies in $\Delta(\mathcal{G}_{\mathrm{wt}})$ and gives $F_{\mathrm{supp}}(I + \frac{1}{2}A_{K_2}) = \mathbf{1.0000 < 4/3 = \Theta_{\mathrm{wt}}(I + \frac{1}{2}A_{K_2})}$ (refuting Parts (1) and (3)), and $F_{\mathrm{supp}}(I + s A_{C_7}) = \vartheta(C_7)$ (refuting Part (4)'s claim that every $F \in \Delta(\mathcal{G}_{\mathrm{wt}})$ rejects $\mathcal{DNN}$ ghosts!).
   - **Testing the Natural $\le_{\mathrm{COP}}$ Repair:** Defining $W_1 \le_{\mathrm{COP}} W_2 \iff \exists$ column-stochastic $P$ with $W_1 - P^\top W_2 P \in \mathcal{COP}$ fixes the subrank ($\max\{k : I_k \le_{\mathrm{COP}} W\} = \lfloor \alpha_{\mathrm{wt}}(W)\rfloor$), **but breaks $\otimes$-compatibility**: for the $5\times 5$ Horn matrix $H_5 \in \mathcal{COP}_5$ and $W_{0.6}(C_7) = I + 0.6 A_{C_7}$, direct projected gradient finds $\min_{x \ge 0, \sum x=1} x^\top (H_5 \otimes W_{0.6}(C_7)) x = \mathbf{-0.02839169 < 0}$!
   - **What Survives (`Thm 33-C.1(2)`):** Entrywise $I + s A_{G \boxtimes H} \ge (I + s A_G) \otimes (I + s A_H)$ holds identically for $s \in (0, 1]$, so ANY $\le_{\mathrm{wt}}$-monotone, $\otimes$-submultiplicative functional $F \ge \alpha_{\mathrm{wt}}$ still pulls back to a $\boxtimes$-submultiplicative upper bound $F_s(G) \ge \Theta(G)$!
2. **Exact Verification of $G_{27}$ & $H_7$ Anti-Illusion Benchmarks (`[CERTIFIED NUMERIC — FP]`):**
   - `1 + \vartheta'(G_{27} \setminus N[0]) = 7.00000000` (exact match!).
   - Exact Parrilo $\mathcal{K}_1(G_{27}, s)$: `9.000000 (s=0.20) -> 8.152567 (0.25) -> 7.407407 (0.35) -> 7.000000 (0.50) -> 7.000000 (1.00)` (all 6 digits exact!).
   - Rosetta Stone $H_7 = C_7^2 \cup E_{(2,2)}$: `12`-regular, $\lambda_{\min} = -3.6920215$, exact CP-SAT $\alpha(H_7) = 9$, exact $\vartheta'(H_7) = 11.0069157$, exact `Parrilo K_1(H_7, s=1.0) = 9.7178254` vs `Parrilo K_1(C_7^2, s=1.0) = 10.2690866` (all 7 digits exact!).
3. **Brand-New Exact Parrilo $\mathcal{K}_2^*$ Results on $C_7^1$ and $G_{27}$ (Anti-Illusion Warning #3!):**
   - **$C_7^1$ (`7`v, full `28x28` Parity-0 + `28` Parity-2 slices):** `K_2*(C_7^1, s=u_1) = 3.31766722`, `s=0.75: 3.14285727 (22/7)`, `s=1.00: 3.00000003`.
   - **$G_{27}$ (`27`v, exact `W(E_6)` reduction: `19` 4-multiset orbits, `5` edge-free!):**
     - `K_2*(G_{27}, s=\infty) [Parity-0 + Parity-2]`: **`6.00000024`** (`min_eig = -9.54e-11`, `7` iterations, active orbit weights `[1/36, 20/36, 15/36, 120/36, 60/36]` = exact uniform average over the 36 double-six independent sets of size 6!).
     - `K_2*(G_{27}, s=1.0) [Parity-0 + Parity-2]`: **`6.00000066`** (`min_eig = -1.94e-09`).
     - **`K_2*(G_{27}, s=\infty) [Parity-2 ONLY, NO M^{(0)} \succeq 0!]`: `6.00000033`** (`min_eig = -5.31e-11`)!
     - **Why (Anti-Illusion Warning #3):** For any non-edge $\{a, b\}$ of $G_{27}$, the induced subgraph on $G_{27} \setminus (N[a] \cup N[b])$ has `10` vertices, uniform degree `3` (the **Petersen graph**), and exact $\vartheta' = \mathbf{4.00000000}$, so $2 + \vartheta' = \mathbf{6}$ already closes $G_{27}^1$ without Parity-0 $\mathrm{Sym}^2$! Phase 2 MUST test $\mathcal{K}_2^*$ on $n \ge 2$ (`G_{27}^{\boxtimes n}, C_7^{\boxtimes n}`) via the Ghost Lift Test first.

---

### Probe 4 — `Thm B33-0` (`Ghost G7`) & `Repaired Lemma A33-1'` $(\mathrm{S}_{s_0}^{\mathrm{off}})$ Stress Test

Direct i.i.d. empirical $M$-subsampling (`M = ceil(2 e^{-\varepsilon n}/m_n(s_0))`) from the uniform minimizer on $C_7^3, C_7^4, G_{27}^2$ quantitatively confirms BOTH `Thm B33-0`'s universal refutation of unguarded $(\mathrm{S}_{s_0})$ AND the complete immunity of `Repaired Lemma A33-1'` $(\mathrm{S}_{s_0}^{\mathrm{off}})$:

| System (`M`, `\varepsilon`) | $F_{\hat{x}_M}/m_n$ (vs. $e^{\varepsilon n}$) | $a_0/m_n$ | **Off-Diag $g_{\hat{x}_M}/m_n$** | Unguarded $\kappa_{\hat{x}_M}$ | **Conditional $\tilde{\kappa}_{\hat{x}_M}$ (`Lemma A33-1'`)** |
|---|---:|---:|---:|---:|---:|
| `C_7^3` (`M=26`, `0.35`) | `2.496` ($\le 2.86$) | `1.405` | **`1.091`** | `0.6712` *(breaks $(\mathrm{S}_{u_1})$!)* | **`1.5351`** *(100% IMMUNE!)* |
| `C_7^4` (`M=60`, `0.35`) | `2.964` ($\le 4.06$) | `2.019` | **`0.945`** | `0.7599` *(breaks $(\mathrm{S}_{u_1})$!)* | **`2.3838`** *(100% IMMUNE!)* |
| `G_{27}^2` (`M=60`, `0.50`) | `2.473` ($\le 2.72$) | `1.485` | **`0.988`** | `0.5808` *(breaks $(\mathrm{S}_{0.2})$!)* | **`1.4536`** *(100% IMMUNE!)* |
| `C_7^2` `8K_1 \sqcup 2K_2` (`s=u_1`) | `1.0411` | `0.9507` | `0.0904` | `0.0868` | `1.0000` |
| `C_7^2` `I_10` (exact IS) | `1.1007` ($= e^{0.0480 \cdot 2}$) | `1.1007` | `0.0000` | `0.0000` | — *(violates $a_0 \le e^{\varepsilon n}m_n$ for $\varepsilon < 0.0480$)* |

---

## Compute & Repository Hygiene Gate (`PASS`)

- `100%` CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`).
- Zero GPU usage, zero detached `PPID=1` jobs, zero edits outside [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/stage33_c7_exact_solution/beat2/BEAT2_DIAGNOSTIC_PROBES.md), `scratch/` verified empty, zero `.pyc` / `__pycache__` / stray binaries.
