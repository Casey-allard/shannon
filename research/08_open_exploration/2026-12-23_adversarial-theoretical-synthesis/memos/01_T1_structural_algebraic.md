# Chair T1 Memo — Algebraic, Structural, Quantum/Tracial & Quotient Geometry of $\Theta(C_7)$

**Convocation:** `2026-12-23_adversarial-theoretical-synthesis` (Chair 1 of 4, strictly sequential)  
**Scope:** Exact negative space of Buckets 1–50, first-principles anatomy of Bucket 49 (`exp206` & `exp211`), equality-side geometry ($Q_H$, `NonPerronBarrier.lean`, `R7/R8/R8'`), and 3 concrete build-from mechanisms.  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23` `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} =$ `3.3176672073940954` (`proved (Lean)`, `ShannonC7/LovaszC7.lean`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

---

## Executive Headline Findings

1. **Bucket 49 (`exp206`/`exp211`) mystery resolved — `coeff_t == 0` is a weak-duality requirement, NOT an absence of 3-color coupling (`proved (written)` + `computer-assisted (exact)` inspection).** In [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json), `Z_b`, `Y_2`, `Y_3`, and `Y_4` all collapse to the interior-point margin $\varepsilon I$ (`1.4454 I`), while **>99.9%** of the refutation of $k=11$ is driven by **$(Z_a, Y_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$** with $\|W_T\|_F = 330{,}897.81$ and $\lambda_{\mathrm{row}} \in [-50{,}300.14,\; +20{,}751.11]$. Thus `exp206` is the **signed-$T$ (no $T \ge 0$) $S_3$-symmetric relaxation of $\vartheta_3^{S_3}$**, genuinely passing the 24-cell $G_{24}$ ($\min T_{24} = -2.60\times 10^{-4}$) yet using no commutators and needing none of $M_b, G_2, G_3, G_4$ at $d=2$.
2. **Prior-art collision caught for Seam `S2` (`proved (written)` + `computer-assisted (exact)`):** [`chunk1/alpha_audit/REPORT.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/REPORT.md) **already proved** an explicit closed-form all-$d$ lift $\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge \beta_7\,\vartheta(C_7)^d$ with $\beta_7 = \frac{-2-2\rho+3\rho^2}{7} = 0.591009048506$ (zero vertex deletion!). Because dropping $T \ge 0$ only relaxes $\vartheta_3^{S_3,+}$, the **entire active dual core $(Z_a, Y_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ of `exp206` cannot drop below `0.591009 * vartheta(C_7)^d` asymptotically.** Only the complement localizer $G_3, G_4$ (literally `Alpha-Audit`'s open residual $M_{\overline{0}} = M_1 - M_0 \succeq 0$) and $M_b, G_2$ remain untested against that lift.
3. **Logical erratum caught in [`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) line 61 (`proved (written)`):** Because $Q_H = C_7^{\boxtimes 3}/H$ gives $\Theta(Q_H) \le \Theta(C_7)^3/7 \le \vartheta(Q_H)$, proving $\Theta(Q_H) = \vartheta(Q_H)$ **does** imply $\Theta(C_7) = \vartheta(C_7)$, **but** proving $\Theta(Q_H) < \vartheta(Q_H)$ does **NOT** imply $\Theta(C_7) < \vartheta(C_7)$ — it only kills the $Q_H$-quotient equality route.
4. **Minor numerical erratum caught in Bucket 49 README:** $\vartheta(C_7)^3 = \text{36.517283...}$ (README wrote `36.517347`).

---

## 1. Exact Algebraic / Geometric Negative Space Carved by Buckets 1–50

After 50 obstruction buckets (and Chunk 1's re-audits), every single classical "one-matrix / one-cone / one-rank" upper bound collapses under a **five-part structural vise**. Any surviving upper-bound mechanism on $\Theta(C_7)$ MUST live strictly inside the complement of all five walls simultaneously:

### 1.1 The Triple Lock (Buckets 16, 38, 39) + Stage 29 Tracial Seals
| Wall | Exact Theorem / Status | Hidden Assumption That Forces Collapse |
|---|---|---|
| **Bucket 16** (Fractional / NC Haemers) | $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7)$ over every field, division ring, and $\mathrm{II}_1$ factor (`refuted/closed`). | Subspace-dimension **submodularity** + monotonicity. (Same lock kills Schatten-$p$ quasi-norms $0 < p < 1$, Bucket 23, and signed/MPS diagonal slices, Bucket 30.) |
| **Bucket 38** (Sub/Super-PSD Sandwich) | For any matrix cone $K_n$: $CP_n \subseteq K_n \subseteq S_+^n$ with $\phi_K(C_7) < \vartheta(C_7)$ forces $\phi_K(C_7)\phi_K(\overline{C_7}) < 7$ (violates ComplementDuality on $\Delta$); $S_+^n \subseteq K_n$ forces $\phi_K(C_7) \ge \vartheta(C_7)$ (`proved (written)` / `computer-assisted (exact)`). Also `S_{+,k}` collapses for $k = 2..7$ (Chunk 1). | Comparability with $S_+^n$ (either $K_n \subseteq S_+^n$ or $S_+^n \subseteq K_n$). |
| **Bucket 39** (Universal Positive-Map Factorization) | For **every finite family** $\mathcal{P} = \{\Phi_j\}$ of positive maps $\Phi_j: M_k \to M_k$ (incl. indecomposable Choi, non-unital, `PPT*`, `R_k*`) and Hermitian $D \succ 0, W \succeq 0$ ($W \ne 0$), $\phi_{\mathcal{P};D,W}(G) = c_{\mathcal{P}}(D,W)\cdot \vartheta(G)$ identically for all $G$ (`proved (written)` / `numerical` rel err $\le 1.17\times 10^{-6}$). | Finite-dimensional **linear** conic combination $\mathcal{PSD} + \sum_{j=1}^r (\mathrm{id}\otimes\Phi_j^*)(\mathcal{PSD})$. |
| **Stage 29 `Thms S29-A2.1–A2.3`** ([`S29_A_TRACIAL_SPECTRUM.md`](../../../research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md)) | Every Schatten-$L^p(\tau)$ bilinear fitting bound satisfies $\Phi_p^{\mathrm{tr}}(G) \ge |V|/\vartheta(\overline{G})$ ($= \vartheta(G)$ on VT graphs); operator norms are blind to traciality ($\sup \|\sum P_v\|_{\mathrm{op}} = \vartheta(G)$); fixed-$k \ge 3$ vanishing $\mathrm{Tr}(A_{v_1}\cdots A_{v_k}) = 0$ fails $\boxtimes$-multiplicativity unless it already vanishes at $k=2$ (`proved (written)`). | Orthogonality $A_u^* A_v = 0$, operator-norm objective, or fixed-arity $k \ge 3$ vanishing under $\boxtimes$. |

*Note on non-PSD copositive escapes:* Kron-product instability kills naive exceptional copositive generators too — the Horn matrix satisfies $H_p^{\otimes 2} \notin \mathcal{COP}_{p^2}$ for $p \in \{5,7\}$ (`cycle6_banach` Thm B6.3, `gen16` Prop W24.1(d), `operation_c7_crash`), and Chunk 1 (`Beta-InverseCone`) proved any valid 2-leg incomparable matrix cone must obey **mixed-tensor closure** $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$.

### 1.2 The Graph-Poset Pinch (`P_6`, `H_8`, `14`-Diagonal Collapse, `W32.3`)
Even leaving matrix cones entirely for an abstract Vrana asymptotic spectrum point $\phi \in \Delta(\mathcal{G}, \le)$ (equivalent to an anti-blocking convex-corner family $C(G) \subseteq \operatorname{STAB}(G)^\circ$ obeying Kronecker closure and co-homomorphism contravariance):
- **`P_6 \Leftrightarrow \overline{K_3} = 3` (Bucket 37, `computer-assisted (exact)`):** Pins $\phi(P_6) = 3$, and Chunk 1 (`Beta-InverseCone`) proved **`P_6 \equiv \overline{H_8}`**, so $\phi(\overline{H_8}) = 3.0$ identically. This immediately destroys loose curve-fits (`P2-W04`, `P2-W22`, `p2_w11`, and raw `H3` `P_6 = 2.990050 < 3`).
- **`H_8 = \overline{\mathrm{Paley}(17)}[S_8] \le C_7` (Bucket 43, `computer-assisted (exact)`):** Lifts the co-homomorphism runner-up pinch from $\overline{\mathrm{Pet}}$ (`1+\sqrt{5} = 3.236068`) to **`3.301694342465`** (`+0.042854` above $\Theta_{\mathrm{LB}}$). Only a **0.015973-wide** sliver `(3.301694, 3.317667)` remains for any graph-poset functional that shrinks $C_7$ below $\vartheta(C_7)$ without pushing $H_8$ below $\vartheta(H_8)$ — wait: unless it also shrinks $H_8$ strictly below $\vartheta(H_8) = 3.301694$!
- **`14`-diagonal polar collapse on $C_7 \boxtimes \overline{C_7}$ (Bucket 43, `proved (written)` / `computer-assisted (exact)`):** All `11,907` non-diagonal maximum independent sets of $C_7 \boxtimes \overline{C_7}$ are redundant on $\operatorname{STAB}(C_7)^\circ \times \operatorname{QSTAB}(C_7)$; **only the `14` diagonals cut**. For any $\phi$ beating $\vartheta(C_7)$ with $\phi(C_5)=\sqrt{5}$, ComplementDuality (`W32.3`) forces $\phi(\overline{C_7}) \in (2.109916264,\; \sqrt{5}]$, and Chunk 1 (`Beta-Audit-NonMatrix`) narrows the non-self-polar pyramid-cap window to $r_7 \in (0.301417, 0.302875]$ (`H_8` unshrunk) or $(0.301417, 0.306858]$ (`H_8` bulged).
- **Exact 7th-vertex jump identity (Domain III, `proved (written)`):** Relative to universal $P_6$ anchors ($F(C_7, u_6) = \log_2 3, F(\overline{C_7}, u_6) = \log_2 2$), $j + \bar{j} = \log_2(7/6) + D_f(u_7) \ge \log_2(7/6)$. Beating $\vartheta$ requires **simultaneous asymmetry**: small bulge $j < 0.145207$ on $C_7$ AND large complement shrink $\bar{j} > 0.077186$ on $\overline{C_7}$.

### 1.3 Why $C_3, C_5, C_9$ Are Galois-Silent While $C_7$ Is Not (`R7`, `R8`, `R8'`, `NonPerronBarrier.lean`)
- **`proved (Lean)` (`ShannonC7/NonPerronBarrier.lean`, `CubicBounds.lean`):** The minimal polynomial of $\vartheta(C_7)$ is $y^3 + 7y^2 - 49y + 49$, with roots $\vartheta_7 \approx 3.317667$, $\sigma(\vartheta_7) \approx +1.2741 > 0$, and $\theta_3 \approx -11.591794$ ($|\theta_3| > \vartheta_7$). So $\vartheta(C_7)^d$ is **never** rational and **never** a Perron number.
- **`proved (written)` (`BREAKTHROUGHS.md` §6.1, independently audited by Round-7 Seat $\Omega$):**
  - **Theorem `R7`:** Every $\vartheta$-tight true relation $A \boxtimes L \le A \boxtimes R$ ($L, R \in \mathbb{N}[C_7]$, $A$ vertex-transitive) is trivial — the positive conjugate $\sigma(\vartheta_7) \approx 1.2741$ combined with $\overline{\chi}_f(C_7) = 3.5$ yields a Farkas contradiction.
  - **Theorem `R8` (Galois curve):** No finite family of $\vartheta$-tight relations among vertex-transitive graphs admitting a joint positive real Galois embedding $\sigma : \vartheta(C_7) \mapsto 1.2741$ certifies $\Theta(C_7) = \vartheta(C_7)$ (every such relation is $\ge 0$ along $G \mapsto \vartheta(G)e^{-\tau d_G}$).
  - **Theorem `R8'` (odd-cycle classification):** A finite VT $\vartheta$-tight certificate of $\Theta(G) = \vartheta(G)$ is impossible whenever $\vartheta(G)$ has a real conjugate in $(0, \vartheta(G))$. **Among all odd cycles, only $C_3, C_5, C_9$ are Galois-silent** (e.g., $\vartheta(C_9)$ obeys $y^3 + 27y^2 - 81y - 243 = 0$, which has 1 positive root and 2 negative roots — zero conjugates in $(0, \vartheta(C_9))$!). For $C_7, C_{11}, C_{13}, \dots$, a positive conjugate strictly in $(0, \vartheta)$ exists and seals all finite VT $\vartheta$-tight certificates.
  - **Why this matters negatively:** Every Shannon capacity known exactly today is Galois-silent. On $C_7$, **both** upper proofs (outside Buckets 16+38+39 and Stage 29 `S29-A2`) **and** equality proofs (outside finite VT $\vartheta$-tight relations and single Perron transfer matrices) are forced into genuinely infinite-dimensional / non-proportional territory.

### 1.4 The Surviving Negative Space (What Is Still Mathematically Legal)
Combining §1.1–§1.3 with Domain IV (`u_1`-face) and Domain VII (quantum/moment hierarchies), **only four genuinely live structural regions remain open:**
1. **Non-degree-2 global positivity/entropy on $\mathcal{P}_n = \Delta \cap \ker(A_n)$ (`S1`):** $H(p) - n\ln\vartheta \ge cn$ or surviving $R_\varphi(p) \ge cn$ (since `R_full, R_J, R_2` failed on hitting planes in Bucket 45, and `w3+w5` is now sealed in exact $\mathbb{Q}(\rho)$ by Chunk 1 `Alpha-Audit`).
2. **Global non-submodular, non-conic, or infinite-dimensional asymptotic functionals (`S3`):** Either incomparable cones obeying mixed-tensor closure $K_m^* \otimes \mathrm{CP}_n \subseteq K_{mn}^*$, non-self-polar duals in $r_7 \in (0.301417, 0.306858]$, or regularized asymptotic oblique-idempotent / nonlinear-in-$k$ invariants (`S2` / Stage 29 `Open Lemma S29-Tracial-Mult`).
3. **Full coupled $\vartheta_3^{S_3}$ with $T \ge 0$ AND/OR $M_{\overline{0}} \succeq 0$ (and unrestricted degree-4 NPA for $\alpha^*(C_7^2) \in \{10,11\}$, `S5`).**
4. **Non-Galois-proportional two-gadget doors (`R12`) & infinite / JSR / $S$-adic non-periodic constructions (`S4`, `Q_H`).**

---

## 2. Deep Anatomy of Bucket 49 (`exp206` & `exp211`)

Direct source inspection of [`exp206_rationalize_alphaq_c7sq_10.py`](../../2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py) and [`exp211_rationalize_alphaq_c7cube_35.py`](../../2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py), plus exact read-only inspection of [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json).

### 2.1 Exact Primal SDP Recovered from the Dual Variables
Let $N = 7^d$ (`49` for $d=2$; `343` for $d=3$), $W = V(C_7^{\boxtimes d}) \setminus N[0]$ of size $m = 7^d - 3^d$ (`40` for $d=2$; `316` for $d=3$). Orbits under $B_d = \{\pm 1\}^d \rtimes S_d$ give `n_p` pair orbits ($7$ for $d=2$; $16$ for $d=3$), and orbits under $S_3 \times B_d$ on mutually non-adjacent triples $(0, u, v)$ give `n_t` triple orbits ($35$ for $d=2$; $406$ for $d=3$).

For a synchronous tracial $k$-PVM independent set $\{E_{a,x}\}_{a \in [k], x \in V}$ normalized so $\tau(E_{a,x}) = \frac{1}{N}$ (and $\sum_x E_{a,x} = I$), define:
- **Nonnegative 2-color pair moments:** $p_i = P(u) = \tau(E_{1,0} E_{2,u}) \ge 0$ for $u \in W$ in orbit $i \in [n_p]$ (with $P_{\mathrm{mat}}(x,y) = P(y-x)$ on $W$, $0$ on $N[0]$; $D = \operatorname{diag}(P|_W)$; $P_W(u,v) = P(u-v)$ on non-adj pairs in $W \times W$, $0$ otherwise).
- **FREE signed 3-color trace moments:** $t_j = T(u,v) = \operatorname{Re}\tau(E_{1,0} E_{2,u} E_{3,v}) \in \mathbb{R}$ (unconstrained in sign!) for $(u,v) \in \mathcal{O}_j$, $j \in [n_t]$. (Cyclic traciality + Hermitian adjoint yield full $S_3$-symmetry of $T(0,u,v)$ for **any** tracial state on **any** $C^*$-algebra — commutativity $[E_{a,x}, E_{b,y}] = 0$ is never used.)

Matching every coefficient of `exp206` L118–137 (`exp211` L225–254) term-by-term, the **exact** primal system consists of:
1. **Two linear equalities** (multipliers $\lambda_{\mathrm{sum}} \in \mathbb{R}$, $\lambda_{\mathrm{row}} \in \mathbb{R}^{n_p}$):
   $$\sum_{u \in W} P(u) = \frac{1}{N} \quad (p_{\mathrm{counts}}^\top p = \tfrac{1}{N}), \qquad \sum_{v \in W \setminus N[u]} T(u,v) = P(u) \quad (R_{T,u} t = R_{D,u} p).$$
2. **Level-1 $S_k$-symmetrized Gram blocks** (dual PD matrices $Z_a, Z_b \in \mathbb{S}_{++}^N$):
   $$M_a = \frac{1}{N} I_N + (k-1) P_{\mathrm{mat}} \succeq 0 \quad (\text{trivial } S_k), \qquad M_b = \frac{1}{N} I_N - P_{\mathrm{mat}} \succeq 0 \quad (\text{standard } S_k).$$
3. **Localized $E_{1,0}$ $S_{k-1}$-symmetrized Gram blocks** (dual PD matrices $Y_1, Y_2 \in \mathbb{S}_{++}^m$):
   $$G_1 = D + (k-2) T \succeq 0 \quad (\text{trivial } S_{k-1}), \qquad G_2 = D - T \succeq 0 \quad (\text{standard } S_{k-1}).$$
4. **Complement $(I - E_{1,0})$ $S_{k-1}$-symmetrized Gram blocks** (dual PD matrices $Y_3, Y_4 \in \mathbb{S}_{++}^m$):
   $$G_3 = \left(\frac{1}{N} I_m - D\right) + (k-2)(P_W - T) \succeq 0, \qquad G_4 = \left(\frac{1}{N} I_m - D\right) - (P_W - T) \succeq 0.$$

The exact Farkas identity summing $\langle Z_a, M_a \rangle + \langle Z_b, M_b \rangle + \sum_{r=1}^4 \langle Y_r, G_r \rangle + \lambda_{\mathrm{sum}}(\frac{1}{N} - p_{\mathrm{counts}}^\top p) + \lambda_{\mathrm{row}}^\top(R_{D,u} p - R_{T,u} t) \ge 0$ produces literally the code's four dual objects:
- `const_expr`: $\frac{1}{N}(\operatorname{tr} Z_a + \operatorname{tr} Z_b + \operatorname{tr} Y_3 + \operatorname{tr} Y_4 + \lambda_{\mathrm{sum}}) < 0$ (`-61241/61250 = -0.999853` in `exp206`; `-9.67356e-5` in `exp211`),
- `W_T` $= (k-2) Y_1 - Y_2 - (k-2) Y_3 + Y_4$ with **`coeff_t`** $= M_T(W_T) - R_{T,u}^\top \lambda_{\mathrm{row}} = 0$ (all `35` in `exp206`, all `406` in `exp211`),
- `W_P` $= (k-1) Z_a - Z_b$, `W_D` $= Y_1 + Y_2 - Y_3 - Y_4$, `W_PW` $= (k-2) Y_3 - Y_4$ with **`coeff_p`** $= A_P(W_P) + M_D(W_D) + M_{PW}(W_{PW}) - \lambda_{\mathrm{sum}} p_{\mathrm{counts}} + R_{D,u}^\top \lambda_{\mathrm{row}} \le 0$ (all `7` in `exp206`, all `16` in `exp211`).

In `exp206`, exact `Fraction` $LDL^T$ certifies all 6 matrices PD (`D = 10,000`, `res_t` absorbed directly into `Y_4`). In `exp211`, exact `Fraction` $LDL^T$ certifies all 40 $B_3$-irrep blocks (`max 27×27`, `D_U = D_Y = 10^11`), rank-2 rational cosine SOS certifies $Z_a, Z_b \succeq 0$, and exact rational Gershgorin diagonal dominance certifies $\Delta Y_4 + \delta I_{316} \succeq 0$ ($\delta = 3.543\times 10^{-6}$). Note that because `res_t` lives on zero-diagonal $T$-orbits, adding $\delta I_{316}$ preserves `coeff_t == 0` identically.

### 2.2 WHY Do All `35/35` (`d=2`) and `406/406` (`d=3`) Free `t`-Coefficients Vanish?
**Direct answer (`proved (written)` + `computer-assisted (exact)`):**
1. **By weak SDP duality, `coeff_t == 0` is mandatory for ANY certificate when $t$ is a free real variable.** If `coeff_t[j] != 0` for even one orbit $j$, sending $t_j \to \mp \infty$ destroys the inequality $\text{const} + \text{coeff}_p^\top p + \text{coeff}_t^\top t \ge 0$. Both scripts enforce `coeff_t == 0` as a hard equality (`exp206` L142, `exp211` L251) and project rounding residuals into `Y_4` to restore exact `0` in $\mathbb{Q}$.
2. **`coeff_t == 0` does NOT mean the dual ignores $T$ — in fact, `W_T` is the largest matrix in the entire certificate!** Direct inspection of [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json) reveals the exact structural anatomy at $d = 2$ ($k = 11$, $\varepsilon \approx 1.4454$):

| Dual Object | Exact Value / Trace | Diagonal `(min, max)` | Structural Role in `exp206` |
|---|---:|---|---|
| **`Y_1`** ($40\times 40$) | `tr = 95,486.68` | `(623.83, 5701.63)` | **Primary driver.** Effective rank 11 (top 11 evals `21016..1130`, 12th `178.6`, bottom 28 $\approx 1.445$). |
| **`Z_a`** ($49\times 49$) | `tr = 4,269.05` | circulant | **Primary driver.** Fourier evals: `(0,1): 485.64`, `(1,1): 253.05`, `(0,2): 167.13`, `(1,2): 74.64`, `(3,3): 3.13`; **Lovász face `(0,0),(0,3)` and `(1,3),(2,2),(2,3)` are ALL $\approx \varepsilon = 1.4454$!** |
| **`Z_b`** ($49\times 49$) | `tr = 70.82 = 49×1.445` | `1.445` | **Pure interior-margin noise ($\approx \varepsilon I_{49}$).** Inactive! |
| **`Y_2, Y_3, Y_4`** ($40\times 40$) | `tr = 57.82 = 40×1.445` each | `(1.445, 1.445)` each | **Pure interior-margin noise ($\approx \varepsilon I_{40}$).** `‖Y2-Y4‖_F = 0.0022`, `‖Y3-Y4‖_F = 0.0022`, `‖WPW‖_F = 73.13` (on non-adj: `[-0.0002, +0.0001]`). Inactive! |
| **`lam_sum`** | `-4,504.5009` | scalar | Balances `const_expr`: `tr(Za)/49 = +87.12`, `lam_sum/49 = -91.93`, rest `= +3.80`, sum `= -0.999853`. |
| **`lam_row`** (7 orbits) | `[-50300, -14930, -44715, -13487, +13587, +20751, +13226]` | sign-split | **Primary driver.** Strongly **negative** on all 4 orbits with a `{0,1}` coord `(0,2),(0,3),(1,2),(1,3)`; strongly **positive** on all 3 interior `{2,3}^2` orbits `(2,2),(2,3),(3,3)`. |

`‖W_T‖_F = 330,897.81` (`W_T` on non-adj pairs ranges `[-16,485.3, +5,021.6]`), `‖W_D‖_F = 36,766.42`. All 7 `coeff_p` inequalities sit tight at $-\varepsilon \approx -1.4454$.

*(Caveat: `exp211` saved only the summary JSON [`cert_alphaq_c7cube_le_35_exact_Q_summary.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7cube_le_35_exact_Q_summary.json), not the full $316\times 316$ dual matrices; we cannot assert from the summary alone whether `Z_b, Y_2, Y_3, Y_4` also collapse to $\varepsilon I$ at $d = 3$.)*

### 2.3 Is `exp206` Commutative/Classical or Genuinely Tracial?
**Precise verdict (`proved (written)`):** **Neither purely classical nor commutatively trivial — it is the *exact signed-$T$ relaxation of classical 3-point Terwilliger/Lasserre $\vartheta_3^{S_3}$*.**
- **NOT classical/2-color ($\vartheta$ or `RLT-2`):** It relies essentially on the 3-point PSD matrix $G_1 = D + (k-2)T \succeq 0$ and the $S_3$-symmetrized completeness tie $\sum_v T(u,v) = P(u)$ via `lam_row` (matching `Alpha-Audit`'s 4-way circulant ablation finding that **`S3 + S0` drives 100.00% of the drop** via signed orbit cancellation!).
- **NOT assuming classical nonnegativity:** Because $T(u,v)$ is free in sign, it strictly passes the 24-cell $G_{24}$ ($\alpha=5 < \alpha_q=6$, $\min T_{24} = -2.60\times 10^{-4}$).
- **NOT using genuine non-commutativity:** It uses only $S_3$-symmetry of $\operatorname{Re}\tau(E_{1,0} E_{2,u} E_{3,v})$ (true in every tracial $C^*$-algebra!) and PVM completeness. At $d=2$, `G_2, G_3, G_4, M_b` are completely slack ($\approx \varepsilon I$), so the exact $k=11$ refutation is purely the 2-block system $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ — **which sits strictly between classical $\vartheta_3^{S_3}$ and $\vartheta$:**

$$\alpha(C_7^{\boxtimes d}) \;\le\; \vartheta_3^{S_3}(C_7^{\boxtimes d}) \;\le\; \alpha_{qc}^{\mathrm{NPA\text{-}2}}(C_7^{\boxtimes d}) \;\le\; \tilde\vartheta_{\mathrm{tr}}^{(M_a,G_1)}(C_7^{\boxtimes d}) \;\le\; \vartheta(C_7^{\boxtimes d}).$$

Concrete numbers confirm this exact ordering:
- $d=2$: `alpha = 10`, classical `Las 1.5` (`S32_3`) $= 10.2593$, `exp206` integer cutoff $\le 10$ (`k=11` refuted), $\vartheta^2 = 11.006916$.
- $d=3$: `alpha = 33`, classical `Las 1.5` (`S32_3`) $= 35.1273$, `exp211` integer cutoff $\le 35$ (`k=36` refuted), $\vartheta^3 = 36.517283$.
- $d=4$: `alpha >= 108`, classical `theta_3` (Bucket 44) $= 119.5367$ (`0.986666 * vartheta^4`, root `3.306552`), $\vartheta^4 = 121.152193$.

### 2.4 Can Bucket 49 Escape Bucket 27/44 `(3/7)^d` Decay as $d \to \infty$?
**Be completely honest: almost certainly NO for `exp206`'s active core $(M_a, G_1)$ (`proved (written)` via Chunk 1 `Alpha-Audit`), and UNDECIDED only for the complement localizer $G_3, G_4$ (`M_{\overline{0}}`).**
1. **Empirical decay of the integer cutoffs:** Deficit ratios $\frac{1 - 35/\vartheta^3}{1 - 10/\vartheta^2} = \frac{0.04155}{0.09148} = 0.4542$ vs. **`3/7 = 0.42857`** (and for classical `theta_3` at $d=4$: $\frac{0.013334}{0.04155} = 0.3209$). *(Caveat: `10` and `35` are integer cutoffs, not the continuous SDP optima — the continuous deficits at $d=2,3$ are bounded above by `9.15%` and `4.16%`, though `Las 1.5` already bounds them below by `6.79%` and `3.81%`.)*
2. **Exact asymptotic theorem from Chunk 1 ([`chunk1/alpha_audit/REPORT.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/REPORT.md), `proved (written)`):** `Alpha-Audit` constructed an explicit closed-form $S_3$-symmetric lift proving
   $$\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \;\ge\; \beta_7\,\vartheta(C_7)^d, \qquad \beta_7 = \frac{-2 - 2\rho + 3\rho^2}{7} = 0.591009048506 \quad \forall d \ge 1,$$
   with **zero vertex deletion**. Because `exp206`'s active core $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ is strictly **weaker** than $\vartheta_3^{S_3,+}$ (it drops $T \ge 0$), it **immediately inherits** the same asymptotic floor $\liminf_{d\to\infty} \tilde\vartheta_{\mathrm{tr}}^{(M_a, G_1)}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$!
3. **Exact narrow escape remaining in `S2`:** The **only** constraints in `exp211` not covered by `Alpha-Audit`'s proved `M_1, M_0, S_3` theorem are $M_b = \frac{1}{N}I - P_{\mathrm{mat}} \succeq 0$, $G_2 = D - T \succeq 0$, and the complement localizer $G_3, G_4$ ($M^{(I - E_{1,0})} \succeq 0$) — which corresponds directly to `Alpha-Audit`'s flagged open residual $M_{\overline{0}} = M_1 - M_0 \succeq 0$! Checking whether `Alpha-Audit`'s exact `s_d` lift satisfies $M_b, G_2, G_3, G_4 \succeq 0$ will settle Seam `S2` cleanly (and if it does, proves $\Theta_{\mathrm{NPA\text{-}2}}^{\mathrm{sync}}(C_7) = \vartheta(C_7)$ outright).

---

## 3. Equality-Side Geometry ($Q_H$ & Non-Periodic Constructions)

### 3.1 Exact Structural Meaning of `alpha(Q_H^2) = 21` vs. `vartheta(Q_H) = 5.216755`
- **Definition & homomorphism direction (`computer-assisted (exact)`):** $Q_H = C_7^{\boxtimes 3}/H$ is the unique $\mathrm{GL}(2,7)$ class of 49-vertex subgroup quotients (order-7 subgroup $H$) with $\vartheta(Q_H) = \vartheta(C_7)^3/7 \approx 5.216755$ (and $\vartheta(\overline{Q_H}) = 49/\vartheta(Q_H) = \vartheta(\overline{C_7})^3 \approx 9.3928$). Every independent set $S \subseteq Q_H^{\boxtimes k}$ lifts to an $H^k$-invariant independent set $S + H^k \subseteq C_7^{\boxtimes 3k}$ of size $7^k |S|$, giving:
  $$\Theta(Q_H) \;\le\; \frac{\Theta(C_7)^3}{7} \;\le\; \frac{\vartheta(C_7)^3}{7} = \vartheta(Q_H).$$
  - **Valid:** $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ (one-way!).
  - **Correction to [`SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) L61:** $\Theta(Q_H) < \vartheta(Q_H)$ does **NOT** prove $\Theta(C_7) < \vartheta(C_7)$ (it only refutes $\Theta(Q_H) = \vartheta(Q_H)$!).
- **What `alpha(Q_H^2) = 21` (`PHASE9_SYNTHESIS.md`, 4 independent HiGHS MILPs, `computer-assisted (exact)`) forces:**
  - $\vartheta(Q_H)^2 \approx 27.214530 \implies \delta_2(Q_H) = 1 - 21/27.214530 = 0.2283533875$ (more than **2.5× larger** than $\delta_2(C_7) = 1 - 10/11.006916 = 0.091480$!).
  - Rate comparison: $\sqrt{21} = 4.582576$ (`87.84%` of $\vartheta(Q_H)$), far below the cube of $C_7$'s lower bound $3.2588407547^3/7 = 4.944147$ (`94.77%` of $\vartheta(Q_H)$). Its lifted $C_7^{\boxtimes 6}$ code has size $49 \times 21 = 1{,}029$ (`3.177381`), **91 words short** of the Lean-certified $d=6$ record `1,120`.
  - **Galois inheritance (`proved (written)`):** Because $\sigma(\vartheta(C_7)) \approx 1.2741 > 0$, the quotient inherits a positive real conjugate $\sigma(\vartheta(Q_H)) = \sigma(\vartheta(C_7))^3/7 \approx 0.2955 \in (0, 5.216755)$! So `Q_H` is **NOT** Galois-silent either — Theorems `R7/R8/R8'` apply verbatim to $Q_H$!
  - **Structural takeaway:** No small-power ($k=2$) periodic blow-up of $Q_H$ is even competitive with `C23`! If $\Theta(Q_H) = \vartheta(Q_H)$ holds, $Q_H$ must hide an **enormous** late-onset non-periodic growth transition in $k \ge 3$ (and Bucket 48 already killed the `H3 -> F_2(Q_H)` upper-bound route via exact $\rho_2(Q_H) \le 4.0122176$).

### 3.2 What an Equality Proof $\Theta(C_7) = \vartheta(C_7)$ Must Construct
Given `NonPerronBarrier.lean` (`proved (Lean)`), `R7/R8/R8'` (`proved (written)`), and Stage 27's three-universe synthesis ([`EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md`](../../../research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round3_blueprint/EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md) §1), an equality proof $\Theta(C_7) = \vartheta(C_7)$ MUST simultaneously satisfy **four non-negotiable structural constraints**:
1. **Escape `NonPerronBarrier.lean`:** No single finite nonnegative integer transfer matrix, fixed-window Pisot cut-and-project set, finite-state automaton, or periodic block code can attain $\vartheta(C_7)$. The construction must be genuinely aperiodic with diverging correlation length — e.g., a **non-stationary $S$-adic substitution** or a **finite set of nonnegative matrices with Joint Spectral Radius (JSR) $= \vartheta(C_7)$** (noting prior art `FS-3` in `c7_discovery_lab/seats/field-analysis-dynamics.md`!).
2. **Escape `R7/R8/R8'`:** Either (a) an **infinite sequence of strictly non-tight** lower bounds whose roots converge to $\vartheta(C_7)$ from below (no finite $\vartheta$-tight relation set suffices), OR (b) a finite catalyst proof passing through **non-Galois-tight / non-proportional** intermediate gadgets (`R12` door, §6.2 of `BREAKTHROUGHS.md` — noting `round7_derivation.md` repaired "non-proportional" to "not Galois-tight, $\gamma > 0$").
3. **Satisfy Universe III's Regime B & C simultaneously (`proved (written)`):** An extremal quiet normal form $C_n^{\mathrm{ext}}$ with pinned pair fractions $(0.362994, 0.498643, 0.138363)$, zero clique-suffix headroom, and pure-$\mathcal{Z}_n^3$ 3-wave sum rule — built atop unthinned maximizers $I_{n+1}$ maintaining $\ge 63.53\%$ amortized (or $100\%$ peak on $\ge 27.81\%$ of axes) bipartite 7-layer domino alternation and a $d_7 = 3$ cross-layer shortcut web.
4. **Distinguish Universe II ($\Theta < \Theta_{\mathrm{tr}} = \vartheta$) from Universe III ($\Theta = \Theta_{\mathrm{tr}} = \vartheta$):** Even proving $\Theta_{qc}(C_7) = \vartheta(C_7)$ would NOT settle $\Theta(C_7)$ if non-commuting projections separate the two (just as on Hadamard graphs / $G_{24}$).

---

## 4. Three Concrete, Brand-New Build-From Mechanisms

*(All three passed dual prior-art lookup via `scripts/atlas_query.py` and `scripts/archive_search.py` before inclusion; citations given explicitly below.)*

---

### Mechanism T1-1 — Exact `u_1`-Face Signed-3-Point `G_1` Obstruction (`S1 × S2` Fusion)
- **Status:** `conjecture` (build-from proposal; smallest test unrun).
- **Exact definition / equations:** On the exact optimal Lovász face $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n) = \{p \ge 0,\; \sum p = 1,\; \hat{p}|_{B_0\setminus\{0\}} = 0\}$, couple the face condition **directly** to the active 2-block core $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ isolated from `exp206` (§2.2) — with $T \in \mathbb{R}^{S_3\text{-sym}(I_3(C_7^n))}$ **free in sign**:
  $$\alpha_{\mathrm{signed\text{-}}\vartheta_3}(C_7^{\boxtimes n};\, \eta) := \max \Big\{ k : \exists\, P \in \mathbb{R}_{\ge 0}^W,\; T \in \mathbb{R}^{S_3} \;\text{s.t.}\; \sum_{u\in W} P(u) = \tfrac{1}{N},\; \sum_{v\in W\setminus N[u]} T(u,v) = P(u),$$
  $$\tfrac{1}{N} I_N + (k-1) P_{\mathrm{mat}} \succeq 0,\quad \operatorname{diag}(P) + (k-2) T \succeq 0,\quad \forall \xi \in B_0\setminus\{0\}:\; \Big|\widehat{P}(\xi) + \tfrac{1}{N(k-1)}\Big| \le \tfrac{\eta^2}{N(k-1)} \Big\}.$$
  *(Exact algebraic bridge: for any uniform IS indicator $p = \frac{1}{M}\mathbf{1}_I$ with $\|\hat{p}|_{B_0\setminus\{0\}}\|_\infty \le \eta$, $P(u) = \frac{M}{N(M-1)}(p*p_-)(u)$ on $W$ satisfies $\widehat{P}(\xi) = \frac{M}{N(M-1)}|\hat{p}(\xi)|^2 - \frac{1}{N(M-1)}$, so $\hat{p}|_{B_0\setminus\{0\}} = 0$ pins the exact $B_0\setminus\{0\}$ eigenvalues of $M_a$ to $0$!)*
  **Key contrast with `exp206`:** In `exp206`, $Z_a$ sat at $\varepsilon$ on the Lovász face $B_0\setminus\{0\}$ because $k = 11 < \vartheta^2$ allowed slack on $B_0$; forcing $\widehat{P}|_{B_0\setminus\{0\}} \approx -\frac{1}{N(k-1)}$ targets the **exact $\eta$-stability floor $\Phi(\eta)$** of Seam `S1` (which unconditionally implies $\Theta(C_7) \le \vartheta(C_7) e^{-\eta}$ if infeasible at $k = \vartheta^n$!).
- **Which closed Bucket(s) & hidden assumption(s) it breaks:** Breaks **Bucket 25** (degree-2 RLT-2/Shor lacks $S_3$-symmetric 3-point PSD matrix $G_1$), **Bucket 41** (`w3+w5` is 2-point only, now sealed in $\mathbb{Q}(\rho)$ by Chunk 1 `Alpha-Audit`), **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}$ are scalar/2-point collision bounds on hitting planes without $G_1$), and bypasses **Stage 29 `Thm S29-A2.3`** (it is used directly on $\mathcal{P}_n$ for Seam `S1`, NOT assumed $\boxtimes$-multiplicative on general graphs).
- **Prior-art lookup citations:**
  - `atlas_query.py --search "tracial"` $\to$ hit Bucket 49 + `S1, S2, S4, S6` (cross-angle hook confirms untried).
  - `archive_search.py "S3-symmetric OR triple correlation AND ker(A_n) OR u1-face" --all` $\to$ 8 hits: `12_stages31-33.md` (`Lasserre 1.5` gave `10.2593` on $C_7^2$, `35.1273` on $C_7^3$ *with* $T \ge 0$ + Boole–Fréchet), `SYNTHESIS_PLAYBOOK.md`, `u1-renyi2-stability/README.md`, `W6_SP.md`. **No prior test strips $T \ge 0$ + Boole–Fréchet on $\mathcal{P}_d(\vartheta)$ to isolate whether tracial $S_3$-symmetry alone forces $\Phi(\eta) > 0$.**
- **Calibration Quartet check:**
  - `C_5` non-overkill & keyed-flat $C_5^{\boxtimes 4}$ ($M=25$): **PASS** by construction (every real IS at $M = 5^m$ with $\hat{p}|_{B_0\setminus\{0\}} = 0$ gives an exact feasible $(P, T)$ at $\eta = 0$!).
  - `W32.3` / `P_6 = 3` / `H_8 = 3.301694`: **N/A** (this is an $\mathcal{P}_n$-face stability bound for Seam `S1`, not a standalone multiplicative $\phi$ on all graphs; its output implies $\Theta(C_7) < \vartheta(C_7)$ directly via the core equivalence in Domain IV).
  - `G0` ghost/null separation: separates exact zero-conflict IS from positive-conflict sets (`P|_E = 0` hard).
  - `G_27` positive control: on $G_{27}$ ($\Theta \le 7 < 9 = \vartheta$), the analogous optimal-face condition at $k = 9$ must be infeasible for $\eta = 0$.
- **Exact smallest `< 30 s` falsifier:** Solve the $B_4$-symmetrized signed-$T$ SDP (`G_1 >= 0`, `M_a >= 0`, `T` free, $\widehat{P}|_{B_0\setminus\{0\}} = -\frac{1}{343 \cdot (\vartheta^4 - 1)}$? — use $d=3$ first: $N=343, m=316$, `exp211` already runs in `< 30 s`!) at $k = \vartheta(C_7)^3$ and $d=4$ at $k = \vartheta(C_7)^4$ (compare directly against Bucket 44's classical `P_4(vartheta) cl=True` where `minE >= 0.042270`). If feasible at $\eta = 0$ with `T` free on $d=3$ or $d=4$, signed $S_3$ traciality alone does **not** certify $\Phi(\eta) > 0$ (forcing $T \ge 0$ or higher-degree moments / `R_\varphi`).

---

### Mechanism T1-2 — Exact Completion Test of Seam `S2`: `Alpha-Audit`'s `s_d` Lift vs. the Complement Localizer $(M_b, G_2, G_3, G_4)$
- **Status:** `conjecture` (sharp binary decision theorem targeting Seam `S2` & `S4`).
- **Exact definition / equations:** Take Chunk 1 `Alpha-Audit`'s explicit closed-form $S_3$-symmetric 3-point lift $(P^{(d)}, T^{(d)})$ achieving $\vartheta_3^{S_3,+}(C_7^{\boxtimes d}) \ge 0.591009048506\cdot \vartheta(C_7)^d$ (`chunk1/alpha_audit/REPORT.md` §2c) and evaluate the **four remaining `exp211` PSD blocks** that `Alpha-Audit` did NOT yet certify for all $d$:
  $$M_b = \tfrac{1}{N} I_N - P_{\mathrm{mat}}^{(d)} \succeq 0, \qquad G_2 = D^{(d)} - T^{(d)} \succeq 0,$$
  $$G_3 = (\tfrac{1}{N} I_m - D^{(d)}) + (k-2)(P_W^{(d)} - T^{(d)}) \succeq 0, \qquad G_4 = (\tfrac{1}{N} I_m - D^{(d)}) - (P_W^{(d)} - T^{(d)}) \succeq 0.$$
  *(Note: $G_3, G_4 \succeq 0$ is literally the complement localizer $M^{(I - E_{1,0})} \succeq 0$, i.e., `Alpha-Audit`'s exact open residual $M_{\overline{0}} = M_1 - M_0 \succeq 0$!)*
  **Secondary target (same exact code):** Evaluate the full 6-block `exp206` continuous optimum $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{NPA\text{-}2}}(G)$ on:
  1. `Circ(45;{1,13})` and `Circ(47;{1,13})` (diagnosing whether dropping $T \ge 0$ preserves `S3+S0`'s `F_del` violation!), and
  2. The 49-vertex quotient **$Q_H$** (`vartheta(Q_H) = 5.216755`; if $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{NPA\text{-}2}}(Q_H) < \vartheta(Q_H)$ — even stronger, $< 5$ — it kills $\Theta(Q_H) = \vartheta(Q_H)$ immediately without touching `C_7`!).
- **Which closed Bucket(s) & hidden assumption(s) it breaks:** Breaks **Bucket 44's** implicit reliance on $T \ge 0$ and resolves the **exact gap** between `Alpha-Audit`'s proved $\vartheta_3^{S_3,+}$ lower bound (`0.591009 * vartheta^d`) and `exp206`/`exp211`'s full 6-block synchronous tracial NPA-2 hierarchy (**Bucket 49 / Seam `S2`**). Escapes Buckets 16, 38, 39 by working on the nonlinear-in-$k$ 3-color tracial moment space (not submodular rank, not $S_+$-comparable matrix cone, not finite positive-map cone).
- **Prior-art lookup citations:**
  - `atlas_query.py --search "quantum"` $\to$ Buckets 27, 36, 44, 49 + `S3, S5`.
  - `archive_search.py "Circ(45 OR Circ(47 F_del" --all` $\to$ 8 hits including **`chunk1/alpha_audit/REPORT.md`** and **`CHUNK1_SYNTHESIS.md`** (revealing the proved `0.591009` lift and `M_{\bar 0}` residual!).
  - `archive_search.py "theta_qc OR asymptotic quantum OR non-commutative u1" --all` $\to$ 8 hits including `S29_A_TRACIAL_SPECTRUM.md`.
- **Calibration Quartet check:**
  - `C_5` & keyed-flat $C_5^{\boxtimes 4}$ ($M=25$): **PASS** (`alpha_qc(C_5^2) = 5`, `alpha_qc(C_5^4) >= 25`).
  - `W32.3`: $\alpha_{qc}(\overline{C_7}) = 2 \le \vartheta(\overline{C_7}) = 2.109916$ (valid **lower** bound on $\Theta_{qc}$, upper bound $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{NPA\text{-}2}}$ on $\Theta$).
  - `P_6 = 3`: **PASS** ($\alpha_{qc}(P_6) = 3$).
  - `H_8 = 3.301694`: Check $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{NPA\text{-}2}}(H_8) \ge \alpha(H_8)$ (always valid since every classical IS is feasible).
  - `G_27` positive control: $\tilde\vartheta_{\mathrm{tr}}^{\mathrm{NPA\text{-}2}}(G_{27}) \le \vartheta(G_{27}) = 9$ (can detect strict gap below $9$, since `exp206` already drops below $\vartheta$ on $C_7^2$ and $C_7^3$!).
- **Exact smallest `< 30 s` falsifier:**
  - **2-second kill of `S2`:** Compute $\lambda_{\min}(M_b), \lambda_{\min}(G_2), \lambda_{\min}(G_3), \lambda_{\min}(G_4)$ on `Alpha-Audit`'s explicit closed-form $(P^{(d)}, T^{(d)})$ at $d = 1, 2, 3$ (and $B_d$-irrep blocks at $d = 4, 5$). If all 4 stay $\ge 0$ for all $d$ (with $\beta_7 = 0.591009$), **Seam `S2` closes negatively immediately**: $\lim_{d\to\infty} \alpha_{qc}^{\mathrm{NPA\text{-}2}}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$, proving that **no** asymptotic $\Theta(C_7) < \vartheta(C_7)$ proof can come from 3-color tracial NPA-2! Conversely, if $G_3$ or $G_4$ fails strictly and persistently on `s_d`, the complement localizer $M^{(I - E_{1,0})} \succeq 0$ becomes the sole live asymptotic mechanism of Bucket 49.

---

### Mechanism T1-3 — Non-Galois-Tight Two-Gadget Catalyst Test (`R12` Door) & `Q_H` JSR/$S$-adic Substitution Blueprint
- **Status:** `conjecture` (equality-branch & Fritz-boundary diagnostic).
- **Exact definition / equations:**
  1. **(Dual / `R12` door — strictly non-Galois-tight product test):** From `BREAKTHROUGHS.md` §6.2 (`R10`–`R12`) and `round7_derivation.md`, the Galois affinity is
     $$\Phi_s(G) := \sup\Big\{ \sum_{v \in V(G)} x_v^{1-s} z_v^s \;:\; x \in \mathcal{F}_\vartheta(G),\; z \in \mathbb{R}_{\ge 0}^{V(G)} \text{ Galois-conjugate optimal weighting}\Big\},$$
     where $\mathcal{F}_\vartheta(G)$ is the $\vartheta$-optimal face. By `R11`, $\Phi_s(G \boxtimes H) = \Phi_s(G)\Phi_s(H)$ whenever either factor is Galois-tight ($\gamma = 0$, which includes **all** vertex-transitive graphs and split gadgets like `G1`). The **sole finite catalyst door left by `R7–R12`** is a pair of **non-Galois-tight ($\gamma > 0$) gadgets $(A, B)$** (e.g., induced asymmetric subgraphs of $C_7^{\boxtimes 2}$, the 42-vertex $\vartheta$-core of $C_7^{\boxtimes 2}$, or $Q_H$-minus-vertex / $H_8$-induced subgraphs) violating multiplicativity:
     $$\Phi_s(A \boxtimes B) \;>\; \Phi_s(A)\,\Phi_s(B) \quad \text{for some } s \in (0, 1).$$
  2. **(Primal / `S4` JSR escape):** Rather than a single integer transfer matrix $M$ (banned by `NonPerronBarrier.lean`), model a **row-dependent substitution** on $Q_H^{\boxtimes k}$ (or $C_7^{\boxtimes d}$, aligning with the external `d=700` row-dependent checkpoint) as a **finite pair of nonnegative integer matrices $(M_0, M_1)$** whose switching constraint encodes compatibility across adjacent rows, and target $\operatorname{JSR}(M_0, M_1)^{1/k} > 3.2588407547$ (and theoretically $\to \vartheta(C_7)$).
- **Which closed Bucket(s) & hidden assumption(s) it breaks:**
  - Part (1) breaks **`R8/R11`'s Galois-tightness / vertex-transitivity hypothesis** (the exact Fritz Vergleichsstellensätze boundary case in `BREAKTHROUGHS.md` §6.3), testing whether non-VT $\vartheta$-body curvature can generate a valid monotone $\vartheta$-derivation $D(C_7) < 0$.
  - Part (2) breaks **`NonPerronBarrier.lean`'s single-matrix Perron hypothesis** (a finite matrix pair's JSR can be any computable non-Perron number; explicitly citing prior art `FS-3`).
- **Prior-art lookup citations:**
  - `archive_search.py "R12 OR Galois affinity OR non-proportional gadget" --all` $\to$ 8 hits including `BREAKTHROUGHS.md`, `round7_derivation.md` (critical repair: the right condition is Galois-tight $\gamma = 0$, NOT merely non-proportional, since split `G1` is harmless!), and `r7_tight_fill.md`.
  - `archive_search.py "non-Perron OR R12 OR two-gadget OR Q_H substitution" --all` $\to$ 8 hits including `c7_discovery_lab/seats/field-analysis-dynamics.md` (`FS-3`: JSR/$S$-adic escape from `NonPerronBarrier.lean`).
  - `archive_search.py "Q_H quotient homomorphism OR subgroup" --all` $\to$ 8 hits including `cycle18_sift.md` (confirming $Q_H = C_7^{\boxtimes 3}/H$ and the one-way direction $\Theta(Q_H) \le \Theta(C_7)^3/7$).
- **Calibration Quartet check:**
  - `C_5` & `G_27`: **Galois-silent** ($\vartheta(C_5) = \sqrt{5}$ has only negative conjugate $-\sqrt{5} < 0$; $\vartheta(G_{27}) = 9 \in \mathbb{Q}$ has no distinct conjugate) — so `z >= 0` Galois-conjugate coupling vanishes identically, giving zero false signal on $C_5$, keyed-flat $C_5^4$, or $G_{27}$.
  - `W32.3` / `P_6 = 3` / `H_8 = 3.301694`: Any derivation $D$ extracted from a broken `R12` pair must satisfy $D(P_6) = 0$, $D(H_8) \le 0$ if $D(C_7) < 0$ (no — co-homomorphism monotonicity $H_8 \le C_7$ requires $D(H_8) \le D(C_7)$? Wait: $G \le H \implies f(G) \le f(H)$, so at equality $f(H_8) < f(C_7)$ gives no constraint on $D(H_8)$, whereas $C_7 \le C_9$ constrains $D(C_7) \le D(C_9)$!), and `D(C_7) + D(Cbar_7) >= 0`.
- **Exact smallest `< 30 s` falsifier:** Compute $\Phi_{1/2}(A)$, $\Phi_{1/2}(B)$, and $\Phi_{1/2}(A \boxtimes B)$ via a tiny convex program on the smallest non-Galois-tight ($\gamma > 0$) connected graphs over $\mathbb{Q}(\rho)$ (`|V(A)|, |V(B)| <= 10`, constructed as asymmetric vertex deletions / joins of $C_7$ and $P_6$ whose $\vartheta$-optimal faces are non-unique and curved — verify $\gamma(A), \gamma(B) > 0$ first!). If $\Phi_{1/2}(A \boxtimes B) = \Phi_{1/2}(A)\Phi_{1/2}(B)$ to solver tolerance on all tested curved pairs, the `R12` door empirically resists curvature coupling; conversely, any strict gap $\Phi_s(A \boxtimes B) > \Phi_s(A)\Phi_s(B)$ yields the first concrete witness beyond `R11`. *(Also fix [`SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) L61's reversed $Q_H$ implication during convocation sync.)*

---

## Summary Table for Chair T2–T4 Handoff

| Mechanism | Target Seam | Broken Wall / Assumption | Primary Status | `< 30 s` Decisive Test |
|---|---|---|---|---|
| **T1-1** | `S1 × S2` | Buckets 25, 41, 45 + Stage 29 `A2.3` (adds signed-$T$ $G_1$ to exact $\mathcal{P}_n$ face) | `conjecture` | Feasibility of $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$ on exact $\mathcal{P}_d(\vartheta)$ at $d=3, 4$ |
| **T1-2** | `S2` (× `S4`) | Resolves Bucket 49 gap vs. `Alpha-Audit`'s proved `0.591009 * vartheta^d` lift | `conjecture` | Evaluate $M_b, G_2, G_3, G_4$ on `Alpha-Audit`'s closed-form `s_d` lift + $Q_H$ |
| **T1-3** | `S3` / `S4` (`R12`) | `R8/R11` Galois-tightness + `NonPerronBarrier.lean` single-matrix transfer | `conjecture` | Check $\Phi_{1/2}(A \boxtimes B) > \Phi_{1/2}(A)\Phi_{1/2}(B)$ on curved $\gamma > 0$ gadgets (`\|V\| <= 10`) |
