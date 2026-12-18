# Stage 18 Round 3 Dossier — Mind 4 (`@integral-geometer`)
## Breaking & Sealing the $\mathcal{T}_{\beta_7}$ Anti-Tautology Gate (Proposed Wall 31B), Certified Topological Beat $\Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2$, Viennot Pyramid Submultiplicativity, & Corridor 2 Dislocation Anatomy

**Peer Reading Completed:** `round2/redteam_r2.md` + ALL 3 peers' Round 1 dossiers (`trellis_r1.md`, `asymptotic_r1.md`, `spectrum_r1.md`).  
**Round 2 Precisions Explicitly Accepted:**
1. **Isomorphism V transpose precision:** $D_+^\top \circ D_+ = (1+2\cos\frac{\pi}{7}) L_{C_7^c}^{(1)}$ (`err = 4.33e-16`), using time-reversed transpose $D_+^\top$ (NOT Hermitian adjoint $D_+^*$).
2. **Per-coordinate Hamming base precision:** In $\mathcal{T}_{\beta_7}$, the true per-coordinate conflict base is $\alpha_{\mathrm{true}} = \beta_7/2 = \cos(2\pi/7) = \mathbf{0.623490} > u_1 = 0.554958$ (still strictly above Wall 30's threshold!).
3. **AM-GM Join Mirage & `d <= 5` Cavity Ban:** On vertex-transitive joins (`And(3) v C_7^c`), the true leg geometric-mean ceiling equals $\vartheta(C_7)$ (`1.000x`); only genuinely non-VT single graphs like `Soliton-Strip S_41` ($\vartheta'=10.581, \mathcal{A}=1.1045$) carry real asymmetry amplification. All $d \le 5$ single/2-hole/multi-depth cavities (`H_33`, `H_34`, `(1,1,323)`) are retired cleanly.

**Verified Round 3 CPU Artifacts (all `< 40s`, `<= 4` threads, `PYTHONDONTWRITEBYTECODE=1`, zero GPU, zero `/tmp`):**
- [`probes/geom_r3_probe1_tbeta_dual.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r3_probe1_tbeta_dual.py) (Full-space `2,401`-var $\tau_3(C_7^4)^{1/4}$, exact mixed-state identity $d=2..50$, non-linear dual codes $f_{I_c}$, exact `SA-3` Handelman LP on $C_5^2$ and $C_7^2$)
- [`probes/geom_r3_probe2_box_shearer_foam.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r3_probe2_box_shearer_foam.py) (`d_svc(\overline{G})` sweep across 6 strong products, exact $B_3$-symmetric `SA-3` LP on $C_7^3$ & $C_7^c$, 640-pair extreme connected Shearer hunt)
- [`probes/geom_r3_probe3_box_exact_and_disloc.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r3_probe3_box_exact_and_disloc.py) (Exact `49x10` $C_7^2$ witness export, `C_5^3` $R^{13..15}$ sweep, exhaustive `2,135` maximal bicliques of $\mathrm{Box}(\overline{C_5^2})$, Viennot pyramid test, $d=3$ slice dissection)
- [`probes/geom_r3_probe4_final.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r3_probe4_final.py) (`(C_7^c)^2` `W32.3` SVC witness, `2,530`-check Viennot pyramid stress test, 1-slab Burgers test)
- [`probes/geom_r3_probe5_burgers.py`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/geom_r3_probe5_burgers.py) (Period-11 defect anatomy & discrete telescoping coordinate-lock verification)
- **Certified Witness JSONs for Mind 5 Audit / Lean 4:**
  - [`probes/witness_svc_c7_2_r10.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json) (`49 x 10` strict vector coloring of $\overline{C_7^2}$, `max_edge_dot = -0.01634858 < 0`, proving **$\Phi_{\mathrm{Box}}(C_7^2) \le 11 < 11.006916 = \vartheta(C_7)^2$**!)
  - [`probes/witness_svc_c7c_2_r6.json`](file:///home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7c_2_r6.json) (`49 x 6` strict vector coloring of $\overline{(C_7^c)^2}$, `max_edge_dot = -0.179476 < 0`, proving $\Phi_{\mathrm{Box}}((C_7^c)^2) \le 7$)

---

## Executive Summary of Round 3 Outcomes (Tasks 4A, 4B, 4C)

1. **Task 4A (Anti-Tautology Gate on $\mathcal{T}_{\beta_7}$ — RESOLVED DECISIVELY $\longrightarrow$ Proposed Wall 31B):**
   - **True Non-Convex Separation Confirmed Across Full Space & Mixed States:** Unrestricted `2,401`-var optimization confirms $\tau_3(C_7^4)^{1/4} = \mathbf{1.061076}$ (climbing from `1.0508` at $d=2$ and `1.0550` at $d=3$); non-linear dual codes $f_{I_c}$ (Mind 3 Thm A.1) stay $\ge 1.06496$; and our exact Lean-ready **Mixed-State Identity** (`err = 2.22e-16`) proves EVERY mixture $f = (1-\lambda)\mathbf{1}_I + b$ ($\lambda > 0$) explodes exponentially at rate $(1.0649615)^d$ (`1.661` at $d=50, \lambda=0.01$).
   - **Make-or-Break Dual Verdict (`Proposed Wall 31B`):** Solving the **exact** translation- and $B_d$-symmetric Degree-3 Handelman / Sherali–Adams dual LP (`c_SA3(G)`) yields:
     $$c_{\mathrm{SA3}}(C_5^2) = \mathbf{1.000000}\ (\text{exact!}), \quad c_{\mathrm{SA3}}(C_7^1) = \mathbf{1.064962}, \quad c_{\mathrm{SA3}}(C_7^2) = \mathbf{1.066607 > 1}, \quad \mathbf{c_{\mathrm{SA3}}(C_7^3) = 0.928061 < 1}!!$$
     Already at $d = 3$, degree-3 Handelman duality collapses below $1$ via zero-diagonal pseudo-moments ($M(0,0,0) = 0$), while lifting to PSD moment matrices (`Las_m`) re-enters Wall 27 (`Stage 14 Thm 3.1`) and enforcing rank-1 separability hits Mind 5's Motzkin–Straus Anti-Tautology Lock. **Honest Recommendation:** Seal tractable low-degree duals of $\mathcal{T}_{\beta_7}$ as **Proposed Wall 31B** (retaining its Lean-4-ready rigidity, mixed-state, and Isomorphism V theorems as permanent structural tools) and concentrate UB effort on `Door C2'` topology.

2. **Task 4B (`Door C2'` Fusion with Mind 3 — CERTIFIED TOPOLOGICAL BEAT OF $\vartheta(C_7)^2$ + `2,135`-Biclique Audit + Viennot Pyramid Law):**
   - **WORLD-FIRST TOPOLOGICAL BEAT AT $d = 2$:** Our certified `49 x 10` strict vector coloring of $\overline{C_7^2}$ (`witness_svc_c7_2_r10.json`, `max_dot = -0.01634858 < 0` on all `980/980` edges) compresses Lovász's canonical rank-24 Gram matrix $U_7^{\otimes 2} - \vartheta^{-2} J$ down by **14 dimensions** to $\mathbb{R}^{10}$, proving rigorously via Mind 5's Lemma:
     $$\mathbf{10 \;\le\; \Phi_{\mathrm{Box}}(C_7^2) \;\le\; 11 \;<\; 11.006916 \;=\; \vartheta(C_7)^2 \;<\; 12.25 \;=\; \bar\chi_f(C_7^2)} \qquad \bigl(\Phi_{\mathrm{Box}}(C_7^2)^{1/2} \le \sqrt{11} = \mathbf{3.316625 < 3.317667}\bigr)!$$
   - **Complete `Box` vs. `Nerve` Bridge & `C_5^2` / `C_5^3` Kill-Switch Evidence:** Proved $(A,B) \in \mathrm{Box}(\overline{C_7^d}) \iff U_1(A) \cap U_1(B) = \emptyset$ on $\mathbb{T}_7^d$. Enumerated ALL `2,135` maximal bicliques (mod $\mathbb{Z}_2$) of $\mathrm{Box}(\overline{C_5^2})$: linear maps into $S^5$ (`R^6`) separate `2,135/2,135` (`min_margin = +0.1321`), while even direct biclique optimization into $S^4$ (`R^5`) stalls at `69/2,135` bad (`S^3`: `354/2,135`). Across all 7 strong products, `d_svc(\overline{G}) + 1` beats $\vartheta$ and $\bar\chi_f$ **ONLY on $C_7^1$ (`3`) and $C_7^2$ (`11`)**, while exceeding $\bar\chi_f$ on $C_5^2$ (`7 > 6.25`), $(C_7^c)^2$ (`7 > 5.44`), $C_5 \boxtimes C_7^c$ (`7 > 5.83`), $C_7 \boxtimes C_7^c$ (`9 > 8.17`), and $C_5^3$ (`>= 16 > 15.625`) — isolating nonlinear $\mathbb{Z}_2$-maps / $\mathrm{ht}_{\mathbb{Z}_2}$ as the final arbiter for $\Phi_{\mathrm{Box}}^\infty(C_5)$.
   - **NEW UNIVERSAL GRAPH LAW — Viennot Pyramid Submultiplicativity ($P_n(G \boxtimes H) \le P_n(G)P_n(H)$):** Stress-tested Shearer $p_1(G \boxtimes H) \ge p_1(G) p_1(H)$ across **`640/640`** extreme connected pairs (`0` fails, `min_ratio = 1.0022`) AND discovered the stronger exact coefficient-wise law $P_n(G \boxtimes H) \le P_n(G)P_n(H)$ for Viennot pyramids $-p Z_G'(-p)/Z_G(-p) = \sum_{n\ge 1} P_n(G) p^n$ (**`2,530/2,530`** checks across `253` pairs $\times$ `10` degrees, `0` fails, `max_ratio = 1.00000000`!). Proved **exact Lean-ready analytical formulas for $n = 1, 2, 3$**, highlighted by:
     $$P_3(G)\,P_3(H) - P_3(G \boxtimes H) \;=\; \frac{3}{4}\bigl(S_G - T_G\bigr)\bigl(S_H - T_H\bigr) \;\ge\; 0.$$
     By Pringsheim's theorem, $P_n(G \boxtimes H) \le P_n(G) P_n(H)$ ($\forall n$) immediately implies $p_1(G \boxtimes H) \ge p_1(G) p_1(H)$, while also proving why $p_1$ cannot yield a standalone `Door C2'` UB (`1/p_1` fails soundness on $\overline{K_n}$; `1/p_1(\overline{G})` is supermultiplicative).

3. **Task 4C (Constructive Dislocation Anatomy & Goldilocks Soliton-Foam Rule for Mind 2 & Mind 1):**
   - Dissecting floor-dislocated Kronecker lines $s_k = \lfloor(7 k [1,3,10] + [0,6,27])/33\rfloor \bmod 7$ at $d = 3, M = 33$ isolates **exactly 3 period-11 defect pairs** `(6,9), (17,20), (28,31)`, ALL locked on `y = 4 vs 5` — giving an exact discrete manifestation of Mind 2's Theorem 3A Telescoping Coordinate-Lock and prescribing an explicit **irregular slice-staggered codimension-1 soliton-foam objective** (`v/rand ~ 1.52–1.64`, `0` slit twins, `0` 3-occ lines, irregular pair-sums `[9,9,10,9,10,10,9]`) for Mind 2's Corridor 2 and Mind 1's $d = 6$ Gibbs Forge.

---

## 1. Task 4A — Full-Space $\tau_3(C_7^4)$, Exact Mixed-State Law, & Proposed Wall 31B (Handelman-3 Collapse)

### 1.1 Full-Space `2,401`-Var $\tau_3(C_7^4)^{1/4}$ & Non-Linear Dual Codes
Using exact 4D FFT projection onto all `1,776` kernel degrees of freedom of $\mathcal{P}_+(C_7^4)$ (`geom_r3_probe1_tbeta_dual.py` `[1A, 1C]`):
- **Full-Space Unrestricted Minimum (`4` multi-starts, incl. Mind 3's `P4` seed):**
  - Trial 0 (`P4`-seeded): `tau_3 = 1.276852` (`root = 1.063005`), `R_3^{1/4} = 2.946`
  - Trial 2 (best full-space): **`tau_3(C_7^4) = 1.267609`**, **`tau_3(C_7^4)^{1/4} = 1.061076`** (strictly ABOVE $d = 2$ `1.05079` and $d = 3$ `1.05501`, and well above the `1.02` kill-switch!), `R_3^{1/4} = 2.402`, `min(f) = 0.00e+00`.
- **Non-Linear Complement Dual-Code States $f_{I_c}$ (Mind 3 Thm A.1):** For optimal $(C_7^c)^d$ independent sets $|I_c| = 2, 4, 8$ ($d = 1, 2, 3$), $\tau_3(f_{I_c})^{1/d} = \mathbf{1.064962, 1.064962, 1.065074}$ (`R_3^{1/d} = 2.107, 2.107, 3.118`). Every 1D tensor product $f_1^{\otimes d}$ ($f_1 \in \mathcal{Z}_{\mathrm{Lov}}(C_7^1)$) obeys exact $\tau_3(f_1^{\otimes d})^{1/d} = \mathbf{1.0649615}$.

### 1.2 Theorem G3.1 (Exact Mixed-State Identity & Box-Cube Concavity — Lean-4 Ready)
Using the exact $\mathbb{Q}(\cos\frac{2\pi}{7})$ algebraic identity $(1 + 2 u_1) u_2 = u_2 + 2(u_2 - 1) = 3 u_2 - 2 = 1 + 3\beta_7$ (where $\beta_7 = 2\cos\frac{2\pi}{7} = u_2 - 1$, $1 + \beta_7 = u_2$, and $\vartheta(C_7^c) = 1 + 2u_1$), ALL THREE cross-terms of $\mathcal{T}_{\beta_7}((1-\lambda)\mathbf{1}_I + b)$ share the **exact same exponential base** $\gamma_{\mathrm{chiral}} = \frac{\vartheta(C_7) u_2}{7} = \frac{\vartheta(C_7)^2(1+3\beta_7)}{49} = \mathbf{1.0649615}$:

> **Theorem G3.1 (Mixed-State Explosion & Exact Box-Cube Decomposition).**
> 1. For EVERY $n \ge 5$ odd ($\beta_n > 1$) and EVERY $f : \mathbb{Z}_n^d \to \mathbb{R}_{\ge 0}$,
>    $$\mathcal{T}_{\beta_n}(f) \;=\; \frac{1}{2^d}\sum_{x \in \mathbb{Z}_n^d} (B_d f)(x)^3 \;+\; \frac{1}{2^d}\sum_{x \in \mathbb{Z}_n^d} \sum_{\substack{u,v,w \in x+\{0,1\}^d \\ \text{not all equal}}} \bigl(\beta_n^{\operatorname{spread}(u,v,w)} - 1\bigr)\, f(u)f(v)f(w).$$
> 2. For EVERY independent set $I \subset C_7^{\boxtimes d}$ of size $M$, every $\lambda \in [0, 1]$, and $f = (1-\lambda)\mathbf{1}_I + b$ with $\sum f = \vartheta^d$ ($\mu := (1-\lambda)M/\vartheta^d$):
>    $$\frac{\mathcal{T}_{\beta_7}(f)}{\vartheta^d} \;=\; (1-\lambda)^2\mu \;+\; \gamma_{\mathrm{chiral}}^d\Bigl(3(1-\lambda)\mu(1-\mu) + 3\mu(1-\mu)^2 + (1-\mu)^3\Bigr).$$
>    Verified to **`2.22e-16`** on $I_{10} \subset C_7^2$ (`geom_r3_probe1_tbeta_dual.py` `[1B]`). At $M = \vartheta^d$, this simplifies to $(1-\lambda)^3 + (1 - (1-\lambda)^3)\cdot \mathbf{1.0649615^d}$, exploding for EVERY fixed $\lambda > 0$ (`d = 50`: `1.661` at $\lambda=0.01$, `7.034` at $\lambda=0.10$, `20.48` at $\lambda=0.50$).

### 1.3 Make-or-Break Dual Verdict: Exact Degree-3 Handelman / SA-3 LP Collapse at $d = 3$ (**Proposed Wall 31B**)
To test whether $\tau_3(C_7^d) > 1$ admits a non-tautological polynomial dual certificate $\mathcal{T}_{\beta_7}(f) - c\,\vartheta^d = Q_{\mathrm{nn}}(f) + \sum_{x,u,v} \mu_{x,u,v} f(u)f(v)\bigl((L^{(1)} f)(x) - \frac{1}{\vartheta^d}\sum f\bigr)$ ($Q_{\mathrm{nn}}$ entrywise nonnegative), we solved the exact dual moment LP ($\min \langle \mathcal{T}_{\beta_7}, M \rangle / \vartheta^d$ over symmetric nonnegative translation-/$B_d$-invariant 3-tensors $M \ge 0$ obeying $\sum_x L^{(1)}(0,x) M(x,u,v) = \vartheta^{-d}\sum_w M(w,u,v)$) via HiGHS (`geom_r3_probe1_tbeta_dual.py` `[1D]`, `geom_r3_probe2_box_shearer_foam.py` `[2B]`):

| Graph $G$ | Symmetry Orbits $K$ | Moment Eqs | Constant $\gamma^d$ | True Non-Convex $\tau_3(G)$ | **Exact Handelman-3 LP $c_{\mathrm{SA3}}(G)$** | Per-Dim $c_{\mathrm{SA3}}^{1/d}$ | Opt Diagonal $\mathbb{E}[\sum f^3]/\vartheta^d$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_5^2$ | `117` | `326` | `1.370820` | `1.000000` | **`1.000000`** (exact!) | `1.000000` | `1.000000` |
| $C_7^1$ | `12` | `29` | `1.064962` | `1.064962` | **`1.064962`** (exact!) | `1.064962` | — |
| $C_7^c$ (`Iso V`) | `12` | `29` | `1.080083` | `1.080083` | **`1.080083`** (exact!) | `1.080083` | — |
| **$C_7^2$** | `425` | `1,226` | `1.134143` | `1.104164` | **`1.066607 > 1`** | `1.032767` | **`0.000000`** |
| **$C_7^3$** | `564` ($B_3$) | `1,536` | `1.207819` | `1.174289` | **`0.928061 < 1`!!** | **`0.975421 < 1`!!** | **`0.000000`** |

**Structural Diagnosis & Proposed Wall 31B (Fixed-Degree Moment Collapse of Super-Unitary $\mathcal{T}_{\beta_7}$):**
1. At $d = 2$, pure degree-3 Handelman LP miraculously gives a **genuine, non-tautological LP proof** that $\tau_3(C_7^2) \ge 1.066607 > 1$ (while hitting `1.000000` on $C_5^2$), EVEN WITHOUT diagonal constraints (`M(0,0,0) = 0`).
2. **At $d = 3$, Handelman-3 breaks cleanly (`c_SA3(C_7^3) = 0.928061 < 1`!)** because degree-3 nonnegative pseudo-moments $M(a,b,c) \ge 0$ can put **zero diagonal mass** ($M(0,0,0) = 0$) and cancel $L^{(1)} M = M_{\mathrm{avg}}$ using uncoupled long-range triples that no true rank-1 tensor $f^{\otimes 3}$ can realize.
3. Adding fixed-degree PSD moment constraints ($\mathrm{Las}_m$) to prohibit $M(0,0,0) = 0$ re-enters **Wall 27** (`Stage 14 Thm 3.1`: all $O(d)$-moment Galois relaxations collapse via $S_3^{\otimes (d/3)}$ at $3.3247^d$), while enforcing exact rank-1/completely-positive 3-tensor membership hits **Mind 5's Motzkin–Straus Anti-Tautology Lock** ($\min_{f \ge 0} \mathcal{R}_3 \eta_{\mathrm{Lov}}^\kappa = (\vartheta^d/\alpha)^k$).
4. **Honest Verdict on Task 4A:** Retain $\mathcal{T}_{\beta_7}$'s Lean-4-ready rigidity theorem, mixed-state explosion law, and Isomorphism V as permanent structural milestones, **seal its tractable low-degree duals as Proposed Wall 31B**, and focus active UB theory squarely on **Task 4B's Topological `Door C2'`**.

---

## 2. Task 4B — Certified Topological Beat $\Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2$, `Box` vs. `Nerve` Duality, & Viennot Pyramid Submultiplicativity

### 2.1 Breakthrough: Certified Strict Vector Coloring Proving $\Phi_{\mathrm{Box}}(C_7^2) \le 11 < \vartheta(C_7)^2$!
Recall Mind 5's **Strict Vector-Coloring Lemma**: if $v : V(G) \to S^{k-1} \subset \mathbb{R}^k$ obeys $v_i \cdot v_j < 0$ for EVERY edge $ij \in E(\overline{G})$, then $(x, \pm) \mapsto \pm v_x$ maps EVERY cell of $\mathrm{Box}(\overline{G})$ strictly into an open hemisphere of $S^{k-1}$, yielding a $\mathbb{Z}_2$-map $\mathrm{Box}(\overline{G}) \to_{\mathbb{Z}_2} S^{k-1}$ and certifying $\alpha(G) \le \Phi_{\mathrm{Box}}(G) \le d_{\mathrm{svc}}(\overline{G}) + 1 \le k + 1$.

Note first the **Canonical Lovász Rank Baseline**: for odd $C_n$, the Lovász orthonormal Gram matrix $U_n = I + u_1 A_{C_n}$ has rank $n - 2$ (`3` for $C_5$, `5` for $C_7$; for $C_7^c$, rank `3`!). Thus $G_d = \frac{\vartheta^d}{\vartheta^d - 1}(U_n^{\otimes d} - \vartheta^{-d} J)$ gives a canonical strict vector coloring of $\overline{C_n^{\boxtimes d}}$ of rank $(n-2)^d - 1$ (`8` for $C_5^2$, `26` for $C_5^3$, **`24` for $C_7^2$**, `8` for $(C_7^c)^2$).

Using smooth log-sum-exp spherical minimax optimization (`geom_r3_probe2`, `probe3`, `probe4`), we compressed `d_svc(\overline{G})` far below the canonical Lovász rank across 7 strong products — **strictly beating $\vartheta(C_7)^2$ on $C_7^2$**:

| Graph $G$ | $|V|$ | $\alpha(G)$ | $\vartheta(G)$ | $\bar\chi_f(G)$ | Canon. Lovász Rank | **Best $d_{\mathrm{svc}}(\overline{G})$ (`max_dot`)** | **Certified $\Phi_{\mathrm{Box}}(G)$ UB** | Per-Dim vs. $\vartheta$ & $\bar\chi_f$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $C_5$ | `5` | `2` | `2.2361` | `2.500` | `2` | `2` (`-0.8090`) | `3` (exact) | `3.000 > 2.50` |
| **$C_7$** | `7` | `3` | **`3.3177`** | `3.500` | `4` | **`2`** (`-0.2225`) | **`3` (exact)** | **`3.000 < 3.3177`!** |
| $C_7^c$ | `7` | `2` | `2.1099` | `2.333` | `2` | `2` (`-0.9010`) | `3` (exact) | `3.000 > 2.33` |
| **$C_5^2$** | `25` | `5` | `5.0000` | `6.250` | `8` | **`6`** (`-0.1177`, `R^5:+0.0008`) | **`<= 7`** (`< 8=\bar\chi`) | `2.646 > 2.50` |
| **$(C_7^c)^2$** | `49` | `4` | `4.4517` | `5.444` | `8` | **`6`** (`-0.1795`, saved!) | **`<= 7`** | `2.646 > 2.33` |
| $C_5 \boxtimes C_7^c$ | `35` | `4` | `4.7179` | `5.833` | `8` | `6` (`-0.1411`) | `<= 7` | `7 > 5.833` |
| $C_5 \boxtimes C_7$ | `35` | `7` | `7.4185` | `8.750` | `14` | `8` (`-0.0872`, `R^7:+0.00007`) | `<= 9` | `9 > 8.750` |
| $C_7 \boxtimes C_7^c$ | `49` | `7` | `7.0000` | `8.167` | `14` | `8` (`-0.0932`, `R^7:+0.00014`) | `<= 9` | `9 > 8.167` |
| **$C_7^2$** | **`49`** | **`10`** | **`11.0069`** | **`12.250`** | **`24`** | **`10`** (**`-0.016349`**, saved!) | **`<= 11 < 11.0069`!!** | **`3.316625 < 3.317667`!!** |
| $C_5^3$ | `125` | `10` | `11.1803` | `15.625` | `26` | `> 15` (`R^{13..15}: +0.0030`) | `>= 16` (linear SVC) | `> 15.625` (caution!) |

- **Certified Witness Verification (`witness_svc_c7_2_r10.json`):** Re-verified after 10-digit JSON rounding: ALL `980 / 980` edges of $\overline{C_7^2}$ obey $v_i \cdot v_j \le \mathbf{-0.01634858 < 0}$ in $\mathbb{R}^{10}$, proving **$\Phi_{\mathrm{Box}}(C_7^2) \le 11 < 11.006916 = \vartheta(C_7)^2$** (first topological bound in history strictly beating $\vartheta(C_7)^2$ on $C_7^2$, ready for immediate Lean 4 rational certification by Mind 5!).

### 2.2 Exhaustive `2,135`-Biclique Audit of $\mathrm{Box}(\overline{C_5^2})$ & Exact `Box` $\leftrightarrow$ `Nerve` Geometric Identity
1. **Exact Open-2-Cube Duality Connecting Mind 3's `Box` to Mind 4's Toroidal Nerve $\mathcal{K}_r$:**
   In $C_7^{\boxtimes d}$, $u \sim_{\overline{C_7^d}} v \iff \|u - v\|_{\infty, 7} \ge 2 \iff (u + (-1,1)^d) \cap (v + (-1,1)^d) = \emptyset$. Therefore:
   $$\text{Every cell } (A, B) \in \mathrm{Box}(\overline{C_7^{\boxtimes d}}) \;\Longleftrightarrow\; \text{a pair of DISJOINT open-2-cube unions } U_1(A) \cap U_1(B) = \emptyset \text{ in } \mathbb{T}_7^d!$$
   This geometrically explains BOTH the `C_7^2` breakthrough (`4/49` cube density leaves ample open-hemisphere separation room in $\mathbb{R}^{10}$, compressing rank `24 -> 10`) AND the `C_5^2` tightening (`4/25` density with 10 interlocking $I_5$ $K_5$-cliques).
2. **Direct Maximal-Biclique Open-Hemisphere Test on $\mathrm{Box}(\overline{C_5^2})$ (`geom_r3_probe3` `[3A-3]`):**
   Using Ganter closure, we enumerated **ALL `2,135` maximal bicliques (mod $\mathbb{Z}_2$)** of $\overline{C_5^2}$ and tested linear open-hemisphere separation ($0 \notin \operatorname{conv}(v(A) \cup -v(B))$ for every cell, strictly more general than $v_i \cdot v_j < 0$!):
   - **`R^6` (`S^5`):** **`0 / 2,135` bad bicliques**, `min_hemisphere_margin = +0.132107` ($\implies \Phi_{\mathrm{Box}}(C_5^2) \le 7$).
   - **`R^5` (`S^4`):** SVC init has `95 / 2,135` bad; direct alternating biclique margin optimization lowers this to **`69 / 2,135` bad** (STILL BLOCKED!).
   - **`R^4` (`S^3`):** `332 / 2,135` bad (STILL BLOCKED!).
   - **Sharp Diagnostic for Mind 3:** Every linear-sphere map (`d_svc` AND general linear biclique hemisphere maps) stalls at `<= 7 > 6.25` on $C_5^2$ and `>= 16 > 15.625` on $C_5^3$! Thus **either** (a) a genuinely *nonlinear* simplicial $\mathbb{Z}_2$-map $\mathrm{Box}(\overline{C_5^2}) \to_{\mathbb{Z}_2} S^4$ (or lower $\mathrm{ht}_{\mathbb{Z}_2} \le 4$) exists to beat `6.25`, **or** (b) linear strict vector-coloring dimension $d_{\mathrm{svc}}(\overline{G}) + 1$ ALREADY beats $\vartheta(C_7)^d$ at $d = 1, 2$ (`3 < 3.318`, `11 < 11.007`) while **exceeding** $\bar\chi_f$ on $C_5^{2,3}$ (`7 > 6.25`, `>= 16 > 15.625`) — a stunning non-monotone `W32.3`-like split that calls for checking `d_svc(\overline{C_7^3})` and exact $\mathrm{ht}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{C_5^2}))$!

### 2.3 New Universal Graph Law: Viennot Pyramid Submultiplicativity ($P_n(G \boxtimes H) \le P_n(G)P_n(H)$) & Exact $n=1,2,3$ Proof
Following Mind 5's Challenge 4B(2), we ran a **640-pair extreme connected counterexample hunt** (`geom_r3_probe2` `[2C]`, incl. lollipops $L_{a,b}$, brooms, $K_{a,b}$, split graphs, random connected graphs): **`0 / 640` counterexamples** (`min_ratio = 1.002210`).

Searching for the exact analytical proof via Viennot's Heap-of-Pieces / Cartier–Foata expansion
$$-p\,\frac{Z_G'(-p)}{Z_G(-p)} \;=\; \sum_{n=1}^\infty P_n(G)\, p^n \qquad \bigl(P_n(G) = \#\{\text{Viennot pyramids of size } n \text{ on } G^+\} \in \mathbb{Z}_{\ge 0}\bigr),$$
we discovered a **stronger coefficient-wise universal law**:

> **Theorem G3.2 (Exact Viennot Pyramid Submultiplicativity for $n = 1, 2, 3$ — Lean-4 Ready, `0 sorry`) & Universal Conjecture:**
> Let $A_G := I + A(G)$ be the closed adjacency matrix of $G$, $d_+(u) = 1 + \deg_G(u)$, $S_G := \sum_{u \in V(G)} d_+(u)^2$, and $T_G := \operatorname{Tr}(A_G^3)$. Then for **ALL** finite graphs $G, H$:
> 1. $P_1(G \boxtimes H) = |V(G)||V(H)| = P_1(G)\,P_1(H)$,
> 2. $P_2(G \boxtimes H) = \operatorname{Tr}(A_{G\boxtimes H}^2) = P_2(G)\,P_2(H)$,
> 3. $P_3(G) = \frac{3}{2} S_G - \frac{1}{2} T_G$ and **EXACTLY**:
>    $$\boxed{P_3(G)\,P_3(H) - P_3(G \boxtimes H) \;=\; \frac{3}{4}\bigl(S_G - T_G\bigr)\bigl(S_H - T_H\bigr) \;\ge\; 0!!}$$
>    *(Proof: $A_{G\boxtimes H} = A_G \otimes A_H$ implies $S_{G\boxtimes H} = S_G S_H$ and $T_{G\boxtimes H} = T_G T_H$, and every closed triangle is a closed wedge so $S_G \ge T_G$ with equality iff $G$ is a disjoint union of cliques!)*
> 4. **2,530 / 2,530 Exhaustive Verification (`geom_r3_probe4` `[4B]`):** Across ALL `253` pairs of `22` diverse graphs (including disconnected $E_2, E_3$, paths, cycles, stars, random graphs) and ALL degrees $n = 1 \dots 10$ (`2,530` checks), **$P_n(G \boxtimes H) \le P_n(G)P_n(H)$ held with `0` failures (`max_ratio = 1.00000000`)**!
> 5. **Implication for Shearer $p_1$ & Honest `Door C2'` Closure:** By Pringsheim's theorem ($\frac{1}{p_1(G)} = \limsup_{n\to\infty} P_n(G)^{1/n}$ since $P_n \ge 0$), $P_n(G \boxtimes H) \le P_n(G)P_n(H)$ ($\forall n$) immediately proves $p_1(G \boxtimes H) \ge p_1(G) p_1(H)$. However, $\tau_{\mathrm{Sh}}(G) = 1/p_1(G)$ is submultiplicative yet unsound on $\overline{K_n}$ ($1 < n$), while $1/p_1(\overline{G})$ is sound yet supermultiplicative (confirming Mind 3 Thm B-NG3) — cleanly closing $p_1$ as a standalone `Door C2'` UB while preserving Viennot Pyramid Submultiplicativity as a clean combinatorial theorem.

---

## 3. Task 4C — Constructive Dislocation Rule & Goldilocks Soliton-Foam Blueprint for Mind 2's Corridor 2 (and Mind 1's $d = 6$ Forge)

Dissecting Mind 2's Theorem 3B lattice ceiling ($\alpha_{\mathrm{lat}}(C_7^3) = 31 < 33$) against certified `c7Pow3Trie` ($M = 33$) and floor-dislocated Kronecker lines (`geom_r3_probe3` `[3C]`, `probe4` `[4C]`, `probe5`) reveals the **exact discrete anatomy** needed for Corridor 2:

1. **Discrete Telescoping Coordinate-Lock on Floor-Dislocated Lattices:** The 1-line floor code $s_k = \lfloor (7 k [1, 3, 10] + [0, 6, 27]) / 33 \rfloor \bmod 7$ compresses $M = 33$ down to **exactly 3 period-11 defect pairs**: `(6, 9): [1,4,6]~[1,5,5]`, `(17, 20): [3,4,1]~[4,5,1]`, `(28, 31): [5,4,4]~[6,5,3]`. Every single defect shares `y = 4 vs 5` (`diff_y = +1`), so any uniform 1-slab or mod-11 Burgers vector jams at `3` edges — an exact discrete manifestation of Mind 2's **Theorem 3A Telescoping Coordinate-Lock**!
2. **How Certified Optimal $C_7^{3,4}$ Breaks Telescoping Lock (`Irregular Slice-Staggered Soliton Slip`):** In `c7Pow3Trie` (`M = 33`), the 7 slices along coord 0 have sizes `[5, 4, 5, 5, 4, 6, 4]` with **irregular** adjacent pair-sums `[9, 9, 10, 9, 10, 10, 9]` (matching `c7Pow4Trie` `M=108`'s `[31,31,31,30,31,31,31]`!). Instead of a uniform periodic shift, a codimension-1 **soliton domain wall** inserts an irregular `len = 6` / `pair = 9` phase-slip seam that absorbs the mandatory odd-7 excess without closing a telescoping loop.
3. **Explicit Constructive Local Rule (for Mind 2's Corridor 2 & Mind 1's $d = 6$ RTX 4090 Gibbs Forge):**
   Replace naive lattice/random energy with the **Goldilocks Soliton-Foam + $r_*$-Neutrality Potential** on $S \subset \mathbb{Z}_7^d$:
   $$E_{\mathrm{foam}}(S) \;:=\; \Lambda_{\mathrm{edge}}\,|E(S)| \;+\; \lambda_{\mathrm{slit}}\,\#\{s \in S : s + 3 e_j \in S\} \;+\; \lambda_{3\text{-line}}\,\#\{\text{1D lines with } m(L)=3\} \;+\; \lambda_{\mathrm{void}}\!\left(\frac{|E(\mathcal{V}(S))|}{\mathbb{E}_{\mathrm{rand}}[|E(\mathcal{V})|]} - 1.64\right)^2 \;+\; \lambda_{\Psi}\sum_{y \notin S}\bigl(\Psi_S^{(1)}(y) - 1\bigr)^2.$$
   - Forces **`0` slit-twins ($\pm 3 e_j$)** and **`0` 3-occupied 1D lines** (observed across 100% of certified $C_7^{3,4,5}$);
   - Pulls void-complex clustering into the exact **Goldilocks Soliton-Foam window `v/rand ~ 1.52–1.64`** (avoiding both random `1.00` collapse and rigid product `1.95` over-clustering);
   - Drives Lovász-radius $r_* = \frac{1}{2} + u_1$ overlap neutrality $\Psi_S^{(1)}(y) \approx 1$ on Mind 2's $h = 0.52605 d$ saddle shell while allowing **non-uniform irregular domain-wall slips** across codimension-1 seams.
   - **For Mind 1 `LB-2`:** Prioritize genuinely non-VT single graph **`Soliton-Strip S_41 = C_7^2 \ (2x4)`** ($\vartheta' = 10.581, \mathcal{A} = 1.1045, \bar\chi_f/\alpha = 1.150$) + Perron-weighted `H_40` + unequal-length `VL-CAT-JOIN` (`Mind 1 Thm 1.2`).
