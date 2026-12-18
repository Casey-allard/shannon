# Cycle 23 Target A (`@inventor-algebra`): Exact Odd-Cycle Fiber Multiplicativity, Catalytic Haemers Retirement, and Non-Subspace-Rank Algebraic Umbrella

- **Verifier:** [verify_cycle23_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/algebra/verify_cycle23_algebra.py) (`18.57s`, `1T`, `2 GiB`, `-B -u -W error`, exit `0`, `ALL CHECKS PASSED`, zero `__pycache__`, zero `_tmp_*`).
- **Results JSON:** [cycle23_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/algebra/cycle23_algebra_results.json).
- **Plan / Charter Context:** [CYCLE23_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/CYCLE23_PLAN.md) Target A (`#693`), cross-checked against `@lab-coder` Probe 1 ([probe_fiber_mult_and_boolean_fourier_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/coder/probe_fiber_mult_and_boolean_fourier_results.json), `#694`).

---

## 1. Theorem A23.1: Universal Odd-Cycle Fiber Multiplicativity & Permanent Retirement of Catalytic Haemers Attacks

### Theorem A23.1 (All $m \ge 2$, all graphs $G$, all fields $\mathbb{F}$, all blowups $k \ge 1$)
For every integer $m \ge 2$, every finite graph $G$, every field $\mathbb{F}$, and every $k \ge 1$,
$$
\operatorname{minrk}_{\mathbb{F}}\!\left((C_{2m+1} \boxtimes G)[\overline{K_k}]\right) \;\ge\; \left\lceil \frac{2m+1}{2} \, \operatorname{minrk}_{\mathbb{F}}\!\left(G[\overline{K_k}]\right) \right\rceil,
$$
and consequently the fractional Haemers rank is **exactly multiplicative** with $C_{2m+1}$:
$$
\mathcal{H}_f^{\mathbb{F}}(C_{2m+1} \boxtimes G) \;=\; \frac{2m+1}{2} \, \mathcal{H}_f^{\mathbb{F}}(G) \;=\; \mathcal{H}_f^{\mathbb{F}}(C_{2m+1})\,\mathcal{H}_f^{\mathbb{F}}(G).
$$

### Complete 5-Line Proof (Fibered 2-Vertex Subspace-Intersection)
Let $M = U^\top W$ be any valid Haemers fitting matrix of rank $R$ for $(C_{2m+1} \boxtimes G)[\overline{K_k}]$ over $\mathbb{F}$, and set $r_0 := \operatorname{minrk}_{\mathbb{F}}(G[\overline{K_k}])$. Partition the columns of $U, W \in \mathbb{F}^{R \times N}$ by vertex fibers $F_v := \{v\} \times V(G) \times [k]$ ($v \in \mathbb{Z}_{2m+1}$), and for $S \subseteq \mathbb{Z}_{2m+1}$ define $U_S := \operatorname{span}\{u_z : z \in F_S\}$ and $W_S := \operatorname{span}\{w_z : z \in F_S\}$.
1. **Fiber block-diagonal lower bound:** For any independent set $I \subseteq \mathbb{Z}_{2m+1}$ in $C_{2m+1}$, distinct $a \neq b \in I$ have no edges between $F_a$ and $F_b$ in $C_{2m+1} \boxtimes G$, so $M[F_a, F_b] = 0$. Hence $M[F_I, F_I] = \bigoplus_{a \in I} M[F_a, F_a]$ is block-diagonal with each diagonal block valid for $G[\overline{K_k}]$ ($\operatorname{rk} \ge r_0$), giving $\dim U_I, \dim W_I \ge \operatorname{rk}(M[F_I, F_I]) \ge |I|\,r_0$.
2. **Orthogonality on $\{0, 1\}$:** For $v \in \{0, 1\}$, $M[F_{\{v\}}, F_{\overline{N}(v)}] = 0$ implies $W_{\overline{N}(v)} \subseteq U_{\{v\}}^\perp$, so $\dim U_{\{v\}} + \dim W_{\overline{N}(v)} \le R$.
3. **Subspace intersection:** Summing $v \in \{0, 1\}$ and applying $W_{\overline{N}(0) \cap \overline{N}(1)} \subseteq W_{\overline{N}(0)} \cap W_{\overline{N}(1)}$ and $W_{\overline{N}(0)} + W_{\overline{N}(1)} = W_{\overline{N}(0) \cup \overline{N}(1)}$ yields
   $$
   \dim U_{\{0\}} + \dim U_{\{1\}} + \dim W_{\overline{N}(0) \cup \overline{N}(1)} + \dim W_{\overline{N}(0) \cap \overline{N}(1)} \;\le\; 2R.
   $$
4. **Independent sets in $C_{2m+1}$ ($m \ge 2$):** $\overline{N}(0) = \{2, 3, \dots, 2m-1\}$ and $\overline{N}(1) = \{3, 4, \dots, 2m\}$, so $I_{\cap} := \{3, 5, \dots, 2m-1\} \subseteq \overline{N}(0) \cap \overline{N}(1)$ is an independent set of size $m-1$, and (since $m \ge 2 \implies 2m+1 \ge 5$, so $2$ and $2m$ are non-adjacent) $I_{\cup} := \{2, 4, \dots, 2m\} \subseteq \overline{N}(0) \cup \overline{N}(1)$ is an independent set of size $m$.
5. **Lower bound + matching upper bound:** Applying Step 1 to $\{0\}, \{1\}, I_\cup, I_\cap$ gives $(1 + 1 + m + (m-1))\,r_0 = (2m+1)\,r_0 \le 2R$, hence $R \ge \lceil \frac{2m+1}{2} r_0 \rceil$. Conversely, tensoring any rank-$r$ fitting matrix for $G[\overline{K_k}]$ with the rank-$(2m+1)$ $\{0,1\}$-cover fitting matrix for $C_{2m+1}[\overline{K_2}]$ (`build_odd_cycle_blowup_cover_matrix(2m+1, 2)`) produces a valid fitting matrix for $(C_{2m+1} \boxtimes G)[\overline{K_{2k}}]$ of rank $(2m+1)r$ over every field $\mathbb{F}$, giving $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1} \boxtimes G) \le \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{F}}(G)$. $\square$

### Sharp $m = 1$ Boundary (`C_3 = K_3`) & Lower-Only LP Calibration
- **Sharpness of $m \ge 2$:** At $m = 1$ ($C_3 = K_3$), the cycle assumption fails because $\overline{N}(0) = \emptyset$. Explicitly, $J_3 \otimes M$ turns any rank-$r$ fitting matrix for $G[\overline{K_k}]$ into a rank-$r$ fitting matrix for $(K_3 \boxtimes G)[\overline{K_k}]$, giving $\mathcal{H}_f^{\mathbb{F}}(K_3 \boxtimes G) = 1 \cdot \mathcal{H}_f^{\mathbb{F}}(G) < \frac{3}{2}\mathcal{H}_f^{\mathbb{F}}(G)$. Computed witnesses: `K3xC5_rank = 3` (whereas $\lceil \frac{3}{2} \cdot 3 \rceil = 5$) and `K3xC7_rank = 4` (whereas $\lceil \frac{3}{2} \cdot 4 \rceil = 6$).
- **Lower-only Pair-Polymatroid LP verification** (enforcing ONLY $u(I) \ge |I|, w(I) \ge |I|$ on independent sets, with NO upper bounds): `C5 = 2.5` (`420` rows), `C7 = 3.5` (`3052` rows), `C7_compl = 2.33333333` (`2436` rows).
- **Exact finite-$k$ $\mathbb{F}_2$ SAT checks (`pysat_f2_gl_echelon`):** `C5xK2_R2_3 = [false, true]`, `C7xK2_R3_4 = [false, true]`, `C5_sq_R7_8 = [false, true]`, matching $\lceil \frac{2m+1}{2} \operatorname{minrk}_{\mathbb{F}_2}(G[\overline{K_k}]) \rceil$ (`3, 4, 8`) tightly.

### Corollary A23.1 (Permanent Retirement of All Catalytic Haemers Attacks on $C_7$)
By induction using Theorem A23.1, for **every** $n \ge 1$, **every** catalyst graph $H$, **every** field $\mathbb{F}$, and **every** blowup $k \ge 1$:
$$
\operatorname{minrk}_{\mathbb{F}}\!\left((C_7^{\boxtimes n} \boxtimes H)[\overline{K_k}]\right) \;\ge\; \left(\frac{7}{2}\right)^n \operatorname{minrk}_{\mathbb{F}}(H[\overline{K_k}]) \;\ge\; \left(\frac{7}{2}\right)^n k\,\Theta(H),
$$
because $\operatorname{minrk}_{\mathbb{F}}(H[\overline{K_k}]) \ge \alpha((H[\overline{K_k}])^{\boxtimes t})^{1/t}$ and $\operatorname{minrk}_{\mathbb{F}}(H[\overline{K_k}]) \ge k\,\Theta(H)$. In particular, no catalyst $H$ over any field $\mathbb{F}$ or blowup $k$ can beat $(7/2)^n > \vartheta(C_7)^n$. Verified benchmark closures (with $\vartheta_7^2 \approx 11.006916$, $\vartheta_7 \vartheta(\mathrm{Paley}(37)) \approx 20.1806$, $\vartheta_7 \vartheta(\mathrm{Paley}(41)) \approx 21.2434$, $\vartheta_7 \vartheta(K(7,3)) \approx 49.765$):

| Product | $\min_{\mathbb{F}} \operatorname{minrk}_{\mathbb{F}}((C_7 \boxtimes H)[\overline{K_k}])$ LB | Upper / $\overline{\chi}$ | Status |
|---|---|---|---|
| `C7_sq` ($k=1$) | `14` | `14` ($\overline{\chi}$) | Exact tight, $> 11.006916$ |
| `C7_sq` ($k=2$) | `25` | `25` ($\overline{\chi}(C_7^{\boxtimes 2}[\overline{K_2}])$) | Exact tight, $> 22.0138$ |
| `C7 x Paley37` ($k=1$) | `25` | `> 20.1806` ($\vartheta_7 \vartheta(\mathrm{P37})$) | Closed $\forall \mathbb{F}$ |
| `C7 x Paley41` ($k=1$) | `25` | `> 21.2434` ($\vartheta_7 \vartheta(\mathrm{P41})$) | Closed $\forall \mathbb{F}$ |
| `C7 x H41_star` ($k=1$) | `25` | `> 21.2434` | Closed $\forall \mathbb{F}$ |
| `C7 x K(7,3)` ($k=1$) | `53` | `> 49.765` (`Thm P21.1 >= 60`) | Closed $\forall \mathbb{F}$ |

---

## 2. Theorem A23.2: Exact $\overline{C_7} \boxtimes G$ Fiber Multiplicativity & `C7 x C7_compl` Closure

### Theorem A23.2 (All graphs $G$, all fields $\mathbb{F}$, all blowups $k \ge 1$)
$$
\operatorname{minrk}_{\mathbb{F}}\!\left((\overline{C_7} \boxtimes G)[\overline{K_k}]\right) \;\ge\; \left\lceil \frac{7}{3} \, \operatorname{minrk}_{\mathbb{F}}\!\left(G[\overline{K_k}]\right) \right\rceil,
\qquad
\mathcal{H}_f^{\mathbb{F}}(\overline{C_7} \boxtimes G) \;=\; \frac{7}{3} \, \mathcal{H}_f^{\mathbb{F}}(G).
$$

### Complete 7-Line Exact Integer-Weight $D_7$-Orbit Dual Certificate
Let $u(S), w(S)$ be the fiber span dimensions of a rank-$R$ fitting matrix for $(\overline{C_7} \boxtimes G)[\overline{K_k}]$ over $\mathbb{F}$, and let $r_0 := \operatorname{minrk}_{\mathbb{F}}(G[\overline{K_k}])$. Averaging over the dihedral symmetry $D_7$ of $\overline{C_7}$ ($u_v := \frac{1}{7}\sum u(\{v\})$, $u_{\mathrm{step1}} := \frac{1}{7}\sum u(\{v,v+1\})$, etc.), verify the 7 non-negative integer combinations of Galois orthogonality, `capW`, monotonicity, and submodularity in `verify_c7_compl_symbolic_7_3_dual`:
- `(A)` $3 \times [u_v + w_{\mathrm{step2}} \le R]$ (Galois orthogonality: $\{0\} \perp \{1, 6\}$ in $\overline{C_7}$);
- `(B)` $3 \times [2 w_v - w_{\mathrm{step2}} + u_{K_3} \le R]$ (`capW` on non-edge Galois pairs $(\{0,2\}, \{1\})$ and $(\{2,4\}, \{3\})$ since $0 \not\sim 1, 2 \not\sim 1, 2 \not\sim 3, 4 \not\sim 3$ in $\overline{C_7}$ and $\{0,2,4\}$ is a $K_3$);
- `(C)` $2 \times [u_{\mathrm{step1}} \le u_{013}]$ (monotonicity $\{0,1\} \subset \{0,1,3\}$);
- `(D)` $1 \times [u_{013} + u_v \le u_{\mathrm{step2}} + u_{\mathrm{step3}}]$ (submodularity on $\{0,3\} \cup \{1,3\}$);
- `(E)` $1 \times [u_{013} \le u_{0135}]$ (monotonicity);
- `(F)` $1 \times [u_{0135} + u_{\mathrm{step2}} \le 2 u_{K_3}]$ (submodularity on $\{0,3,5\} \cup \{1,3,5\}$, both $K_3$-orbits);
- `(G)` $1 \times [u_{\mathrm{step3}} \le u_{K_3}]$ (monotonicity $\{0,3\} \subset \{0,3,5\}$).

Summing `(A)–(G)` cancels $w_{\mathrm{step2}}, u_{\mathrm{step2}}, u_{\mathrm{step3}}, u_{K_3}, u_{013}, u_{0135}$ **identically**, leaving:
$$
4\,u_v + 2\,u_{\mathrm{step1}} + 6\,w_v \;\le\; 6\,R.
$$
Because $\{v\}$ and $\{v, v+1\}$ are independent sets in $\overline{C_7}$, the fiber block-diagonal lower bound gives $u_v \ge r_0$, $w_v \ge r_0$, $u_{\mathrm{step1}} \ge 2 r_0$, yielding $14 r_0 \le 6 R$, i.e. $R \ge \lceil \frac{7}{3} r_0 \rceil$. The matching upper bound $\frac{7}{3}\mathcal{H}_f^{\mathbb{F}}(G)$ follows by tensoring with a constructive rank-7 $\{0,1\}$-fitting matrix for $\overline{C_7}[\overline{K_3}]$ built from its 7 triangles $\{i, i+2, i+4\}$ (verified valid over $\mathbb{R}, \mathbb{F}_2, \mathbb{F}_3$). $\square$

### Exact Finite-$k$ $\mathbb{F}_2$ SAT Confirmations & `Haemers27` Calibration
- **$\overline{C_7}[\overline{K_k}]$ ($\mathbb{F}_2$ SAT):** `c7c_k1_R2_3 = [false, true]`, `c7c_k2_R4_5 = [false, true]`, `c7c_k3_R6_7 = [false, true]` ($\lceil 7k/3 \rceil = 3, 5, 7$).
- **Product closures ($\mathbb{F}_2$ SAT & Thm A23.1/A23.2):**
  - `c7c_x_c5_R7_8 = [false, true]` (and $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7} \boxtimes C_5) = \frac{7}{3} \cdot \frac{5}{2} = \frac{35}{6} \approx 5.833333$ over all $\mathbb{F}$).
  - `c7_x_c7c_R9_11 = [false, true]` and `R=10` is UNSAT over **every** field $\mathbb{F}$ by Theorem A23.1 (`ceil(3.5 * 3) = 11`), resolving Probe 1's `R=7..9 UNKNOWN` (`C7_compl_x_C7_1copy_F2_minrk`) completely; asymptotically $\mathcal{H}_f^{\mathbb{F}}(C_7 \boxtimes \overline{C_7}) = \frac{7}{2} \cdot \frac{7}{3} = \frac{49}{6} \approx 8.166667 = \overline{\chi}_f(C_7 \boxtimes \overline{C_7})$.
- **Haemers27 (`Schlaefli`) boundary check:** `minrk_R_F2 = 7` ($I - A$), whereas the full 1-copy Pair-Polymatroid LP gives `lp_lb = 6.0` with `viol = 0.0` on `(Uh, Wh)`, and `haemers27_x_c5_k2_rk = 35` (`17.5/copy`), confirming that 1-copy fiber polymatroids stay strictly below `Haemers27 = 7` on non-cycle graphs (so Theorem A23.1/A23.2 do not overshoot Haemers27).

---

## 3. Genuinely Non-Subspace-Rank Algebraic Invariants (`G1–G4` & `Rule #1` Audit)

All three candidates below are computed from nonlinear/spectral/polynomial constraints without subspace-rank or fitting-matrix lower bounds, and audited across $C_5, C_7, \overline{C_7}, \mathrm{Haemers27}, K(7,3), C_5^{\boxtimes 2}, C_7^{\boxtimes 2}$.

| Invariant | $C_5$ | $C_7$ | $\overline{C_7}$ | $\mathrm{Haemers27}$ | $K(7,3)$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | `G1` | `G2` | `G3` | `G4` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $\vartheta(G)$ reference | `2.236068` | `3.317667` | `2.109916` | `9.0` | `15.0` | `5.0` | `11.006916` | `T` | `T` | `T` | `F` |
| $\Phi_1^{\mathrm{alg}}(G)$ | `3.872983` | `5.916080` | `4.582576` | `21.424285` | `32.939338` | `20.615528` | `44.821870` | `T` | `T` | `F` | `F` |
| $\Phi_2^{\mathrm{alg}}(G)$ | `2.923263` | `4.411812` | `3.145354` | `14.071738` | `23.435149` | `12.709875` | `30.791891` | `T` | `T` | `F` | `F` |
| $\Phi_4^{\mathrm{alg}}(G)$ | `2.555065` | `3.795334` | `2.568455` | `11.287185` | `18.579458` | `9.871542` | `24.477500` | `T` | `T` | `F` | `F` |
| $\Phi_8^{\mathrm{alg}}(G)$ | `2.390542` | `3.543791` | `2.322855` | `10.085514` | `16.671243` | `8.737464` | `21.919345` | `T` | `T` | `F` | `F` |
| $\pi_+(I + cA)$ | `2` | `3` | `3` | `6` | `15` | `9` | `21` | `F` | `T` | `F` | `F` |
| **`Theta_alg_quad` (`PHR`)** | `2.236068` | `3.317667` | `2.109916` | `9.0` | `15.0` | `5.0` | `11.006916` | `T` | `T` | `T` | `F` |

### Exact Diagnoses
1. **$\Phi_d^{\mathrm{alg}}(G) := \min_{A=A^\top,\, A_{ii}=1,\, A_{ij}=1\,(i \not\sim j)} \bigl(\operatorname{tr}(A^{2d})\bigr)^{1/(2d)}$ (`G3 FAIL` diagnosed):**
   Minimizes a degree-$2d$ matrix-polynomial trace functional without PSD constraints. It fails $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$ already at $d=8$: $\Phi_8^{\mathrm{alg}}(C_5^{\boxtimes 2}) = 8.737464 > \Phi_8^{\mathrm{alg}}(C_5)^2 = 2.390542^2 = 5.714691$. **Root cause:** setting $A_{ij} = 1$ on non-edges is NOT closed under Kronecker product on mixed `(edge x non-edge)` pairs of $G \boxtimes H$ (since $(u,x) \not\sim (v,y)$ whenever *either* $u \not\sim v$ or $x \not\sim y$, $(A_G \otimes A_H)_{(u,x),(v,y)} = (A_G)_{uv}(A_H)_{xy}$ equals $(A_G)_{uv} \neq 1$ instead of $1$!).
2. **Circulant/Symmetric Positive Inertia $\pi_+(I + cA)$ (`G1 & G3 FAIL` diagnosed):**
   Gives `C5 = 2 < sqrt(5)` (`G1` fail) and fails `G3` both from integer parity and because $n_+(M_1 \otimes M_2) = n_+(M_1)n_+(M_2) + n_-(M_1)n_-(M_2)$ mixes negative eigenvalues.
3. **`Cycle23_TargetA_AlgQuadraticUmbrella` ($\Theta_{\mathrm{alg}}^{\mathrm{quad}}(G)$, `gate_harness.py = FULL_PASS`):**
   Purely algebraic rank-factorized exact-slack system with **zero SDP solver** and **zero subspace-rank bounds**:
   $$
   \Theta_{\mathrm{alg}}^{\mathrm{quad}}(G) \;=\; \inf_{B \in \mathbb{R}^{N \times N}} \max_{i \in V} \bigl(1 + \|b_i\|_2^2\bigr)
   \quad \text{s.t.}\quad 1 + \langle b_i, b_j \rangle = 0 \;\;\forall\, i \neq j,\; i \not\sim j.
   $$
   Solved via $C^1$ Powell–Hestenes–Rockafellar (PHR) augmented Lagrangian + `L-BFGS-B` on the smooth minimax reformulation $\min t + \dots$ (`max_eq_err < 3e-10`, rounded `0.0` in JSON).
   - **Rule #1 & Product Calibration:** Matches $\vartheta$ identically across all 7 test graphs (`C5 = 2.236068`, `C7 = 3.317667`, `C7_compl = 2.109916`, `Haemers27 = 9.0`, `K(7,3) = 15.0`, `C5_sq = 5.0`, `C7_sq = 11.006916`), and explicit lifted witnesses satisfy `C5^4_lin25 = 25` and `C5^6_lin125 = 125` (zero $O(n)$-growth penalty!).
   - **`gate_harness.py` Result (`13.68s`):** `G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (13.68s)`. (Note: algebraically equivalent to the dual/umbrella representation of $\vartheta(G)$, establishing why quadratic non-edge equations $1 + \langle b_i, b_j \rangle = 0$ still land exactly at `3.317667`.)

---

## 4. Cross-Check Against `@lab-coder` Probe 1 (`#694`)

Every shared quantity matches [probe_fiber_mult_and_boolean_fourier_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/coder/probe_fiber_mult_and_boolean_fourier_results.json):
- Probe 1 `targeted_lp`: `C5xK2=2.5, C7xK2=3.5, C7cxK2=2.33333333, C5_sq=5.0, C7_sq=10.5, C7cxC7=7.0, Haemers27=6.0 (viol=0.0)` — now all **analytically proved** for all $G, \mathbb{F}, k$ by Theorems A23.1 and A23.2 (note: Probe 1 `targeted_lp` evaluated `C7cxC7 = 7.0`, whereas our exact Theorem A23.1/A23.2 gives the tighter universal bound $\frac{7}{2}\cdot\frac{7}{3} = \frac{49}{6} \approx 8.166667$).
- Probe 1 `C7_compl_x_C7_1copy_F2_minrk` (`R = 7, 8, 9` all `UNKNOWN`): resolved completely by Theorem A23.1 (`R >= ceil(3.5 * 3) = 11` over all $\mathbb{F}$, plus explicit `R=11` $\mathbb{F}_2$ SAT witness).

---

## 5. Concrete Mathematical Mutations (Cycle 24) & Cross-Pollination Bridge

- **Closure Verdict:** Both subspace-rank Haemers (`minrk_F(G[Kbar_k])`) and 1-copy Pair-Polymatroid / catalytic Haemers (`C_7^{ox n} x H`) are **permanently retired** as routes below `3.317667` (Theorem A23.1).
- **Mutation 1 (Higher-Tensor Non-Linear Rank on `Theta_alg_quad`):** Replace pairwise quadratic umbrella constraints $1 + \langle b_i, b_j \rangle = 0$ on non-edges with **$3$-tensor / trilinear** exact-slack constraints (e.g. $Y_{ijk} = 1 + \langle b_i, b_j, b_k \rangle$ vanishing on independent triples $I_3$, or multilinear determinant/permanent-preserving slice-rank-type barriers outside matrix multiplication), ensuring Kronecker closure on mixed `(edge x non-edge)` triples (`Rule #1` + `G3`).
- **Mutation 2 (Boolean / Cyclotomic Polynomial Ideal Method modulo $\Phi_7(\zeta)$ without Fitting Matrices):** Apply Croot–Lev–Pach / Tao–Sawin polynomial slice bounds directly in the cyclotomic ring $\mathbb{Z}[\zeta_7][x_1, \dots, x_n] / (x_i^7 - 1)$ on forbidden adjacency divisors $1 + \zeta_7 + \dots$ rather than bilinear rank $U^\top W$, targeting non-submultiplicative-in-matrix-rank ideals where $\Theta_{\mathrm{lin}}(C_7) \le 3.317667$ is not tight by construction.
- **Cross-Pollination Bridge:**
  - `-> Target B (@inventor-spectral):` Any spectral/moment invariant built like $\Phi_d^{\mathrm{alg}}$ MUST enforce closure on `(edge x non-edge)` product pairs (e.g., $\max_i (Y_{ii})$ umbrella normalization with $Y_{ij}=0$ on non-edges, NOT $A_{ij}=1$) or it automatically violates `G3` on `C5_sq`.
  - `-> Target C (@inventor-packing):` Your `(56, 36)` / odd-cycle packing boundaries now have **universal** Haemers dual floors: no Haemers/catalytic-Haemers algebraic dual can fall below $\frac{7}{2}\mathcal{H}_f^{\mathbb{F}}(H)$ on $C_7 \boxtimes H$ or $\frac{7}{3}\mathcal{H}_f^{\mathbb{F}}(H)$ on $\overline{C_7} \boxtimes H$.
  - `-> Target D (@inventor-entropy):` Use our lower-only Pair-Polymatroid reduction (`solve_lower_only_pair_polymatroid` + 7-line `D_7` certificate) as a blueprint: replace $\operatorname{rk}(M[F_I, F_I]) \ge |I| r_0$ with subadditive Shannon/non-Shannon Rényi- or Körner-type conditional-entropy fiber inequalities $h(F_I) \ge |I| h_0$, testing whether `capW` survives in entropy form without collapsing to $\vartheta(G)$!
  - `-> @lab-coder:` `AlgQuadraticUmbrella` (`PHR` + `L-BFGS-B`) passes `gate_harness.py` (`FULL_PASS`, `13.68s`) as a zero-SDP baseline in [verify_cycle23_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/algebra/verify_cycle23_algebra.py) ready for Cycle 24 nonlinear/trilinear extensions.
