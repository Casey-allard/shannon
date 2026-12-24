# Chair T4 Memo — Cross-Domain Blackboard Provocations (`T4-1`, `T4-2`)

**Convocation:** `Convocation 6` (`2026-12-24_convocation6-post-move18-review-board-and-blackboard`)  
**Role:** Chair T4 (*Cross-Domain Blackboard Provocateur*)  
**Certified Corridor (unchanged):** `3.258840066218353` (`proved (Lean)`) $\le$ `3.2588407547461085` (`C23`, `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) =$ `3.3176672073940954` (log-gap `0.0178903522`; **both branches open**).  
**Hygiene:** Local macOS single-threaded `python3 -B -W error`, zero multiprocessing, dense matrices $\le 49\times 49$; zero edits outside this memo.

---

## Executive Summary

Two radical, mathematically concrete, freshly verified cross-domain collisions outside Buckets `1–51` and Convocation 5 kills:

1. **`T4-1` — Nonlinear `Thm 15-1` & `k`-Marginal Realizability (`IDel_k`):** Collides Move 14's `Thm 14-1` (`IDel` Bucket 51), Move 15's `Thm 15-1` (Poisson/gap identity), and Fourier marginal positivity $p_S \in \Delta(\mathbb{Z}_7^k)$. **Verified live discovery:** Move 14-1's certified witness `idel_witness_n7_M3910.json` (`n=7, M=3910`, rate `3.259629 > C23`) **explicitly violates** the exact $k=1$ marginal nonnegativity bound ($\widehat{a}(3e_j)/M^2 = 0.55497 > 0.307979 = \beta_0^2$, **`1.80×` violation** on all 7 coordinates!). Simultaneously, we catch the exact $k=1$ escape $a_2$ on $C_7^{\boxtimes 2}$ ($\widehat{a_2}(0,3)=0$, $\widehat{a_2}(1,3)/M=\beta_0/2$, $\widehat{a_2}(2,3)/M=\beta_0^2/2$) and prove its **symmetric** $k=2$ realizing distribution $p_2 \in \Delta(\mathbb{Z}_7^2)$ is **infeasible** — isolating the genuinely open `IDel_k` separation threshold for **unrestricted $\Theta(C_7)$**.
2. **`T4-2` — Universal $\mathrm{II}_1$-Factor Halmos–Lovász Moment-Decay & Angle-Gap Theorem:** Collides Move 18's rigid $\delta_{\mathrm{comm}}(a) \in [0.0036, 0.0085]$ on $\overline{C_7}^{\boxtimes 2}$ (`pal4` inert at `0.01%–0.20%` trace), Bucket 49's exact-$\mathbb{Q}$ synchronous quantum certificates (`exp206`/`exp211`), Halmos's Two-Projections Theorem, and Lovász $\vartheta$-dual Cauchy–Schwarz. Yields a **6-line, zero-commutation, universal $C^*$/$\mathrm{II}_1$-factor inequality** bounding $\|X_u X_v\|_{\mathrm{op}}^2 \le 1 - c(u,v)$ and $X_u \wedge X_v = 0$ — which **proves $\alpha_{\mathrm{tr}}(C_7)=\alpha_q(C_7)=\alpha_{qc}(C_7)=3$ without any SDP**, **passes `G_24` ($\alpha_q=6$) tightly** (`0.750000 == 0.750000`), **passes Gate `G1` ($C_5^2$) exactly**, puts a strict operator-norm ceiling on **all `7/7` non-edge orbits of $C_7^{\boxtimes 2}$ at $k=11$** (`c = 0.1814..0.6321`), and directly activates `pal4` on $\overline{C_7}^{\boxtimes 2}$ ($\delta_{\mathrm{comm}} \ge 0.00856\,\tau(X_0 X_a)$ on orbits `(1,1)` and `(1,3)`).

---

## Diagnostic Catch on Paradox 2 (Before `T4-1` / `T4-2`)

Direct inspection of [`route_b_sparse_and_analytic_l2_out.json`](../../2026-12-24_move18-cbar7sq-quartic-t4tr-and-routeb-sparse-l2/route_b_sparse_and_analytic_l2_out.json) explains a clean KKT identity behind Move 18's `core_type_L2`: across all `6/6` benchmarks, the optimal `g*(w_1, w_2) >= 0` satisfies the exact relation
$$E_{\mathrm{pos2,lb}} = \frac{(F_0^r - 1)^2}{\mathbb{E}_p[g^{*2}]}, \qquad \text{with } \frac{\mathbb{E}_p[g^*]}{F_0^r - 1} \approx \frac{\mathbb{E}_p[g^*]^2}{\mathbb{E}_p[g^{*2}]} \quad (\text{e.g., } Y8\_\mathrm{neg}:\; 0.9078 \text{ vs } 0.9152;\; S41\text{-}11\;\mathrm{ORIG}:\; 0.9948 \text{ vs } 0.9948).$$
Weighted quadratic-plus-parity regression in $(1, w_1, w_2, w_1^2, w_1w_2, w_2^2, \mathbf{1}_{w_1=1}, w_1\bmod 2)$ explains only `R^2 = 0.457–0.733` for `r >= 4`, and the `w_1 mod 2` / `w_2 mod 2` weighted means on `Y8_neg` are nearly flat (`32.87 vs 33.16`; `32.34 vs 33.49`). The dramatic spikes at `(2, 10)` (`g=100.7`, `p=3e-5`) and `(2, 8)` (`g=96.9`, `p=1.5e-4`) next to `(2, 9)` (`g=0`, `p=1.1e-4`) are therefore **low-mass LP-boundary KKT vertices**, not a global parity law — reinforcing why `T4-1` pushes beyond linear-code `core_type_L2` directly to unrestricted independent sets.

---

## Proposal `T4-1` — Nonlinear `Thm 15-1`, All-$n$ $B_0$-Dispersion, and the $k$-Marginal Realizability Hierarchy `IDel_k`

- **Exact scope tag:** **`Unrestricted Theta(C_7) < vartheta`** (plus sharp separation of `IDel_k` from Bucket 51 `IDel`).
- **Disjoint artifacts collided:**
  1. **Move 14 `Thm 14-1` & `idel_witness_n7_M3910.json`** (Bucket 51 `IDel` collapse via $\lambda_n h_1^{\otimes n}$ rounding);
  2. **Move 15 `Thm 15-1`** (exact all-$r$ Poisson/gap identity on linear subspaces $U \le \mathbb{F}_7^n$);
  3. **Seam `S1`** (`u_1`-face $\mathcal{P}_n = \Delta \cap \ker(A_n)$ via the Galois map $x \mapsto 3x \bmod 7$, which identifies $\operatorname{supp}(\widehat{p_I}) \subseteq \{0\} \cup B_0(n)$ as the dual of $\mathcal{P}_n$);
  4. **Fourier marginal positivity / non-Delsarte realizability** ($p_S \in \Delta(\mathbb{Z}_7^k)$ for all $|S| = k$).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This escapes **Bucket 51 (`IDel`)** and the linear-code restriction of **Moves 14–18 (`Theta_lin`)** because it drops the assumption that an integral autocorrelation vector $a$ comes from a single independent set only through 2-point positivity $\widehat{a} \ge 0$, enforcing instead exact $k$-coordinate **probability-marginal realizability** $\widehat{a}(\xi_S, 0_{-S})/M^2 = |\widehat{p_S}(\xi_S)|^2$ ($p_S \in \Delta(\mathbb{Z}_7^k)$) — which directly refutes Move 14-1's $\lambda_n h_1^{\otimes n}$ witness.*

### Prior-Art Query Receipts
- `atlas_query.py --search "marginal realizability IDel_k nonlinear Phi_I B_0 slice"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py "marginal realizability hat_a beta_0^2 IDel_k"` $\to$ `8` diagnostic hits (`operation_c7_crash` `IDel_3` integer 3-point moments `N_3`; `socratic_step23` Lasserre flat extension; `Move 15`, `Move 14`, `socratic_step16`). **Zero** hits derive the nonlinear `Thm 15-1` identity, detect the `1.80×` violation in `idel_witness_n7_M3910.json`, or test the `a_2` escape.

### Exact Mathematical Statements & Verified Receipts

Let $I \subseteq C_7^{\boxtimes n}$ be **any** (unrestricted, possibly nonlinear) independent set of size $M = |I| \ge 1$, with autocorrelation $a_I(x) = (1_I * 1_{-I})(x)$, $\widehat{a_I}(\xi) = |\widehat{1_I}(\xi)|^2 \ge 0$, $W_7 = [1, u_1, u_2, 0, 0, u_2, u_1]$ ($u_1 = 0.801937736$, $u_2 = 0.356895868$), $\beta_0 = \frac{1}{2\cos(\pi/7)} = 0.554958132$, $a_1 = (1-u_1)/u_1$, $a_2 = (1-u_2)/u_2$, and $\pi_I(\xi) := \frac{W_7^{\otimes n}(\xi)|\widehat{1_I}(\xi)|^2}{M\vartheta_7^n}$ on $\mathrm{Core}_n = \{0,1,2,5,6\}^n$.

1. **Lemma `T4-1a` (Nonlinear `Thm 15-1` Identity — `proved (written)` + verified to `1.11e-16` on $C_7^{\boxtimes 2}$ $I_{10}$):**  
   From the exact 1D trigonometric identity
   $$\beta_0 W_7(\xi) - \frac{a_1}{2}W_7(\xi)\mathbf{1}_{\xi=\pm 1} - \frac{a_2}{2}W_7(\xi)\mathbf{1}_{\xi=\pm 2} - \frac{1}{2}\mathbf{1}_{\xi=\pm 3} = \beta_0\cos\!\left(\frac{2\pi\xi}{7}\right),$$
   summing against $|\widehat{1_I}(\xi)|^2 / (M\vartheta_7^n)$ and using $a_I(x) = 0$ on edges $\{-1,0,1\}^n\setminus\{0\}$ yields, for every $j \in [n]$:
   $$\Phi_I(j) := \frac{1}{M\vartheta_7^n}\sum_{\xi_{-j}\in\mathrm{Core}_{n-1}} W_7^{\otimes(n-1)}(\xi_{-j})\,|\widehat{1_I}(\xi_{-j}, 3)|^2 = \frac{1}{M\vartheta_7}\sum_{\substack{x_{-j}\in\{-1,0,1\}^{n-1}}} a_I(x)\beta_0^{\|x_{-j}\|_0}\cos\!\left(\frac{6\pi x_j}{7}\right) = \beta_0 - \frac{a_1}{2}\pi_1^{(I)}(j) - \frac{a_2}{2}\pi_2^{(I)}(j) \le \beta_0.$$
   *(Numerical check on exact $I_{10} = \{(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)\} \subset C_7^{\boxtimes 2}$: `phi_spec = phi_spat = rhs = 0.515519201`, `err = 1.11e-16` / `2.22e-16`.)*

2. **Lemma `T4-1b` ($k$-Marginal Realizability & Exact Kill of Move 14-1's Witness — `proved (written)` + `verified`):**  
   For every $S \subseteq [n]$ of size $k$, the coordinate marginal $p_S(x_S) := |I \cap \pi_S^{-1}(x_S)| / M \in \Delta(\mathbb{Z}_7^k)$ satisfies
   $$\frac{\widehat{a_I}(\xi_S, 0_{-S})}{M^2} = |\widehat{p_S}(\xi_S)|^2 \qquad \forall \xi_S \in \mathbb{Z}_7^k.$$
   At $k = 1$, $p_j(a) = \frac{1}{7}\bigl(1 + 2|\widehat{p_j}(3)|\cos(6\pi a/7 + \theta) + 2\operatorname{Re}(\widehat{p_j}(1)e^{2\pi i a/7} + \widehat{p_j}(2)e^{4\pi i a/7})\bigr) \ge 0$ forces:
   $$\widehat{p_j}(1) = \widehat{p_j}(2) = 0 \implies \frac{\widehat{a_I}(3e_j)}{M^2} = |\widehat{p_j}(3)|^2 \le \beta_0^2 = 0.307978528 < 0.554958132 = \beta_0.$$
   - **Live falsification of Move 14-1's `n=7, M=3910` witness (`idel_witness_n7_M3910.json`, rate `3.259629 > C23`):** `hat_a(1*e_j)/M^2 <= 3e-5`, `hat_a(2*e_j)/M^2 <= 4e-5`, yet **`hat_a(3*e_j)/M^2 = 0.55497`** (`sqrt = 0.74497`) on **all 7 coordinates** — violating the exact $k=1$ ceiling $\beta_0^2 + O(0.015) \approx 0.323$ by **`1.80×`**!
   - **All-$n$ $B_0$-Dispersion Corollary (at $M = \vartheta_7^n$, and continuously as $M/\vartheta_7^n \to 1$):** For any $\vartheta$-tight independent set $I$, $\pi_I = \delta_0$ forces $\Phi_I(j) = \beta_0$, while the DC-slice $\xi_{-j}=0$ contributes at most $\beta_0^2$. Hence **at least $(1 - \beta_0) = 44.50\%$ of $\Phi_I(j)$ (weight $\beta_0(1-\beta_0) = 0.246980$ per coordinate)** must live on **non-DC** $B_0$ frequencies $(\xi_{-j}, 3)$ with $\xi_{-j} \in \mathrm{Core}_{n-1}\setminus\{0\}$.

3. **Honest $k=1$ Escape Discovered & Formal `IDel_k` Definition:**  
   We explicitly tested $B_2$-symmetric Delsarte autocorrelations with $\widehat{a}(0,3) = 0$ on $C_7^{\boxtimes 2}$ and found a valid escape at $k=1$:
   $$a_2:\quad M = \vartheta_7^2 = 11.006916,\quad \widehat{a_2}/M = \Bigl\{((0,0),1),\; (\mathcal{O}(1,3),\tfrac{\beta_0}{2}),\; (\mathcal{O}(2,3),\tfrac{\beta_0^2}{2})\Bigr\},$$
   with $|\operatorname{supp}(a_2)| = 32$ ($\sqrt{32} = 5.6569 < 11.0069$, so $a_2^{\otimes(n/2)}$ still rounds inside `IDel_1`!). *(Gate `G1` $C_5^{\boxtimes 2}$ counterpart: $I_5$ itself satisfies $\widehat{a}(0,2)=0$ with $\mathcal{O}(1,2): 1/2$.)*  
   **However**, on $C_7^{\boxtimes 2}$, a **symmetric real** $p_2 \in \Delta(\mathbb{Z}_7^2)$ realizing $|\widehat{p_2}| = \sqrt{\beta_0/2}$ on all 8 modes of $\mathcal{O}(1,3)$ with $\widehat{p_2}|_{\mathrm{Core}_2\setminus\{0\}}=0$ and $\widehat{p_2}(0,3)=\widehat{p_2}(3,3)=0$ is **LP-INFEASIBLE** (`HiGHS Status 8`)! Define **`IDel_k(7, n)`** as `IDel(7, n)` augmented with exact $k$-marginal realizability: $\exists p_S \in \Delta(\mathbb{Z}_7^k)$ with $|\widehat{p_S}(\xi_S)|^2 = \widehat{a}(\xi_S, 0_{-S})/M^2$ for all $|S|=k$ (plus optionally $p_S(x_S) \le \text{cap}$ / $L^1$ bounds). Note `IDel_k` does **not** kill $C_5$ (`I_5^{\otimes m}$ achieves $M = (\sqrt{5})^{2m}$ at every $k$).

### Sharpest Weakest-Lemma Falsifier (`< 10 s` locally + Calibration Quartet)
- **Weakest lemma (`WL-T4-1`):** *"There exists a fixed $k \in \{2, 3, 4\}$ such that the $k$-marginal-realizable Delsarte value `IDel_k(7, k)` (or its tensorized asymptotic rate $\sup \{M^{1/k} : a \text{ obeys Delsarte } + \exists p \in \Delta(\mathbb{Z}_7^k)\text{ with } |\widehat{p}|^2 = \widehat{a}/M,\; \widehat{a}(0,\dots,3,\dots)=0\}$) drops strictly below $\vartheta_7^k$."*
- **Concrete `< 10 s` local test:**
  1. Test whether **any** (asymmetric / complex-phased) $p_2 \in \Delta(\mathbb{Z}_7^2)$ can realize $\widehat{a_2}/M$ via a tiny alternating-projection / rank-1-phase check on the 16 modes $\mathcal{O}(1,3) \cup \mathcal{O}(2,3)$ (plus exact `u_1`-face $\widehat{p_2}|_{\mathrm{Core}_2\setminus\{0\}} = 0$ and $\widehat{p_2}(0,3)=\widehat{p_2}(3,0)=\widehat{p_2}(3,3)=0$). If **no** such $p_2$ exists, `a_2` is killed at `k=2`! *(Note: `max Re hat_p2(1,3) = 0.692021 = beta_0/u_1 > 0.526763 = sqrt(beta_0/2)`, so the kill—if true—must come from **joint** phase coupling across $\mathcal{O}(1,3) \cup \mathcal{O}(2,3)$, not a single-mode cap.)*
  2. **Gate `G1` ($C_5$):** Verify $I_5$ (`C_5^2`, `M=5`) passes `IDel_2` identically (exact witness: $p_2 = \frac{1}{5}\mathbf{1}_{I_5}$, where $|\widehat{p_2}(1,2)|^2 = 1$, $|\widehat{p_2}(1,-2)|^2 = 0$, averaging to $1/2$).
  3. **Calibration Quartet:** If `IDel_k` yields any candidate upper bound $\Phi_k(G)$, run `scripts/calibration_suite.py` (`W32.3`, $C_5$, nonlinear keyed-flat $C_5^4$, Haemers $G_{27} \le 7 < 9$).

---

## Proposal `T4-2` — Universal $\mathrm{II}_1$-Factor Halmos–Lovász Moment-Decay & Angle-Gap Theorem

- **Exact scope tag:** **`Unrestricted Theta(C_7) <= Theta_{qc}(C_7) < vartheta`** *(also directly governs `Cbar_7^2` `alpha_tr` / `alpha_fd`, `exp206`/`exp211`, and Seam `S5`!)*.
- **Disjoint artifacts collided:**
  1. **Move 18 / Move 17 on $\overline{C_7}^{\boxtimes 2}$** (`pal4` inert at `0.01%–0.20%` trace while $\delta_{\mathrm{comm}}(a) = \tau(X_0 X_a) - \tau(X_0 X_a X_0 X_a)$ stays rigid at `0.0036–0.0085` across `4.055 -> 4.017`);
  2. **Bucket 49 (`exp206`/`exp211`)** exact-$\mathbb{Q}$ synchronous quantum independent sets ($X_v := \sum_{a=1}^k E_{a,v}$ projections with $X_u X_v = 0$ on edges and $\sum_v X_v = k I$);
  3. **Halmos's Two-Projections Theorem** (Jordan angle spectrum $\nu_{u,v}$ on $[0, 1]$, $m_r(u,v) := \tau((X_u X_v)^r) = \int_0^1 t^r\,d\nu_{u,v}(t)$, meet $M_{u,v} := X_u \wedge X_v = \lim_{r\to\infty}(X_u X_v)^r$);
  4. **Lovász $\vartheta$-dual Cauchy–Schwarz** (universal operator-norm inequality $\|S_H\|_{\mathrm{op}} \le \vartheta(H)$ in any tracial von Neumann algebra $(\mathcal{M}, \tau)$).
- **Closed Bucket(s) & hidden assumption(s) broken:**
  > *This escapes **Buckets `16, 38, 39`** and **Move 18's inert `T_4^tr` (`pal4`) plateau** because it drops finite-degree polynomial moment positivity and fixed-arity vanishing, deriving an exact **non-polynomial ($m \to \infty$) spectral/operator-norm bound** $\|X_u X_v\|_{\mathrm{op}}^2 \le 1 - c(u,v)$ and meet vanishing $X_u \wedge X_v = 0$ directly from $\sum_v X_v = k I$ inside **every** tracial von Neumann algebra $(\mathcal{M}, \tau)$.*

### Prior-Art Query Receipts
- `atlas_query.py --search "Halmos two projections meet projection angle gap operator norm"` $\to$ **`0 bucket(s), 0 open seam(s)`**.
- `archive_search.py "Halmos two projections meet X_0 X_a"` $\to$ `8` diagnostic hits (`stage29` defined qualitative `C_comm`; `socratic_step12` refuted $Q(3,2)+Q(3,-2)=(1+\beta_0)I$ on $Z_0(C_7^2)$). **Zero** hits derive the Halmos–Lovász moment-decay theorem, prove $\alpha_{\mathrm{tr}}(C_7) = 3$ via $\vartheta(C_7^{\mathrm{dist}\le 2})$, or derive the `m_{2m} <= (1-c) m_{2m-1}` cuts on `C_7^2` ($k=11$) and `Cbar_7^2` ($k=4.0171$).

### Exact Theorem (`Thm T4-2` — `proved (written)` & Verified on `G_24`, `C_7`, `C_5^2`, `C_7^2`, `Cbar_7^2`)

Let $G$ be any finite graph, and let $\{X_v\}_{v\in V(G)}$ be **any** family of orthogonal projections in a faithful tracial von Neumann algebra $(\mathcal{M}, \tau)$ ($\tau(I)=1$) satisfying $X_u X_v = 0$ for all $\{u,v\} \in E(G)$ and $\sum_{v\in V(G)} X_v = k I$ (this includes **every** synchronous quantum / commuting-operator independent set of size $k$ via $X_v := \sum_{a=1}^k E_{a,v}$).

1. **Lemma (Zero-Commutation Lovász Operator Bound):** For any induced subgraph $H \subseteq G$ with $S_H := \sum_{v \in V(H)} X_v$ and any $M \in \mathcal{M}$, pick the optimal Lovász dual $Y \succeq J_H$ ($Y_{vv} = \vartheta(H)$, $Y_{vw} = 0$ on non-edges). Writing $Y - J_H = L^\top L$:
   $$0 \le \sum_r \tau\!\left(\Bigl|\sum_{v\in V(H)} L_{rv} X_v M\Bigr|^2\right) = \vartheta(H)\sum_{v\in V(H)} \tau(M^* X_v M) - \tau(M^* S_H^2 M),$$
   since $X_v^2 = X_v$ and $X_v X_w = 0$ on edges. By Cauchy–Schwarz ($\tau(M^* S_H M)^2 \le \tau(M^* M)\tau(M^* S_H^2 M)$):
   $$\tau(M^* S_H M) \le \vartheta(H)\,\tau(M^* M) \qquad \forall M \in \mathcal{M}$$
   *(and sharply with $\alpha_{\mathrm{tr}}(H)$ replacing $\vartheta(H)$ whenever the induced upper bound holds).*

2. **Theorem `T4-2` (Halmos–Lovász Moment-Decay & Angle-Gap Inequality):** Fix any non-edge $(u, v)$ of $G$, set $R(u,v) := V(G)\setminus(N[u]\cup N[v])$, $N_o(u,v) := N(v)\setminus N(u)$, and $Q_m := (X_u X_v)^m$ ($m \ge 1$). In Halmos's $2\times 2$ decomposition ($t = \cos^2\theta \in [0, 1]$), $\|Q_m\|_2^2 = m_{2m-1} = \mathbb{E}[t^{2m-1}]$, $\langle Q_m, X_u Q_m\rangle_\tau = m_{2m-1}$, $\langle Q_m, X_v Q_m\rangle_\tau = m_{2m}$, and $\|(I - X_v)Q_m\|_2^2 = m_{2m-1} - m_{2m}$ *(verified to `< 1e-12` for $m=1,2,3$)*. Since $X_b Q_m = 0$ for all $b \in N(u)$ and $X_b X_v = 0$ for all $b \in N_o(u,v)$:
   $$k\,m_{2m-1} = \langle Q_m, (X_u + X_v + S_{N_o} + S_R) Q_m\rangle_\tau \le m_{2m-1} + m_{2m} + \vartheta(G[N_o])\,(m_{2m-1} - m_{2m}) + \vartheta(G[R])\,m_{2m-1}.$$
   Rearranging gives, for **every** $m \ge 1$:
   $$\boxed{\bigl(k - 2 - \vartheta(G[R(u,v)])\bigr)\,m_{2m-1}(u,v) \;\le\; \bigl(\vartheta(G[N_o(u,v)]) - 1\bigr)\,\bigl(m_{2m-1}(u,v) - m_{2m}(u,v)\bigr).}$$
   In particular, defining $c(u,v) := \frac{k - 2 - \vartheta(G[R(u,v)])}{\vartheta(G[N_o(u,v)]) - 1}$ when $k > 2 + \vartheta(G[R])$ and $\vartheta(G[N_o]) > 1$:
   - **At $m = 1$ (exact linear commutator cut linking to `pal4`!):** $\delta_{\mathrm{comm}}(u,v) = m_1 - m_2 \ge c(u,v)\,m_1(u,v)$, i.e. $\tau(X_u X_v X_u X_v) \le (1 - c(u,v))\,\tau(X_u X_v)$.
   - **As $m \to \infty$ (non-polynomial angle gap & exact meet vanishing):** $m_{2m}/m_{2m-1} \le 1 - c(u,v)$ for all $m \ge 1$ forces **$\operatorname{supp}(\nu_{u,v}) \subseteq [0,\; 1 - c(u,v)]$**, hence **$\|X_u X_v\|_{\mathrm{op}}^2 \le 1 - c(u,v)$** and **$X_u \wedge X_v = 0$** identically!
   - **Degenerate case $\vartheta(G[N_o]) = 1$ and $k > 2 + \vartheta(G[R])$:** forces **$X_u X_v = 0$ identically**!

### Verified Numerical Receipts (`G_24`, `C_5^2`, `C_7`, `C_7^2`, `Cbar_7^2`)

| Graph (`k` tested) | Orbit $(u,v)$ | $\vartheta(R)$ | $\vartheta(N_o)$ | $k - 2 - \vartheta(R)$ | $c(u,v)$ | Bound $\|X_u X_v\|_{\mathrm{op}}^2 \le 1-c$ | Ground-Truth / Status |
|---|---|---:|---:|---:|---:|---:|---|
| **`C_7`** ($k > 3$) | $d=2$ | `1.0000` | `1.0000` | `> 0` | $\infty$ | **`X_0 X_2 = 0`!** | $\vartheta(C_7^{\mathrm{dist}\le 2}) = 2.1099 < 3 \implies$ **6-line proof $\alpha_{\mathrm{tr}}(C_7)=\alpha_{qc}(C_7)=3$** |
| **`G_24`** ($k=6$, $\alpha=5$) | `ip=0.5` | `3.0000` | `3.0000` | `+1.0000` | `0.5000` | $\le 0.5000$ | **PASS:** true $u=0.25$ (`lhs/rhs = 0.6667`, $m=1..3$) |
| **`G_24`** ($k=6$, $\alpha=5$) | `ip=1/\sqrt{2}` | `3.4142` | `3.0000` | `+0.5858` | `0.2929` | $\le 0.7071$ | **PASS (EXACT TIGHT!):** true $u=0.50$; `sno_act = 0.750000 == thNo*(m1-m2)` |
| **`C_5^2`** ($k=5$, Gate `G1`) | `(1,2)` (`I_5` active) | `3.0000` | `3.0000` | `0.0000` | `0.0000` | $\le 1.0000$ | **PASS (`G1`):** zero overkill on $I_5$! (`(0,2),(2,2)` force $X_0 X_a=0$, satisfied by $I_5$) |
| **`Cbar_7^2`** ($k=4.01711$) | `(1,1)` & `(1,3)` | `2.0000` | `3.0000` | `+0.01711` | `0.00856` | $\le 0.99144$ | **Forces $X_0 \wedge X_a = 0$ and $\delta_{\mathrm{comm}} \ge 0.00856\,m_1$!** (`(0,1),(1,2)`: gap `-0.0928`) |
| **`C_7^2`** ($k=11$, `exp206`) | `(0,2)` | `8.3679` | `2.0000` | `+0.6321` | **`0.6321`** | **$\le 0.3679$** | Strict angle gap on **all 7/7** non-edge orbits at $k=11$! |
| **`C_7^2`** ($k=11$, `exp206`) | `(2,2)` / `(3,3)` | `8.0000` | `3.0` / `4.0` | `+1.0000` | `0.500` / `0.333` | `0.500` / `0.667` | Remaining: `(0,3): 0.313`, `(2,3): 0.303`, `(1,2): 0.262`, `(1,3): 0.181` |

*(Generalization to larger independent sets $I \subset V(G)$: $M_I := \bigwedge_{v\in I} X_v$ obeys $(k - |I| - \vartheta(G[R(I)]))\,\tau(M_I) \le 0$, forcing $M_I = 0$ whenever $k > |I| + \vartheta(G[R(I)])$.)*

### Sharpest Weakest-Lemma Falsifier (`< 10 s` locally + Calibration Quartet)
- **Weakest lemma (`WL-T4-2`):** *"Appending the valid non-polynomial `Thm T4-2` moment-decay cuts $m_2(u,v) \le (1 - c(u,v))\,m_1(u,v)$ (equivalently $\delta_{\mathrm{comm}}(u,v) \ge c(u,v)\,\tau(X_u X_v)$) and the meet-projection variable $M_{u,v} = 0$ strictly lowers the `T_2^{tr} + pal4` bound on $\overline{C_7}^{\boxtimes 2}$ (breaking Move 18's inert `4.0551` $\to$ `4.0355` plateau) **AND** yields a non-vanishing asymptotic exponent $c_d(u,v)$ on $C_7^{\boxtimes d}$ at $k = \lceil(\vartheta - \varepsilon)^d\rceil$ (extending `alpha_qc` beyond `d=2, 3`)."*
- **Concrete `< 10 s` local test:**
  1. **Immediate `< 2 s` SDP (`Cbar_7^2` `T2_pal4`):** Add the two exact linear cuts `m_2(a) <= (1 - c(k)) m_1(a)` for `a in orb(1,1) cup orb(1,3)` with `c(k) = (k - 4.0) / 2.0` and bisect `k` downward from `4.05513` (also verify `k=4.000` remains feasible on classical $I_4$ and **`G_24` remains feasible at `k=6.000`** with `c = 0.5000, 0.2929`!).
  2. **Immediate `< 5 s` `C_7^2` `k=11` SDP (`exp206` comparison):** Check whether `T_2^{tr} + pal4` **plus all 7 exact `c(a)` cuts** (zero `3IS` or 3-color $t$-variables!) already refutes `k=11` on $C_7^{\boxtimes 2}$, giving an independent, non-`exp206` proof of $\alpha_{qc}(C_7^{\boxtimes 2}) = 10$.
  3. **Asymptotic survival check (`C_7^3` at $k=36$):** Compute $\max_{(u,v)} c_3(u,v)$ on the 16 non-edge orbits of $C_7^{\boxtimes 3}$ (and $\max_{|I|=2,3} [k - |I| - \vartheta(R(I))]$) to measure whether `Thm T4-2` stays strictly active as $d$ grows or decays to $0$ as $d \to \infty$ (the exact test distinguishing finite-$d$ quantum certification from unrestricted $\Theta_{qc}(C_7) < \vartheta(C_7)$).
  4. **Calibration Quartet:** Any derived upper bound $\phi(G)$ from iterated `Thm T4-2` (replacing $\vartheta(G[R])$ by $\phi(G[R])$) must preserve `G_24` ($\le 6$), $C_5$ ($\sqrt{5}$), $C_5^{\boxtimes 2}$ ($5$), `W32.3`, and Haemers $G_{27}$ ($\le 7 < 9$) via `scripts/calibration_suite.py`.

---

## Cross-Collision Bonus Note (`T4-1 × T4-2`)

Notice that **`T4-1`** constrains the **classical** spectral measure $\pi_I(\xi) = W_7^{\otimes n}(\xi)|\widehat{1_I}(\xi)|^2/(M\vartheta_7^n)$ via the $k$-marginal positivity of $p_S$, whereas **`T4-2`** constrains the **non-commutative** vertex-projection algebra $X_v = \sum_{a=1}^k E_{a,v}$ via the Halmos angle gap $c(u,v)$. In any finite-$d$ synchronous quantum independent set on $C_7^{\boxtimes d}$, $X_v$ has `trace = k / 7^d` and positive spectral distribution $\widehat{\tau_X}(\xi) = \sum_v \tau(X_0 X_v) e^{-2\pi i \langle \xi, v\rangle/7} \ge 0$ — so **`T4-1`'s `Thm 15-1` identity holds verbatim for $\alpha_{qc}(C_7^{\boxtimes d})$**, while **`T4-2` enforces `X_u X_v = 0` or `||X_u X_v||^2 <= 1 - c(u,v)` on the spatial support of `a_X(v) = tau(X_0 X_v)`**, directly pinching the `IDel`-like flat tail of `a_X` inside the $B_0$-dispersion window.
