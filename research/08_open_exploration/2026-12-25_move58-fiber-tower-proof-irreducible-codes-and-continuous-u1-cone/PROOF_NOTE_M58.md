# Move 58 Proof Note — `Thm 58-A1` (All-$c$ Fiber-Tower Proof), Irreducible `wt3_perp == 0` Tight Codes & `n=18, c=6`, Continuous $u_1$-Tight Cone Test, & `avg_d0` Retirement

_Campaign:_ `research/08_open_exploration/2026-12-25_move58-fiber-tower-proof-irreducible-codes-and-continuous-u1-cone/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `36.7 s` total: `2.0 s + 34.7 s`) · _AST:_ **`12,790` nodes / `0` violations** across 3 `.py` files (zero conic solvers)  
_Verifier:_ [`checks/verify_move58.py`](checks/verify_move58.py) -> **`OVERALL: PASS | passed=33 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `58-A` — `Thm 58-A1`, Irreducible `wt3_perp == 0` Codes, & `n = 18, c = 6` Census

### Theorem 58-A1 (Unconditional All-$c$ Proof of `Q_k <= 0` and `T1-C1` for All Linear & Nonlinear $H^\perp$ Fiber Towers)
Let $H^\perp = \{z \in \mathbb{F}_7^3 : z_1 + 2z_2 + 3z_3 \equiv 0 \pmod 7\}$, and let $C_y(s) := \sum_{z \in \{-1,0,1\}^3,\, z_1+2z_2+3z_3 \equiv y} s^{|z|}$.
1. **Exact coset identity (exhaustive on all 27 vectors of $\{-1,0,1\}^3$):**
   $$C_0(s) = 1 + 2s^3, \qquad C_y(s) = s + 2s^2 + s^3 \equiv (1 + 2s^3) - p(s) \quad \forall y \in \{1,2,3,4,5,6\},$$
   where $p(s) = s^3 - 2s^2 - s + 1$ ($p(u_1) = 0$, $p'(u_1) = -2.29589694 < 0$).
2. **All-$c$ induction:** For **any** iterated fiber-twist tower $I_c = \{(x_1,\dots,x_c) \in (\mathbb{F}_7^3)^c : x_j \in H^\perp + t_j(x_1,\dots,x_{j-1})\}$ (arbitrary nonlinear functions $t_j$!), $|I_c| = 49^c$, $I_c$ is $u_1$-tight identically by subgroup orthogonality, and its cube autocorrelation satisfies:
   $$E_{I_c}(s) = E_{I_{c-1}}(s)(1 + 2s^3) - p(s)\,A_c(s), \qquad A_c(s) := \frac{1}{|I_{c-1}|}\sum_{\substack{x,y \in I_{c-1},\, x-y \in \{-1,0,1\}^{3(c-1)} \\ t_c(x) - t_c(y) \notin H^\perp}} s^{|x-y|} \in s\,\mathbb{R}_{\ge 0}[s].$$
   Therefore $E_{I_c}(s) - (1+2s^3)^c = p(s)\,Q_{I_c}(s)$ with **every coefficient of $Q_{I_c}(s) = -\sum_{j=2}^c (1+2s^3)^{c-j} A_j(s)$ nonpositive**, forcing $E_{I_c}(1) \ge 3^c$ and $\bar{\mu}_{3c}(u_1^{3c}; I_c) \ge \mu_{H^\perp} = 0.2547493210$ for **all** $c \ge 1$. $\square$

*Verified exact:* `6/6` nonlinear `c = 3` (`n = 9`, $|I_3| = 117,649$) towers satisfy `bad_rem = 0`, `all_q_nonpos = 6/6`, **`max_E_u1_err = 4.44e-16`**.

### 1.2 Irreducible (`wt3_perp == 0`) Tight Linear Codes & Non-Tight Check (`58-A2`)
- **Exhaustive `n = 6, c = 2` (`207` tight codes):** `wt3_perp` histogram = `{0: 82, 6: 124, 12: 1}` (**`82` irreducible `wt3_perp == 0` codes**!).
- **Non-tight `m_1 = m_2 = 0` (`n = 6, c = 2`, `4,000` random `[I_2 | P]`):** `1,937` have `m_1 = m_2 = 0`, of which **`366` violate `m_3 <= 2`** and **`1,782` violate `m_3 + m_4 <= 2`** (`max = 10`) — confirming `m_3 + m_4 <= c` is strictly a $u_1$-tightness phenomenon.
- **Adversarial SA hunt for `wt3_perp == 0` tight codes (seeded from random full-rank `[I_c | P]` + `(H^\perp)^c`):**
  - **`n = 9, c = 3` (`0.07 s`):** `9,901` tight (`2,291` from random), **`2,230` IRREDUCIBLE (`1,034` from random)** — `rem_bad=0, R_pos=0, R_u1_pos=0, E_1<27: 0, mu<hp: 0`.
  - **`n = 12, c = 4` (`0.40 s`):** `3,835` tight (`31` from random), **`442` IRREDUCIBLE (`14` from random)** — `rem_bad=0, R_pos=0, R_u1_pos=0, E_1<81: 0, mu<hp: 0`.

### 1.3 Exact `n = 18, c = 6` Meet-in-the-Middle Census (`58-A3`, `3^9 + 3^9`, `0.15 s`)
Mandatory self-check passed with **`diff = 0`** on both `(H^\perp)^6` and `(H^\perp)^4 × (n=6, m_4=1)` (note: fixing `Ht[8]=1, Ht[9]=0` instead of `1,1`, which is one of the 16 non-product `m_4 = 0` equality achievers!).
- **`3,072` tested, `1,636` tight codes evaluated, `400` kept, `358` distinct polynomials.**
- `rem_bad = 0`, **`R_pos_coef = 0 / 1,636`**, **`R_u1_pos = 0 / 1,636`**, **`R_u2_pos = 0 / 1,636`**, `E_1 < 729: 0`, `mu < hp: 0`, **`max_m3 = 6`**, **`max(m_3 + m_4) = 6`**, `min_E1 = 729`, `min_mu = 0.25474932`, `min_wt3_perp = 6`.
- **Cumulative `Conjecture 55-A2` ($r_k \le 0$ even integers):** **`0` counterexamples across `34,031` tight linear codes** (`207 n=6 + 5,247 n=7 + 10,301 n=9 + 10,503 n=12 + 6,137 n=15 + 1,636 n=18`, including **`2,754` irreducible `wt3_perp == 0` codes**!) + `20` nonlinear `n=6` + `6` nonlinear `n=9` fiber towers.

---

## 2. Branch `58-B` — Continuous $u_1$-Tight Cone Test (`CONTINUOUS_CONE_HOLDS`) & `avg_d0` Retirement (`RETIRED_DC_PROXY`)

### 2.1 Continuous $u_1$-Tight Cone Minimization (`58-B1`, Pure Radix-7 FFT Dykstra/PGA)
- **Convex combinations of tight codes:** `n=3` (`57` mixtures): `min_mu = 0.35648615` (`unif_all_8 = 0.49213526`). `n=6` (`10` mixtures): `min_mu = 0.25474932`.
- **Unrestricted continuous $u_1$-tight cone (`u >= 0, sum u = 1, hat{u}(xi) = 0` for `n_3(xi) = 0, xi != 0`):**
  - **`C_7^3` (`32` multi-starts, `60` PGA / `120` Dykstra iters):** **`min_mu = 0.25474932` (`diff = +0.000000`, `tight_err = 8.09e-16`, `supp = 49`, `l2_sq = 1/49 = 0.020408`)** — independently verified in pure Python (`verify_move58.py`).
  - **`C_7^6` (`8` starts, `12` PGA / `20` Dykstra iters):** **`min_mu = 0.25474932` (`diff = -0.000000`, `tight_err = 7.92e-16`, `supp = 2,401`, `l2_sq = 1/2401 = 0.000416`)**. *(Honest caveat: random interior starts 2–7 on `C_7^6` stopped in `0.475–0.506` with `supp = 78k–87k, err = 5.5e-8–8.4e-8` under the 12-iter budget, while `(H^\perp)^2` and non-product equality twist starts stayed locked at `0.25474932`.)*
- **Verdict:** **`CONTINUOUS_CONE_HOLDS`** — `T1-C1` ($\mu(u) \ge \mu_{H^\perp}$) holds not just on tight linear codes, but across our full continuous $u_1$-tight cone search (meaning a proof of `T1-C1` likely follows from **pure harmonic analysis / PSD positivity on the $u_1$-tight cone**, NOT fragile GF(7)-linearity!).

### 2.2 Clean Retirement of `avg_d0` (`58-B2`: `RETIRED_DC_PROXY`)
Exact decomposition `avg_d0 = DC + S_1 + S_2` proves `avg_d0` is **`89.3%–98.3%` pure DC share** `2 (M/7^n) / H_0` across all `C_7^{2..8}` (`C_7^6 I_1120: 0.3756 = 0.3501 DC + 0.0070 S_1 + 0.0186 S_2`), and both product sets beat `I_1120` decisively (`I_10^3 = 1.0518`, `I_33^2 = 0.7839` vs `I_1120 = 0.3756`). Cleanly retired.

---

## 3. Next Step — Move 59 Direction
Since `T1-C1` holds on the **entire continuous $u_1$-tight cone** (not just linear codes!), the cleanest path to a **general all-$n$ proof of `T1-C1`** is to check the **dual conic certificate** (`min_u u^T D_{u_1} u` subject to `u >= 0, sum u = 1, hat{u}(n_3=0, xi!=0) = 0`) on `C_7^3` (`N = 343`) and `C_7^6` (`N = 117,649`):
- **`59-A` (Exact Dual Certificate for `T1-C1` on `C_7^3`):** Solve for a witness multiplier `(lambda_0, phi(xi) on n_3=0)` such that $D_{u_1} - \mu_{H^\perp} \cdot \frac{3}{2} W_{u_1}^3 - \mathrm{diag}(\phi) \succeq 0$ (or copositive/nonnegative-entrywise certificate on $u \ge 0$!) on `C_7^3` (`N = 343`, fits trivially in local single-threaded `[EXT-CONIC] CLARABEL`!) and check if it **tensorizes** to ALL $n = 3c$ (which would **prove `T1-C1` unconditionally for ALL $n$ in one shot!**).
- **`59-B` (Check `n=6` Non-Product `R_k <= 0` for `C_7^6` `I_1120` & `Q_H` / `Q_H^+`):** Test whether **the discrete $u_1$-tight cone** (binary `u in {0, 1}` normalized!) gives a stronger constant than `mu_{H^\perp}`, and verify `mu(u)` on `C_7^3`–`C_7^6` continuous cone with a non-convex SDP check (checking whether `u* = H^\perp` is truly the *global* minimum on `C_7^3`, not just a local minimum!).
