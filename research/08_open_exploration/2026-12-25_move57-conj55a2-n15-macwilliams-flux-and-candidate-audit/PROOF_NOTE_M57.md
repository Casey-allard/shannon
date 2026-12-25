# Move 57 Proof Note — `Thm 57-A1` Line Formula, `Conjecture 55-A2` Survives `6,137/6,137` `n=15, c=5` Codes & `20/20` NL Twists, Flux Balance Identity, & 5-Number Audit

_Campaign:_ `research/08_open_exploration/2026-12-25_move57-conj55a2-n15-macwilliams-flux-and-candidate-audit/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, **`2.8 s`** total: `0.7 s + 2.1 s`) · _AST:_ **`15,921` nodes / `0` violations** across 3 `.py` files (zero conic solvers)  
_Verifier:_ [`checks/verify_move57.py`](checks/verify_move57.py) -> **`OVERALL: PASS | passed=38 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `57-A` — Exact Projective-Line MacWilliams Formula, `r_k <= 0` LP Closure, `n = 15, c = 5` Census, & `n = 6` Nonlinear Quotients

### 1.1 Exact Projective-Line MacWilliams Formula (`Thm 57-A1`)
For any $u_1$-tight linear code $L = \ker(H) \le \mathbb{F}_7^{3c}$ of codimension $c$, let $p(s) = s^3 - 2s^2 - s + 1$ and $c_k = 2\cos(2\pi k/7)$. For each projective line $[\xi] \in \mathbb{P}(L^\perp)$ (unique representative with leading nonzero entry `1`), set $m(\xi) = \min(n_1, n_2, n_3) \ge 1$ and $G_\xi(s) = \frac{1}{3}\sum_{\text{cyc}(a,b,d) = (n_1-m, n_2-m, n_3-m)} (1+c_1 s)^a(1+c_2 s)^b(1+c_3 s)^d$. Using $(1+2s)^3 = 7(1+2s^3) - 6p(s)$:
$$s^3 R_L(s) \;=\; \frac{1}{7^c}\!\left[6\sum_{[\xi] \in \mathbb{P}(L^\perp)} (1+2s)^{n_0(\xi)}\,p(s)^{m(\xi)-1}\,G_\xi(s) \;-\; \sum_{k=1}^c \binom{c}{k} 6^k (1+2s)^{3(c-k)} p(s)^{k-1}\right].$$
At $s = u_1$ ($p(u_1) = 0$), every $m \ge 2$ and $k \ge 2$ term collapses:
$$u_1^3 R_L(u_1) \;=\; \frac{6}{7^c}\!\left[\sum_{[\xi]:\,m(\xi)=1} (1+2u_1)^{n_0(\xi)}\,G_\xi(u_1) \;-\; c\,(1+2u_1)^{3(c-1)}\right].$$
- *Verified exact:* `207/207` canonical `n=6, c=2` tight codes across $s \in \{-0.5, 0, 0.25, 0.5, u_1, 0.75, 1, u_2, u_3\}$, **`max_err = 1.07e-14`**.

### 1.2 Exact `Fraction` Simplex LP Closure with `r_k <= 0` Cuts (`57-A2`)
Writing $E_L(s) - (1+2s^3)^c = s^3 p(s) R_L(s)$ yields exact bottom-up linear forms `r_0 = 2(m_3 - c)`, `r_1 = 2(m_3 + m_4 - c)`, `r_2 = 2(3m_3 + m_4 + m_5 - 3c)`, etc.:

| `n` (`c`) | `R_0<=0` | `R_0..R_1<=0` | `R_0..R_2<=0` | `R_0..R_1+E_1` | `R_0..R_2+E_1` | `R_all<=0` | Prefix `j*` closing `mu_hp` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `6 (2)` | **`0.254749`** | `0.254749` | `0.254749` | `0.254749` | `0.254749` | `0.254749` | **`0`** |
| `9 (3)` | `0.233957` | **`0.254749`** | `0.254749` | `0.254749` | `0.254749` | `0.254749` | **`1`** ($m_3+m_4\le 3$) |
| `12 (4)` | `0.201817` | `0.232753` | `0.249265` | `0.239142` | `0.249776` | `0.254749` | **`4`** |
| `15 (5)` | `0.181936` | `0.217787` | `0.236652` | `0.220323` | `0.238377` | `0.254749` | **`7`** |

### 1.3 Exact `n = 15, c = 5` Tight Census (`57-A3`, Meet-in-the-Middle `3^8 + 3^7`, `0.21 s`)
Mandatory brute-force `3^{15} = 14,348,907` vs MITM self-check passed with **`diff = 0`** on both `(H^\perp)^5` and a non-product twist (independently confirmed in pure Python on `top_15_polys[0,1]`).
- **`12,800` tested, `6,137` tight codes evaluated, `500` kept, `416` distinct polynomials.**
- `rem_bad = 0`, **`R_pos_coef = 0 / 6,137`**, **`R_u1_pos = 0 / 6,137`**, **`R_u2_pos = 0 / 6,137`**, `R_u3_pos = 1,740 / 6,137` ($u_3 = -0.8019 < 0$).
- `E_1 < 243: 0`, `mu < mu_hp: 0`, **`max_m3 = 5`**, **`max(m_3 + m_4) = 5`**, `min_E1 = 243`, `min_mu = 0.25474932`.
- Cumulative `Conjecture 55-A2` ($r_k \le 0$ even integers) status: **`0` counterexamples across `207 (n=6) + 5,247 (n=7) + 400 (n=9) + 6,668 (n=12) + 6,137 (n=15) = 18,659` tight linear codes!**
- First non-equality polynomial (`mu = 0.270876, m_3 = 4, m_4 = 1, E_1 = 297`): $R_L(s) = [-2, 0, 0, -12, 0, 0, -24, 0, 0, -16] = -2(1+2s^3)^3$ (exact product `(H^\perp)^3` $\times$ `(n=6, m_4=1)`!).

### 1.4 `n = 6` Exact Nonlinear Fiber-Twists (`57-A4`)
**`20/20`** exact nonlinear fiber-twisted $u_1$-tight sets (`M = 2,401`, exact `Fraction` denominator `49`) obey `bad_rem = 0` AND **`all_q_nonpos = 20/20`** (`max_q = 0.000000`). This strongly suggests `Conjecture 55-A2` reflects a deeper $u_1$-tight Fourier/positivity property beyond GF(7)-linearity!

---

## 2. Branch `57-B` — Exact $k=0 \leftrightarrow k=1$ Flux Balance Identity (`FLUX_EXACT_ATTENUATION_EXPLAINED`)

Differentiating $\mathbf{1}_I^\top W_s^{\otimes n}\mathbf{1}_I \equiv M$ at $s = u_1$ yields:
$$\underbrace{\sum_{n_{\mathrm{neg}}(\xi)=0} q_I(\xi)\Lambda_{u_1}(\xi)\sum_{j=1}^n \frac{c_{\xi_j}}{1+c_{\xi_j}u_1}}_{\mathrm{LHS}_0} \;=\; \underbrace{\frac{1}{u_1}\sum_{n_{\mathrm{neg}}(\xi)=1} q_I(\xi)\Lambda_{u_1}^{(n-1)}(\xi_{\mathrm{rest}})}_{\mathrm{RHS}_1},$$
so $n H_0 / H_1 \equiv \mathrm{avg\_wt}_1 / (u_1 \cdot \mathrm{avg\_deriv}_0)$ identically. Verified **`max_flux_rel_err <= 1.85e-15`** across all `C_7^{2..8}`, `I_10^3`, `I_33^2`, `SA` random IS (`d=4..6`), and exact `C_5` controls (`len(periods) == 1`: `avg_deriv_0 === 2.0000` identically; `avg_wt_1` decays `0.6180 -> 0.4446 -> 0.3071`).
- On `C_7^{2..8}`, `avg_d0` drops `1.539 -> 0.335` (**`z = +6.23, +19.25, +58.64` above `SA`** — reflecting lower `S_2` mass: `LHS_S2 = +0.050` vs `SA = +0.156` at `C_7^6`), while `avg_w1` drops faster (`0.690 -> 0.135 < 1.0`), explaining why `n H_0 / H_1 in [0.669, 0.888]` sits below `r_1^{\otimes n}`'s `1/(2u_1) = 0.901`. Cleanly closed as `FLUX_EXACT_ATTENUATION_EXPLAINED`.

---

## 3. Branch `57-C` — Exact Audit of User's 5 Candidate Numbers

Corridor: `3.258840066218` (Lean 4) $\le$ `3.258840754746` (`C23 d=700`) $\le \Theta(C_7) \le$ `3.317667207394` ($\vartheta(C_7)$).

| Candidate | Value (`12` dec) | Status | `7 / v` (vs `vt_bar = 2.109916`) | `H^\perp` `s_0` (vs `u_1 = 0.554958`) | Algebraic Status |
|---|---:|---|---:|---:|---|
| `146097^(1/10)` | `3.284461154495` | `IN_CORRIDOR` | `2.131248` (`+0.02133`) | `0.576369` (`+0.02141`) | `146097 = 3^3·7·773`; deg 10 over $\mathbb{Q}$, not in $\mathbb{Q}(\cos\tfrac{\pi}{7})$ |
| `23/7` | `3.285714285714` | `IN_CORRIDOR` | `2.130435` (`+0.02052`) | `0.575574` (`+0.02062`) | Rational (`3 + 2/7`, deg 1) |
| `160/49` | `3.265306122449` | `IN_CORRIDOR` | `2.143750` (`+0.03383`) | `0.588398` (`+0.03344`) | Rational (`2^5·5 / 7^2`, deg 1) |
| `343/104` | `3.298076923077` | `IN_CORRIDOR` | `2.122449` (`+0.01253`) | `0.567681` (`+0.01272`) | Rational (`7^3 / (2^3·13)`, deg 1) |
| `(28 + 2/7)^(1/3)` | `3.046882572537` | **`BELOW_LB`** | `2.297430` (`+0.18751`) | `0.715414` (`+0.16046`) | `(198/7)^(1/3)`; pure cubic, **ruled out** below $\sqrt{10}=3.1623$ & `3.2588` |

*Honest assessment:* 4 of 5 sit numerically inside `[3.258841, 3.317667]`, but none has a known graph-theoretic mechanism tying it to $\Theta(C_7)$; `(28 + 2/7)^{1/3}` is unconditionally refuted.

---

## 4. Next Step — Move 58 Direction
- **`58-A` (Direct Proof Attack on `Conjecture 55-A2` / `m_3 + m_4 <= c`):** `m_3 + m_4 <= c` (`r_1 <= 0`) alone closes `n = 9` completely (`j* = 1`) and holds `18,659/18,659` across `n=6..15` linear codes + `20/20` nonlinear `n=6` fiber-twists! Notice `m_3 + m_4` counts weight-3 **plus** weight-4 vectors in $L \cap \{-1,0,1\}^{3c}$! Attack a direct combinatorial/MacWilliams proof of `m_3 + m_4 <= c` (and test whether `q_k <= 0` holds for general *non-fiber-twisted* $u_1$-tight measures on `C_7^6`, plus `n = 18, c = 6` on `wick` 32c MITM!).
- **`58-B` (Check `n = 6` `avg_d0` & `Q_H`-class bridge):** Since `C_7^{4..6}` show `avg_d0` massively above `SA` (`z = +6.23, +19.25, +58.64`), check analytically whether `H_0(I_n)` + `avg_d0` gives a clean finite-`n` contradiction target alongside `T1-C1`.
