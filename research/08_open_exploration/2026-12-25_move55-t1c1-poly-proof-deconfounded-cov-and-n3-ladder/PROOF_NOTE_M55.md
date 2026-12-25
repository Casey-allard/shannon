# Move 55 Proof Note — Theorem `55-A1` (`T1-C1` at `n=6`), `n=9` Nonpositive `R_k` Discovery, `Cov(Y_Lov)` Kill, and `N_3`-Ladder Band

_Campaign:_ `research/08_open_exploration/2026-12-25_move55-t1c1-poly-proof-deconfounded-cov-and-n3-ladder/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, **`3.4 s`** total: `0.4 s + 3.0 s`) · _AST:_ **`11,436` nodes / `0` violations** (zero conic solvers)  
_Verifier:_ [`checks/verify_move55.py`](checks/verify_move55.py) -> **`OVERALL: PASS | passed=31 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `55-A` — **PROVED** Theorem `55-A1` (`T1-C1` at $n = 6, c = 2$) & Exact `n = 9, c = 3` Quotient Discovery

### Theorem 55-A1 (Unconditional 4-Line Proof of `T1-C1` at $n = 6, c = 2$)
Let $p(s) := s^3 - 2s^2 - s + 1$ be the minimal polynomial of $u_1 = \frac{1}{2\cos(\pi/7)}$ over $\mathbb{Q}$, noting $p(u_1) = 0$ and $p'(u_1) = 3u_1^2 - 4u_1 - 1 = -2.29589694 < 0$.  
For **every** $u_1$-face-tight linear subspace $L \le \mathbb{F}_7^6$ of codimension $c = 2$:
1. By `Thm 54-A1`, $m_1(L) = m_2(L) = 0$ and $E_L(u_1) = (1 + 2u_1^3)^2$, so $E_L(s) - (1 + 2s^3)^2 \in 2s^3\mathbb{Z}[s]$ has degree $\le 6$ and vanishes at $u_1$.
2. Therefore $p(s)$ divides $(E_L(s) - (1 + 2s^3)^2)/(2s^3)$ in $\mathbb{Z}[s]$; comparing degree $3$ and constant terms forces:
   $$E_L(s) - (1 + 2s^3)^2 \;=\; -2\,t\,s^3\,p(s), \qquad t := m_4(L) \in \mathbb{Z}_{\ge 0}.$$
3. Differentiating at $s = u_1$ gives $E_L'(u_1) - \frac{d}{ds}(1+2s^3)^2\big|_{u_1} = -2t\,u_1^3\,p'(u_1) = +2t\,u_1^3\,(2.29589694) \ge 0$, so:
   $$\bar{\mu}_6(u_1^6; u_L) \;=\; \mu_{H^\perp} + \frac{2t\,u_1^4\,(-p'(u_1))}{6\,(1 + 2u_1^3)^2} \;\ge\; \mu_{H^\perp} = 0.2547493210,$$
   with equality iff $m_4(L) = 0$ (i.e. $E_L(s) = (1 + 2s^3)^2$). $\square$

*Verified exact:* `207/207` canonical `codim=2, n=6` tight codes have remainder `0` and exact counts **`t = m_4` in `{0: 17, 1: 164, 2: 26}`** (and `LP-1` confirms `min_mu = 0.25474932` uniquely from $m_w \ge 0$ alone!).

### Exact $\mathbb{Z}[u_1]$ Polytope Wall (`n >= 9`) vs Real-Code `R_k <= 0` Discovery
Enumerating ALL extreme points of `LP-1` ($m_1=m_2=0, m_w \ge 0$), `LP-2` (adding $m_3 \le c$), and `LP-3` ($m_3 = c$):
- **`n = 6, c = 2`:** `LP-1 = LP-2 = LP-3 = 0.25474932` (**suffices**).
- **`n = 9, c = 3`:** `LP-1 = 0.23305892 (-0.021690)`, **`LP-2(m_3<=3) = 0.23395720 (-0.020792)`** at the non-code fractional point `m_3=3, m_4=1.5, m_8=4.5, m_9=2.5`!
- **`n = 12, c = 4`:** `LP-1 = 0.19186569`, `LP-2 = 0.20181671`. **`n = 15, c = 5`:** `LP-1 = 0.16642990`, `LP-2 = 0.18193637`.

**YET across ALL `400/400` real tight `n = 9, c = 3` linear codes (`35` distinct polynomials, `max_m3 = 3`):**
$$E_L(s) - (1 + 2s^3)^3 \;=\; s^3\,p(s)\,R_L(s) \qquad\text{has }\mathbf{r_k \le 0\text{ (even integer) for ALL }k = 0,1,2,3\text{ on }400/400\text{ codes!}}$$
- `R_u1 <= 0`: **`400/400`** · `all_R_coef <= 0`: **`400/400`** · `min_mu = 0.25474932` (`m3=3, wt3p=6, R=[0,0,0,0]`, proving `n = 9` also has non-product equality achievers!).
- **Open Move 56 Target (`Conjecture 55-A2`):** Prove $R_k \le 0$ for all $k$ (or $R_L(u_1) \le 0$) for every $u_1$-tight linear $L \le \mathbb{F}_7^{3c}$!

---

## 2. Branch `55-B` — Deconfounded Un-Subsampled `Cov(Y_Lov)` (**CLEAN `KILL`**)

Eliminating deletion bias completely using our 32c C99 conflict-count SA/ILS grower and product sets:
- **`BEST C7^4 I_108`:** `c1 = +0.5812` vs `SA (M=[95,98], mean=96.3)`: `+0.5913 ± 0.0155` (**`z = -0.65`**) vs `I_10^2 (100)`: `+0.7357`.
- **`BEST C7^5 I_367` (our tightest finite-$n$ witness, $\mu_5 = 0.9131$!):** `c1 = +0.5846` vs `SA TOP (M=283.5)`: `+0.6074 ± 0.0071` (**`z_top = -3.20`** — *lower* than random SA!) vs `I_10 × I_33 (330)`: `+0.7547`.
- **`BEST C7^6 I_1120`:** `c1 = +0.6554` (between `SA TOP M=847.9: +0.6205` and **`PROD I_33^2 (1,089): +0.7603`**, **`I_10^3 (1,000): +0.8104`**!).
- **`BEST C7^7 I_3686`:** `c1 = +0.7976, c2 = +0.5386` vs **`PROD I_10 × I_367 (3,670): +0.8085, +0.5682`**.
- **`BEST C7^8 I_12143`:** `c1 = +0.7868, c2 = +0.5152` vs **`PROD I_33 × I_367 (12,111): +0.7941, +0.5461`**.
- **Verdict:** **CLEAN `KILL` — Retire `Cov(Y_Lov)`!** Move 53/54's `C_7^{6..8}` jump was a pure product-factor signature (since `I_3686` and `I_12143` extend `I_10 × I_367` and `I_33 × I_367`), and `I_367` sits *below* un-subsampled SA random IS.

---

## 3. Branch `55-C` — Exact $N_{\mathrm{neg}}(\xi) = 0..n$ Fourier Ladder (**NEW INVARIANT BAND!**)

- **Exact `C_5` controls (`I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`, `len(periods)==1`):** `k0_S_1 + k0_S_2 <= 1.52e-32`, **`rho_{0/1} === 0.0000` identically**.
- **`C_5^{3,5}` defects:** `rho_{0/1}` decays cleanly `0.0314 -> 0.0131`.
- **Every `C_7^{2..8}` (all 3 `I_10` orbits + `I_10^3` + `I_33^2`):** Even as `H_0` drops **`19×`** (`0.2715 -> 0.0141`) and `S_1` collapses **`81×`** (`0.00810 -> 0.00010`), **`rho_{S_2/1} := q_I(S_2) / H_1(I)` stays remarkably locked in `[0.0703, 0.1267]`:**
  - `C_7^2`: `0.0769–0.1267` · `C_7^3`: `0.0874` · `C_7^4`: `0.1061` · `C_7^5`: `0.1111` · `C_7^6`: `0.1207` · `C_7^7`: `0.0835` · `C_7^8`: `0.0768` · `I_10^3`: `0.0705` · `I_33^2`: `0.0703`.
- **Exact linear active-step $W_{0.58^n}$ ratio `e58_k1 / e58_k0`:** `-0.0428 (d=2) -> -0.0632 (d=3) -> -0.0837 (d=4) -> -0.1048 (d=5) -> -0.1221 (d=6) -> -0.1464 (d=7) -> -0.1675 (d=8)` (**slope `-0.0208` per coordinate!**).

---

## 4. Next Step — Move 56 Direction

1. **`56-A` (Test & Prove `Conjecture 55-A2`: $R_k \le 0$ for all $u_1$-tight linear $L \le \mathbb{F}_7^{3c}$):** Check `n = 12, c = 4` tight linear codes (and exact algebraic origin of $R_k \le 0$ even integers — note $E_L(s) - (1+2s^3)^c$ vanishes at all 3 conjugates of $u_1$? Check $s = u_2, u_3$ and $s = -1/2$!) + check `n = 6` `E_L(s)` on `C_7^6`'s **non-linear** sets (`I_1120`, `I_33^2`).
2. **`56-B` (Explain the `rho_{S_2/1} in [0.07, 0.13]` invariant band & `e58_k1 / e58_k0 = -0.0208·n` law!):** Test `rho_{S_2/1}` and `e58_k1 / e58_k0` on **un-subsampled `SA` random IS (`C_7^{4..6}`)** vs `I_n` vs `C_5` defects, and test analytically whether **`rho_{S_2/1}(I_n) >= c > 0`** is forced by binary integrality + `T2-SLICE-m` (`0.09058` slice floor!) while staying `0` on `p = 1 KF_chiral / I_3^{ch}(f)` — and check the exact relation between **`e58_k1 / e58_k0`** and `M-T4-1a-BIN`!
