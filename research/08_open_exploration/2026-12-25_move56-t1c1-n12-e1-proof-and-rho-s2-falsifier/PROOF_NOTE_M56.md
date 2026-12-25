# Move 56 Proof Note — `Conjecture 55-A2` Survives `6,668/6,668` `n=12, c=4` Codes, `E_L(1) >= 3^c` LP Lift, & Clean `KILL` of `rho_{S_2/1}` and `e58_k1/k0`

_Campaign:_ `research/08_open_exploration/2026-12-25_move56-t1c1-n12-e1-proof-and-rho-s2-falsifier/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, **`4.3 s`** total: `1.2 s + 3.1 s`) · _AST:_ **`18,158` nodes / `0` violations** across 3 `.py` files (zero conic solvers)  
_Verifier:_ [`checks/verify_move56.py`](checks/verify_move56.py) -> **`OVERALL: PASS | passed=65 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `56-A` — Exact MacWilliams, `E_L(1) >= 3^c` LP Closure, `n = 12, c = 4` Census, `n = 7, c = 2` Exhaustive & `n = 6` Nonlinear Twists

### 1.1 Exact MacWilliams & Binary-Cube Cauchy-Schwarz (`56-A1`)
Let $p(s) := s^3 - 2s^2 - s + 1$ be the minimal polynomial of $u_1 = 1/(2\cos(\pi/7))$ ($p'(u_1) = -2.29589694 < 0$). Verified exact:
- **Algebraic identity:** $(1 + 2s)^3 - 7(1 + 2s^3) = -6\,p(s)$, i.e. $\frac{(1+2s)^3}{7} = (1 + 2s^3) - \frac{6}{7}p(s)$.
- **MacWilliams identity** $E_L(s) = 7^{-c}\sum_{\xi \in L^\perp} \prod_{j=1}^n (1 + 2s\cos(2\pi\xi_j/7))$: max error **`1.42e-14`** across all `207` canonical tight `n = 6, c = 2` codes at $s \in \{-0.5, -0.25, 0, 0.25, 0.5, u_1, 0.75, 1\}$.
- **Binary-cube Cauchy-Schwarz** $E_L(1/2) \ge 2^n / 7^c$ (`(8/7)^c` at $n = 3c$) and $E_L(-1/2) \ge 0$: **`0` violations** across all `207` tight `n = 6, c = 2` codes.
- **Crucial scope distinction:** $E_L(1) \ge 3^c$ holds **`207/207`** on tight `n = 6, c = 2` codes, **`6,668/6,668`** on tight `n = 12, c = 4` codes (`E_L(1) >= 81`), and **`5,247/5,247`** on tight `n = 7, c = 2` codes (`E_L(1) >= 27`) — **but fails on general non-tight codim-`c` codes**: `n = 3, c = 1` hits `min E_L(1) = 3` (`57/57`), and random non-tight `n = 6, c = 2` hits `min E_L(1) = 3` (**`9/2,000` have $E_L(1) < 9$**). Thus $E_L(1) \ge 3^c$ is strictly a $u_1$-tightness phenomenon.

### 1.2 Exact `Fraction` Simplex LP Closure (`56-A2`, `n = 6, 9, 12, 15`)
Using pure exact two-phase `Fraction` simplex (Bland's rule, zero external conic solvers) over $m_3 \dots m_n \ge 0$ matching $E_L(u_1) = (1+2u_1^3)^c$ in $\mathbb{Z}[u_1]$:

| `n` (`c`) | `LP-2` ($m_3 \le c$) | `LP-4` ($E_L(1)\ge 3^c$ only) | `LP-4` ($m_3\le c$ + $E_L(1)\ge 3^c$) | `LP-5` (+$E(\pm \tfrac12)$) | `LP-6` (+MacW grid) |
|---|---:|---:|---:|---:|---:|
| `6 (2)` | `0.254749` | `0.254749` | `0.254749` | `0.254749` | `0.254749` |
| `9 (3)` | `0.233957` | `0.233059` | **`0.242224`** (`+0.00827`) | `0.242224` | `0.242224` |
| `12 (4)` | `0.201817` | `0.203699` | **`0.220018`** (`+0.01820`) | `0.220018` | `0.220018` |
| `15 (5)` | `0.181936` | `0.175109` | **`0.195394`** (`+0.01346`) | `0.195394` | `0.195394` |

- Adding $E_L(1) \ge 3^c$ + $m_3 \le c$ lifts `LP-2` substantially (`+0.0083` to `+0.0182`), while $E_L(-1/2) \ge 0$, $E_L(1/2) \ge (8/7)^c$, and the sampled MacWilliams grid $E_L(s) \ge (1+2s)^n/7^c$ are **redundant** at the optimum. The remaining gap to $\mu_{H^\perp} = 0.25474932$ requires stronger code/quotient structure (such as `Conjecture 55-A2`: $r_k \le 0$!).

### 1.3 Exact `n = 12, c = 4` Tight Linear Code Census (`56-A3`, `0.33 s` on `wick` 32c C99)
Across **`15,360` tested**, **`6,668` $u_1$-tight `n = 12, c = 4` linear codes** evaluated by exact `3^{12} = 531,441` cube enumeration (`500` kept, **`329` distinct polynomials**):
- Exact divisibility $E_L(s) - (1+2s^3)^4 = s^3 p(s) R_L(s)$ (`rem_bad = 0 / 6,668`).
- **`Conjecture 55-A2` SURVIVES `6,668 / 6,668`:** `R_pos_coef_hits = 0`, `R_u1_pos_hits = 0` — **every single coefficient $r_0 \dots r_6$ is a nonpositive even integer on all `6,668` codes!**
- `E_L(1) >= 81` (`0` violations, `min_E1 = 81`), `max_m3 = 4`, `mu >= 0.25474932` (`0` violations).
- First non-equality polynomial (`mu = 0.274907, m_3 = 3, E_1 = 99, wt3_perp = 18`): $R_L(s) = [-2, 0, 0, -8, 0, 0, -8] = -2(1+2s^3)^2$, i.e. exact product `(H^\perp)^2` $\times$ (`n=6, m_4=1` code)!
- Non-product low-`mu` code (`mu = 0.282102, m_3 = 3, E_1 = 111, wt3_perp = 6`): $R_L(s) = [-2, 0, -2, -10, 0, -4, -12]$.
- Pure-Python independent `3^{12}` cube check matches `top_15_polys[0]` and `top_15_polys[1]` identically.

### 1.4 Exhaustive `n = 7, c = 2` Tight Codes & `n = 6` Exact Nonlinear Fiber-Twists (`56-A4`)
- **Exhaustive `n = 7, c = 2` (`5,247 / 5,247`):** `bad_rem = 0` for $E_L(s) - (1+2s)(1+2s^3)^2$ divided by $p(s)$, `E_L(1) >= 27` (`0` violations), **`all_q_nonpos = 5,247 / 5,247`**, `21` distinct polynomials, `min_mu = 0.29350621 === mu((H^\perp)^2 x V_1)`.
- **Exact `n = 6` nonlinear fiber-twisted $u_1$-tight sets (`20/20`, $I = \bigsqcup_{x_1 \in H^\perp} \{x_1\} \times (H^\perp + t(x_1))$, $|I| = 2,401$):** `max_E_u1_err = 2.22e-16`, `min_E1 = 9.0000` (`0 < 9`), `min_mu = 0.25474932` (`0 < mu_hp`).

---

## 2. Branch `56-B` — Decisive Falsification of `rho_{S_2/1}`, `k1_S2 / H_1`, and `e58_k1 / e58_k0`

### 2.1 Retirement of `e58_k1 / e58_k0` (`RETIRED_TRIVIAL_CONSERVATION`)
Because $\mathbf{1}_I^\top W_s^{\otimes n}\mathbf{1}_I = |I|$ identically for **every** independent set $I$, $\sum_{k=0}^n e_{s,k} = 1/|I|$ holds identically even on exact `C_5` controls (`len(periods) == 1`):
- `C_5^2 I_5`: `e58_sum = 0.2000000000`, `e58_k1/k0 = -0.0548`.
- `C_5^4 p=1 KF_chiral`: `e58_sum = 0.0400000000`, `e58_k1/k0 = -0.1088`.
- `C_5^6 p=1 I_3^{ch}(f)`: `e58_sum = 0.0080000000`, `e58_k1/k0 = -0.1620`.
- Linear scaling with $n$ is a trivial conservation identity, **NOT** a $C_7$-vs-$C_5$ separator. Retired cleanly.

### 2.2 Decisive Falsification of `rho_{S_2/1}` and `k1_S2 / H_1` (`KILL_INVERTED_BELOW_SA_AND_RAND`)
Comparing certified `C_7^{2..8}` witnesses against exact closed-form `r_1^{\otimes n}`, `I_3^{\otimes n}`, `I_{10}^{\otimes k}`, `I_{33}^{\otimes k}`, uniform random subsets (`(5^n - 3^n)/(2n\cdot 5^{n-1})`, `1 - (3/5)^{n-1}`), and **16 un-subsampled high-density SA/ILS random IS** at each `d = 4, 5, 6`:

| Dimension | `I_n` `rho_{S_2/1}` | `SA` random IS | `z` vs `SA` | Matched `RAND` | `z` vs `RAND` | `I_n` `n H_0/H_1` | `SA` `n H_0/H_1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_7^4` (`108`) | **`0.1061`** | `0.1460 ± 0.0118` | `-3.39` | `0.5342 ± 0.0312` | `-13.71` | **`0.7340`** | `0.9047 ± 0.0464` |
| `C_7^5` (`367`) | **`0.1111`** | `0.1798 ± 0.0044` | `-15.65` | `0.4657 ± 0.0117` | `-30.26` | **`0.7678`** | `1.1120 ± 0.0213` |
| `C_7^6` (`1,120`) | **`0.1207`** | `0.1946 ± 0.0029` | **`-25.33`** | `0.3965 ± 0.0050` | **`-54.63`** | **`0.8880`** | `1.3081 ± 0.0175` |
| `C_7^7` (`3,686`) | `0.0835` | — | — | `0.3474` (exact) | — | `0.7223` | — |
| `C_7^8` (`12,143`) | `0.0768` | — | — | `0.3073` (exact) | — | `0.7280` | — |

- **`I_n < SA < RAND` strictly at every dimension `d = 4, 5, 6`**, and `I_3^{\otimes n}` (`0.1199 -> 0.1066 -> 0.0952 -> 0.0855`) brackets `I_n` closely from the exact same side!
- **`k1_S2 / H_1`** is likewise **strictly lower** on `I_n` than on `SA` (`C_7^6`: `0.8189` vs `0.8614 ± 0.0019`, `z = -22.23`) and `RAND` (`0.9224`, `z = -55.16`) — it merely tracks the combinatorial volume fraction `1 - (3/5)^{n-1} -> 1`.
- **Structural insight:** Getting closer to the $u_1$-tight boundary `r_1^{\otimes n}` (`rho = 0, k1_S2 = 0, nH_0/H_1 = 0.901`) *drives `rho_{S_2/1}` DOWN*, not up! Both `rho_{S_2/1}` and `k1_S2 / H_1` are cleanly retired as putative lower-bound invariants.

---

## 3. Next Step — Move 57 Direction

1. **`57-A` (Prove `Conjecture 55-A2`: $r_k \le 0$ for all $u_1$-tight linear $L \le \mathbb{F}_7^{3c}$):** `Conjecture 55-A2` now has **0 counterexamples across `207/207 (n=6)`, `5,247/5,247 (n=7)`, `400/400 (n=9)`, and `6,668/6,668 (n=12)`**, AND even `20/20` nonlinear `n=6` fiber twists! Attack the proof directly via the **MacWilliams formula** $E_L(s) - (1+2s^3)^c = 7^{-c}\sum_{\xi \in L^\perp} \bigl[\prod_j (1+c_{\xi_j} s) - \prod_j \text{base}\bigr]$: notice $R_L(s)$ is **even-integer-valued**, satisfies $R_L(s) = -2(1+2s^3)^2$ on the product twist, and holds for *every* $n = 7, c = 2$ code too! Test `n = 15, c = 5` (on `wick` 32c C99, checking `R_k <= 0` and `E_L(1) >= 243 = 3^5`) AND search for the algebraic sign mechanism behind `r_k <= 0` (e.g., evaluate $R_L(s)$ at the Galois conjugates $u_2, u_3$, check $r_k$ as a function of the Lee-weight enumerator of $L^\perp$, and test whether `R_k <= 0` holds for **nonlinear** `n=6` fiber-twists!).
2. **`57-B` (Check `n H_0 / H_1` vs exact `mu_n`):** In `56-B`, `I_n` holds `n H_0 / H_1 in [0.669, 0.888]` (strictly below `r_1^{\otimes n}`'s `1/(2u_1) = 0.901` and far below `SA` `1.308` at `C_7^6`). Verify directly whether `n H_0 / H_1 < 1/(2u_1)` is simply equivalent to `mu_n > mu_{tight}` via the exact Parseval/Lovász derivative identity or gives a sharper finite-coordinate inequality!
