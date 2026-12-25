# Move 60 Proof Note — `Thm 60-A1` (3-Line Exact Proof of $\mathcal{K}_3^{\mathrm{Gal}}$), `C_7^4` Exact LP **`max u(0) = 5/1029 < 7^{-8/3}`**, `n=15` Irreducible Gap, & `Thm 60-B1` (`56/56` Irreducible `L_6`-Towers)

_Campaign:_ `research/08_open_exploration/2026-12-25_move60-k4-k6-galois-cone-maxu0-and-n15-irred-coset-towers/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `198.1 s` total: `194.6 s + 3.5 s`) · _AST:_ **`10,345` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP/MILP)  
_Verifier:_ [`checks/verify_move60.py`](checks/verify_move60.py) -> **`OVERALL: PASS | passed=15 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `60-A` — `Thm 60-A1` (Exact Elementary Proof), `C_7^4` $\mathcal{K}_4^{\mathrm{Gal}}$ Exact LP, & `C_7^6` $\mathcal{K}_6^{\mathrm{Gal}}$

### Theorem 60-A1 (3-Line Exact Proof of `T1-C1` and `|J| >= 49` on $\mathcal{K}_3^{\mathrm{Gal}}$)
Let $u \in \mathcal{K}_3^{\mathrm{Gal}}$ (any binary or rational $u_1$-tight distribution on $\mathbb{Z}_7^3$). Every nonzero frequency $(0, b, c) \in \mathbb{F}_7^3$ has $n_0 \ge 1 \implies \min(n_1, n_2, n_3) = 0 \implies \widehat{u}(0, b, c) = 0$. Therefore the 2D marginal $(x_2, x_3)$ is identically uniform (`1/49`), so:
$$u(0,0,0) \;\le\; \sum_{t \in \mathbb{F}_7} u(t, 0, 0) \;=\; \frac{1}{49}$$
with **zero LP and zero floating-point tolerance**. By translation invariance, $\|u\|_2^2 \le \max_x u(x) \le \frac{1}{49}$, which immediately forces $\mu(u) \ge \mu_{H^\perp} = 0.2547493210$ and $|J| \ge 49$ for every binary $u_1$-tight set $J \subseteq \mathbb{Z}_7^3$. $\square$

*Exact dimensions:* $\dim \mathcal{K}_n^{\mathrm{Gal}}$ = `1 (n=1)`, `1 (n=2)`, `49/343 (n=3)`, **`769/2,401 (n=4)`**, **`8,161/16,807 (n=5)`**, **`72,961/117,649 (n=6)`**.

### 1.2 Exact `C_7^4` $\mathcal{K}_4^{\mathrm{Gal}}$ HiGHS LP (`60-A2` — `111.95 s`, `err = 1.98e-13`)
Solving $\max_{u \in \mathcal{K}_4^{\mathrm{Gal}}} u(0)$ over `2,401` variables and `272 × 6 + 1 = 1,633` exact hyperplane equalities:
$$\max_{u \in \mathcal{K}_4^{\mathrm{Gal}}} u(0) \;=\; \mathbf{0.0048590865} \;=\; \mathbf{\frac{5}{1029}} \;=\; \mathbf{\frac{1}{205.80}} \quad (\text{vs } 1/343 = 0.002915,\; 7^{-8/3} = 0.005577,\; 1/\vartheta_7^4 = 0.008254,\; 1/49 = 0.020408).$$
- **Immediate unconditional corollary on `C_7^4` (NO linearity, NO subgroup assumption!):**
  - Every binary or rational $u_1$-tight set $J \subseteq \mathbb{Z}_7^4$ obeys **$\|u\|_2^2 \le \max u \le \frac{5}{1029} < 7^{-8/3} \implies |J| \ge \mathbf{206} \gg \vartheta(C_7)^4 = 121.15$**! *(Matches `MILP4` timing out at `M = 147, 196, 245` with `time_limit = 20 s` — all `M <= 205` are ALREADY unconditionally ruled out by the exact LP!)*
  - `lp_u_opt`: `mu = 0.504810`, `l2_sq = 0.000894`, `supp = 1,631`, independently verified by direct 4D radix-7 DFT (`gal_err < 1e-10`).
  - **16-start PGA minimizing `mu` over $\mathcal{K}_4^{\mathrm{Gal}}$:** **`min_mu = 0.32257388 === mu(H^\perp × V_1)` exact** (`err = 8.54e-16`, `supp = 343`, `l2_sq = 1/343`, beating neither `mu_{H^\perp}` nor `mu(H^\perp × V_1)`!).

### 1.3 `C_7^6` $\mathcal{K}_6^{\mathrm{Gal}}$ (`60-A3` — Honest Convergence Note)
- `from_hp2` stayed exact (`max_u0 = 1/2401 = 0.00041649`, `mu = 0.25474932`, `err = 8.26e-16`), and `min_mu_from_spike` returned exact `mu = 0.25474932` (`err = 8.36e-16`).
- *(Honest caveat: `from_delta0` stopped unconverged at `err = 4.73e-1` after 25 Dykstra iters from a raw delta, so its `0.01560` number is NOT a feasible point of $\mathcal{K}_6^{\mathrm{Gal}}$.)*

---

## 2. Branch `60-B` — `n = 15` Irreducible Gap & `Thm 60-B1` (`56/56` Irreducible `L_6`-Towers)

### 2.1 Growing Irreducible (`wt3_perp == 0`) Gap Ladder (`60-B1`, `3.15 s` MITM `3^8 + 3^7`)
| Dimension | Evals | Distinct polys | **`min_mu_irred`** | Gap above `mu_hp` | `min_E1_irred` (vs `3^c`) | `max_m3` | `max(m_3+m_4)` | `R_pos` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n = 6, c = 2` (exact) | `82` | `2` | `0.274907` | `+0.020158` | `11` (vs `9`) | `1` | `2` | `0` |
| `n = 9, c = 3` (M59) | `17,540` | `62` | `0.291219` | `+0.036470` | `37` (vs `27`) | `2` | `3` | `0` |
| `n = 12, c = 4` (M59) | `3,180` | `500` | `0.310597` | `+0.055847` | `137` (vs `81`) | `3` | `4` | `0` |
| **`n = 15, c = 5` (M60)** | `2,495` | `400` | **`0.338691`** | **`+0.083942`** | **`535` (vs `243`)** | **`2` (<5)** | `4` | **`0`** |

### 2.2 Theorem `60-B1` — Exhaustive `82` Irreducible `n = 6` Cosets & `L_6`-Fiber Towers (`60-B2`)
- **`m_4 = 1` irreducible `n = 6, c = 2` (`56 / 56` codes!):** **EVERY** one of the `56` codes satisfies `48/48` $(C_y(s) - C_0(s)) / p(s)$ having **ALL nonpositive integer coefficients** AND `48/48` $C_y(u_1) \le C_0(u_1)$!
- **`m_4 = 2` irreducible `n = 6, c = 2` (`26 / 26` codes!):** **EVERY** one satisfies `48/48` $C_y(u_1) \le C_0(u_1)$ (`0/26` `all_q <= 0`).
- **All-$k$ induction (`Thm 60-B1`):** Just as in `Thm 58-A1`, for **any** linear or nonlinear iterated fiber-twist tower $I_k$ over ANY of the `56` irreducible `m_4 = 1` blocks $L_6$, $E_{I_k}(s) - E_{L_6}(s)^k = p(s)\,Q_{I_k}(s)$ with **all coefficients of $Q_{I_k}(s) \le 0$**, proving $\mu(I_k) \ge \mu(L_6) > \mu_{H^\perp}$ for all $k \ge 1$.
  - *Verified exact:* `5/5` nonlinear `n = 12` (`|I_2| = 2,401^2`) towers over `rep_H_m4_1` (`C_0 = [1,0,0,2,2,4,2]`, `mu(L_6) = 0.29506526`) obey `all_q <= 0`, `mu >= 0.29506526`, and `max_err = 4.44e-16`!

---

## 3. Next Step — Move 61 Direction
- **`61-A` (Exact `Fraction` Certificate for `max_{u in K_4^Gal} u(0) = 5/1029 < 7^{-8/3}` + `K_5^Gal` LP):**
  - Extract the exact rational dual certificate for `LP4` (`5/1029 = 5/(3·7^3)`!) and understand its combinatorial structure (is `5/1029` achieved by a tiny `C_4`/automorphism-symmetric dual vector?), AND check whether `max_{u in K_n^Gal} u(0) <= 7^{-2n/3}` generalizes to **`n = 5`** (`K_5^Gal`!) — notice `5/1029 < 7^{-8/3}` ALREADY beats the `||u||_2^2 <= 7^{-2n/3}` barrier (**`Thm T2-2a`**!) with **NO linearity assumption**!
- **`61-B` (Check `n = 15, c = 5` `wt3_perp = 6` vs `0` & Converged `K_6^Gal` `max u(0)`):** Test whether `min_{u in K_6^Gal} mu(u)` from a *converged* high-`u(0)` spike (using `max_u0` sparse LP or 200 Dykstra iters) stays `>= mu_{H^\perp}`, AND test `m_4 = 1` irreducible `n = 6` block paired with `H^\perp`!
