# Move 62 Proof Note — Nonnegative Realizability (`u >= 0` in $\mathcal{K}_n^{\mathrm{Gal}}$) Separates From Both Continuous & Integer Autocorrelation (`C_7^{4,5,6}`)

_Campaign:_ `research/08_open_exploration/2026-12-25_move62-u-nonneg-realizability-and-lee-orbit-integrality-milp/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `186.75 s`: `63.96 s + 122.79 s`) · _AST:_ **`18,435` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP/MILP + C99 radix-5/radix-7 DFT + exact `fractions.Fraction`)  
_Verifier:_ [`checks/verify_move62.py`](checks/verify_move62.py) -> **`OVERALL: PASS | passed=27 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Headline Diagnostic Separation (What Actually Closes `Barrier 61-A2`)

Move 61 showed that the Galois-closed autocorrelation LP (`LP-B2(p)`) drops below $\mu_{H^\perp} = 0.254749$ at `n = 5` (`0.125840`) and `n = 6` (`0.169605`). Move 62 cleanly tested the two missing constraints side by side:

| Model | `C_7^4` `min_mu` | `C_7^5` `min_mu` | `C_7^6` `min_mu` | Closes $\ge \mu_{H^\perp}$? |
|---|---:|---:|---:|---|
| `LP-B2(p)` continuous (M61) | `0.322574` | `0.125840` | `0.169605` | **NO** |
| **Exact `49 \| M` integer $\mathbb{Z}[c_1]$ MILP (`62-B`)** | `0.322574` (`M=343`) | **`0.132247`** (`M=490`) | **`0.170231`** (`M=1666`) | **NO** |
| **Orbit-symmetric $u \in P_n^{\mathrm{sym}}$ (`62-A` P2)** | `0.514219` | `0.515675` | `0.513676` | **YES** (`n=3..10`) |
| **Full unrestricted $u \ge 0$ in $\mathcal{K}_n^{\mathrm{Gal}}$ (`62-A` P3)** | `0.322574` (M60) | **`0.363269`** (`=H^\perp\times V_2`) | **`0.254749`** (`=(H^\perp)^2`) | **YES** (`32/32, 16/16`) |

**Key takeaway:**
> **Integer autocorrelation constraints (`49 | M`, $C_\sigma \in 2\mathbb{Z}_{\ge 0}$, exact $\mathbb{Z}[c_1]$ $(a,b,d) = (0,0,0)$) do NOT eliminate the dip below $\mu_{H^\perp}$** (`C_7^5 M=490`: exact `OPTIMAL 0.132247`).  
> **Nonnegative realizability $u \ge 0$ in $\mathcal{K}_n^{\mathrm{Gal}}$ DOES eliminate it at both `n = 5` (`0.36326861 === mu(H^\perp x V_2)`) and `n = 6` (`0.25474932 === mu((H^\perp)^2)`)!**

---

## 2. Branch `62-A` — Nonnegative Realizability (`m62a_u_nonneg_realizability_wick.py`, `63.96 s`)

### 2.1 Part 1 — `LP-B2` Extremizers Fail Symmetric Square-Root Nonnegativity
Expanding Move 61's `LP-B2` optimal orbit-constant autocorrelation $p^*_n$ on $\mathbb{Z}_7^n$ and taking $f^*_n = \mathcal{F}^{-1}\bigl(\sqrt{\max(0, \widehat{p}^*_n)}\bigr)$:
- **`C_7^5` (`N = 16,807`):** `dft_max_bad = 7.1e-16`, `dft_mu = 0.125840`, **`min_f = -2.020e-3`, `neg_mass = 0.9735`, `frac_neg = 30.88%`**.
- **`C_7^6` (`N = 117,649`):** `dft_max_bad = 3.2e-13`, `dft_mu = 0.169605`, **`min_f = -2.922e-4`, `neg_mass = 2.3924`, `frac_neg = 55.63%`**.

### 2.2 Part 2 — Exact Concave-QP Frank-Wolfe on $P_n^{\mathrm{sym}} \subset \mathcal{K}_n^{\mathrm{Gal}}$
- **`C_7^{3..10}` (`64` starts each, `gal_err <= 2.2e-13`):**
  `n=3: 0.492135 · n=4: 0.514219 · n=5: 0.515675 · n=6: 0.513676 · n=7: 0.514518 · n=8: 0.516572 · n=9: 0.518182 · n=10: 0.518054` — ALL nearly $2\times$ above $\mu_{H^\perp}$!
- **`C_5^{2..8}`:** `0.276393, 0.491366, 0.460655, 0.507203, 0.497508, 0.517233, 0.513302` (confirms orbit-averaging $u$ destroys `mu = 0` on `I_5`, making full unrestricted Part 3 essential).

### 2.3 Part 3 — Full Unrestricted Multi-Start PGD + Dykstra on $\mathcal{K}_n^{\mathrm{Gal}}$
- **`C_5` calibration (`16` starts each):**
  - `C_5^2`: `16/16` feas, **`best_mu = 1.172e-16`** (`gal = 2.0e-16`, `0.00 s`).
  - `C_5^3`: `16/16` feas, `best_mu = 0.4558` (`gal = 1.9e-16`, `0.01 s`).
  - `C_5^4`: `16/16` feas, **`best_mu = 2.496e-15`** (`gal = 3.3e-16`, `0.07 s`).
- **`C_7^5` (`N = 16,807`, `32` starts, `1.79 s`):** `32/32` feas, **`best_mu = 0.36326861 === mu(H^\perp × V_2)`** (`gal = 1.2e-15`, `supp = 2,401 = 7^4`, `l2_sq = 1/2401`).
- **`C_7^6` (`N = 117,649`, `16` starts, `4.98 s`):** `16/16` feas, **`best_mu = 0.25474932 === mu((H^\perp)^2)`** (`gal = 8.6e-16`, `supp = 2,401 = 49^2`, `l2_sq = 1/2401`).

*(Honest caveat: Part 3 is multi-start concave minimization — strong numerical evidence matching exact product structures `H^\perp × V_2` and `(H^\perp)^2`, not yet a dual certificate!)*

---

## 3. Branch `62-B` — Exact `49 | M` & Integer $\mathbb{Z}[c_1]$ MILP (`m62b_lee_orbit_integrality_milp_wick.py`, `122.79 s`)

### 3.1 `Thm 62-B1` — Exact `49 | M` Divisibility Floors (`n = 3..15`)
For every binary $u_1$-tight set $J \subseteq \mathbb{Z}_7^n$ ($n \ge 3$), every 2-coordinate marginal has Fourier support inside $\{\min(n_1, n_2, n_3) = 0\}$ and is therefore uniform (`1/49`), forcing **`49 | |J|`** unconditionally. Tightened floors from Move 61:
`n=3: 49 (root 3.6593) · n=4: 245 (3.9563) · n=5: 490 (3.4517) · n=6: 1,666 (3.4431) · n=7: 4,949 (3.3712) · n=8: 16,170 (3.3581) · n=9: 51,499 (3.3384) · n=12: 1,811,824 (3.3228) · n=15: 65,411,717 (3.3193)`.

### 3.2 Part 2 & Part 3 — Exact `Fraction` / $\mathbb{Z}[c_1]$ Verified Integer MILPs
- **Part 2 (`C_3`-collapsed feasibility):** `31/31` feasible (`C_7^4: 3/3, C_7^5: 12/12, C_7^6: 16/16`), **all `31/31` exact `Fraction`-verified (`0` tolerance)**.
- **Part 3 `C_5` calibration (`5/5` exact $\mathbb{Z}[c_1]$-verified):**
  - `C_5^2 M=5`: `OPTIMAL mu=0.0` · `C_5^3 M=10`: **`INFEASIBLE`** · `C_5^3 M=15,20,25`: `OPTIMAL 0.1318, 0.1646, 0.1843` · `C_5^4 M=25`: `OPTIMAL mu=0.0`.
- **Part 3 `C_7` (`16/16` feasible solutions exact $\mathbb{Z}[c_1]$-verified, `max_int = 0` on all 16):**
  - `C_7^4`: `M=245: 0.327521 · M=294: 0.324635 · M=343: 0.322574` (all `OPTIMAL`).
  - `C_7^5`: `M=490: 0.132247 · M=539: 0.145785 · M=588: 0.166106 · M=637: 0.183277 · M=686: 0.198029 · M=735: 0.210795` (all `OPTIMAL`) · `M=980: 0.256310 (lb=0.256008)` · **`M=2401: OPTIMAL 0.363269` (`=== mu(H^\perp × V_2)`)**.
  - `C_7^6`: `M=1666: 0.170231 (lb=0.169666)` · `M=1764: 0.200688` · `M=1960: 0.211645` · **`M=2058: INFEASIBLE`** (under full $\mathbb{Z}[c_1]$ `(a,b,d)=0` despite `C_3`-feasibility!) · `M=2352: 0.250758` · `M=2401: 0.254749 (lb=0.173165)`.

---

## 4. Next Step — Move 63 Direction
**The bottleneck is now pinpoint-sharp:** we need a **certifiable mathematical consequence of $u \ge 0$ in $\mathcal{K}_n^{\mathrm{Gal}}$** that `LP-B2(p)` (`p = u * \tilde{u}`) misses — and that works for **all $n$**!
1. **`63-A` (Higher-Moment / 3-Point Realizability & Exact Dual Certificate on `K_n^Gal`):**
   - Notice `LP-B2` drops **$u \ge 0$** (it only keeps $p \ge 0, \widehat{p} \ge 0$). Check exact linear/LP consequences of $u \ge 0$ directly on `u` (e.g., **exact `C_7^5` `K_5^Gal` vertex structure** via `u` marginals & coordinate-slice `49 | M` / `7^{n-2}` marginal uniformity! Wait: on $\mathcal{K}_n^{\mathrm{Gal}}$, **every $(n-2)$-dimensional marginal is uniform `1/7^{n-2}`?** Wait: check `Thm 60-A1`! Every 2-coord slice has `min(n_1,n_2,n_3)=0`, so for `n=5`, every 2D marginal is `1/49` AND every 3D marginal... wait: at `n=5`, `u(0) <= 5/2401`!).
   - **EVEN BETTER:** Since every $u \in \mathcal{K}_n^{\mathrm{Gal}}$ satisfies **exact coordinate-slice uniformity** on ALL 2D marginals (`sum_{x_{S^c}} u(x) = 1/49` for every $|S| = 2$!), that implies exact **nonnegativity / Bochner-on-slices** inequalities on `p` AND **exact triple-correlation / `n`-point marginals**! Test the **3-point / slice-restricted `LP-B2` on `C_7^5` and `C_7^6`** AND test exact **global minimization of `mu(u)` on `K_5^Gal` (`u >= 0`)** using `u` itself via **exact linear-programming-based McCormick / RLT / branch-and-bound on `K_n^Gal`** (remember `u` is nonneg, AND for binary $u \in \{0, 1/M\}$, **$p = u * \tilde{u}$ satisfies `p(x - y) >= 1/M^2` whenever `x, y \in J`** — wait: `p(z)` satisfies **exact 3-cycle triangle inequality** $p(z_1) + p(z_2) - p(z_1 + z_2) \le p(0)$, **which is LINEAR in $p$ and FALSE for arbitrary positive-definite $p$!!**).
   - **STOP — CHECK THAT:** The classic **$\ell_1$-/Hamming/hypermetric triangle inequality** on `p = u * \tilde{u}` for ANY $u \ge 0$ (even real-valued!): wait, for binary $u \in \{0, 1/M\}$, $p(x) + p(y) - p(x - y) \le p(0)$ holds for ALL $x, y$ (because $\mathbf{1}_A(z)\mathbf{1}_A(z+x) + \mathbf{1}_A(z)\mathbf{1}_A(z+y) - \mathbf{1}_A(z+x)\mathbf{1}_A(z+y) \le \mathbf{1}_A(z)$ pointwise!!)!
   - **AND IT IS A 100% PURE LINEAR INEQUALITY ON THE `C(n+3,3)` ORBIT VECTOR `p` (ZERO SDP, ZERO MATMUL, WORKS FOR ALL $n$!!)!**
2. **`63-B` (Check Move 61 `LP-B2` against the exact triangle inequality `p(x) + p(y) - p(x-y) <= p(0)` + `n=5..12`):** Does adding the exact binary triangle inequalities (`100%` linear, `0` SDP!) kill `C_7^5` (`0.125840`) and `C_7^6` (`0.169605`) right up to `mu_{H^\perp} = 0.254749` (and keep `min_mu >= c > 0` through `n = 12`)?!
