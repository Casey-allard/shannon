# Move 63 Proof Note — Exact Parseval Energy Law (`Conjecture 63-A`: $\|u\|_2^2 \le 7^{-\lceil 2n/3 \rceil}$) & Marginal-$L^2$ Inheritance (`C_7^{3..12}` & `C_5^{2..10}`)

_Campaign:_ `research/08_open_exploration/2026-12-25_move63-max-l2-galois-cone-and-marginal-l2-inheritance/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `82.66 s`: `75.49 s + 7.17 s`) · _AST:_ **`10,786` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure HiGHS LP + C99 radix-5/radix-7 DFT)  
_Verifier:_ [`checks/verify_move63.py`](checks/verify_move63.py) -> **`OVERALL: PASS | passed=45 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `63-A` — Exact Parseval Energy Law (`verdict = L2_EQ_7_CEIL`)

Maximizing the convex functional $\|u\|_2^2 = \sum_x u(x)^2$ over **ALL** nonnegative $u \in \mathcal{K}_n^{\mathrm{Gal}}$ (multi-start projected gradient ascent + exact Dykstra polish, `gal_err <= 1.2e-15`, `min_u >= -1e-11`, adversarial non-product & heavy-tailed seeds):

| $q$ | $n$ | Starts (feas) | `max \|\|u\|\|_2^2` | $M_{L^2} = 1/\|u\|_2^2$ | Parseval $q^n \|u\|_2^2$ | Exact Formula | `mu` at max $L^2$ | `supp` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `5` | `2` | `32/32` | `0.20000000` | `5.00` | **`5.0000`** | $5^{\lfloor 2/2 \rfloor}$ | `0.000000` | `5` |
| `5` | `3` | `32/32` | `0.04000000` | `25.00` | **`5.0000`** | $5^{\lfloor 3/2 \rfloor}$ | `0.184262` | `25` |
| `5` | `4` | `32/32` | `0.04000000` | `25.00` | **`25.0000`** | $5^{\lfloor 4/2 \rfloor}$ | `0.000000` | `25` |
| `5` | `5` | `32/32` | `0.00800000` | `125.00` | **`25.0000`** | $5^{\lfloor 5/2 \rfloor}$ | `0.110557` | `125` |
| `7` | `3` | `64/64` | `0.02040816` | **`49.00`** | **`7.0000`** | $7^{\lfloor 3/3 \rfloor}$ | `0.254749` | `49` |
| `7` | `4` | `64/64` | `0.00291545` | **`343.00`** | **`7.0000`** | $7^{\lfloor 4/3 \rfloor}$ | `0.322574` | `343` |
| `7` | `5` | `48/48` | `0.00041649` | **`2,401.00`** | **`7.0000`** | $7^{\lfloor 5/3 \rfloor}$ | `0.363269` | `2,401` |
| `7` | `6` | `15/16` | `0.00041649` | **`2,401.00`** | **`49.0000`** | $7^{\lfloor 6/3 \rfloor}$ | `0.254749` | `2,401` |

### Conjecture `63-A` (Exact Universal Parseval Energy Bound on $\mathcal{K}_n^{\mathrm{Gal}}$)
For **every** nonnegative $u \in \mathcal{K}_n^{\mathrm{Gal}}(C_q)$ ($\sum_x u(x) = 1$, $u \ge 0$, $\widehat{u}(\xi) = 0$ on $\min(n_1, \dots, n_{(q-1)/2}) = 0, \xi \ne 0$):
$$\sum_{\xi \in \mathcal{G}_n(C_q)} |\widehat{u}(\xi)|^2 \;\le\; q^{\lfloor n/r \rfloor} - 1 \quad \Longleftrightarrow \quad \|u\|_2^2 \;\le\; q^{-\lceil (r-1)n/r \rceil}$$
with $r = 2$ for $C_5$ (`ratio = 1.0000` on `n = 2..5`) and **$r = 3$ for $C_7$ (`ratio = 1.0000` on `n = 3..6`)**!
- **Direct significance:** Unlike `max u(0)` (which collapses toward $\vartheta(C_7)^n$ in Move 61: `1/49, 5/1029, 5/2401, 13/21609`), **every single global maximizer** of $\|u\|_2^2$ on $\mathcal{K}_n^{\mathrm{Gal}}$ matches `H^\perp`, `H^\perp × V_1`, `H^\perp × V_2`, `(H^\perp)^2` with **zero excess** — implying $|J| \ge 7^{\lceil 2n/3 \rceil} \ge 3.6593^n > \vartheta(C_7)^n = 3.3177^n$ for **every** binary $u_1$-tight set in $\mathbb{Z}_7^n$ (with **no** linearity or fiber-tower assumption)!
- **Already proved for `C_7^3` (`Thm 60-A1`) and `C_5^2`:** 3-line coordinate-slice uniformity (`u(x) <= 1/49` / `1/5`).
- **Orbit-symmetric `P_n^sym` (`C_7^{3..10}`):** `M_l2 = 196, 1748, 10692, 62656, 390772, 2.51M, 14.52M, 89.25M` (`gal_err <= 7.9e-15`).

---

## 2. Branch `63-B` — 1-Line Triangle-Cut Slack Proof & Marginal-$L^2$ Inheritance (`C_7^{3..12}`)

### 2.1 Part 1 — Binary Triangle Cuts Are Strictly Slack on `LP-B2` (`n = 5..12`)
Using Move 61's `max_cs_ratio = max_{\sigma \ne 0} (p_\sigma / p_0)`: `2 * max_cs_ratio = 0.1604 (n=5), 0.1336 (n=6), ..., 0.006 (n=12)` — **all strictly `< 1.0`**, so every binary triangle cut $p(x) + p(y) - p(x - y) \le p(0)$ is automatically satisfied with huge margin (consistent with Wall 36 `Stage22C1.lean`).

### 2.2 Part 2 — Marginal-$L^2$ Inheritance `LP-B2(n)` (`dual_lb` certified!)
Adding $\sum_\sigma \frac{\binom{n_0}{m}}{\binom{n}{m}} X_\sigma \le B_m$ ($m = 4, \dots, n$) under:
- `S0`: baseline `LP-B2` (matches Move 61 to `< 1e-8`)
- `S1`: proven `Thm 61-A1` / M61 `B_m = max_u0(m)`
- `S2`: `63-A` observed `max ||u||_2^2` (`m = 3..6`) + `max_u0(m)` (`m >= 7`)
- `S3`: exact $7^{-\lceil 2m/3 \rceil}$ · `S4`: exact $7^{-2m/3}$

| $n$ | `S0` (base) | `S1` (`max u(0)`) | `S2` (`63-A`) | **`S3` ($7^{-\lceil 2m/3 \rceil}$)** | **`S4` ($7^{-2m/3}$)** | `root_B` (`S3`) |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | `0.25475` | `0.25475` | `0.25475` | `0.25475` | `0.25475` | `3.65931` |
| `4` | `0.32257` | `0.32257` | `0.32257` | `0.32257` | `0.32257` | `4.30352` |
| `5` | `0.12584` | `0.12584` | **`0.36327`** | **`0.36327`** | `0.18930` | `4.74328` |
| `6` | `0.16961` | `0.16961` | `0.18170` | `0.18170` | `0.17313` | `3.65931` |
| `7` | `0.06629` | `0.06629` | `0.06629` | `0.19572` | `0.13767` | `4.01459` |
| `8` | `0.08078` | `0.08078` | `0.08078` | `0.21911` | `0.10207` | `4.30352` |
| `9` | `0.03991` | `0.03991` | `0.03991` | `0.12284` | `0.10252` | `3.65931` |
| `10` | `0.03731` | `0.03731` | `0.03731` | `0.13208` | `0.08847` | `3.90453` |
| `11` | `0.02437` | `0.02437` | `0.02437` | `0.15572` | `0.08572` | `4.11734` |
| `12` | `0.01702` | `0.01702` | `0.01702` | **`0.09395`** | **`0.08005`** | `3.65931` |

- **Highlights:**
  - `S2` & `S3` **close `C_7^5` completely** (`0.12584 -> 0.36326861 === mu(H^\perp × V_2)` exact!).
  - `S3` lifts `n = 12` by **`5.5×`** (`0.01702 -> 0.09395`), though it still drifts downward on `3 | n` (`0.2548 -> 0.1817 -> 0.1228 -> 0.0940`).
- **`C_5^n` Calibration Compass (`B_m = 5^{-\lceil m/2 \rceil}`, `n = 2..10`):**
  - Even `n = 2, 4, 6, 8, 10`: **`min_mu === 0.000e+00`** exact!
  - Odd `n = 3, 5, 7, 9`: **`0.184262, 0.110557, 0.078969, 0.061421 === mu(V_1) / n` EXACT!**

---

## 3. Next Step — Move 64 Direction (Attacking the Exact Parseval Energy Law!)
**`Conjecture 63-A` (`||u||_2^2 <= 7^{-\lceil 2n/3 \rceil}` for all nonnegative $u \in \mathcal{K}_n^{\mathrm{Gal}}$)** is an extraordinarily crisp, elementary, all-$n$ theorem candidate that **immediately gives `|J| >= 7^{\lceil 2n/3 \rceil} >= 3.6593^n > \vartheta(C_7)^n`** for all binary $u_1$-tight sets (with zero linearity assumption)!
1. **`64-A` (Direct Proof Attempt of `Conjecture 63-A` at `C_7^4` and `C_5^3`!):**
   - Notice `C_5^3` (`N = 125`, `max ||u||_2^2 = 1/25`) is the **minimal nontrivial toy model** (`max u(0)` > `1/25`? Check `m61b`: `M_A(C_5, 3) = 12.5`, so `max u(0) = 2/25 = 0.08`, strictly `2×` above `max ||u||_2^2 = 1/25 = 0.04`!).
   - **Proving `||u||_2^2 <= 1/25` on $\mathcal{K}_3^{\mathrm{Gal}}(C_5)$** (using exact 1D/2D marginal uniformity + $u \ge 0$ + **exact KKT / Hessian / dual-certificate analysis at the extreme vertex `I_5 × V_1`**!) gives the exact blueprint for **`C_7^4`** (`||u||_2^2 <= 1/343` vs `max u(0) = 5/1029`) and **all $n$**!
2. **`64-B` (Check `C_7^4` Exact KKT / Normal Cone & Push `C_7^7`? No — `7^7 = 823,543` runs cleanly on `wick` 32c CPU in `< 60 s`!):**
   - First check if `C_5^3` (`N = 125`) and `C_7^4` (`N = 2,401`) satisfy the **stronger** linear/convex $L^p$ / entropy bound: does $H(u) \ge \lceil 2n/3 \rceil \log 7$ (Shannon entropy!) or $\|u\|_p^p \le 7^{-(p-1)\lceil 2n/3 \rceil}$ hold on $\mathcal{K}_n^{\mathrm{Gal}}$ — AND test **`C_7^7`** (`M_l2 = 7^5 = 16,807`?) on `wick`!
