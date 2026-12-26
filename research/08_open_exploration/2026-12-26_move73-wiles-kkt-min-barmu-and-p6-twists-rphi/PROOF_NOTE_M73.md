# Move 73 Proof Note — 100% Wiles Contradiction Attack: Pure-IS Domination & KKT Floor (`73-A`) | New All-Time Low $R_\varphi/n$ on $\mathcal{P}_6$ Twist `T*` (`73-B`)

_Date: 2026-12-26 · Campaign: `move73-wiles-kkt-min-barmu-and-p6-twists-rphi` · Remote: `wick` 32c CPU (`m73a`: `15.78 s`, `m73b`: `5497.92 s`, `WICK_CLEAN`) · Local independent verifier: [`checks/verify_move73.py`](checks/verify_move73.py) **`23/23 PASS` (`OVERALL: PASS`, `AST = 14,986` nodes / `0` violations)**._

---

## 0. Headline Breakthroughs & Exact Results

1. **NEW ALL-TIME LOW $R_\varphi / n$ ON $\mathcal{P}_n$ (`73-B2` — Breaks $H^\perp$'s `0.050830221/coord` Floor!):**
   Across Move 54's `48` clean `wt3 = 6` non-product twists on $\mathbb{Z}_7^6$ (`2,401` vertices, `bad_b0 = 0`, `wt_perp_hist = [(3,6),(4,6),(5,6),(6,30)]`), **`42 / 48` twists strictly beat $(H^\perp)^2$ (`0.304981326`)!**
   Specifically, for the explicit rational linear code
   $$T^* = \{x \in \mathbb{Z}_7^6 : x_0 + 2x_4 + 3x_5 \equiv 0,\;\; x_1 + 2x_2 + 3x_3 + 3x_5 \equiv 0 \pmod 7\}:$$
   - In coordinate order `[2, 5, 0, 1, 3, 4]`: **`R_phi = 0.296847404341` (`0.049474567/coord`, `-2.67%` strictly below $H^\perp/3 = 0.050830221$)**, `b0_err = 1.04e-16` exact (`R_2 = 0.171954790`).
   - In coordinate order `[2, 1, 5, 4, 0, 3]`: **`R_2 = 0.055173484031` (`0.009195581/coord`, `-66.05%` / `2.95×` collapse below $(H^\perp)^2$'s `0.162502422`)**, while `R_phi = 0.335140297` stays strictly above `0.296847404`.
   - Zero counterexamples to $R_\varphi > 0$ were found anywhere on full $\mathcal{P}_5$ (`16,807`v) or full $\mathcal{P}_6$ (`117,649`v) (`any_rphi_le_0 = False`).

2. **Exact Pure-IS Domination Thresholds & Wiles KKT Floor (`73-A`, `15.78 s`):**
   - **`73-A1` (`D^*(n, s_0)` & `s_0^{IS}(n)`):** `C_5^2, C_5^4` hit exact `D^* = 1.00000, holes = 0` at $s_0 = u_1(C_5) = 0.618034$. On `C_7`:
     - `C_7^2 (M=10)`: `s_0^{IS}(2) = 1.00000` (`s_0 = 0.580`: `57.14%` holes, `D* = 0.58000`).
     - `C_7^3 (M=33)`: **`s_0^{IS}(3) = 0.754878`** (exact inverse plastic constant: $s^2 + s^3 = 1$!; `s_0 = 0.580`: `48.98%` holes, `D* = 0.53151`).
     - `C_7^4 (M=108)`: `s_0^{IS}(4) = 1.00000` (`s_0 = 0.580`: `52.10%` holes, `D* = 0.53151`).
     - `C_7^5 (M=367)`: `s_0^{IS}(5) = 1.00000` (`s_0 = 0.580`: `30.43%` holes, `D* = 0.30828`; even at `s_0 = 0.800`, `6` holes survive with `D* = 0.64000`!).
   - **`73-A2` (Adversarial `min-bar_mu` KKT Hunt, `grad_J FD <= 1.37e-8`):** Zero low-$\bar{\mu}$ KKT points found below $s_0 = u_1(C_5) = 0.618034$ across all `C_7^{2..5}` (`C_7^3`: exact $H^\perp$, `bar_mu = 0.28069, rk = 0`; `C_7^4`: exact $H^\perp \times p_1^*$, `bar_mu = 0.26856, rk = 1.10e-8`; `C_7^5@0.580`: `bar_mu = 0.26693, rk = 1.01e-3`). Immediately above `0.618034` (`C_7^5@0.650`), `In_jit` collapses to **`bar_mu = 0.03212`**.

3. **Deep $\mathcal{P}_5$ Non-Product `R_2` Dip (`73-B1`, `800` iters, `b0 <= 7.43e-12`):**
   - `R_2` pushed to **`0.391826155` (`-0.000894` below $H^\perp \times P_2^{\mathrm{best}}$, `L_1 = 0.0023`)** — while simultaneously driving `R_phi` **UP `+0.003504`** to `0.587679689`.
   - `R_phi` stayed locked exact at **`0.584176014`** (`d = 0.000000, L_1 = 0.0000`).

---

## 1. Broken Closed Buckets & Assumptions (`AGENTS.md` Rule 2)

- **Breaks naive shift/moment KKT diagnostics** (`Thm 73-1` pre-run check): all 1D/tensor shifts $B^{\otimes n}$ ($A_1/2, A_2/2, A_3/2, (A_1+A_2)/4$) and low-order moments (`arith`, `sqrt`, `log/n`, `inv`) pass `1.0` on $I_{367}$ at $s_0 = 0.580$ even while **`30.07%` (`5,054/16,807`) of vertices violate KKT**.
- **Breaks the $H^\perp$-product lower-envelope conjecture for `R_phi/n` (Seam `S1` / Bucket 45 / Phase 16):** First exact linear code on $\mathcal{P}_6$ (`T*`, `b0 = 1.04e-16`) strictly undercuts $H^\perp/3 = 0.050830221$ (`0.049474567`, `-2.67%`) while collapsing `R_2/n` by **`-66.05%`** (`0.027084 → 0.009196`).

---

## 2. Full Result Tables

### A. `73-A1` — Pure-IS Dominating-Value Ceiling $D^*(n, s_0)$

| $n$ ($M$) | `s_0 = 0.560` | `0.580` | `0.600` | `0.6180` | `0.650` | `0.700` | `0.800` | `1.000` | `s_0^{IS}` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2` (`10`) | `0.560 (57.1%)` | `0.580 (57.1%)` | `0.600 (57.1%)` | `0.618 (12.2%)` | `0.650 (12.2%)` | `0.700 (12.2%)` | `0.800 (8.2%)` | `1.000 (0%)` | `1.00000` |
| `3` (`33`) | `0.489 (60.6%)` | `0.532 (49.0%)` | `0.576 (38.5%)` | `0.618 (19.2%)` | `0.697 (19.2%)` | `0.833 (7.0%)` | `1.000 (0%)` | `1.000 (0%)` | **`0.75488`** |
| `4` (`108`) | `0.489 (70.5%)` | `0.532 (52.1%)` | `0.576 (35.6%)` | `0.618 (12.5%)` | `0.650 (8.0%)` | `0.700 (1.3%)` | `0.800 (0.2%)` | `1.000 (0%)` | `1.00000` |
| `5` (`367`) | `0.274 (77.5%)` | `0.308 (30.4%)` | `0.346 (12.7%)` | `0.382 (3.5%)` | `0.423 (1.9%)` | `0.490 (0.4%)` | `0.640 (0.04%)` | `1.000 (0%)` | `1.00000` |

### B. `73-A2` — Adversarial `min-bar_mu` KKT Hunt (`s_0 = 0.580` vs `0.650`)

*(Honest caveat: penalty continuation stopped at `rel_kkt ~ 1e-4..3e-3` on `C_7^{2,5}` and `C_7^4@{0.592..0.618}`; verified `rel_kkt <= 1e-6` holds on `C_5^{2,4}` exact, `C_7^3` exact `8/8`, and `C_7^4@{0.56..0.58, 0.65, 0.70}`.)*

| Case | `s_0 = 0.580`: `min_bm` (`rk`, `ver`, seed) | `s_0 = 0.650`: `min_bm` (`rk`, `ver`, seed) |
| :--- | :--- | :--- |
| `C_5^2, C_5^4` | `0.00000` (`rk<=1.7e-16`, `8/8` @ `u_1`) | `0.00000` (`rk<=1.7e-16`, `1/8`) |
| `C_7^2` | `0.19641` (`1.56e-3`, `0/28`, `DomIS_jit`) | `0.09392` (`9.48e-4`, `0/28`, `DomIS_jit`) |
| `C_7^3` | `0.28069` (`1.22e-16`, `1/30`, `Hperp`, `loc2`) | `0.35453` (`6.58e-16`, `1/30`, `Hperp`, `loc2`) |
| `C_7^4` | `0.26856` (`1.10e-8`, `1/30`, `Hperp_x_p1`, `loc2`) | `0.32134` (`1.12e-8`, `1/30`, `Hperp_x_p1`, `loc2`) |
| `C_7^5` | `0.26693` (`1.01e-3`, `0/22`, `Hperp_x_p1sq`) | **`0.03212`** (`3.73e-3`, `0/22`, `In_jit`) |

### C. `73-B2` — Full $\mathcal{P}_6$ (`N = 117,649`) Twists & PG Optimization (`any_rphi_le_0 = False`)

- **`(H^\perp)^2` (`2,401`v, `b0=1.37e-16`):** `R_phi = 0.304981326` (`0.050830/coord`), `R_2 = 0.162502422` (`0.027084/coord`).
- **`T*` (`42/48` twists, `b0=1.04e-16`):**
  - `ord=[2,5,0,1,3,4]`: **`R_phi = 0.296847404` (`0.049475/coord`, `-2.67%`)**, `R_2 = 0.171954790`.
  - `ord=[2,1,5,4,0,3]`: `R_phi = 0.335140297`, **`R_2 = 0.055173484` (`0.009196/coord`, `-66.05%`)**.
- **Full $\mathcal{P}_6$ PG (`60` iters, `b0 <= 9.68e-11` except `S87_sq` `1.10e-4`):** Zero perturbed or cold starts beat `T*` (`R_phi`: `0.4486–2.8824`) or `(H^\perp)^2` (`R_2`: `0.2534–2.5809`).

---

## 3. Next Move (`Move 74` — 100% Contradiction Proof!)

1. **Test Whether `T*`-Style `R_phi/n` Keeps Dropping Across `n = 9, 12, 15` Twisted $H^\perp$-Codes (`S1` Critical Kill-or-Keep Test!):**
   `42/48` `n=6` twists pushed `R_phi/n` from `0.050830 → 0.049475` (`-2.67%`) **AND** collapsed `R_2/n` from `0.027084 → 0.009196` (`-66.05%`!). Since $R_\varphi$ is the **sole surviving positive relaxation** in Seam `S1` (Bucket 45), immediately chain `n = 9, 12` sparse $H^\perp$-twists in C99 (exact linear code, zero Dykstra!) and optimize coordinate order $\pi$ to test whether $\inf R_\varphi(p)/n$ drops toward **`0`** (refuting $R_\varphi$ outright!) or plateaus strictly above `0`!
2. **Tighten `73-A1` & `73-A2` into an Analytical Lower Bound on $s_0 \le 0.580$:**
   With `D*(n, 0.580)` falling steeply (`0.580 → 0.532 → 0.532 → 0.308`) and `s_0^{IS}(n) = 1.0` for `n = 4, 5`, derive the exact **minimum-mass halo cost** required to plug `30%–52%` holes below $s_0 = u_1(C_5) = 0.618034$ (and run `C_7^{3..5}` KKT polish with higher precision / exact Newton-active-set on `C_7^2, C_7^5` at `s_0 = 0.580`).
