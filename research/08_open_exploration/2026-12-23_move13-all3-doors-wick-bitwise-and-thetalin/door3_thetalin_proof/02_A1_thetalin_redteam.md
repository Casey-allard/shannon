# Move 13 — Door 3: Chair A1 Adversarial Red-Team Audit of Chair T1's Proof Attempt

**Audited document:** `door3_thetalin_proof/01_T1_thetalin_proof_attempt.md`  
**Probe script & receipt:** `door3_thetalin_proof/a1_door3_probe.py` (`17.567 s`, exit `0`, `-B -W error`, single-threaded, `N <= 343` / `7^6` FFT) → `door3_thetalin_proof/a1_door3_probe.json`, plus follow-up multiplicity/column check on `Phi_2(U, 0)` (exit `0`).  
**Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.

---

## 1. Claim-by-Claim Verdict Table

| Claim | Verdict | Primary Receipt / Reason |
|---|---|---|
| **Notation hygiene** (`u_1` vs `beta_0`) | **`GAP FOUND`** | Internally consistent, but T1 names `0.801937735805` `u_1` and `0.554958132087` `beta_0`, reversing `WORKING_STATE.md` (which calls `0.554958` `u_1`). |
| **`Gate G1` ($C_5$, Route A)** | **`VERIFIED`** | `H = [1, 2]` mod `5`: `Z = 1.0`, `eps = 0`, `pi0 = 1`, `u_1^(5) = beta_0^(5) = 0.61803399`, `p_2(j)/2 = 0.61803399`, `rk(d1+) = 1`, `ef = True`. |
| **`Gate G1` ($C_5$, Route B)** | **`VERIFIED`** | `F_0(C_5) = 1.0`, `Core = empty`, `Z = empty`, `P(Z) = empty` → returns `1.000000` identically. |
| **`Lemma A1`** (exact $k=1$ Gibbs-boundary sandwich) | **`VERIFIED`** | `eq0`, `eq1` hold `< 1e-11` across all 6 codes (`C_5`, `H=[[3,1]]`, `H_5`, `S41-11`, `Y6_neg`, `th_219`). Note `pi_1(j) = 0` lower-bound saturation is **not generic**: holds on `H_5` coords `[2,3]`, vanishes (`[]`) on `S41-11`, `Y6_neg`, `th_219`. |
| **`Lemma A2 (1)-(2)`** (`H(pi)/n`, `H_min(pi) = eps*n`) | **`VERIFIED`** | Exact `< 1e-12` across all 6 codes. On `H_5, S41-11, th_219`, `H_2(pi)/n = 0.06230, 0.06268, 0.06303` tracks `2*eps = 0.06343` tightly from below. |
| **`Lemma A2 (3)`** (`max w(xi_{-j}) <= u_1 u_2`, `|d1+(j)|` LB) | **`REFUTED`** | **False for every code with `eps > 0` tested (5/5 violated)!** `max w <= u_1 u_2 = 0.286208` requires *core-free* `xi` (`eps = 0`). Literal edge-free counterexamples: **`H = [[3, 1]]`** (`max_w = 0.80194 = u_1`, `2.80×` ceiling, `|d1+(0)|` shortfall **`1.802`**) and **`H_5` itself** (`max_w = 0.51573 = u_1^3`, `1.80×` ceiling, `|d1+(j)|` shortfall **`0.159`**). Also violated on `S41-11` (`0.51573`), `Y6_neg` (`0.41358 = u_1^4`), `th_219` (`0.51573`). |
| **`Obstruction A3`** (`e^{eps n}` + Core-contamination walls) | **`VERIFIED`** | Confirmed on `H_5`: `p_3(j)/2 in [0.4228, 0.5273]` beats the core-free `0.397359` ceiling at every coordinate despite `pi_1(j) = 0` at `j = 2, 3`. |
| **`OPEN LEMMA A-stab`** (`Phi_2(U, j) <= beta_0 - c_2`) | **`GAP FOUND`** | Not refuted (`max` found **`0.539283 < 0.554958`**), **but `H_5`'s `0.52727` is NOT extremal!** Duplicating column `(0,3)` of `H_5` (`n=6`, `a=[3,0,0,1,1,1], b=[0,3,3,3,4,5]`, `ef=False`) cuts `core_sum` by `37.0%` (`0.171844 -> 0.108220`) and jumps `Phi_2` to **`0.539283`** — **halving** T1's suggested margin (`0.02769 -> 0.015675`). Moreover, Part 1 alone does not prove `Theta_lin(C_7) < vartheta(C_7)` (Case 2 has `rk(d1+) = r >= 4` on `S41-11, Y6_neg, th_219`). |
| **`Lemma B1`** (`K=2` anti-flattening reformulation) | **`GAP FOUND`** | Core identity holds (`b1_matches_thp = True` on all 5 benchmarks), **but has 2 bugs:** **(1)** omits symmetry `mu(z) = mu(-z)` (`mu = delta_{z_0}` on `M_H5` gives `max|Im(mu_hat)| = 0.974928`, making `(Y_mu - alpha)_+` ill-defined); **(2)** boxed implication `D(mu) >= 1 - gamma^r ==> vartheta' <= gamma^r F_0^r` is **false** — true RHS is `1 + (F_0^r - 1) gamma^r = gamma^r F_0^r + (1 - gamma^r) > gamma^r F_0^r` (at `r=2, gamma=0.9`: claimed `2.002720` vs actual `2.192720`, excess **`+0.190000`**). |
| **`Lemma B2`** (Parseval variance + `Thm B5` check) | **`VERIFIED` (minor text typo)** | Exact identity verified to `< 1e-10` on uniform `mu` and `< 1e-5` on LP optimal `mu*`. **Text typo:** T1 prints `1.9381826732` as `E_p[Y_mu^2]` on `M_H5` uniform `mu`, whereas `1.9381826732 = F_0^2 * mu^T f_0 mu`; true `E_p[Y_mu^2] = (F_0^2 - 1)(1.938183 - 1) = 1.381468` (matching Lemma B1). |
| **`OPEN LEMMA B-antiflat`** (`D(mu) >= 1 - gamma^r`) | **`GAP FOUND`** | **No proof path yet:** `S41-11 ORIG` shows `Var_p(Y_mu*) = 0.08643`, `D* = 0.09119` (`(1-D*)^{1/4} = 0.97638`). On Edmonds cuts, `F_0^r / |Z|` collapses to `0.00539` (`th_219`), `EY2^{1/r}` drifts down (`1.180 -> 1.114..1.141`), and `mf0m / ||m||_2^2` explodes (`1.574 -> 11.927`), so `Thm B5` gives zero variance floor. |

*(Note: T1's hunch that `K = 2` might collapse identically to `Thm 13.1` core-minimax `alpha* = Y_max` is **`REFUTED` for all `r >= 4`** — see §3 below.)*

---

## 2. Route A Detailed Audit & Exact Receipts

### 2.1 Route A Metrics Across Benchmarks (`a1_door3_probe.json`)
*(Note: in `a1_door3_probe.json`, the label `"A2(3) CE [3,1,1]"` refers to the actual tested matrix `H = [[3, 1]]`, `n = 2, r = 1`.)*

| Code | `r, n` | `Z` | `eps` | `H(pi)/n` | `H_2(pi)/n` | `2*eps` | `pi0 / pi1 / pi2` | `pi1==0` | `p_mid/2` range | `rk(d1+)` | `max w(xi_{-j})` | `A2(3)` short | `ef` |
|---|---|---:|---:|---:|---:|---:|---|---|---|---:|---:|---:|---|
| `C_5 [1,2]` | `1, 2` | `1.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `1.0000 / 0.0000 / 0.0000` | `[0,1]` | `[0.6180, 0.6180]` | `[1,1]` | `0.61803` | `0.000` | `True` |
| `H = [[3, 1]]` | `1, 2` | `1.57242` | `0.22631` | `0.45402` | `0.37676` | `0.45261` | `0.6360 / 0.1820 / 0.1820` | `[1]` | `[0.2270, 0.5100]` | `[1,1]` | **`0.80194`** | **`1.802`** | `True` |
| `H_5` | `2, 5` | `1.17184` | `0.03172` | `0.13342` | `0.06230` | `0.06343` | `0.8782 / 0.0293 / 0.0924` | `[2,3]` | `[0.4228, 0.5273]` | `[2,2]` | **`0.51573`** | **`0.159`** | `True` |
| `S41-11` | `4, 10` | `1.37322` | `0.03172` | `0.14694` | `0.06268` | `0.06343` | `0.8272 / 0.0776 / 0.0952` | `[]` | `[0.3977, 0.5121]` | `[4,4]` | **`0.51573`** | `0.000` | `True` |
| `Y6_neg` | `6, 12` | `15.11491` | `0.22631` | `0.55824` | `0.43080` | `0.45261` | `0.3364 / 0.4345 / 0.2291` | `[]` | `[0.2887, 0.3011]` | `[6,6]` | **`0.41358`** | `0.000` | *(n=12)* |
| `th_219` | `6, 15` | `1.60920` | `0.03172` | `0.16999` | `0.06303` | `0.06343` | `0.7722 / 0.1192 / 0.1087` | `[]` | `[0.3851, 0.4868]` | `[6,6]` | **`0.51573`** | `0.000` | *(n=15)* |

**Why `Lemma A2 (3)` fails cleanly:**
- `H = [[3, 1]]` mod `7` has `ker(H) = {(t, 4t) mod 7}`, strictly edge-free in `C_7^{\boxtimes 2}`. Its dual contains `xi = (3, 1) in d1+(0)` with `w(xi_{-0}) = u_1 = 0.801938` (`2.80×` above `u_1 u_2 = 0.286208`), because `2 xi = (-1, 2) in Core`. Here `|d1+(0)| = 1` vs claimed LB `2.802` (shortfall `1.802`).
- Witnesses on the other codes:
  - `H_5`: `[1, 3, 0, 6, 6]` (`w = u_1^3 = 0.51573`, shortfall **`0.159`** right on T1's own example!).
  - `S41-11`: `[1, 1, 0, 0, 0, 3, 0, 0, 1, 0]` (`w = u_1^3 = 0.51573`).
  - `Y6_neg`: `[1, 0, 0, 0, 0, 0, 3, 6, 6, 0, 6, 0]` (`w = u_1^4 = 0.41358`).
  - `th_219`: `[0, 0, 0, 0, 3, 1, 0, 0, 0, 0, 1, 0, 6, 0, 0]` (`w = u_1^3 = 0.51573`).
- **Fix:** Replace `Lemma A2(3)` with the honest core-free hypothesis (`xi` generates no Core vector, which fails whenever `2xi` or `3xi in Core`), OR use the trivial `max w(xi_{-j}) <= 1` (`|d1+(j)| >= (p_3(j)/2) e^{eps n}`).

### 2.2 Adversarial Attack on `OPEN LEMMA A-stab` (`Phi_2(U, j) <= beta_0 - c_2`)
- **Best 2D subspace found (multiplicity & coordinate-ascent search across `n = 3..12`):**
  - `n = 6`, `a = [3, 0, 0, 1, 1, 1]`, `b = [0, 3, 3, 3, 4, 5]` (column multiset `[(3,0), (0,3,×2), (1,3), (1,4), (1,5)]`, i.e., `H_5` with column `(0,3)` duplicated!).
  - `num = 0.597645`, `core_sum = 0.108220` (`6` nonzero Core vectors), **`Phi_2(U, 0) = 0.539283304`** (`beta_0 - Phi_2 = +0.015674828`).
  - Varying copies `k` of `(0, 3)`: `k=1` (`H_5`, `ef=True`) → `0.527268`; **`k=2` (`ef=False`) → `0.539283`**; `k=3` → `0.535618`; `k=4` → `0.527571`; `k=5` → `0.519281`; `k=6` → `0.511985`.
  - No `U` in `500` random multiplicity restarts + coordinate-ascent trials broke `beta_0 = 0.554958132`.
  - On `n = 3`, `ef = True` reached `0.510003`. On `S41-11`, sampled 2D subspaces inside `V_opus` peaked at `0.395026`.
- **Verdict:** Part 1 is **not refuted**, but T1's implicit benchmark (`0.52727`, margin `0.02769`) is broken (`0.539283`, margin `0.015675`). Note also that `U` with duplicate `(0,3)` is `ef = False`; whether the `ef = True` supremum exceeds `0.52727` remains open. Even if Part 1 holds, T1 correctly notes it does not resolve Case 2 (`rk(d1+) = r`) or Case 1 (`pi_0 -> 1`, `eps*n -> infinity`).

---

## 3. Route B Detailed Audit & `K=2` vs `Thm 13.1` Collapse Check

| Benchmark | `r` | `nZ` | `F_0^r / nZ` | `R2` | `K=2`: `thp/F` (`rt`) | `a*` | `Y_max` | **`a*/Y_max`** | `13.1?` | `D(mu*)` | `(1-D)^{1/r}` | `EY2` (`^{1/r}`) | `mf0m/||m||_2^2` | `supp` | `K=inf`: `thp/F` (`a*/Y_max`) |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---:|---:|---|---:|---:|---|
| `M_H5` | `2` | `8` | `0.30906` | `0.5623` | `0.85336` (`0.92377`) | `1.32667` | `1.32667` | **`1.000000`** | `True` | `0.24623` | `0.86820` | `1.3923` (`1.1800`) | `1.574` | `1` | `0.85336` (`1.000000`) |
| `S41-11 ORIG [8,9]` | `4` | `260` | `0.02351` | `0.6415` | `0.92373` (`0.98036`) | `1.09399` | `1.40458` | **`0.778873`** | **`False`** | `0.09119` | `0.97638` | **`1.0864`** (`1.0209`) | `8.578` | `32` | `0.92287` (`1.000000`) |
| `S41-11 Edm [2,6]` | `4` | `108` | `0.05660` | `0.5769` | `0.73027` (`0.92442`) | `1.44698` | `2.24382` | **`0.644873`** | **`False`** | `0.32248` | `0.90726` | `1.7371` (`1.1480`) | `3.056` | `14` | `0.72822` (`1.000000`) |
| `Y6_neg` | `6` | `612` | `0.02470` | `0.2992` | `0.57923` (`0.91301`) | `1.53154` | `3.80252` | **`0.402769`** | **`False`** | `0.45058` | `0.90501` | `1.9159` (`1.1145`) | `10.653` | `108` | `0.53599` (`1.000000`) |
| `th_219 Edm [0,3,10]` | `6` | `2806` | **`0.00539`** | `0.6232` | `0.66049` (`0.93321`) | `1.50011` | `3.00267` | **`0.499591`** | **`False`** | `0.36357` | `0.92745` | `2.2103` (`1.1413`) | `11.927` | `196` | `0.64657` (`1.000000`) |

**Key Route B Findings:**
1. **`K = 2` does NOT collapse to `Thm 13.1` (`K = inf`) for `r >= 4`:** `alpha* / Y_max` drops monotonically away from `1` (`1.000 -> 0.779 -> 0.645 -> 0.500 -> 0.403`). On `Y6_neg`, `K = inf` (`0.53599`) beats `K = 2` (`0.57923`) by `0.04324`. `M_H5`'s `alpha* = Y_max` was an `r = 2` coincidence.
2. **Every LP optimal `mu*` attains `D(mu*)` at `a_min_D = alpha*` exact.**
3. **Exact `M_H5` uniform-`mu` check:** `EY2 = 1.381468`, `F_0^2 * mu^T f_0 mu = 1.938183`, `mu^T f_0 mu = 0.783898` (`6.2712 × ||mu||_2^2`). This fixes the text typo in T1's Lemma B2.
4. **Two required fixes in `Lemma B1`:**
   - Restrict `mu in P_sym(Z(S))` (symmetric: `mu(-z) = mu(z)`), or replace `mu_hat` with `Re(mu_hat)`. (Counterexample: `delta_{z_0}` on `M_H5` gives `max|Im(mu_hat)| = 0.974928`.)
   - Fix boxed implication from `<= gamma^r F_0^r` to `<= 1 + (F_0^r - 1) gamma^r` (strictly larger for all `gamma < 1`; at `r=2, gamma=0.9`, `+0.190000` excess).
5. **Hard asymptotic gap in `OPEN LEMMA B-antiflat`:** As `r` grows (`2 -> 4 -> 6`), `F_0^r / nZ` collapses (`0.309 -> 0.00539`), `mu^T f_0 mu / ||mu||_2^2` grows (`1.574 -> 11.927`), and `EY2^{1/r}` drifts near `1.11..1.14` (and `1.021` on `S41-11 ORIG`). Any all-`r` proof of `D(mu) >= 1 - gamma^r` needs a non-Parseval upper-tail mechanism using `mu >= 0` directly (and note `K = inf` / `Thm 13.1` minimax is **strictly stronger** than `K = 2` on `Y6_neg` and `th_219`!).

---

## 4. Bottom-Line Assessment

- **Verified exact foundations:** `Gate G1` (`C_5`, both routes), `Lemma A1`, `Lemma A2(1)-(2)`, `Obstruction A3`, `Lemma B2` (equation exact; text typo `1.938183`).
- **Must fix immediately:** `Lemma A2(3)` (**REFUTED** for all `eps > 0`), `Lemma B1` symmetry + boxed `gamma^r F_0^r` slip.
- **Sharpest surviving open target:** Between the two routes, **Route B (`Thm 13.1` / `K = inf` core-minimax, NOT just `K = 2`, since `K = 2` strictly loses at `r >= 4`)** stays closer to an all-`r` exponential bound, while **Route A (`OPEN LEMMA A-stab`)** is tightened to `margin <= 0.015675` (`0.539283` vs `0.554958`) and still lacks any Case-1/Case-2 bridge from 2D `U` to `r >= 3`.
