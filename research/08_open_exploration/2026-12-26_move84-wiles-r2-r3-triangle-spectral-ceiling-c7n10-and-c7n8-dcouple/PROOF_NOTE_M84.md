# Move 84 — Proof Note: Exact $\mathbb{Q}(c)$ 2D $(R_2, R_3)$ Independent-Set Triangle, Certified Perron-Frobenius Through $C_7^{10}$ (`I_{134705}`), Unconstrained $R_2$ Plateau, and $C_7^8$ (`5.76M`) Coupled Pareto

**Campaign:** `2026-12-26_move84-wiles-r2-r3-triangle-spectral-ceiling-c7n10-and-c7n8-dcouple`  
**Status:** `PASS 5/5` (`AST = 18,979` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)  
**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)  
**Broken Assumption:** Move 83 proved exact all-$n$ KKT for `M82-CEIL` on $I_{3,\mathrm{opt}}^{\otimes n}$ and uncovered the 1-rescue formula on independent sets, but did not yet formulate the exact $\mathbb{Q}(c)$ 2D $(R_2, R_3)$ triangle (where all four invariants are exact affine functions of $(R_2, R_3)$), certify via exact Perron-Frobenius whether $\max_{\Delta(I)} R_2$ and $\max_{\Delta(I)} \bar{\nu}_0$ stay strictly below the Lovász apex through $C_7^{10}$ (`I_{134705}`), test unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2$ for `n = 1..6`, nor measure `d_couple` on $C_7^8$ (`5.76M`) inside the true Wiles gap (`δ = 0.015`).

---

## 1. Theorem 84-1a — Exact Zero-Float $\mathbb{Q}(c)$ 2D $(R_2, R_3)$ Triangle, `M82-CEIL` Truncation, and Unconstrained $C_7^1$ $R_2$ KKT

Certified in pure `Fraction` arithmetic over $\mathbb{Q}(c)$ ($c = 2\cos(\pi/7) \in [1.801937735804838, 1.801937735804839]$, $c^3 - c^2 - 2c + 1 = 0$, $u_1 = c^{-1} = 2 + c - c^2$, $u_2 = c^2 - 1$, $1 - u_1 = u_2^{-1}$, $\vartheta_7 = \frac{7c}{2+c}$):

For **every** independent set $I \subset C_7^{\boxtimes n}$ and **every** probability distribution $p \in \Delta(I)$, let the two nonnegative 1-rescue densities be
$$R_2(p) = \frac{p^\top \mathcal{A}_{2,\mathrm{res}} p}{n \|p\|_2^2}, \qquad R_3(p) = \frac{p^\top \mathcal{A}_{3,\mathrm{res}} p}{n \|p\|_2^2}.$$
Because $I$ has no edges at all-$\le 1$ distance and $\lambda_3 = 1 + u_1 e_{1,3} = 0$, all four spectral invariants are **exact affine functions** of $(R_2, R_3)$:

| Invariant | Constant ($1$) | Coeff of $R_2$ | Coeff of $R_3$ |
|---|---|---|---|
| $\bar{\nu}_0$ | $\frac{5 + 2c - 2c^2}{7} = \vartheta_7^{-1}$ (`0.30141661`) | $\vartheta_7^{-1}$ (`+0.30141661`) | $\vartheta_7^{-1}$ (`+0.30141661`) |
| $\bar{\nu}_1$ | $\frac{-6 - 2c + 4c^2}{7}$ (`0.48343471`) | $\frac{-4 + c^2}{7}$ (`-0.10757434`) | $\frac{2 - c - c^2}{7}$ (`-0.43555962`) |
| $\bar{\nu}_2$ | $\frac{8 - 2c^2}{7}$ (`0.21514868`) | $\frac{-1 - 2c + c^2}{7}$ (`-0.19384227`) | $\frac{-7 - c + 3c^2}{7}$ (`+0.13414301`) |
| $\widetilde{E}_{B_1}$ | $\frac{2}{7}$ (`0.28571429`) | $\frac{-2 + c^2}{7}$ (`+0.17813994`) | $\frac{1 + c - c^2}{7}$ (`-0.06357741`) |

- **Exact identities verified to exact `Qc(0)`:**
  1. $\bar{\nu}_0 + \bar{\nu}_1 + \bar{\nu}_2 \equiv 1$.
  2. $c_0 \bar{\nu}_0 + c_1 \bar{\nu}_1 + c_2 \bar{\nu}_2 - \widetilde{E}_{B_1} \equiv 0$ (since $u_1 A_{1,j} = (\lambda - 1)P_{012} - P_3 = 0$ on $I$).
- **Exact Lovász Apex ($\bar{\nu}_1 = \bar{\nu}_2 = 0$, $\bar{\nu}_0 = 1$):**
  $$R_2^* = -2 + 2c = 1.6038754716, \qquad R_3^* = 4c - 2c^2 = 0.7137917358,$$
  with $R_2^* + R_3^* = \vartheta_7 - 1$, $R_3^*/R_2^* = 1 - u_1 = u_2^{-1}$, and $\widetilde{E}_{B_1}(R_2^*, R_3^*) = c_0(C_7) = 0.5260475418$.
- **Exact linear $R_2 \implies \bar{\nu}_0$ bound from $\bar{\nu}_1 \ge 0$:** Since the $\bar{\nu}_1 = 0$ edge has slope $-e_{1,2}/e_{1,3} = u_1^2 - u_1 < 0$, any all-$n$ bound $R_2 \le R_2^{\max} < R_2^*$ implies
  $$\bar{\nu}_0 \le \frac{1 + 2u_1 + (1 - u_1 + u_1^2) R_2^{\max}}{\vartheta_7} < 1.$$
  In particular, $R_2 \le \sqrt{2} \implies \bar{\nu}_0 \le 0.956952$, and $R_2 \le 2 - u_1 \implies \bar{\nu}_0 \le 0.963949$.
- **Exact `M82-CEIL` Apex Truncation ($\widetilde{E}_{B_1} \le \kappa_1 = \frac{3 + u_1}{7} = 0.507851$):**
  - Intersecting $\widetilde{E}_{B_1} = \kappa_1$ with $\bar{\nu}_1 = 0$ gives **`T1`**: $R_2 = \frac{-10 - 3c + 8c^2}{7} = 1.5100033746$, $R_3 = \frac{3 + 3c - c^2}{7} = 0.7369762291$, **`nu_0(T1) = (2c + c^2)/7 = 0.9786935822`** — slicing **`0.021306`** off $\bar{\nu}_0 = 1$ and **`0.093872`** off $R_2^*$.
  - Intersecting with $\bar{\nu}_2 = 0$ gives **`T2`**: $(R_2, R_3) = (1.3929467843, 0.4089909515)$, $\bar{\nu}_0(T_2) = 0.8445505714$.
- **Exact zero-float $\mathbb{Q}(c)$ KKT for unconstrained $C_7^1$ $\max_{p \in \Delta(\mathbb{Z}_7)} R_2(p)$:**
  - Attained at $q^* = \frac{1}{2(1+u_2)}(1, 0, u_2, 0, u_2, 0, 1)$ with exact maximum **`R2_max(C7^1) = 2 - u_1 = 1 + 1/u_2 = c^2 - c = 1.4450418679`**.
  - `4/4` on-support residuals `== 0`, `3/3` off-support residuals strictly `< 0` (`max_hi = -0.246980`), `7/7` $(K_{u_1} q^*)_x > 0$, and the 3D tangent-space Hessian is strictly positive definite in exact $\mathbb{Q}(c)$ LDL$^\top$ (`pivots = [4.890084, 2.463067, 0.445974]`).

---

## 2. Theorem 84-1b — Odd-Cycle Unconstrained $R_2$ Jump Dichotomy & $C_7^{1..4}$ 2D Frontier

- **Odd-cycle unconstrained $n = 1 \to 2$ $R_2$ jump (`120` random starts + tensor seed):**
  - `C_5`: apex `1.236068`, `n=1: 1.111786 -> n=2: 1.236068` (`jump = +0.124282`, **`gap = 0.000000`**, `10/120` beat)
  - `C_7`: apex `1.603875`, `n=1: 1.445042 -> n=2: 1.469396` (`jump = +0.024354`, **`gap = +0.134480`**, `12/120` beat)
  - `C_9`: apex `1.758770`, `n=1: 1.628712 -> n=2: 1.632150` (`jump = +0.003438`, `gap = +0.126620`, `5/120` beat)
  - `C_11`: apex `1.837972`, `n=1: 1.736454 -> n=2: 1.736628` (`jump = +0.000174`, `gap = +0.101343`, `4/120` beat)
  *(Unlike `M82-CEIL`, which had `0.000000` jump on $C_7, C_9, C_{11}$, unconstrained $R_2$ DOES exhibit a small positive $n = 2$ jump — `+0.0244` on $C_7$ — while staying `0.1345` below the apex.)*
- **2D reachable $(R_2, R_3)$ frontier on $C_7^{1..4}$ (`24` angles + exact $\bar{\nu}_0, \widetilde{E}_{B_1}$ directions):** All 4 sets lie `100%` inside the exact $\mathbb{Q}(c)$ triangle and `100%` below the `M82-CEIL` cut (`max_nu0 = 0.904250, 0.920813, 0.925416, 0.911149`; `max_EB1 = 0.507851, 0.502981, 0.491279, 0.486973`).
- **`C_5` Calibration Compass:** `C_5^2 I_5` hits exact `R_2 = 1.236067977500` (`err = 2.2e-16`), `nu_0 = 1.000000`.

---

## 3. Theorem 84-2a — Certified Perron-Frobenius Through $C_7^{10}$ (`I_{134705}`) & Unconstrained $R_2$ Through $C_7^6$

Using lazy-shifted ($A + I$) per-component symmetric-CSR Perron-Frobenius with unconditional Collatz-Wielandt brackets $\lambda_{\mathrm{lo}} \le \lambda_{\max} \le \lambda_{\mathrm{hi}}$ (`0` conflicts across all `11` sets, all single connected component `comp = 1`, `max_aff_err = 0.0e+00`, `max_gap = 9.8e-11`, `max_res = 7.9e-12`):

| Set | $M$ | 1-Rescue Pairs | Unif $(R_2, R_3, \bar{\nu}_0)$ | Certified `max R_2` (`gap`) | Certified `max nu_0` (`gap`) | At `max nu_0`: $(R_2, R_3, \widetilde{E}_{B_1})$ |
|---|---:|---:|---|---:|---:|---|
| `C7_1_I3` | 3 | 3 | `(1.3333, 0.6667, 0.90425)` | `1.414214` (`3.2e-12`) | `0.904250` (`0.0e+00`) | `(1.3333, 0.6667, 0.48085)` |
| `C7_2_I10` | 10 | 32 | `(1.3769, 0.6659, 0.91718)` | `1.418178` (`2.0e-11`) | `0.920813` (`8.1e-12`) | `(1.3900, 0.6650, 0.49105)` |
| `C7_3_I33` | 33 | 240 | `(1.3705, 0.6947, 0.92388)` | `1.383619` (`2.6e-11`) | `0.925416` (`2.5e-11`) | `(1.3690, 0.7013, 0.48500)` |
| `C7_4_I108` | 108 | 1,320 | `(1.3513, 0.6686, 0.91026)` | `1.360116` (`2.5e-11`) | `0.911149` (`3.2e-11`) | `(1.3541, 0.6688, 0.48442)` |
| `C7_5_I367` | 367 | 8,345 | `(1.3876, 0.6932, 0.92862)` | `1.392581` (`3.6e-11`) | **`0.929519`** (`5.6e-11`) | `(1.3906, 0.6933, 0.48935)` |
| `C7_6_I1120` | 1,120 | 34,485 | `(1.2854, 0.6393, 0.88157)` | `1.303390` (`3.7e-11`) | `0.885143` (`4.6e-11`) | `(1.2974, 0.6392, 0.47621)` |
| `C7_7_I3686` | 3,686 | 118,398 | `(1.3693, 0.6745, 0.91745)` | `1.386244` (`3.7e-11`) | `0.920376` (`4.8e-11`) | `(1.3780, 0.6755, 0.48824)` |
| `C7_8_I12143` | 12,143 | 455,741 | `(1.3710, 0.6743, 0.91790)` | `1.386125` (`5.3e-11`) | `0.921612` (`6.5e-11`) | `(1.3826, 0.6750, 0.48909)` |
| **`C7_10_I134705`** | **134,705** | **6,447,232** | **`(1.3857, 0.6922, 0.92772)`** | **`1.391121`** (`6.9e-11`) | **`0.928809`** (`9.8e-11`) | **`(1.3892, 0.6923, 0.48916)`** |
| `C5_2_I5` | 5 | 10 | `(1.2361, 0, 1.00000)` | `1.236068` (`0.0e+00`) | `1.000000` (`0.0e+00`) | `(1.2361, 0, 0.55279)` |
| `C5_4_KF_chiral` | 25 | 140 | `(1.2361, 0, 1.00000)` | `1.236068` (`2.2e-16`) | `1.000000` (`2.2e-16`) | `(1.2361, 0, 0.55279)` |

- **Key discovery:** **No tilting of ANY record $C_7$ independent set through $C_7^{10}$ (`I_{134705}`, `282.5M` ambient) can raise $\bar{\nu}_0$ above `0.929519`** — leaving a certified **`0.0705` gap below the Lovász apex `1.000000`** and **`0.0492` below the `M82-CEIL` truncation vertex `0.978694`**!
- **Unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2(p)$ (`n = 1..6`, with exact superadditive $q_2^*$ product seeds):**
  - `n=1: 1.445042`, `n=2: 1.469396`, `n=3: 1.461278` ($q_2^* \otimes q_1^*$), `n=4: 1.469396` ($q_2^{*\otimes 2}$), `n=5: 1.464525` ($q_2^{*\otimes 2} \otimes q_1^*$), `n=6: 1.469396` ($q_2^{*\otimes 3}$).
  - None of the perturbed product seeds or random starts on `n = 3..6` beat the `n = 2` value **`1.469396`** — leaving a **`+0.134480` gap below `R_2^* = 1.603875`**!

---

## 4. Theorem 84-2b — $C_7^8$ (`N = 5,764,801`) Coupled Pareto `d_couple` (Lean ALM Budget)

Executed on `wick` 32 CPU cores (`728.27s` total, `alm_r = 8, sub_it = 18`, 2 ALM seeds + direct `2+6` eval):

| $\delta$ | `phi0` (`eps_0`) | `EB1M` (`eps_eb`) | `dgap` | `phi1` (`eps_1`) | `d_couple` | `phi1_nu` $(\bar{\nu}_0, \bar{\nu}_1, \bar{\nu}_2)$ |
|---:|---:|---:|---:|---:|---:|---|
| `0.010` | `0.49284` (`0.01000`) | `0.44798` (`0.00992`) | `+0.04486` | **`+0.05035`** (`0.00997`) | `+0.00548` | `(0.9594, 0.0170, 0.0236)` |
| **`0.015`** | `0.47770` (`0.01500`) | `0.47147` (`0.01495`) | `+0.00623` | **`+0.03774`** (`0.01500`) | **`+0.03151`** | `(0.9436, 0.0266, 0.0298)` |
| `0.020` | `0.46357` (`0.02000`) | `0.48856` (`0.02000`) | `-0.02499` | **`+0.00365`** (`0.02000`) | **`+0.02864`** | `(0.9279, 0.0358, 0.0364)` |

- **Scientific precision note:** On $C_7^8$, `I_{12143}` has $\epsilon_{B_0} = \ln\vartheta_7 - \frac{1}{8}\ln 12143 = 0.023698 > 0.020$ (whereas `I_{134705}` on $C_7^{10}$ has $\epsilon_{B_0} = 0.018178$), so `phi1(8, 0.020) >= 0` is strictly valid. Because `alm_r = 8, sub_it = 18` is leaner than Move 83's `C_7^7` run (`alm_r = 10, sub_it = 48`, where `phi0(7, 0.01) = 0.48539`, `d_couple(7, 0.02) = +0.04575`), the $C_7^8$ figures above are **verified feasible primal bounds**, not yet converged to the $C_7^7$ product floor.

---

## 5. Next Wiles Target (Move 85)

1. **Exact all-$n$ KKT / copositive attack on `uncon R_2 <= R_2(n=2) = 1.469396`:** Since unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2$ plateaus right at `n = 2` (`1.469396`, **`0.1345` below `R_2^* = 1.603875`**), extract the exact algebraic `n = 2` maximizer `q_2^*` (is it in $\mathbb{Q}(c)$ or a small radical?), certify its zero-float KKT, AND check whether `q_2^{*\otimes n}` satisfies an **all-$n$ KKT** — because ANY all-$n$ proof of $R_2(p) \le 1.469396$ (even just on independent sets!) immediately forces $\bar{\nu}_0(I) \le 0.9702 < 1$ via **Theorem 84-1a**, proving $\Theta(C_7) < \vartheta(C_7)$ by contradiction!
2. **Adversarial stress-test of `R_2` ceiling on $C_7^{3,4}$** (with `q_2^*` perturbed starts + pure random starts) AND **converged $C_7^8$ (`alm_r = 12, sub_it = 40`) check at `δ = 0.015`** (strictly inside the true Wiles gap `< 0.01789`)!
