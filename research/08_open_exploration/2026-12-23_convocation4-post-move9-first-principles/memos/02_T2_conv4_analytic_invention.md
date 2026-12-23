# Convocation 4 — Chair T2 Memo: Move 8a Submultiplicativity Catch, Audit of Chair T1, & Analytic Inventions

**Date:** 2026-12-23 · **Chair:** T2 (Analytic & Entropic, Chair 2 of 4)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean LB `3.258840066218353`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`); log-gap `ln(vartheta/C23) = 0.0178903522`.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

**Plain-sentence erratum acknowledgment:** My Convocation 2 memo (`T2-C2-2`) cited the old reversed Step 19 `Thm D2` direction; under the fixed `Thm D2`, `P* = C_5[359,19,8,8,348] <= H_6[w] <= C_7^5` is a **lower-bound** sandwich (`C=lambda => Theta(C_7) >= 3.2589102`; `C<lambda` seals `H_6` and yields a non-$\vartheta$ Vrana point on `C_5[q]`, not `Theta(C_7) < vartheta(C_7)`).

---

## 1. Honest Technical Critique of Chair T1 (`T1-C4-1`, `T1-C4-2`, & Collision-Loss Theorem)

### 1.1 Chair T1's `R_lin_avg` Kill Table vs. Overstatement on `R_phi` (`proved (written)`, verified in `0.01 s`)
1. **`R_lin_avg` IS dead as a standalone zero-gap `S1` target (T1 is 100% right):** Verified to 4 decimals — on symmetric-marginal ternary rows $(1-\alpha, \alpha/2, \alpha/2)$ with zero `H - L_n` gap, `R_lin/n` is strictly negative (`-0.0309` to `-0.0508`) across all $\alpha \in [0.20, 0.526048]$, requiring `H - L_n >= 0.0419..0.0608/c` (`2.3×–3.4×` **larger** than the entire corridor gap `0.017890`!). Even for a *mixture* of `{0}` (prob `0.3537`) and `a* = 2u_1/(1+2u_1) = 0.526048` (prob `0.6463`, mean $\bar\alpha = 0.34$), `2 ln 2 (1-C)` loses `16.4%` (`R_lin/n = -0.0329` at zero gap). Move 3b's `R_lin_avg` stayed positive on `n <= 24` linear crystals only because $r/n \le 1/3$ forces $H - L_n \ge 0.098012\,n$.
2. **T1 OVERSTATED `R_phi`'s loss at $\bar\alpha = 0.34$:** T1 plugged the *marginal* $\bar\alpha = 0.34$ into $\varphi_3(C)$ and concluded `R_phi` loses `16.9%` (`minG_phi = 0.0407/c`). **That is a Jensen mistake.** `R_phi` evaluates $\mathbb{E}[\varphi_3(C_i)]$ **per conditional row**, not $\varphi_3(\mathbb{E}[C_i])$! On the exact same `{0}` + `a*` mixture (`0.3537 / 0.6463`, mean $\bar\alpha = 0.34$), `R_phi` loses **only `0.6%` (`minG_phi = 0.0013/c` — `14×` below `0.017890`!)**, and on every 2-support row (`{0}`, `{±1}`, `{0, ±1}`, `{-1, +1}`), `R_phi` loses **`0.0%` identically**. On real `n12_A` (`H_avg = 0.30059/c`), `R_phi_avg`'s exact arch loss is `0.03104/c` (**`10.3%`** of `H_avg`, nearly half `R_lin_avg`'s `19.3%`), driven strictly by asymmetric interior 3-support rows — **not** by low $\bar\alpha$ itself!
3. **Verdict on `T1-C4-1`'s `TC(q_X)` identity:** Algebraically **exact** (`proved (written)` — since $\vartheta(1+2u_1)=7$, $\mathbb{E}_{X\sim p}[D_{\mathrm{KL}}(q_X \| \mu_{u_1}^{\otimes n})] = n\ln 7 - H(p)$ identically, yielding $H(p) - n\ln\vartheta = n\ln(7/\vartheta) - \mathbb{E}_X[\sum D_{\mathrm{KL}}(q_{X,i}\|\mu_{u_1}) + \mathrm{TC}(q_X)]$; verified `0.0000` on `C_5^2` `I_5`). **However, it is currently a diagnostic coordinate system, NOT a proof engine:** `TC(q_X) = \sum H(D_i|X) - H(D|X)` is just a rewrite of the chain rule (`n12_A` already packs `0.5784/c`, ~`89%` of its KL deficit, into `TC`), and any naive polymatroidal / 2-body / Shearer upper bound on `TC(q_X)` collapses directly into **Bucket 07** (`\bar\chi_f = 3.5`, Ingleton-valid!) or **Bucket 42** (`S_3` bispectrum KL). Still, T1's proposed `< 60 s` check of $(\bar\alpha, D_{\mathrm{KL}}, \mathrm{TC}, H-L_n, R_\varphi)$ on $\mathcal{P}_2, \mathcal{P}_3$ and Move 3b crystals is very clean and worth running alongside `A_\varphi` below.

### 1.2 Critique of `T1-C4-2` (Repaired `Thm D2` `p*` & `Q_H` `minrk`)
- **Host-graph ceiling lemma (`proved (written)`):** Exact and clean (`ln 3.5 / ln 7 = 0.643793 > 0.616299`).
- **Notation hazard to fix before coding:** `T1-C4-2` writes `p* = (359, 19, 8, 8, 348)/742 = (0.4838, 0.0256, 0.0108, 0.0108, 0.4690)`, which is the **raw blow-up weight vector `q/|q|`**, NOT the **Lovász $\vartheta$-optimal type** `p*_Lov = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)` (`2026-12-18_weighted-c5-type-adaptive/README.md`). Both are `{0, 4}`-dominated (`95.3%` vs `96.8%`), so test **`p*_Lov`** specifically (since `q/|q|` is **not** the type achieving $\lambda(C_5, p^*_{\mathrm{Lov}}) = 0.141752$!).
- **`Q_H` `minrk` (`N = 49`):** High-leverage `< 30 s` kill check (`3.5 <= H_f <= 6.125` vs `vartheta(Q_H) = 5.2168`; `minrk(Q_H) <= 5` kills $\Theta(Q_H) = \vartheta(Q_H)$ outright, one-way only). Calibration check: verify `minrk(G_27) <= 7 < 9` with the exact same solver.

---

## 2. First-Principles Diagnosis of Move 8a (`L_n(0.60)` Flatness & Submultiplicativity Catch)

### 2.1 Why `S_lt1` (`g_n`) Collapsed on `I_367` While `L_n(0.60)` Stayed Flat
From the exact identity $L_n(s) + g_n(s) = \ln\vartheta - \frac{1}{n}\ln|I_n| =: \delta_{\mathrm{tot}}(I_n)$:
- `g_n(s)` is **NOT** an intrinsic defect-gas constant of `s = 0.60` — it is purely the leftover headroom between the `s=0.60` free-energy floor `L_n(0.60)` and the finite code's rate gap $\delta_{\mathrm{tot}}(I_n)$!
- `I_367` (`367^{1/5} = 3.257866`, $\delta_{\mathrm{tot}} = 0.01819$) is vastly closer to $\vartheta$ than `I_108` (`0.02873`) or `I_1120` (`0.02908`). Thus a flat `L_n(0.60) ≈ 0.0124..0.0149` **automatically** ate `68%` of `I_367`'s budget (`5*g_5 = 0.0272 < 3*g_3 = 0.0567`, `Lam_5 = 0.0543`), while leaving huge `g_6 = 0.0143` on the weaker code `I_1120`.

### 2.2 Major Submultiplicativity Catch in Move 8a's `L_n(s)` Table (`proved (written)`)
Because $m_{n_1+n_2}^*(s) \le m_{n_1}^*(s)\,m_{n_2}^*(s)$ on global minimizers, the **true** global normalized log-energy $L_n^*(s) := \frac{1}{n}\ln(\vartheta^n m_n^*(s))$ obeys exact Fekete subadditivity:
$$L_4^*(s) \le L_2^*(s), \qquad L_5^*(s) \le \tfrac{2}{5}L_2^*(s) + \tfrac{3}{5}L_3^*(s), \qquad L_6^*(s) \le \min\big(L_2^*(s),\, L_3^*(s)\big).$$
Checking Move 8a's Table 2 against `p_2^{\otimes k}` and `p_2 \otimes p_3` **exposes local-basin trapping at `d = 4, 6` (`r = 1.04, 1.0812`)**:

| `r = s/u_1` | `d=4` Move 8a vs `p_2^2` | `d=5` Move 8a vs `p_2 ⊗ p_3` | `d=6` Move 8a vs `min(p_2^3, p_3^2)` |
|---|---|---|---|
| **`1.04`** (`0.5772`) | `0.00859` vs **`0.00690`** (`+0.00169` **LOCAL**) | `0.00887` vs **`0.00774`** (`+0.00113` **LOCAL**) | `0.00963` vs **`0.00690`** (`+0.00273` **LOCAL**) |
| **`1.0812`** (`0.6000`) | `0.01456` vs **`0.01306`** (`+0.00150` **LOCAL**) | **`0.01237`** vs `0.01415` (**`-0.00178` BEATS**) | `0.01418` vs **`0.01306`** (`+0.00112` **LOCAL**) |
| **`1.12`** (`0.6216`) | **`0.01878`** vs `0.02256` (`-0.00378` BEATS) | **`0.01379`** vs `0.02080` (**`-0.00701` BEATS**) | **`0.01672`** vs `0.01962` (`-0.00290` BEATS) |

### 2.3 What This Actually Tells Us About $\Theta(C_7)$ vs. $\vartheta(C_7)$
1. **Move 8a's apparent "monotonic rise" at `r = 1.04` (`0.00690 -> 0.00963`) is a pure local-basin artifact** — `p_2^{\otimes k}` strictly beats `I_108_a`, `I_367`, and `I_1120` at `r = 1.04`! (And explains why Move 8a's random `I_108` multi-starts missed the global minimum.)
2. **Genuine first-order crossing between `p_2`-bulk and `I_367`-defect-gas:** At `s = 0.60` and `0.6216`, **`I_367` (`d=5`) genuinely beats both `p_2` and `p_2 \otimes p_3`**, with **sharply concave** interval slopes in $\ln s$: **`[0.2262, 0.0901, 0.0403]`** (vs. `I_10`'s convex **`[0.1759, 0.1586, 0.2694]`**!). Thus the true global free energy $L_\infty^*(s) = \inf_n L_n^*(s) = \int_{u_1}^s \Lambda_\infty(t)\frac{dt}{t}$ crosses from the small-`n` bulk curve onto the `I_367`-type defect-gas curve inside **`s in (0.5772, 0.6000)`** — matching Convocation 3's linear crossing prediction **`s_c ≈ 0.5939`**!
3. **Bottom line on $\Theta(C_7)$ vs. $\vartheta(C_7)$:** Because $L_\infty^*(1) = \ln(\vartheta/\Theta)$ and $L_\infty^*(s) \le L_n^*(s)$ for **every** $n$, Move 8a **proves** upper caps on $L_\infty^*(s)$ (`<= 0.00690` at `r=1.04`, `<= 0.01237` at `0.60`, `<= 0.01379` at `0.6216`), **consistent** with `Theta(C_7) = 3.258841` (`L_\infty^*(1) = 0.017890`) **AND** not ruling out `L_\infty^*(s) -> 0` (`Theta = vartheta`) as $n \to \infty$ (via sequences of codes with $\delta_{\mathrm{tot}}(I_n) \to 0$). **Notice:** Move 8a's `L_5(0.60) = 0.01237` is already **2.2× smaller** than `L_5(1) = 0.01819` — only an **all-$n$ lower bound** on $L_n^*(s)$ (or on the `u_1^+` right-derivative $\Lambda_n^*(u_1^+)$) can prove $\Theta(C_7) < \vartheta(C_7)$!

---

## 3. Two Genuinely Novel Analytic / Entropic Mechanisms

### Mechanism 1 (`T2-C4-1`, Seam `S1`) — Exact `R_\varphi` Arch-Gap Decomposition `A_\varphi(p)` & Boundary-Row Equilibrium Dichotomy on $\mathcal{P}_n$
- **Status:** Exact identity **`proved (written)`**; all-$n$ `A_\varphi` / `R_\varphi` floor **`conjecture`**.
- **Exact definition:**
  Repairing T1's marginal-Jensen overstatement on `R_phi` (§1.1), decompose the **exact zero-loss entropy gap** on $\mathcal{P}_n$ (and on the `r=1.01..1.04` global minimizers $p_s$!) into the **surviving `R_\varphi` relaxation** plus the **exact non-negative per-row concave-arch defect** $A_\varphi(p)$:
  $$H(p) - L_n \;=\; \underbrace{R_\varphi(p)}_{\sum_i \mathbb{E}_q[\varphi_3(C_i)] - n\Lambda_n\ln(1/s)} \;+\; \underbrace{A_\varphi(p)}_{\sum_i \mathbb{E}_q[H(q_i) - \varphi_3(C_i)] \;\ge\; 0},$$
  where **by exact `3`-simplex geometry**:
  - `H(q_i) - phi_3(C_i) = 0.0000` identically on **every** 2-support row (`{0}`, `{±1}`, `{0, ±1}`, `{-1, +1}`);
  - `H(q_i) - phi_3(C_i) = 0.0067` (**`0.6%`**) on the symmetric 3-support equilibrium `a* = (1-\alpha^*, \alpha^*/2, \alpha^*/2)`;
  - `H(q_i) - phi_3(C_i)` spikes to **`0.04..0.10`/row** *only* on strictly asymmetric 3-support rows (`0 < q_- < q_+ < q_0`).
  Coupled with T1's exact `TC(q_X)` coordinates (`\bar\alpha, D_{\mathrm{KL}}, \mathrm{TC}`), this cleanly tests **the exact remaining mathematical question determining whether `R_\varphi` can close `S1`**: *as `H(p) - L_n` drops toward `0` on $\mathcal{P}_n$ (or as `s -> u_1^+` on global minimizers $p_s$!), does the minimizing conditional row distribution migrate toward `A_\varphi ≈ 0` (2-support + `a*`, where `R_\varphi` is **99.4% tight** and **valid**!), OR toward asymmetric interior 3-support rows (where `R_\varphi` loses `>= 0.02..0.04/c` and dies before `0.017890`!)?*
- **Closed Bucket(s) & hidden assumption(s) broken (one sentence):** Breaks **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}`, `R_lin_avg`) and **T1's marginal-Jensen proxy** ($\varphi_3(\mathbb{E}[C_i])$ instead of $\mathbb{E}[\varphi_3(C_i)]$) by isolating the exact row-level arch gap $A_\varphi(p) \ge 0$ separating valid zero-loss `H - L_n` from surviving `R_\varphi(p)`.
- **Dual prior-art citations:**
  - `atlas_query.py --search "entropy"` $\to$ Buckets 07, 20–22, 25–26, 39, 41–42, 45 + `S1, S6`.
  - `archive_search.py "arch gap OR A_phi OR L_4 <= L_2 OR submultiplicative L_n OR p_2 otimes p_3" --all` $\to$ 8 hits (`02_T2_analytic_entropic.md` noted concave arch of $\varphi_3$, zero prior decomposition of $A_\varphi(p)$ or row-support census!).
  - `archive_search.py "0.526048 OR 0.526047 OR alpha* AND R_phi OR q_X" --all` $\to$ 0 prior hits linking `a*` to `A_\varphi` tightness vs. asymmetric 3-support rows.
- **Calibration Quartet check:**
  - **`C_5` & keyed-flat `C_5^4`:** Exact `0` (`R_\varphi = A_\varphi = H - L = 0` on $I_5^{\otimes k}$ and keyed-flat $I_{25}$, all rows `{0}`).
  - **`W32.3` / `P_6` / `H_8` / `G_27`:** `N/A` as standalone graph functional (diagnostic & proof-target filter for `S1`, where uniform `R_\varphi >= cn` unconditionally implies $\Theta(C_7) < \vartheta(C_7)$).
- **Exact `< 60 s` local falsifier (`N <= 343`, `< 40 MB` RAM):**
  On (i) `n = 3, 6, 9, 12` linear crystals (`n3_base, n6_K, n6_Kstar, n12_A, n12_D153`), (ii) `P_2, P_3` `min H` / `max \bar\alpha` / `min TC` extreme points, and (iii) **`I_33` & `I_10` global minimizers $p_s$ at `s = 0.56, 0.577, 0.60`** (remember `I_33` `s=0.60` is a true bulk liquid!), compute the exact tuple `(\bar\alpha, H-L, R_\varphi, A_\varphi, A_\varphi/H_avg, frac_2supp, frac_asym3supp, TC/n, D_KL_1/n)` under both default and $S_n$-averaged orderings (exact for `n <= 6`, MC-200 perms for `n = 12`). **Decisive fork:** If `A_\varphi / H_avg` stays `<= 0.05` (with `A_\varphi/n < 0.01`) on the lowest-`H-L` non-crystal & `s=0.56..0.60` bulk points, **`R_\varphi` genuinely survives T1's collision-loss attack**; if `A_\varphi/n >= 0.018` persists across non-crystal low-entropy / bulk minimizers, **even `R_\varphi` is dead** on zero-gap codes and must be replaced by a direct zero-loss functional of $q_X$!

---

### Mechanism 2 (`T2-C4-2`, Seam `S1`) — True Global `L_n^*(s)` Crossing & `u_1^+` Curvature Test (`p_2^{\otimes k}`/`p_2 \otimes p_3` vs. `I_n` Defect-Gas Envelope)
- **Status:** Submultiplicativity catch **`proved (written)`**; all-$n$ `L_\infty^*(s) > 0` **`conjecture`**.
- **Exact definition:**
  Fix Move 8a's local-basin trapping (§2.2) by computing the **multi-seed global normalized log-energy**
  $$L_n^*(s) \;:=\; \min_{p \in \Delta(\mathbb{Z}_7^n)} \frac{1}{n}\ln\!\big(\vartheta^n\, p^\top W_s^{\otimes n} p\big) \;=\; \int_{u_1}^s \Lambda_n^*(t)\frac{dt}{t},$$
  seeding **every** dimension $d = 2, 3, 4, 5, 6$ simultaneously from **both** (a) the exact tensor products `p_2^{\otimes k}` / `p_2^{\otimes a} \otimes p_3^{\otimes b}` and (b) the champion independent-set defect-gas basins `I_10, I_33, I_108, I_367, I_1120`, right inside the **bulk-to-defect crossing window** $r = s/u_1 \in \{1.005, 1.01, 1.02, 1.04, 1.06, 1.0812, 1.12\}$.
  Measure the **exact crossing point** $s_{\mathrm{cross}}(n)$ where the defect-gas basin overtakes the small-`n` tensor product, and the **exact `u_1^+` concavity / right-derivative profile** $(\Lambda_n^*(u_1^+),\; \frac{d\Lambda_n^*}{d\ln s}|_{u_1^+})$.
  **Why this is genuinely new and high-leverage:**
  - Directly tests whether `L_\infty^*(s)` is **actually bounded below by the `d=2` bulk curve `p_2` near `u_1^+`** (`r <= 1.04`, where `p_2` **already beat** `I_108, I_367, I_1120` in Move 8a!), **and** whether `s_{\mathrm{cross}}(n)` stabilizes at a strictly positive $s_{\mathrm{cross}} > u_1 + c$ (`~0.58–0.594`) rather than sliding down to $u_1^+$!
  - Links Move 8a directly to **`S1`'s `u_1^+` right-neighborhood / `C_1/LC` curvature**: recall `L_n^*(s)` is **convex** on `I_10` (`[0.176, 0.159, 0.269]`) and **concave** on `I_367` (`[0.226, 0.090, 0.040]`) — computing `Lambda_n^*(s)` for `r in [1.005, 1.08]` reveals whether the global envelope `min(p_2, I_367)` has a **first-order kink** at `s_cross` (implying `C_1` / `LC` holds *inside* the bulk phase `[u_1, s_cross]` and breaks *only* at the crossing!).
- **Closed Bucket(s) & hidden assumption(s) broken (one sentence):** Breaks **Move 8a's `I_n`-only seeding** (which missed `p_2^{\otimes k}` and falsely suggested `L_n(1.04)` rises monotonically `0.00690 -> 0.00963`) and **Bucket 27/44's `s=1` focus** (isolating the exact `u_1^+` bulk-to-gas phase crossing $s_{\mathrm{cross}} \in (0.5772, 0.6000)$).
- **Dual prior-art citations:**
  - `atlas_query.py --search "entropy"` $\to$ `S1` (direct interval floor on `[u_1, s_0]`).
  - `archive_search.py "L_n(s) OR S_lt1 OR defect gas OR 0.0124 OR 0.0543" --all` $\to$ Move 8a only (`0` prior checks of `p_2^{\otimes k}` vs `I_{367}` crossing at `r in [1.005, 1.08]`).
  - `archive_search.py "de Bruijn OR I-MMSE OR Fisher information OR score function OR Stam" --all` $\to$ 8 hits (`lc-proof` only checked `n=1` Fisher info).
- **Calibration Quartet check:**
  - **`C_5` & keyed-flat `C_5^4`:** Exact `L_{2k}^*(s) = 0.000000` identically for all $s \ge u_1(C_5)$ (so $s_{\mathrm{cross}}(C_5) = u_1(C_5)$ — zero false gap!).
  - **`G_27`:** Exact $L_1^*(s) > 0$ on `[u_1(G_27), 0.70)` crossing to `0` at $s = 0.70$ (`g_1 = 0` for `s >= 0.70`, Move 6a).
  - **`W32.3` / `P_6` / `H_8`:** `N/A` (direct variational free-energy curve of $C_7^{\boxtimes n}$).
- **Exact `< 60 s` local falsifier (`matrix-free`, `< 40 MB` RAM):**
  Use Move 8a's exact matrix-free Kronecker matvec for `d = 2, 3, 4, 5` (and `d = 6` if `< 30 s`), comparing `p_2^{\otimes k}`, `p_2 \otimes p_3`, and `I_n`-anchored FW basins at `r in {1.005, 1.01, 1.02, 1.04, 1.06, 1.0812, 1.12}`. **Decisive fork:**
  - If `I_367` (`d=5`) or `I_{1120}` (`d=6`) beats `p_2^{\otimes k}` / `p_2 \otimes p_3` **all the way down to `r = 1.005`**, then `L_n^*(u_1^+)` is **already eroding** at `d = 5, 6` and the `u_1`-bulk slope $\Lambda_n^*(u_1^+)$ is NOT protected by `p_2`;
  - If `p_2`-products dominate for all `r <= 1.04` (showing a sharp first-order crossing `s_cross in (0.577, 0.600)`), check `s_cross` on `d = 7` (`I_{3686}`) as the decisive finite-`n` test of whether $s_{\mathrm{cross}}(n) \to 0.594$ or $s_{\mathrm{cross}}(n) \to u_1^+$. *(Honest caveat: finite-$n$ stability of $s_{\mathrm{cross}}$ is suggestive evidence, not an all-$n$ proof; pair with `T2-C4-1` to find an actual dual certificate on `[u_1, s_cross]`!)*

---

## Summary Table for Chairs T3 & T4

| ID | Seam | Key Finding / Core Idea | Status | `< 60 s` Decisive Test |
|---|---|---|---|---|
| **T1 Audit** | `S1` | `R_lin_avg` kill **exact**; T1 **overstated** `R_phi` loss at `a=0.34` (`0.6%` on `{0}+a*` mix, `10.3%` on `n12_A`); fix `q/|q|` vs `p*_Lov` in `T1-C4-2` | `proved (written)` | — |
| **Move 8a Catch** | `S1` | `L_4, L_6` at `r=1.04, 1.0812` & `L_5` at `r=1.04` **violate global optimality** (`p_2^k` & `p_2⊗p_3` strictly lower!); `I_367` genuinely crosses below `p_2` inside `(0.577, 0.600)` | `proved (written)` | — |
| **`T2-C4-1`** | `S1` | Exact `R_\varphi` arch-gap `A_\varphi(p)` + `TC(q_X)` / `a*` row-support dichotomy | `conjecture` | Exact `(H-L, R_phi, A_phi, frac_2supp, frac_asym3supp, TC/n)` on `P_2, P_3`, crystals, & `I_33` `s=0.56..0.60` |
| **`T2-C4-2`** | `S1` | Multi-seed `L_n^*(s)` crossing (`p_2^k` vs `I_n` defect gas) & `u_1^+` curvature on `r in [1.005, 1.12]` | `conjecture` | Matrix-free `d = 2..5(6)` multi-seed FW comparing `p_2^k / p_2⊗p_3` vs `I_n` across `r = 1.005..1.12` |
