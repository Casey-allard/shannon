# Convocation 3 — Chair A2 Memo: Adversarial Synthesis & Move 7 Executable Blueprint

**Date:** 2026-12-23 · **Chair:** A2 (Adversarial Synthesis & Blueprint Architect)  
**Inputs Reconciled:** [`01_T1_radical_structural_invention.md`](01_T1_radical_structural_invention.md) · [`02_T2_radical_analytic_invention.md`](02_T2_radical_analytic_invention.md) · [`03_A1_adversarial_redteam_conv3.md`](03_A1_adversarial_redteam_conv3.md) · [`memory/WORKING_STATE.md`](../../../../memory/WORKING_STATE.md) · [`PLAN.md`](../../../../PLAN.md)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean 4 LB `3.258840066218353`, `ShannonC7/Main.lean`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Hygiene:** Only this memo was written; no other repo files were modified. Inline check (`s/u_1` control & defect-gas formula) ran single-threaded (`< 0.1 s`, `-B -W error`).

---

## (a) Reconciled Verdict Ledger (All 4 Convocation 3 Proposals)

| ID | Seam | Reconciled Verdict | Exact Basis (Verified Across T1, T2, A1) |
|---|---|---|---|
| **`T1-C3-U`** ($\mathbb{Z}_{\ge 0}[u_1]$ non-saturation `h_I(x) != 1` + 3-conjugate integer cone) | `S3` (`<`) | **`KILLED`** | Core theorem `h_I(x) != 1` is **true** (`C_5`-breaking!), **but** the `(A_k, B_k, C_k)` recurrence is **already in Lean** ([`Stage25Records.lean#L862-L886`](../../../04_specialized_attacks/stage25_theta_c7/lean_proto/Stage25Records.lean#L862-L886), `alpha1PowCoeff`). Asymptotically killed 3 ways: (1) `|S_<=2|/|I^c|` crashes **`1.0000 -> 0.2903..0.4742`** (med `0.3903`) in one step `d=2->3` (tracking $\exp(-1.397^n)$); (2) `min|h_I-1|` crashes **`13.1×`** (`0.109916 -> 0.008361` on `I_33[0]`, `c_k={2:1,3:4}`); (3) exact geometric-series Liouville kill `(1-u_1)(1-u_1^2)=u_1^2` (`M=12`: `3.241e-7`, `c_k in {0,1}`) + Bucket 50 (`u_2=2.2470>2`). |
| **`T1-C3-L`** (Continuous-torus bidirectional twisted-shear doubling `n -> 2n`) | `S4` (`=`) | **`WOUNDED`** *(coordinated half-grid test still open)* | `I_10` has **`22/45` (`48.9%`) tight gap-`1.0` pairs**; `0/200` random `{0, ±1/6}` twists stay 0-conflict; single-fiber half-grid shifts open **`0` cavities**. Continuous `±1/6` **cannot** beat half-grid (`M_torus(d)=alpha(C_7^d)`), and without a recursive rule `(s_n, Φ_n) -> (s_{2n}, Φ_{2n})` it reduces to ad-hoc `2n`-dim search. Still genuinely unobstructed by `D2.1`, `T36-2.4`, `psiC`, `D3`, and passes `C_5 <= 25`. |
| **`T2-C3-1`** (Voronoi imbalance `I_V` & void $\mathcal{E}_p$ — `Repair C3.2`) | `S3/S1` (`<`) | **`KILLED`** | Definition mismatch caught: T2 defined `I_V` as **variance** (`0.003098` exact on `I_10`) while quoting Stage 29's **`0.2041`**, which is **`(max-min)/mean = 0.204082`**. `C_5^4` keyed-flat matches `I_5×I_5` MC noise (`I_V=0.0011` vs `0.0018`). `E_32` **drops 3.0–4.3×** from `I_10` (`6013.5`) to `I_33` (`1384..1977`), and **zero theorem** links `I_V` or `E_p` to `|C| <= (vartheta-eps)^n`. |
| **`T2-C3-2`** (`deg1 = 0` jammed phase `orb 467/928` + `W_n(w)`) | `S4/S1` | **`WOUNDED`** *(real extreme; diagnostic / rigidity only)* | Both `deg1=0` `I_33` orbits verified: **`orb 467` (`deg2=114`)** and **`orb 928` (`deg2=128`)** (`2/1016`, `med=5.0, max=9`). Crucially, `C_5^2(I_5)` and `C_5^4` keyed-flat **both** have `deg1=0` — so `orb 467/928` are the **most `C_5`-like** `I_33` codes (`I_V=0.0023/0.0031`, `E_32=1401/1384`, `min_h(0.6)=0.5760` vs `0.2160` on `orb 503`). T2's `s_c=0.5939` fit is circular (assumes `Lambda(u_1^+)>0`). No UB proof. |

---

## (b) Honest Synthesis After 6 Moves + 3 Convocations

**What genuinely shifted:** All four chairs independently converged on the **exact same stark structural map**:
1. **Zero cheap upper bounds survived.** Every finite-level SDP (`S2`: `r_{2->3}=0.4142`), matrix/positive-map cone (Buckets 38–39), submodular or $\boxtimes$-sound partition rank (Bucket 16, `Stage 41 CS41-All-s-PR`), 2-point/scalar/local-shadow bound (Moves 4, 6a), Track-W small-`n` Marton test (Move 6c), Voronoi/Kantorovich imbalance (`T2-C3-1`), and $\mathbb{Z}[u_1]$-norm/non-saturation gap (`T1-C3-U`, Bucket 50) is now **refuted, collapsed, or strictly blocked**.
2. **Only THREE genuine, narrow, untested pockets remain** across both branches:
   - **Bulk-liquid transition window `s in [u_1, 0.65]` (`S1`, Upper `<`):** Move 6a showed that at `s = 0.60` (`s/u_1 = 1.081163`), $C_7^{\boxtimes 3}$ enters a **genuinely delocalized bulk liquid** (`supp_3 = 69 > 2*33`, `Lam_3/Lam_2 = 1.0052`), NOT `O(1)` surgery. Crucially, even the two most `C_5`-like `deg1=0` orbits (`orb 467, 928`) still have `132 / 144` exterior vertices with `h_I(0.60) < 1` (`min_h = 0.5760`) — whereas matched `C_5^2 I_5` at $s_5 = 0.618034 \times 1.081163 = 0.668195$ has `deg2 = (1,1)`, $h = s_5 + s_5^2 = 1.11468 > 1$ (**zero** defect gain!). **Exact caveat on scaling:** a single-layer gas of $K = \rho M$ exterior vertices only yields a multiplicative drop `1 - (1-h)^2/(1/rho + 1 - 2h)` ($O(1/n)$ in rate!); beating `1/\alpha_n` by **$e^{-cn}$** requires a **multi-defect / extensive-entropy** gas (matching `supp_3 = 69 > 2*33`).
   - **Jammed `deg1 = 0` `I_33` extremal class (`orb 467/928`, `S4`, Diagnostic / Lower):** Unique `C_5`-like frozen `I_33` cores (`2/1016` orbits; `2.67×` higher single-vertex invasion barrier at `s=0.60` than `orb 503`). Unknown whether `deg1=0` persists in `I_108, I_367`, resists `s=0.60` bulk liquid better, or yields stronger `d=6` (`3+3`) packings.
   - **Coordinated half-grid twisted doubling (`T1-C3-L`, `S4`, Lower):** Only **coordinated** multi-fiber half-grid twists `{0, 0.5}^n` (NOT random `±1/6`!) remain untested on `I_10 × I_10` (`n=2->4`, target `108`) — and matter asymptotically **only if** a recursive rule `(s_n, Φ_n) -> (s_{2n}, Φ_{2n})` emerges.

---

## (c) Ranked Move 7 Executable Blueprint (`< 60 s` Local Each, Single-Threaded, `N <= 343`)

Every Move 7 probe uses `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `< 40 MB` RAM, and an independent **zero-shared-code verifier**.

### Move 7a (Priority #1, `< 45 s`, **Diagnostic -> Primal Upper Seed**, Seam `S1`) — **`s = 0.60` Bulk-Liquid & Extensive Defect-Gas Anatomy on `C_7^{2,3}` vs. `orb 467/928` & Matched `C_5`**
- **What it CAN prove:** Directly measures whether `C_7`'s `s = 0.60` bulk liquid (`supp_3 = 69`, `Lam_3/Lam_2 = 1.0052`) is generated by a **multi-defect / extensive gas** beating **every** `I_33` orbit (including `C_5`-like `orb 467, 928`) multiplicatively — isolating the exact combinatorial theorem needed to prove $m_n(0.60) \le e^{-cn}/\alpha_n$ (`=> Theta(C_7) <= vartheta e^{-c}`).
- **What it CANNOT prove:** Even a positive `d=2, 3` result is **NOT** an all-$n$ proof of $\Theta(C_7) < \vartheta(C_7)$ — it only defines the precise target theorem.
- **Exact computation:**
  1. Solve exact/multi-start KKT global min $p_{n,s}$ of $W_s^{\otimes n}$ at `s/u_1 in {1.00, 1.04, 1.081163 (s=0.60), 1.12, 1.17}` on `C_7^2 (49)` and `C_7^3 (343)`.
  2. **Support & overlap decomposition:** For each minimizer, measure max overlap `max_{I in I_33} |supp(p) cap I|`, Hamming-distance distribution from the nearest `I_33` (especially `orb 467, 928, 0, 503`!), and whether `supp_3 = 69` decomposes as a **product/extensive mixture** of `2`- or `3`-defect moves vs. a completely code-unrelated flat liquid!
  3. **Exact matched `C_5` control (`s_5 = u_1(C_5) * (s/u_1(C_7))`):** Confirm `C_5^2 I_5` gives `g_2 = Lambda_2 = 0` at `s_5 = 0.668195` (`h = 1.11468 > 1`), and verify `C_5^4` keyed-flat (`25`) has zero defect gain at `s_5 = 0.668195`!
  4. **Zero-shared-code verifier:** Independently recompute $W_s^{\otimes n} p$, KKT residual `<= 1e-10`, `g_n(s)`, `Lambda_n(s)`, and `max |supp cap I|`.
- **Promote vs. Kill Rule:**
  - **PROMOTE (`wick` Move 8):** `supp_3(0.60)` maps cleanly onto an **explicit extensive-defect ansatz** (e.g., independent per-block `K_4`/dimer/2-swap moves achieving `m_n^{gas}(0.60) <= e^{-cn}/|I_n|` strictly on **`orb 467` and `orb 928`** as well as `orb 0, 503`, while failing on `C_5^2/C_5^4` at matched `s_5`) $\to$ test ansatz on `I_108 (d=4)`, `I_367 (d=5)`, and exact `C_7^4` KKT on `wick`!
  - **KILL / REFRAME:** The `s = 0.60` bulk liquid has small overlap with all `I_33` (pure unstructured fluid unrelated to `I_33`), **AND** `g_3(s)/g_2(s)` drops steadily across `s/u_1 in [1.04, 1.17]` $\to$ defect-gas proof strategy is dead; `S1` returns strictly to proving bulk `Lam_n(s) >= c > 0` without `I_n` reference.

### Move 7b (Priority #2, `< 45 s`, **Diagnostic / Lower-Bound**, Seam `S4`) — **`deg1 = 0` Jammed Core Audit (`orb 467, 928` vs. `orb 0, 503`, `I_108`, `I_367`) & `d = 6` (`3+3`) Doubling Test**
- **What it CAN prove:** Valid `0`-conflict `d=6` lower bounds (if beaten!) and exact structural data on whether `deg1 = 0` jamming persists past `d=3` and helps/hurts packing amplification.
- **What it CANNOT prove:** Cannot prove any upper bound on $\Theta(C_7)$ or settle $\Theta(C_7) = \vartheta(C_7)$.
- **Exact computation:**
  1. Compute exact `deg1`, `deg2`, `min_h(0.60)`, `n<1(0.60)`, and `Aut`-stabilizer sizes for `I_108` (`d=4`) and `I_367` (`d=5`, sparse bitset, `< 10 MB` RAM) + check `1`-swap connectivity of `orb 467` and `orb 928` (are they truly isolated `0`-defect islands?).
  2. Compare exact **`d = 6` (`3+3`) product+cavity packing** starting from `orb 467×467`, `orb 928×928`, `orb 467×928`, `orb 0×0`, and `orb 503×503` (reference: `1,089` core, Lean record `1,120`).
  3. **Zero-shared-code verifier:** Check every candidate `d=6` IS directly for `0` conflicts in $C_7^{\boxtimes 6}$.
- **Promote vs. Kill Rule:**
  - **PROMOTE (`wick` Move 8):** `orb 467/928` yields **strictly higher `d=6` packing** (e.g., `>= 1,120`, beating `orb 0`/`orb 503`) **OR** `deg1 = 0` jammed cores persist in `I_108` & `I_367` with a constructive lifting pattern $\to$ run deeper `d=6/d=9` jammed-core harvesting on `wick`.
  - **CLOSE:** `orb 467/928` give `<= orb 0`/`orb 503` in `d=6` **and** `deg1 = 0` vanishes at `d=4, 5` $\to$ archive `orb 467/928` as a finite-`d=3` curiosity.

### Move 7c (Priority #3, `< 45 s`, **Lower-Bound Only**, Seam `S4`) — **Coordinated Half-Grid Twisted Doubling (`T1-C3-L` Repaired) on `I_10 × I_10` (`n=2 -> 4`)**
- **What it CAN prove:** Only whether a **coordinated, structured** half-grid shift `(s_2, Φ_2) in {0, 0.5}^2` opens cavities reaching `104..108` on `I_10 × I_10` via an algebraic rule that generalizes to `n=3->6` (`I_33`).
- **What it CANNOT prove:** Cannot beat discrete half-grid (`M_torus(d) = alpha(C_7^d)`); cannot prove any upper bound.
- **Exact computation:** Use exact CP-SAT / backtracking (**NOT** random `±1/6`!) over coordinated/affine half-grid twists `(s_2, Φ_2)` on `I_10 × I_10` (`2,401` pts) maximizing `|C_4^{twist}| = 100 + |B_2|` (control: `C_5^2 I_5 × I_5 <= 25`). Inspect any `>= 104` hit for an explicit **recursive** rule `(s_n, Φ_n) -> (s_{2n}, Φ_{2n})`, then test on `I_33 × I_33` (`1,089` core, target `> 1,100`).
- **Zero-shared-code verifier:** Direct $C_7^{\boxtimes 4}$ (`0`-conflict) check on all vertices of `C_4^{twist}`.
- **Promote vs. Kill Rule:**
  - **PROMOTE (`wick` Move 8):** Hits `108` via a **clean recursive rule** (NOT a `10`-entry lookup table!) that also lifts `I_33 × I_33` strictly above `1,100` (ideally `>= 1,120`) $\to$ test `n=4->8` (`I_108`, record `12,143`) on `wick`.
  - **KILL:** Max `|C_4^{twist}| <= 102`, OR `108` occurs only via unstructured lookup matching standard `d=4` codes with zero recursive transfer to `n=3->6` $\to$ close `T1-C3-L` permanently.

---

### Explicit DO NOT RUN List (Zero Compute Wasted)
- `T1-C3-U` disjunctive LP or `Z[u_1]` non-saturation search (recurrence already in `Stage25Records.lean`; killed by `S_<=2` crash, `13.1×` gap drop, `0.308^M` Liouville, Bucket 50).
- `T2-C3-1` Voronoi `I_V` / `E_p` sweep (`E_32` drops `3–4.3×`, zero soundness bridge).
- Random continuous `±1/6` shifts on `I_10 × I_10` (`0/200` feasible; rounding-equivalent to half-grid).
- All Conv 1–2 closed items (`exp206`/`exp211`, `SD-KKT` on `[0.65, 0.95]`, `CS41-All-s-PR` exact `pr`, local-clique/`sum(M)` LP, `R_5`-anchored `(\Sigma_7, \sep)`, small-`n` Track W `P_6/P_7`).
