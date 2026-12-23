# Convocation 3 — Chair A1 Memo: Adversarial Red-Team Audit

**Date:** 2026-12-23 · **Chair:** A1 (Adversarial Mathematician — Red-Team Auditor)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Probe script:** [`checks/a1_conv3_probes.py`](../checks/a1_conv3_probes.py) (`0.71 s`, `-B -W error`, dense `N <= 343`, `< 20 MB` RAM) + exact tie-split Voronoi & `I_33[0]` decomposition check.

---

## Executive Verdict Summary

| Proposal | Seam | Verdict | Decisive Finding |
|---|---|---|---|
| **`T1-C3-U`** | `S3` (`<`) | **`KILLED`** *(prior-art recurrence + Liouville collapse)* | Recurrence **already in Lean** ([`Stage25Records.lean#L862-L886`](../../../04_specialized_attacks/stage25_theta_c7/lean_proto/Stage25Records.lean#L862-L886), `alpha1PowCoeff`). In **one step** `d=2->3`: `|S_<=2|/|I^c|` crashes **`1.0000 -> 0.2903..0.4742`** (med `0.3903`), and `min|h_I-1|` crashes **`13.1x`** (**`0.109916 -> 0.008361`** on `I_33[0]` at `c_k={2:1, 3:4}`!). T2's `(1-u_1)(1-u_1^2)=u_1^2` geometric-series kill (`M=12`: `3.241e-7`) verified exact. |
| **`T1-C3-L`** | `S4` (`=`) | **`WOUNDED`** *(no recursive rule; rounding-equivalent)* | `I_10` has **`22/45` (`48.9%`) tight gap-`1.0` pairs**; **`0/200`** random period-3 `{0, ±1/6}` twists on `I_10×I_10` stay 0-conflict. Single-fiber half-grid shifts `s[0]=(0.5,0),(0,0.5),(0.5,0.5)` stay 0-conflict yet open **`0` cavities**. Continuous `±1/6` cannot beat half-grid (`M_torus(d)=alpha(C_7^d)`). Needs a coordinated recursive twist rule `(s_n, Φ_n) -> (s_{2n}, Φ_{2n})`. |
| **`T2-C3-1`** | `S3/S1` (`<`) | **`KILLED`** *(definition mismatch + no UB theorem + `E_p` falls)* | T2 defined `I_V` as **variance** (`0.003098` exact on `I_10`!) while quoting Stage 29's **`0.2041`**, which is **`(max-min)/mean = 0.204082`**. `C_5^4` keyed-flat is indistinguishable from `I_5×I_5` MC noise (`I_V = 0.0011` vs `0.0018`). `E_32` **drops 3–4.3×** from `I_10` (`6013.5`) to `I_33` (`1384..1977`), and **zero theorem** links `I_V` or `E_p` to `|C| <= (vartheta-eps)^n`. |
| **`T2-C3-2`** | `S4/S1` | **`WOUNDED`** *(real extreme found; diagnostic only)* | Found **both** `deg1=0` orbits in `I_33`: **`orb 467` (`deg2=114`)** and **`orb 928` (`deg2=128`)** (`2/1016`, `med=5.0, max=9`). `C_5^2(I_5)` and `C_5^4` keyed-flat **both** have `deg1=0`! `orb 467/928` are the most `C_5`-like `I_33` codes (lowest `I_V=0.0023/0.0031`, `E_32=1401/1384`, `std_h=0.1566/0.1509`, **`min_h(0.6)=0.5760` vs `0.2160` on `orb 503`**). No UB proof; T2's `s_c=0.5939` fit is circular. |

---

## (a) Proposal-by-Proposal Kill / Wound / Survive Audit

### 1. `T1-C3-U` ($\mathbb{Z}_{\ge 0}[u_1]$ Non-Saturation `h_I(x) != 1`) — **`KILLED`**
- **Prior-art catch missed by both T1 and T2:** The recurrence `A_{k+1}=-C_k, B_{k+1}=A_k+C_k, C_{k+1}=B_k+2C_k` is **already formalized in Lean 4** at [`Stage25Records.lean#L862-L886`](../../../04_specialized_attacks/stage25_theta_c7/lean_proto/Stage25Records.lean#L862-L886) (`def alpha1PowCoeff`, `theorem alpha1PowCoeff_spec`).
- **Core algebraic claim verified (`proved (written)`):** `C_5^2 I_5` control gives `max|h_I - 1| = 0.000e+00`, while `h_I(x) != 1` holds on all `I_3, I_10`, and `1,016` `I_33` orbits (`C_5`-breaking, genuinely true!).
- **All 3 of T2's asymptotic kills verified exact in `a1_conv3_probes.py`:**
  1. **Rapid `S_{\le 2}` collapse:** `I_3: 4/4 (1.0000)` $\to$ `I_10: 39/39 (1.0000)` $\to$ **`I_33` (all `1,016` orbits): `min/med/max = 0.2903 / 0.3903 / 0.4742`** (tracking the expected $\exp(-1.397^n)$ doubly-exponential cliff!).
  2. **Rapid single-point gap collapse:** `I_3: 0.109916` $\to$ `I_10: 0.109916` $\to$ **`I_33[0]: 0.008361`** (a **13.1×** drop in one dimension step, explicitly realized at `x = (0, 3, 0)` with **`c_k = {2: 1, 3: 4}`**, `h = u_1^2 + 4u_1^3 = 0.99163928`).
  3. **Exact geometric-series Liouville kill (`Thm S42`):** `(1-u_1)(1-u_1^2) - u_1^2 = 0.000e+00`; at $M=12$ with `c_k in {0, 1}` only, `|h - 1| = 3.240755e-7`. Combined with `Bucket 50` (`u_2 = 2.2470 > 2` AM–GM blow-up), **no remnant of `T1-C3-U` yields an asymptotic upper bound.**
- **Dual prior-art checks:** `atlas_query.py --search "norm"` $\to$ Buckets 23, 26, 29, 33, 46, 50; `archive_search.py "h_I(x) OR Z[u_1] OR A_k B_k C_k OR non-saturation"` $\to$ hit `Stage25Records.lean` and `audit_cycle1_dual.py`.

### 2. `T1-C3-L` (Continuous-Torus Twisted-Shear Doubling `n -> 2n`) — **`WOUNDED`**
- **Concrete geometry probe (`I_10` on $\mathbb{T}_{3.5}^2$):**
  - Pairwise `L_inf` distances in `I_10`: **`22 / 45` (`48.9%`) sit at tight gap `1.0`**, `23 / 45` at gap `1.5`.
  - Random period-3 `{0, ±1/6}` shifts `(s_2, Φ_2)` on `I_10 × I_10`: **`0 / 200` stay 0-conflict**.
  - Single-fiber shifts `s[0] = (1/6, 0)`, `(0.5, 0)`, `(0, 0.5)`, `(0.5, 0.5)` all stay `min_dist = 1.000`, **yet all open `0` half-grid cavities** on `7^4 = 2,401` points.
- **Fundamental limits:** By `M_torus(d) = alpha(C_7^d)`, continuous period-3 shifts `±1/6` **cannot** achieve larger packings than discrete half-grid shifts — they can only serve as a search parameterization. Without an explicit **recursive** twist law `(s_n, Φ_n) -> (s_{2n}, Φ_{2n})`, this reduces to ad-hoc `2n`-dimensional code search.
- **Why only `WOUNDED` (not `KILLED`):** It genuinely escapes `NonPerronBarrier`, `Stage 20 D2.1`, `Stage 36 T36-2.4`, `psiC Thm C`, and `Stage 38 D3`, and passes the `C_5` control (`<= 25`). A coordinated multi-fiber twist test (`n=2->4` toward `108`) is still untried.
- **Dual prior-art checks:** `atlas_query.py --search "torus"` $\to$ Buckets 33, 40; `archive_search.py "twisted shear OR continuous torus doubling OR period-3 shift"` $\to$ `0` exact prior hits.

### 3. `T2-C3-1` (Voronoi Cell-Volume Imbalance `I_V` & `E_p` — `Repair C3.2`) — **`KILLED`**
- **Definition bug caught directly:** Exact tie-split grid checks (`50^2` on `C_5^2`, `70^2` on `C_7^2`):
  - `C_5^2 I_5`: `vols = [1.25, 1.25, 1.25, 1.25, 1.25]`, **`I_V(var) = 0.000000`**.
  - `C_7^2 I_10`: `vols = [1.3125, 1.1562, 1.2812, 1.2188, 1.0625, 1.2188, 1.2812, 1.2188, 1.25, 1.25]`, **`I_V(var) = 0.003098`**, `std/mean = 0.055657`, **`(max-min)/mean = 0.204082`**! T2 wrote the variance formula while quoting Stage 29's `(max-min)/mean = 0.2041`.
- **`C_5^4` keyed-flat check (`MC 100k`):** `I_V(var) = 0.001113`, `(max-min)/mean = 0.1500` vs. exact product `I_5 × I_5` MC noise floor `I_V(var) = 0.001830`, `(max-min)/mean = 0.1758` (consistent with exact equal-volume shifted `I_5` cells — so keyed-flat does **not** break `I_V = 0`).
- **Two fatal kills as an upper-bound engine:**
  1. **Decay in `d`:** Exact `I_V(var)` drops on `I_33` (`0.0023..0.0063`) and `E_32` **drops 3.0–4.3×** from `I_10` (`6013.5`) to `I_33` (`1384..1977`), and `I_10^2` (`2705.5`) vs `I_10` (`6013.5`) — moving **away** from amplification!
  2. **Zero soundness bridge:** `T2-C3-1` states a Kantorovich notation $\mathcal{K}_p(M, n)$ with **zero** inequality proving `I_V(C) >= c` or `E_p(C) >= c` forces `|C| <= (vartheta - eps)^n`. Pure descriptive geometry, not an upper bound.
- **Dual prior-art checks:** `atlas_query.py --search "Voronoi"` $\to$ `0` hits; `archive_search.py "Voronoi imbalance OR I_V OR S29-Cubical-OT OR Repair C3.2"` $\to$ `STAGE29_ADVERSARIAL_REPAIR.md` §2.4 (explicitly unrun, now tested & closed for `I_V/E_p`).

### 4. `T2-C3-2` (`deg1 = 0` Jammed Phase `orb 928` + `W_n(w)`) — **`WOUNDED`**
- **Exhaustive `1,016`-orbit `I_33` result:** Found **both** `deg1 = 0` orbits:
  - **`orb 467`**: `deg1 = 0, deg2 = 114`, `I_V = 0.0023`, `E_8 = 2.39`, `E_32 = 1400.8`, `std_h(u_1) = 0.1566`, **`min_h(0.6) = 0.5760`**, `n<1(0.6) = 132`.
  - **`orb 928`**: `deg1 = 0, deg2 = 128`, `I_V = 0.0031`, `E_8 = 2.38`, `E_32 = 1384.4`, `std_h(u_1) = 0.1509`, **`min_h(0.6) = 0.5760`**, `n<1(0.6) = 144`.
  - Compare `orb 0` (`I_V=0.0042, E_32=1493.0, std_h=0.1595, min_h(0.6)=0.3600`) and **`max deg1=9` `orb 503`** (`I_V=0.0063, E_32=1977.2, std_h=0.1690, min_h(0.6)=0.2160`).
- **Calibration check (`C_5`!):** `C_5^2 I_5` has **`deg1 = 0, deg2 = 20`**, and `C_5^4` keyed-flat (`M=25`) has **`deg1 = 0`** (`{2: 120, 3: 160, 4: 320}`)! Thus `orb 467` and `orb 928` are literally the two **most `C_5`-like** `I_33` packings (`2.67×` higher single-vertex invasion barrier at `s=0.60` than `orb 503`!).
- **T2's `s_c(n)` linear crossing check:** `n=2: 0.6594`, `n=3: 0.6284`, `C23: 0.5939` (arithmetic confirmed), **but circular**: it assumes `Lambda_n(u_1^+)/u_1 ≈ 0.459` stays bounded away from `0` — which is literally equivalent to $\Theta(C_7) < \vartheta(C_7)$.
- **Dual prior-art checks:** `atlas_query.py --search "cluster"` $\to$ Buckets 28, 34; `archive_search.py "deg1=0 OR jammed OR orb 928 OR close-packing polynomial"` $\to$ `0` prior analysis of `orb 467/928`.

---

## (b) Brutally Honest Assessment: What Genuinely Survived?

**Zero proposed upper bounds survived Convocation 3 intact.**
- `T1-C3-U` is a real, `C_5`-breaking algebraic identity (`h_I(x) != 1`, though its recurrence is already in `Stage25Records.lean`), killed asymptotically by `S_{\le 2}` collapse + geometric-series Liouville `0.308^M` + Bucket 50.
- `T2-C3-1` (`I_V, E_p`) has a variance-vs-range typo, drops across `d=2->3->4`, and lacks any soundness inequality tying it to `|C|`.

**Two narrow, genuinely novel diagnostics/experiments survive as cheap `< 60 s` local tests:**
1. **`T2-C3-2` (`orb 467` & `orb 928` jammed-phase test, `S4`):** Check `deg1` on `I_108` (`d=4`) and `I_367` (`d=5`), AND test whether the two `C_5`-like `deg1 = 0` `I_33` cores (`orb 467, 928`) yield **strictly stronger `d = 6` (`3+3`) packings** (or exact `m_3(s)` bulk-transition delay at `s = 0.60`) than `orb 0` / `orb 103` / `orb 503`.
2. **Coordinated `T1-C3-L` twist (`n=2->4`, `S4`):** Only test **coordinated** (non-random!) shifts on `I_10 × I_10` — e.g., SAT/CP-SAT optimizing `s_2, Φ_2 in {0, 0.5}^2` (since continuous `±1/6` adds zero capacity past half-grid!) to see whether ANY twisted `I_10 × I_10` opens cavities reaching `108` (`gamma_2 = +0.0192`) **via a rule that generalizes cleanly to `n=3->6`**.

**One sharp structural insight emerging directly from Convocation 3:**
Look at the **exact** contrast between **`orb 467/928` (`deg1 = 0`, `min_h(0.6) = 0.5760`)** and **`orb 503` (`deg1 = 9`, `min_h(0.6) = 0.2160`)**: **Move 6a's `[u_1, 0.65]` bulk-phase transition** (`supp_3 = 69 > 2*33` at `s = 0.60`, `Lam_3/Lam_2 = 1.0052`) is the **only** surviving regime in Moves 1–6 where $C_7^{\boxtimes n}$ exhibits a genuinely **delocalized, `n`-independent macroscopic density** (`Lam ~ 0.150` at `s = 0.60`, `0.255` at `s = u_1`) rather than `O(1)` surgery or finite-size artifact. Any upper-bound attempt worth computing next must explain **why the exact bulk free energy at `s = 0.60` stays strictly below `1/\alpha_n`** (i.e., proving **`m_n(0.60) <= (1 - eps)^n / \alpha_n`** — or equivalently **finding a finite-density defect gas in `C_7^{\boxtimes n}` that beats `I_n` at `s = 0.60`!**).
- **Exact falsifier (flips the problem to a clean *primal* check!):** For `orb 467`, `orb 928`, `orb 0`, and `I_108`, does a **finite-density gas of disjoint `deg1`/`K_4` defects** inside `I_n` push $\frac{1}{n}\ln m_n^{\mathrm{gas}}(0.60)$ **below** $\frac{1}{n}\ln(1/|I_n|)$ — matching `supp_3 = 69`? If YES, `s_c >= 0.60` becomes a concrete **primal lower bound** on `m_n(0.60)^{-1}`, isolating exactly how `C_7`'s non-zero defect entropy lowers free energy relative to `C_5`!
