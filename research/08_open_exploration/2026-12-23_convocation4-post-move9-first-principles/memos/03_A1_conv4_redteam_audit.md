# Convocation 4 — Chair A1 Memo: Post-Move-9 Adversarial Red-Team Audit

**Date:** 2026-12-23 · **Chair:** A1 (Adversarial Red-Team Auditor, Chair 3 of 4)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean LB `3.258840066218353`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`); log-gap `ln(vartheta/C23) = 0.0178903522`.  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Probe script & receipt:** [`checks/a1_conv4_probes.py`](../checks/a1_conv4_probes.py) · [`checks/a1_conv4_probes.json`](../checks/a1_conv4_probes.json) (`0.73 s`, `-B -W error`, dense `N <= 343`, `< 40 MB` RAM).

---

## Executive Verdict Summary

| Item / Proposal | Verdict | Decisive Quantitative Evidence |
|---|---|---|
| **T1 `R_lin_avg` kill table** | **`SURVIVES`** | Verified verbatim (`a=0.20..0.526048`): `R_lin/n = -0.0309..-0.0508` at zero gap; demands `minG_lin = 0.0419..0.0608/c` (`2.3×–3.4×` full corridor `0.017890`). |
| **T1 `R_phi` low-$\bar\alpha$ loss claim** | **`KILLED`** | Jensen error caught by T2: on `{0}+a*` mix (`mean a=0.34, w*=0.6463`), `R_phi` loses **`0.64%`** (`minG_phi = 0.0013` — `14×` below `0.017890`), NOT `16.9%` (`0.0407`). |
| **T1 Host-Graph Lemma** | **`SURVIVES`** | Verified verbatim: `ln(3.5)/ln(7) = 0.643793 > ln(vartheta(C_7))/ln(7) = 0.616299` (`+0.027494`). |
| **T2 Move 8a submult. catch** | **`SURVIVES`** | Verified directly against `move8a_results.json`: `L_4, L_5, L_6` at `r=1.04` (`+0.00168, +0.00113, +0.00272`) and `L_4, L_6` at `r=1.0812` (`+0.00150, +0.00112`) are local-basin artifacts; `I_367` genuinely beats `0.4L_2+0.6L_3` at `r=1.0812` (`-0.00178`) and `1.12` (`-0.00701`). |
| **`T1-C4-1`** (`TC(q_X)` identity) | **`WOUNDED`** | Exact identity (`C_5^2 I_5: TC=0.0000`), **but** zero non-polymatroidal / non-Bucket-07 upper bound on `TC` is proposed; `n3_base` puts **`0.4960/c`** into `TC` (`12×` `P_2`'s `0.0414`). Diagnostic coordinate system only. |
| **`T1-C4-2`** (`p*` `C_5[q]` + `Q_H` `minrk`) | **`WOUNDED`** | (1) `q/|q|` bug gives `366.8567` vs exact `theta_w = 367.5886` (`p*_Lov`); (2) **`H_f^F(C_5[q]) = 371 > 367.5886` already proved** (`Step-19 Thm D1`); (3) **`H_f(Q_H)` already bracketed `[sqrt(21), 49/8] = [4.5826, 6.125]`** (`PHASE4_SYNTHESIS.md`); linear `I+cA` on `Q_H` gives `F_2:49, F_3:30, F_7:35, R:43`. Non-linear `minrk(Q_H)` (`<= 5` kills `Q_H` equality one-way) remains untried. |
| **`T2-C4-1`** (`A_phi` arch-gap) | **`WOUNDED`** | Exact identity (`C_5^2 I_5: A_phi=0.0000`), **but** real `P_2, P_3`, and `s=0.560` bulk points are **`93.0%–100.0%` asymmetric 3-support** — NOT 2-support or `a*`! **`A_phi/c = 0.0304` (`s=0.560`), `0.0382` (`P_3`), `0.0472` (`n3_base`), `0.0594` (`P_2`)** — all **1.7×–3.3× larger than the entire corridor gap `0.017890`!** |
| **`T2-C4-2`** (Multi-seed `L_n^*(s)` crossing) | **`SURVIVES`** | Cleanest falsifier of Conv 4: zero prior art, fixes Move 8a's local-basin bug, exact `C_5^2` control (`1.11e-16`), isolates whether `I_367`/`I_{1120}` erodes `p_2`-bulk down to `r = 1.005..1.04`. |

---

## 1. Dual Prior-Art Checks (`atlas_query.py` & `archive_search.py`)

- `atlas_query.py --search "minrk" / "entropy" / "Haemers" / "weighted"` $\to$ confirmed Buckets 02, 06, 07, 08, 11, 14, 16, 20–26, 29, 33, 39, 41–42, 45–46 + Seams `S1, S6`.
- **`archive_search.py "Q_H minrk OR H_f(Q_H) OR minrk(Q_H)" --all`** $\to$ caught **`PHASE4_SYNTHESIS.md#L30-L45`**: `H_f(Q_H)` is already bracketed `[sqrt(21), 49/8] = [4.5826, 6.125]` (best explicit `G_p` value `6.398402 > vartheta(Q_H)`).
- **`2026-12-18_weighted-c5-type-adaptive/README.md`** $\to$ caught **`Step-19 Thm D1`**: `H_f^F(C_5[q]) = max(alpha_w, |q|/2) = 371 > 367.588558 = theta_w` already proved! Also confirmed `p*_Lov = (0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087)` and `lambda(C_5, p*_Lov) = 0.141752247105`.
- `archive_search.py "359 19 8 8 348 OR 0.700903 OR 3.2589102"` $\to$ `0` hits (FTS tokenization); direct README read confirmed all constants verbatim.
- `archive_search.py "TC(q_X) OR total correlation u_1 OR A_phi OR arch gap"` & `"L_4 <= L_2 OR submultiplicative L_n OR p_2 otimes p_3"` $\to$ confirmed `TC`, `A_phi`, and `L_4 <= L_2` multi-seed crossing have **zero** prior runs (only `W5_SP.md` noted marginal-product fails on `I_33` at `0.60`).

---

## 2. Exact Probe Verification & Critique by Proposal

### 2.1 Audit of T1's `R_lin_avg` Kill, T2's `{0}+a*` Correction, & `T1-C4-1` / `T2-C4-1`
Probe 1 reproduced T1's entire ternary table (`a=0.20..0.526048`) and T2's `{0}+a*` mixture identically:
- **At `a = 0.34` (marginal):** `lin_loss = 19.9%` (`Rlin(0) = -0.0398`, `minG_lin = 0.0497`), `phi_loss = 16.9%` (`Rphi(0) = -0.0338`, `minG_phi = 0.0407`).
- **At `{0}+a*` mix (`mean a = 0.34, w* = 0.6463`):** `lin_loss = 16.4%` (`Rlin(0) = -0.0329`), **`phi_loss = 0.64%` (`Rphi(0) = -0.0013`, `minG_phi = 0.0013`)**. T2's Jensen critique of T1 is **100% verified**.

**Now the brutal probe result against BOTH `T1-C4-1` AND `T2-C4-1`:**

| Case (`q, s`) | `H-L/c` | `R_phi/c` | **`A_phi/c` (`%H`)** | `2supp%` | **`asym3%`** | `Lam` | `TC/c` | `KL1/c` | `ch_err` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_2_I5` (`u_5`) | `0.0000` | `0.0000` | `0.0000` (`0.0%`) | `100.0%` | `0.0%` | `0.0000` | `0.0000` | `0.8047` | `2.2e-16` |
| `C7_2_P2` (`u_1`) | `0.6198` | `0.5604` | **`0.0594`** (`6.8%`) | `0.0%` | **`100.0%`** | `0.4404` | `0.0414` | `0.0855` | `6.1e-11` |
| `C7_3_n3base` (`u_1`) | `0.0980` | `0.0508` | **`0.0472`** (`19.0%`) | `66.7%` | `0.0%` | `0.2547` | **`0.4960`** | `0.1526` | `2.2e-16` |
| `C7_3_P3_u1` (`u_1`) | `0.6613` | `0.6230` | **`0.0382`** (`4.0%`) | `0.0%` | **`99.1%`** | `0.5001` | `0.0681` | `0.0172` | `8.7e-05` |
| `C7_3_I33_s0.560` | `0.2735` | `0.2432` | **`0.0304`** (`7.3%`) | `0.0%` | **`93.0%`** | `0.2472` | `0.1800` | `0.2979` | `4.8e-04` |
| `C7_3_I33_s0.577` | `0.1998` | `0.1826` | **`0.0177`** (`5.7%`) | `0.0%` | **`72.4%`** | `0.1962` | `0.1751` | `0.3922` | `1.2e-03` |
| `C7_3_I33_s0.600` | `0.1561` | `0.1441` | **`0.0126`** (`5.3%`) | `0.0%` | **`62.5%`** | `0.1581` | `0.1581` | `0.4738` | `1.6e-03` |

*(Honest disclosure: FW on `P_3` and `I_33` `s=0.56..0.60` terminated slightly off-KKT at `ch_err = 8.7e-5 .. 1.6e-3`, negligible vs. `A_phi = 0.0126..0.0594`. Note `KL1/c` for `s != u_1` uses $\mu_s(d) = s^{|d|}/(1+2s)$.)*

- **`T2-C4-1` (`WOUNDED`):** T2's own `< 60 s` kill criterion stated *"if `A_phi/n >= 0.018` persists across non-crystal low-entropy / bulk minimizers, even `R_phi` is dead on zero-gap codes."* **Probe 1 just triggered that exact alarm:** `A_phi/c` is **`0.0594`** (`P_2`), **`0.0472`** (`n3_base`), **`0.0382`** (`P_3`), **`0.0304`** (`I_33, s=0.560`), and **`0.0177`** (`I_33, s=0.577`), with `93%–100%` asymmetric 3-support rows on the bulk/face points! `R_phi` loses more than the entire corridor gap (`0.017890`) in the very regime approaching `u_1`.
- **`T1-C4-1` (`WOUNDED`):** Algebraically exact, **zero** proof engine — `TC/c` varies wildly from `0.0414` (`P_2`) to `0.4960` (`n3_base`, `89%` of the KL deficit), and any polymatroidal / 2-body / Shearer bound on `TC` hits Bucket 07 (`3.5`).

### 2.2 Audit of `T1-C4-2` (`p*` Weighted `C_5` & `Q_H` `minrk`) — **`WOUNDED`**
1. **Host-Graph Lemma (`SURVIVES`):** Verified `ln(3.5)/ln(7) = 0.643793 > ln(vt_C7)/ln(7) = 0.616299` (`+0.027494`).
2. **`q/|q|` vs `p*_Lov` bug verified directly on Marton's SDP:**
   - `q/|q| = [359,19,8,8,348]/742`: `lam = 0.193523`, `exp(lam + E[ln q]) =` **`366.8567`** (misses `theta_w = 367.5886`!).
   - `p*_Lov = [0.700903,0.013184,0.010228,0.008450,0.267235]`: `lam = 0.141752`, `exp(lam + E[ln q]) =` **`367.5886`** (exact!). `theta_w^(1/5) = 3.2589102` (vs. `C23 d=700 = 3.2588408`).
3. **Prior-art kills:** `H_f^F(C_5[q]) = 371 > 367.5886` is **already proved** (`Step-19 Thm D1`), and `H_f(Q_H)` is **already bracketed `[sqrt(21), 49/8] = [4.5826, 6.125]`** (`PHASE4_SYNTHESIS.md`).
4. **Quick `Q_H` linear-combination `minrk` screen (`N = 49`):** `I + c*A` achieves `F_2: 49`, `F_3: 30 (c=1)`, `F_7: 35 (c=4)`, `R: 43` (11 distinct eigenvalues: `[-6.4058(6), -2.3351(6), -2(6), -1.5157(2), -1.2470(6), -0.8291(2), 0.4450(6), 1.8019(6), 2.7409(6), 10.3448(2), 26(1)]`). Every trivial linear fit is `>= 30 >> vartheta(Q_H) = 5.2168`; testing non-linear `minrk(Q_H)` (`<= 5` kills `Q_H` equality one-way) remains open and cheap (`N=49`).

### 2.3 Audit of Move 8a Submultiplicativity Catch & `T2-C4-2` — **`SURVIVES`**
Direct readout of [`move8a_results.json`](../../2026-12-23_move8a-s1-d456-defect-gas-extensiveness/move8a_results.json) confirms T2's submultiplicativity catch verbatim:
- **`r = 1.040000` (`s = 0.5772`):** `L2 = 0.00690, L3 = 0.00830` | `L4 = 0.00859` (**`+0.00168` LOCAL**), `L5 = 0.00887` (**`+0.00113` LOCAL** vs `0.4L2+0.6L3 = 0.00774`), `L6 = 0.00963` (**`+0.00272` LOCAL**).
- **`r = 1.081163` (`s = 0.6000`):** `L2 = 0.01306, L3 = 0.01487` | `L4 = 0.01456` (**`+0.00150` LOCAL**), **`L5 = 0.01237` (`-0.00178` BEATS `0.01415`!)**, `L6 = 0.01418` (**`+0.00112` LOCAL**).
- **`r = 1.120000` (`s = 0.6216`):** `L2 = 0.02256, L3 = 0.01962` | **`L4 = 0.01878` (`-0.00379` BEATS)**, **`L5 = 0.01379` (`-0.00701` BEATS)**, **`L6 = 0.01672` (`-0.00290` BEATS)**.

Fresh `d=2, 3` multi-seed curve across `r = 1.005..1.12` (`C_5^2` control: `1.11e-16` identically everywhere; finite-diff `Lam = (s/n m) dm/ds`):
- `r=1.005`: `L2=0.00139 (Lam=0.2750)`, `L3=0.00135 (Lam=0.2550)`
- `r=1.010`: `L2=0.00265 (Lam=0.2616)`, `L3=0.00258 (Lam=0.2415)`
- `r=1.020`: `L2=0.00467 (Lam=0.2270)`, `L3=0.00475 (Lam=0.2186)`
- `r=1.040`: `L2=0.00767 (Lam=0.1851)`, `L3=0.00859 (Lam=0.1946)` *(Note: Move 8a's tighter `L2 = 0.00690` is strictly lower, making our `d=4,5,6` local-basin flags even stronger.)*
- `r=1.0812`: `L2=0.01354 (Lam=0.1551)`, `L3=0.01506 (Lam=0.1556)`
- `r=1.120`: `L2=0.01804 (Lam=0.1322)`, `L3=0.01978 (Lam=0.1194)`

**Why `T2-C4-2` is the sole clean `SURVIVES` proposal of Convocation 4:** Running multi-seed `d = 2..6` (comparing `p_2^{\otimes k}` and `p_2 \otimes p_3` against `I_108, I_367, I_{1120}`, plus `d=7` `I_{3686}` if cheap) across `r = 1.005..1.0812` gives an immediate, unconfounded answer on whether `I_{367}`/`I_{1120}` erodes the `u_1^+` bulk slope `Lam_n^*(u_1^+)` or produces a true persistent kink at `s_cross in (0.577, 0.600)`.

---

## 3. Recommended Minimal Next Experiments (Post-Convocation-4)

1. **Primary (`T2-C4-2`, `S1`):** Matrix-free multi-seed `L_n^*(s)` sweep on `d = 2..6` (`p_2^{\otimes k}`, `p_2 \otimes p_3`, and `I_n` basins) at `r = 1.005, 1.01, 1.02, 1.04, 1.06, 1.0812, 1.12` (fixing Move 8a's local-basin trapping cleanly).
2. **Cheap secondary (`T1-C4-2` Part B, `S4`):** Non-linear `minrk(Q_H)` over `F_2, F_3, F_7, Q` (`N = 49`; `<= 5` kills $\Theta(Q_H)=\vartheta(Q_H)$ one-way, calibrating `minrk(G_27) <= 7`).
3. **Do NOT invest further in:** `R_lin_avg` as a zero-gap `S1` target, `R_phi` as a guaranteed `< 0.01789`-loss bound near `u_1` (Probe 1 hit `A_phi/c = 0.0304..0.0594`), `q/|q|` in place of `p*_Lov`, or `H_f^F(C_5[q])` (already `371 > 367.5886`).
