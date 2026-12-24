# Chair A1 — Adversarial Red-Team Audit (Convocation 7, Post-Move-30)

**Chair:** A1 (Adversarial Red-Team Auditor) · **Date:** 2026-12-24  
**Executable evidence:** [`checks/a1_conv7_probes.py`](../checks/a1_conv7_probes.py) · [`checks/a1_conv7_probes.json`](../checks/a1_conv7_probes.json)  
**Run command & exit:** Single-threaded local macOS, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/a1_conv7_probes.py` → **exit `0`, zero warnings (`112.33 s`)**. Zero shared code with Round 1 scripts; zero files modified outside `checks/a1_conv7_probes.{py,json}` and this memo.

---

## 1. Master Verdict Table

| Item | Claim Type | Verdict | Fatal Flaw / Missing Hypothesis / Exact Red-Team Finding |
|---|---|---|---|
| **`Prop T1-0` / `Thm T4-B`** | Theorem (all $H$) | **`SURVIVES`** | **PROVED.** Exact collapse `vt' = vt'_sand = vt'_hsand = vt'_absdom` verified to `<= 5.28e-8` across 10 graphs (incl. complex Hermitian `hsand`). PSD-order escape (`-Z << X << Z` without entrywise `|X| <= Z`) **also collapses** straight back to `vt(H)` (`H_9: 3.313539`, `P29_12: 3.306352`). |
| **`Thm BT-Parseval`** | Theorem (`Theta_lin`) | **`SURVIVES`** | **PROVED** (with normalization note). `E_+* >= (1 + E[Y_-])^2 >= 1` and `E[Y^2] = (F_0^r - 1)(tilde_mu^T W_Z tilde_mu - 1)` verified to `<= 5.94e-13` on `R2_MIN, BT4_0, BT4_best, S41_11_ORIG`. **Note:** `W_Z(d) = sum_u W(u) cos(2pi u.d / 7) = F_0^r * What(d)` must have **`W_Z(0) = F_0^r`**, not `1.0`. |
| **`Thm T3-1a`** | Theorem ($\mathcal{P}_n$ linear codes) | **`SURVIVES`** | **PROVED.** `r*(D(S)) >= 3k - n` holds unconditionally. **Real memo typo caught in `T3-1` §3.3:** threshold is **`7^{-r/3}`**, NOT `7^{-2r/3}` (`r=2 -> 7^{-2/3} = 0.273276`, `r=3 -> 7^{-1} = 1/7 = 0.142857`, and `[3m+2, m+2]` has `r=4 -> 7^{-4/3} = 0.074680`). |
| **`Thm T1-2b`** | Theorem (`core_NPA2`) | **`SURVIVES`** | **PROVED.** `vt(C_7; r_7) = 2.9964728681`, `vt(C_7^2; r_7^{ox 2}) = 8.9788496510` (`mult_err = 1.65e-9`), excluding `X_0^{ox d}` from `core_NPA2(C_7^d)` for all $d \ge 1$. **Minor note:** `H_9` rows `1, 4` have `X_0[1,4] = -0.017122 < 0`; `T1-2`'s `2.924042` requires implicit `max(X_0[u], 0)` renormalization. |
| **`T2-1a`** | Theorem ($\mathcal{P}_n$ all-$n$) | **`SURVIVES`** | **PROVED (and tightened).** Universal constant `C_2 <= 2` improves algebraically to **`C_2 <= 3/2 = 1.5`** (since `r(1-r)/(1-r^2) = r/(1+r) <= 1/2`). Random stress (15k trials each) stays below `1 + vt_q/q` (`Z_5: 1.447214`, `Z_7: 1.473952`). |
| **`T2-2a`** | Theorem + Reduction ($\mathcal{P}_n$) | **`SURVIVES`** | **PROVED identity, pure reduction.** `K_{u1}^{ox n} f = 1`, `Q` PSD doubly stochastic, `M(p) <= alpha`, `F_n(u1^2) >= E_p[||w_x||_2^2] >= exp(-n(h_2(eps) + eps ln 2))`, and `||p||_2^2 <= 7^{-2n/3} => mu/n >= 0.019473` all verified to `<= 7.99e-15`. |
| **`T1-1`** | Paradox 2 mechanism | **`WOUNDED`** | `Prop T1-1a` (`tau_1 = vt`) proved (`<= 4.8e-10`). **Wound:** non-diagonal `beta_eff(H_9^2; F_1)` hits exact `2x2` Cauchy–Schwarz lock **`S_2[u,u]/alpha^2 == 1.000000000`** on all 4 verts of `{1,4}^2`; `lam_min_Q2^{1/2} = 3.313347` closes only `3.8%` of `vt - vt'` even with all `H_9^2` edges free. |
| **`T1-2`** | Seam `S2` / `V_d(C_7)` | **`SURVIVES`** *(narrowed)* | Exact `V_2(C_7) = 10.614924` (`rt = 3.258055 < 10.633271 = 1 + vt'(Nbar(0)) < 11.006916`) holds **even with `r_1 = r_6 > 0`**. **Narrowing kill:** the *1-coord marginal relaxation* `max_{r in F(M_a)} vt(C_7; bar_r)` **collapses to `vt(C_7)`** (`3.317667` at `k = 11.0`, `3.317651` at `k = 10.95`). |
| **`T2-1`** | Paradox 1 mechanism | **`WOUNDED`** | `T2-1a` proved + `T2-1b*` resisted `17/17` non-flat/nonlinear `C_7^3` attacks (`linear_H3` exact `0.286208`). **Wound:** `1/sqrt(2) = 0.707107 > u_1(C_7) = 0.554958`, and `T2-1a` is completely vacuous (`> 1.55`) whenever `E_cond < 0.75` (`p_2*`: `0.5212`). No quantitative link to `T2-1b*` yet. |
| **`T2-2`** | Paradox 1 mechanism | **`SURVIVES`** *(reduction only)* | Zero bugs, machine-precision exact, **pure one-way reduction**: converts `||p||_2^2 <= 7^{-2n/3}` (or `H_gap >= 0.098012`) into `mu/n >= 0.019473`, but does **not** prove `||p||_2^2 <= 7^{-2n/3}` or `H_gap >= c > 0`. |
| **`T3-1`** | Paradox 1 counterexample hunt | **`WOUNDED`** | `D_3` 4-point chiral law (`0.26724377 = 0.977927 * 7^{-2/3}`, `r*=2`) exact (`b0_err = 4.09e-16`). **Wounds:** (1) `7^{-2r/3}` exponent typo in §3.3 (true: `7^{-r/3}`); (2) `43/43` `r*=2` 4-pair subsets in `F_7^3` capped at `0.26724377` (`<= 7^{-2/3}`); (3) non-degenerate `[7,3]` SA found `min |D| = 4` pairs (`r*=2`), no `D_3` realization yet. |
| **`T3-2`** | Paradox 4 LB + `H_9` switching | **`WOUNDED`** | `H_9` structure verified (`0` bad non-edges, 3-colorable, `5` induced `C_5`s, `0` induced `C_7`s). **Wounds:** (1) `vtw(H_9[w+1_2])^{1/5} = 3.260331 > 3.258910` is an **abstract-graph bound only** — vertex `2` is non-adjacent to `{5,6,7,8}` (weight `723`), with zero `C_7^5` embedding; (2) `k=1` `H_9 x H_9bar x C_7` (`567v`) greedy search stalled at trivial `M = 3 I_9` (`rho = 3.0`, `size = 25`). |
| **`T4-1`** | Paradox 1/3/4 FLT architecture | **`WOUNDED`** | 3-way identity (`err <= 1.11e-16`) & `p_alpha` anti-trap proved. **Two major catches:** (1) **Step 3 missing factor `(vt_7/7)^n = 0.473952^n`** (`4.45x` to `41.8x` error on `C_7^{2..5}`); (2) **`C_5^4` nonlinear keyed-flat drops `E_add/M^3` to `0.360000`** (`0.36^k -> 0` on tensor powers while `max_{xi!=0}|phat|^2 = 1.0` and `Theta = vartheta`!), breaking naive `E_add`-based Case B! |
| **`T4-2`** | Paradox 2 `Y_k^odd` dual | **`KILLED`** | **Strictly loses to trivial rank-1 `Y_k^lin` baseline for ALL `k >= 2` on `H_9`!** (`k=2: 3.311543 > 3.311028`, `k=3: 3.313090 > 3.311864`, `k=4: best_a = 0.0` vs `3.312283`.) `WL-T4-2` proves `min ||A_0||_op >= 2.86 * vt(H_9)` (`H_12b` **infeasible** at all gap fractions `5%..99%`). |

---

## 2. Independent Prior-Art Check (`AGENTS.md` Rule 2)

Independent queries (`scripts/atlas_query.py --search` and `scripts/archive_search.py`) confirmed **zero hidden duplicates** of Buckets 1–51 or Conv 5/6 kills among the 8 proposals:
- `atlas_query.py --search`: `0` hits on `"parity Schrijver dual signless Laplacian beta"`, `"Markov coupling reversible fractional tiling"`, `"defect modulated linear code"`, `"neighborhood Schrijver localizer"`, `"PFR additive energy off_0 collision"`.
- `archive_search.py`: confirmed prior art cited honestly where applicable (`vt_7^3 + 7 vt_7^2 - 49 vt_7 + 49 = 0`, `2026-12-19` `Thm 4/6` flat-top/Galois, `Move 24A` `BT` towers, `Move 26A–30B` `H_9`/`RLT-3`/`Thm 30B-1`, `c5_nonlinear_keyed_flat_4d` in `calibration_suite.py`).

---

## 3. Detailed Audit Findings & Exact Probe Numbers

### 3.1 Bonus 1 — `Prop T1-0 == Thm T4-B` (`SURVIVES`, `PROVED`)
- **Proof check:** For complex Hermitian PSD `Z`, the entrywise condition `|X_{ij}| <= Z_{ij}` forces `Z_{ij} in R_{>=0}` for all `(i,j)` (since `|X_{ij}| >= 0` is real). Together with `Z >= 0` PSD, `tr(Z) = 1`, `Z|_E = 0`, `Z` is a valid Schrijver primal, and `Re<J, X> <= |<J, X>| <= sum |X_{ij}| <= sum Z_{ij} = <J, Z> <= vt'(H)`. No edge case escapes.
- **Live check (10 graphs):** `max_diff = max(|vt_sand - vt'|, |vt_absdom - vt'|, |vt_hsand - vt'|)`:
  - `C_5: 7.01e-10`, `C_7: 5.17e-9`, `Cbar_7: 1.04e-8`, `H_8: 5.28e-8`, `H_9: 2.30e-8`, `P29_12: 5.29e-9`, `P37_12: 4.04e-8`, `H_12b: 1.11e-8`, `H_12: 2.67e-8`, `G_27: 1.52e-8` (`vt_hsand` skipped on 27v).
- **Escape killed:** Dropping entrywise `|X| <= Z` in favor of PSD order `-Z << X << Z` (`vt_psd_dom_no_entrywise`) immediately collapses back to **`vt(H)`** (`H_9: 3.31353863`, `P29_12: 3.30635195`), because `Z = X` is PSD-feasible for any `X >> 0`.

### 3.2 `T1-1` — Signless-Laplacian `beta`-Criticality & `odd-F_1` (`WOUNDED`)
- **Proved parts:** `Prop T1-1a` (`tau_1(H) == vt(H)`) verified on all 6 graphs (`H_8: -2.1e-10`, `P29_12: 4.8e-10`, `P37_12: 3.6e-11`, `H_9: -4.5e-12`, `H_12b: 2.0e-10`, `H_12: -1.8e-11`). `H_9` `X_0` has rank `4`, `X_0[1,4] = -0.01712164`, `X_0[1,1] = X_0[4,4] = 0.02820118`, `PX_0 E_{14} PX_0` nonzero eigs `[-0.572601, +0.040732]`, `sqrt(X_0) E_{14} sqrt(X_0)` nonzero eigs `[-0.045323, +0.011080]`, `beta_crit = 0.60712493`.
- **Multiplier check (`T1-1` §1.1 item 2):** At `m = 50`, `beta = 0.5 -> 1.9038 > 1`, `beta = 0.607123 -> 1.4349 > 1`, `beta = 1.0 -> 0.5016 <= 1`.
- **Exact `H_9^2` (`81x81`, zero orbit reduction):** `n_single_F1 = n_odd_F1 = 158`, `n_double_F1 = 2`. `vt'(H_9^2)^{1/2} = 3.30865128`, `vt(H_9^2 + single-F_1)^{1/2} = 3.30869072` (gap to `vt(H_9) = 3.31353862` is `0.004887` vs `0.004848`).
- **Wound (Cauchy–Schwarz lock on `beta_eff`):** Solving `min max_u (Q_1^{ox 2} + S_2)_{uu}` over general `S_2 >= 0` with all `H_9^2` edges free (`Q_1 = Y_p^*(H_9)`, `alpha = 0.17880666`) gives `S_2[u,u] = 0.03197182 = 1.000000000 * alpha^2` identically on all 4 verts of `{1,4}^2`, pushing `lam_min_Q2 = 10.978267` (`rt = 3.313347`, closing only `3.8%` of `vt - vt'` at `k = 2`).
- **Actionable fix:** Move directly to **`H_9^4` `vt'` vs `vt(H_9^4 + odd-F_1)`** on `wick` 32c; stop pursuing single-`F_1` `S_2` cancellation at `k = 2`.

### 3.3 `T1-2` — Coupled Neighborhood Schrijver Localizer `Psi_loc` & `V_d` (`SURVIVES`, narrowed)
- **Proved parts:** `Thm T1-2b` confirmed (`vt(C_7; r_7)` primal `= 2.9964728681`, dual `= 2.9964728681`; `vt(C_7^2; r_7^{ox 2}) = 8.9788496510`, `mult_err = 1.65e-9`; `d=1: Psi_loc = 3.0000 <= 5.2894`; `d=2: Psi_loc = 8.9892 <= 10.8761`).
- **Calibration (`C_5, C_7, Cbar_7, H_9, G_27`):** All match (`G_27: 1 + vt'(Nbar) = 7.0000, vt(r_u) = 6.984045`; `C_5: 2.0, 1.994412`; `Cbar_7: 2.0, 1.998642`). **Implicit-normalization catch on `H_9`:** rows `1, 4` of `X_0(H_9)` contain negative entry `X_0[1,4] = -0.017122`; normalizing `max(X_0[u], 0)` recovers `min/max vt(H_9; r_u) = 2.924042 / 2.996552` (whereas dividing by `sum X_0[u]` and dropping negative entries yields `3.459821` because the positive sum is `1.1832`).
- **Exact `V_2(C_7)` vs killed 1-coord marginal relaxation:**
  - `V_2(C_5)` positive control at `k = 5`: `sumW = 16.000000` (**PASS**).
  - **`V_2(C_7) = 10.614924` (`rt = 3.258055`)** (strictly between `core_NPA2 = 10.302820` and `1 + vt'(Nbar(0)) = 10.633271 < 11.006916 = vt(C_7)^2`), with `r_full_bar_1_plus_6 = 0.246239`, `vt(C_7; r_full_bar) = 3.313315`, `vt(C_7; r_nbar_bar) = 3.279377`.
  - **1-coord marginal relaxation KILLED:** `Ma_C7_2_max_r16` shows `M_a`-feasible rows on `C_7^2` sustain `r_1 + r_6 = 0.285854` and **`vt(C_7; r_full_bar) = 3.31766697` (`== vt(C_7)` to `2.4e-7`)** at `k = 11.0` (`3.317651` at `k = 10.95`, `3.317444` at `k = 10.8`). Mixing just `eps = 0.2` of `u_{1,6}` into `r_7` jumps `vt(C_7; r)` from `2.996473` to `3.250949`.
- **Actionable fix:** Retain **only** the full multi-coordinate `V_d(C_7)` (never the 1-coord marginal relaxation) and test `V_3(C_7)^{1/3}, V_4(C_7)^{1/4}` on `wick` 32c.

### 3.4 `T2-1` — Variance-Defect & Chebyshev–Toeplitz Phase-Coherence Lock (`WOUNDED`)
- **Proved & tightened:** Universal `C_2 <= 2` in `T2-1a` step (3) sharpens to **`C_2 <= 3/2 = 1.5`** unconditionally (`|v| <= 1 - r^2` and `r(1-r)/(1-r^2) = r/(1+r) <= 1/2` for all `r in [0,1]`). Random stress (`15,000` trials each): `Z_5` max `1.4472135946 <= 1.4472135955 = 1 + vt_5/5`; `Z_7` max `1.4739524582 <= 1.4739524582 = 1 + vt_7/7` (both tight at `1/2(delta_0 + delta_2)`).
- **`T2-1a` verified on all 4 laws:** `C5_2_I5` (`E_cond=1, rho1=0.61803, rho2=0, UB=0.70711, T_min=0.1260`), `C7_3_H3` (`E_cond=1, rho1=0.28621, rho2=0, UB=0.70711, T_min=0.5369`), `C7_2_p2*` (`E_cond=0.52119, rho1=0.70366, rho2=0.25040, UB=1.5569, T_min=0.0191`), `C7_1_p1` (`E_cond=0.30798, rho1=1, rho2=1, UB=2.2347, T_min=0`).
- **Weakest lemma `T2-1b*` attack (non-flat `p_{-j} in P_2` on `C_7^3`):** All `17` nonlinear / perturbed / quadratic `f` candidates were **strictly infeasible** (`linprog` infeasible even over unrestricted `p_{-j} in P_2`!); only `linear_H3_(2,4)` succeeded, giving exact `Gamma = 0.2862082642`. `p_2*` with `H_3` has `err = 1.2056` (best shift `[3,0]: 1.2056`); 12-start SA over `f` on `supp(p_2*)` stopped at `err = 1.0582`.
- **Why `WOUNDED`:** `1/sqrt(2) = 0.707107 > u_1(C_7) = 0.554958`, and `T2-1a` becomes vacuous (`> 1.55`) whenever `E_cond < 0.75`. It cannot close Paradox 1 until coupled with a quantitative version of `T2-1b*` holding for `E_cond` bounded away from `1` (or an independent proof pushing minimizers to `E_cond -> 1`).

### 3.5 `T2-2` — Reversible PSD Markov Coupling & Entropy–`mu/n` Bridge (`SURVIVES`, pure reduction)
- **Every identity verified to `<= 7.99e-15`:**
  - `C5_2_I5`: `kf_err=2.2e-16, row_err=5.6e-17, id_err=1.1e-16, F0=1, F_u1sq=1, eps=0, H_gap=0, M_p=5, min_eig_S=1`.
  - `C7_1_p1`: `kf_err=3.3e-15, id_err=5.6e-16, F0=0.76589, F_u1sq=0.89581, E[||w_x||_2^2]=0.70974 >= 0.49338, eps=0.23411, H_gap=0.32838 <= 0.56861, M_p=2, min_eig_S=0.04273`.
  - `C7_2_p2*`: `kf_err=8.0e-15, id_err=3.3e-16, F0=0.69534, F_u1sq=0.84381, E[||w_x||_2^2]=0.61297 >= 0.28564, eps=0.19403, H_gap=0.22401 <= 0.51225, M_p=2, min_eig_S=0.01117`.
  - `C7_3_H3`: `kf_err=6.7e-16, id_err=5.0e-16, F0=0.74525, F_u1sq=0.78879, E[||w_x||_2^2]=0.58785 >= 0.10729, eps=0.25475, H_gap=0.09801 <= 0.59406, M_p=7, min_eig_S=0.51573`.
- **Bridge & `G_27` calibration:** `H_gap >= ln(7^{2/3}/vt_7) = 0.09801155 => eps_star >= 0.01947296` (exact). `K_{G27} = I + 0.2 A_{G27}` has `min_eig = -2.96e-16, max_eig = 3.0, row_sum = 3.0, 27/row_sum = 9.0` (exact).
- **Red-team distinction:** `T2-2` is a **100% sound reduction**, **not** a proof lever by itself: it does not establish `||p||_2^2 <= 7^{-2n/3}` or `H_gap >= c > 0`.

### 3.6 `T3-1` — Defect-Modulated Linear-Code Family & `D_3` Law (`WOUNDED`)
- **Verified exact:** `|D|=2` achieves `0.3676777844 = 1.345445 * 7^{-2/3}` (`b0_err=1.53e-16`), killed by `Thm T3-1a` (`r*(D) >= 3k - n`). `D_3 = {(1,0),(0,1),(1,3)}` has **`r*(D_3) = 2`** (checking all 3 nonzero scalings `a in {1,2,3}`!) and exact 4-point chiral `||f*||_2^2 = 0.2672437683 = 0.977927 * 7^{-2/3}` (`b0_err = 4.09e-16`; memo's rounded 8-digit vector gives `0.2672437687`, `b0_err = 3.54e-9`).
- **Real algebraic typo caught (§3.3):** Memo wrote `max ||f||_2^2 <= 7^{-2r/3}` and `r=3` threshold `7^{-4/3}` for `[3m+2, m+2]`. Exact algebra: `7^{k - n/3} = 7^{(3k-n)/3} <= 7^{r/3}` gives threshold **`7^{-r/3}`** (`r=2 -> 7^{-2/3} = 0.273276`, `r=3 -> 7^{-1} = 1/7 = 0.142857`, and `[3m+2, m+2]` has `r = 3k - n = 4 -> 7^{-4/3} = 0.074680`).
- **Weakest-lemma attack (`F_7^3`):** `43/43` `r*=2` 4-pair subsets capped at **`0.2672437683 = 0.977927 * 7^{-2/3}`** (zero breaks above `0.273276`, e.g. `[(1,0,0),(0,1,0),(0,0,1),(6,0,3)]`). Note `30/30` random `6–8`-pair subsets in `F_7^3` still had `r* <= 2` (`0` `r*=3` instances sampled — need structured or `>= 10`-pair defects to hit `r*=3`). Non-degenerate `[7,3]` SA (`30` starts, no zero rows in `M`) found `min |D| = 4` projective pairs (`r*=2`, `D = [(0,1,-1),(1,1,1),(1,2,0),(2,-2,-1)]`); realizing `D_3` (`|D|=3`) in `[7,3]` / `[10,4]` remains open for `wick`.

### 3.7 `T3-2` — `H_9[w]` Blowup & `M_k(H_9)` Switching (`WOUNDED`)
- **Verified structure:** `H_9` has `0` bad non-edges to `C_7`, exact 3-coloring `I_0={0,3,6}, I_1={1,4,7}, I_2={2,5,8}`, `5` induced `C_5`s (incl. `[0,5,6,7,8]`), `0` induced `C_7`s.
- **Wounds:**
  1. `vtw(C_5[359,19,8,8,348])^{1/5} = 3.2589102248`; adding weight `1` to vertex `2` raises abstract `vtw(H_9[w + 1_2])^{1/5} = 3.2603312707` (`+0.001421`). **This is NOT a lower bound** — vertex `2` is non-adjacent to `{5,6,7,8}` (combined weight `8+8+348+359 = 723`!), so embedding `H_9[w + 1_2]` into `C_7^5` requires an independent vertex avoiding all `723` vertices of `I_5 union I_6 union I_7 union I_8` — unverified and likely impossible on `C_5[P^*]`'s fixed `d=5` embedding.
  2. On `k=1` `H_9 x H_9bar x C_7` (`567v`), `M = 3 I_9` is valid (`rho = 3.0`), and 40 randomized greedy IS constructions stalled at `best_rho = 3.0` (`best_size = 25 < 27`).

### 3.8 `T4-1` — FLT-Style Contradiction Architecture (`WOUNDED`)
- **Proved parts:** Exact 3-way identity `F_0 + vt * off_0^{(j)} + mu_j = vt^n <p, L_{u1}^{ox n} p>` verified to `<= 1.11e-16` on all 4 laws (`C5_2_I5: (1,0,0)`, `C7_1_p1: (0.76589, 0, 0.23411)`, `C7_2_p2*: (0.69534, 0.11062, 0.19403)`, `C7_3_H3: (0.74525, 0, 0.25475)`). `p_alpha` anti-trap verified (`n=20, x=0.05`: `ln F_{u1}/n = 0.06566, ln F_0/n = 0.05000`, `max p_alpha = 1.02e-5 >> 1.04e-10`).
- **Major Catch #1 (Step 3 missing factor `(vt_7/7)^n`):** With `mu_n(xi) = (M_n/7^n)|phat(xi)|^2`, exact algebra gives `sum_{xi in B_0 \ {0}} tilde_lambda^{ox n} mu_n(xi) = (vt_7^n - M_n)/7^n = (vt_7/7)^n (1 - e^{-n delta_n ln vt_7})`. Memo omitted `(vt_7/7)^n = 0.473952^n`:
  - `C7_2_I10`: exact `0.020549` vs memo `0.091480` (`4.45x` off);
  - `C7_3_I33`: exact `0.010254` vs memo `0.096318` (`9.39x` off);
  - `C7_4_I108`: exact `0.005478` vs memo `0.108559` (`19.8x` off);
  - `C7_5_I367`: exact `0.002079` vs memo `0.086934` (`41.8x` off).
  *(Good news: the true constraint is exponentially tighter!)*
- **Major Catch #2 (`C_5^4` nonlinear keyed-flat breaks `E_add`-based Case B!):**
  - `C5_2_I5 (5)`: `E_add/M^3 = 1.000000`, `max |phat|^2 = 1.000000`
  - **`C5_4_keyed_flat (25)`: `E_add/M^3 = 0.360000`**, `max |phat|^2 = 1.000000`! (Tensor powers give **`E_add/M^3 = 0.36^k -> 0` exponentially** while sitting strictly in `F_{4k}(0)` with `Theta(C_5) = vartheta(C_5)`!)
  - `C7_2 (10)`: `E_add/M^3 = 0.494000`, `max |phat|^2 = 0.599221`, `ln(M/vt^d)/d = -0.04797`
  - `C7_3 (33)`: `E_add/M^3 = 0.238556`, `max |phat|^2 = 0.421521`, `ln(M/vt^d)/d = -0.03376`
  - `C7_4 (108)`: `E_add/M^3 = 0.204380`, `max |phat|^2 = 0.466124`, `ln(M/vt^d)/d = -0.02873`
  - `C7_5 (367)`: `E_add/M^3 = 0.136466`, `max |phat|^2 = 0.442102`, `ln(M/vt^d)/d = -0.01819`
  - `C7_3_H3 (49)`: `E_add/M^3 = 1.000000`, `max |phat|^2 = 1.000000`, `ln(M/vt^d)/d = +0.09801`
  - *Required fix:* Case B **cannot** be stated in terms of raw `E_add/M^3`; it must use `max_{xi != 0} |phat|^2` / Gowers `U^3` / nonlinear-keying-invariant slice energy!
- **RLT-2+PSD check:** On `C_7^2`, translation-invariant RLT-2+PSD already collapses (`F_0 = 1.0, vt*off_0 = 0.0, mu = 0.0` both plain and forced). Testing `off_0^{(j)} = 0` inside **RLT-3** (`C_7^{3,4}`) remains open for `wick`.

### 3.9 `T4-2` — Parity-Eliminated Schrijver Dual `Y_k^{odd}` (`KILLED`)
- **Exact `k=2` audit matches memo:** `H_9` has `neg_A0_E = 0`, `max_NE2 = 0.0`, `||A_0||_op = 9.5455`, `||B||_op = 0.1788`; `P29_12, P37_12, H_12b, H_12` all have `neg_A0_E in {4, 6, 8}` and `max_NE2 in [0.013, 0.268]`.
- **Killed by trivial rank-1 baseline `Y_k^lin = vt^{(k-1)/k} vt'^{1/k}` on `H_9`:**
  - `k=1` (`9`): `Y_1^odd = 3.308519` (`100%`) vs `Y_1^lin = 3.308519` (`100%`).
  - `k=2` (`81`): `Y_2^odd = 3.311543` (`39.7%` closed, `best_a = 0.775`) **LOSES to `Y_2^lin = 3.311028` (`50.0%` closed)**.
  - `k=3` (`729`): `Y_3^odd = 3.313090` (`8.9%` closed, `best_a = 0.50`) **LOSES to `Y_3^lin = 3.311864` (`33.3%` closed)**.
  - `k=4` (`6,561`): `Y_4^odd` (`a=1`): `3.341721 > vt(H_9)` (`best_a = 0.0`, `0.0%` closed) **LOSES to `Y_4^lin = 3.312283` (`25.0%` closed)**.
- **Escape killed (`WL-T4-2` `min ||A_0||_op` SDP):**
  - `H_9`: `9.4725` (`5%` gap) → `9.4804` (`25%`) → `9.4921` (`50%`) → `9.5378` (`99%`), i.e. **`2.86x–2.88x` above `vt(H_9) = 3.3135`**!
  - `P29_12`: `12.6289–12.7140` (`3.82x–3.85x`), **infeasible** at `99%`.
  - `H_12b`: **INFEASIBLE** at ALL four gap fractions (`5%, 25%, 50%, 99%`).
  - `H_12`: `12.6113–12.7028` (`3.80x–3.83x`).
- **Conclusion:** Valid finite-`k` identity, **dead** as an asymptotic tool for Paradox 2. Do not spend `wick` compute on uncompensated `Y_k^{odd}`.

### 3.10 Bonus 2 — `Thm BT-Parseval` (`SURVIVES`, `PROVED`)
- Verified machine-precision exact on all 4 tested `[2r, r]` codes (with `W_Z(d) = F_0^r * What(d)` so `W_Z(0) = F_0^r`):
  - `R2_MIN (r=2)`: `EY=1.0, E_+*=1.170372 >= 1.040872, EY^2=1.1889464782, err=2.22e-15`.
  - `BT4_0 (r=4)`: `EY=1.0, E_+*=1.247371 >= 1.057199, EY^2=1.2881096837, err=1.51e-14`.
  - `BT4_best (r=4)`: `EY=1.0, E_+*=1.122188 >= 1.035375, EY^2=1.1815888080, err=5.55e-15`.
  - `S41_11_ORIG (r=4)`: `EY=1.0, E_+*=1.060463 >= 1.005977, EY^2=1.0624515622, err=5.94e-13`.

---

## 4. Prioritized Survivor Actions for Chair A2 Synthesis

1. **Close immediately (zero further `wick` compute):** single-copy Schrijver sandwiches (`Prop T1-0 / Thm T4-B`, plus PSD-order variant), uncompensated `Y_k^{odd}` (`T4-2`), `k=2` single-`F_1` `S_2` cancellation (`T1-1`), and the 1-coord marginal relaxation of `T1-2`.
2. **Highest-leverage `wick` 32-core targets (`CUDA_VISIBLE_DEVICES=""`):**
   - **`T1-2` (`V_3(C_7)^{1/3}, V_4(C_7)^{1/4}`):** Full multi-coordinate coupled localizer (pure-FFT circulant `M_a` + `uint8 Z/256Z` orbits).
   - **`T1-1` (`H_9^4` `vt'` vs `vt(H_9^4 + odd-F_1)`):** Exact `B_4` orbit reduction to settle Paradox 2 scaling.
   - **`T4-1` (fixed Case B + `RLT-3` `off_0^{(j)} = 0`):** Evaluate `max |phat|^2`, Gowers `U^3`, and coset densities on `C_7^{6,7,8,10}` (with `C_5^4` keyed-flat as control!) and add `off_0^{(j)} = 0` to `RLT-3 C_7^{3,4}`.
   - **`T3-1` (`[7,3]`/`[10,4]` `D_3` search + structured `r*=3` vs corrected `7^{-1} = 1/7`):** Hunt for a concrete `P_n` witness breaking `7^{-2n/3}`.
