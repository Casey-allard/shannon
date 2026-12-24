# Chair A2 — Reconciled Synthesis & Executable Zero-Matmul Blueprint (Convocation 9)

**Role:** Chair A2 (*Chief Synthesis & Blueprint Architect*) · **Date:** 2026-12-24  
**Campaign:** `research/08_open_exploration/2026-12-24_convocation9-post-move37-review-board-and-blackboard`  
**Inputs Reconciled:** `00_BLACKBOARD_BRIEF.md`, `01_T1`, `02_T2`, `03_T3`, `04_T4`, `05_A1`, and `checks/a1_conv9_probes.json` (AST zero-matmul check: `PASS`, `16,961` nodes, `7.34 s`).  
**Certified Corridor (Unchanged — Both Branches Open):**  
`3.258840066218353` [`Lean 4`, 74 files, 20,010 theorems, `0 sorry`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `u_1 = 0.554958132`, log-gap `0.0178903522`). **Closed obstruction buckets:** `51`.  
**Mandatory Compute Law:** Every Move 38–40 computational engine runs **strictly ZERO `matmul`** (zero `@`, `np.dot`, `np.matmul`, `np.einsum`, `vdot`, `inner`, `outer`, `tensordot`, `kron`, dense BLAS GEMM) — **`uint8 Z/256Z` bitshift + XOR + popcount + ternary LUT arithmetic only**, targeting `wick` (32 CPU cores, `CUDA_VISIBLE_DEVICES=""`).

---

## 1. Reconciled 30-Row Verdict Ledger (All Chair A1 Overrides Enforced)

### Summary Totals

| Verdict | `T1` | `T2` | `T3` | `T4` | **Total** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`SURVIVES (proved)`** | `6` | `3` | `4` | `4` | **`17`** |
| **`SURVIVES`** | `2` | `4` | `3` | `2` | **`11`** |
| **`WOUNDED`** | `0` | `1` | `0` | `1` | **`2`** |
| **`KILLED`** | `0` | `0` | `0` | `0` | **`0`** |
| **Total Audited** | **`8`** | **`8`** | **`7`** | **`7`** | **`30`** |

### Complete 30-Row Ledger

| # | Chair | Item | Scope Tag | Reconciled Verdict | Live Evidence / Enforced Chair A1 Override |
| :---: | :---: | :--- | :--- | :--- | :--- |
| `1` | `T1` | `Thm T1-Krawtchouk-Lock` | `H_9/H_12` | **`SURVIVES (proved)`** | Exact integer Krawtchouk dual check `k=2..10`: `dual_ev = [2^{k-1}, 0, ..., 0, 2^{k-1}]` (`k=10: [512, 0,...,0, 512]`). At `H_9` `(3.309673, 0.014, 0.16588)`: `d+a = 3.461553` (excess `+0.148014` above `vt(H_9)`). |
| `2` | `T1` | `Cor T1-1*-NoGo-AllSeeds` | `H_9/H_12` | **`SURVIVES (proved)`** | Applying M37A `Thm T1-1*-NoGo` to `G' = G^{⊠ m}` with `X_0(G)^{⊗ m}` kills every finite-block factorized `Thm T1-1*` seed of any size `m >= 1`. |
| `3` | `T1` | `Thm T1-PSD-Slack-Gap` | `H_9/H_12` | **`SURVIVES (proved)`** | Exact necessary escape from `NoGo`: `Y_k - Y_1^{⊗ k}` must be **indefinite** on `{1,4}^k` and hold `odd-F_1` mass `>= vt(G)^k - R > 0`. `H_9` `k=50,100,200` locks to `k*(rt-vt) = [-0.02290, -0.02293, -0.02295]`; `M2_rt = 3.268946`, `V_raw_tr = 1.06849`. |
| `4` | `T1` | `Prop T1-S5-Cayley-K4` | `H_9/H_12` / `Track W` | **`SURVIVES (proved)`** | Exact `Cay(S_5, S_{12})`: `N=120, deg=12, inv_closed=True`, `S12_wt={2:5,4:5,5:2}`, `N_id_deg={0:2,2:5,4:5}`, `tri=15`, `cn_non_nbr={0:45,1:22,2:40}`, `30` disjoint `K_4` right cosets, `omega=4`, `vt=30.0` exact, `Aut >= D_5 × S_5` (`1,200`). `3.33%` `vt'<vt` gap (`22×` wider than `H_9`). |
| `5` | `T1` | `Thm T1-TrackM-Supermult-Concavity` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | Exact Fekete supermultiplicativity + `p_* = 1/7` `u_1`-face invariance + concavity of `f(theta)`. **A1 override:** Move 38 must track `beta = 1` and `beta = inf` (`n_cross = 0`) separately. |
| `6` | `T1` | `M37B 8/20 supermult violations` | `Unrestricted Theta < vt` | **`SURVIVES`** | All `8/20` verified: `(4,2):110.5369`, `(4,3):109.4830`, `(5,1):383.8035`, `(6,1):1273.3322`, `(6,2):1232.8527`, `(6,3):1223.2114`, `(6,4):1219.5873`, `(6,5):1217.5839`. **A1 override:** `(5,3)/(5,4)` carry `E_dk = 0.00756 / 0.00184 > 0` (`beta = 1`), unlike `T2`'s `E_dk = 0` product seeds. |
| `7` | `T1` | `P_4/P_5 fiber maximality & (3,1)` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | `P_4`: `w = [0.801938, 0.356896, 0.356896, 0.801938]`, `sum = vt_7 - 1` (`diff = 4.44e-16`). `P_5`: `w = [1.801938, -1.445042, 2.603875, -1.445042, 1.801938]` (negative entries force collapse). `alpha(C_7 ⊠ P_4) = 6` exact. |
| `8` | `T1` | `S3 status & M38-T1A/B / M39-T1` | `Unrestricted Theta < vt` | **`SURVIVES`** | Honest `S3` status (`0` global Vrana `< vt` claimed). `C_5^4` KF `max_err = 0.0`. Bit-packed `C_7^d` and `odd-F_1` `uint8[3]` orbit layouts verified. |
| `9` | `T2` | `Thm T2-M2` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | Lower bound `alpha(C_q^k) * vt_q^{d-k} <= Psi_{d,k}^beta` exact for all `beta >= 0` (`E_dk = 0, n_cross = 0`). **A1 proof patch enforced:** upper bound `Psi_{d,k}^beta <= vt_q^d` holds for all `beta >= u_1` (including `beta = 1`) via **entrywise** dominance `I + beta A >= I + u_1 A >= 0` on `p in Delta(Z_q^d) subset R_+^N` (not Loewner PSD dominance). |
| `10` | `T2` | `Cor T2-M2a` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | Exact `O(k/d)` decay of `log_tot_rt(d,k)` at fixed `k`; `k=1` satisfies `Psi_{d,1}/vt_7^{d-1} = [3.1099, 3.1594, 3.1679, 3.1527, 3.1301]` and `d * log_tot_rt <= ln(vt_7/3) = 0.100650`. |
| `11` | `T2` | `M37B-1` (4 missed optima + collapse claim) | `Unrestricted Theta < vt` | **`WOUNDED`** | **A1 override:** All 4 cited `Unif(Z_7^{d-k}) × I_k` bounds hold (`(4,3):109.4830`, `(6,3):1205.0703`, `(6,4):1188.7469`, `(6,5):1217.5839`), **but** `T2` missed `(4,2),(5,1),(6,1),(6,2)` AND its claim that all `k >= 2` points at `d = 4, 6` collapse onto `max(alpha_d, alpha_k * vt_7^{d-k})` is **FALSE for `beta = 1`**, refuted by `T1`'s `(1,0)×(5,3) = 1,223.2114` (`+18.1411`, `1.01505×`) and `(1,0)×(5,4) = 1,219.5873` (`+30.8404`, `1.02594×`). Only valid if restricted to `beta = inf` (`n_cross = 0`). |
| `12` | `T2` | `Prop T2-M2b` | `Unrestricted Theta < vt` | **`SURVIVES`** | Continuous degenerate valley at `(2,1)` (`beta = 1`) connects `n_cross = 0` (`n_supp = 12, E_dk = 0`) and `n_cross = 4` (`n_supp = 14, E_dk = 0.0156..0.0226`) at exact `7 + vt_7`; `alpha(C_7^2 \ N[P_4]) = 8` exact. |
| `13` | `T2` | `Thm T2-C1` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | Exact closed-form perturbed `Thm T2-C0` ceiling on `C_{0,0,1}`: vertex & adj-pair halfplane bounds verified (`u_1^2 = 0.307979`, `c1_vtx_ub = 0.937332`, `c1_adj_apothem = 0.706663`, `c1_adj_circum = 0.784336`). |
| `14` | `T2` | `Obs T2-I1109` | `Unrestricted Theta < vt` | **`SURVIVES`** | Verified directly from `ShannonC7/Pow6Lower.lean`: `coord 5 = [19,40,327,8,359,8,348]`, `S_2 subset S_4`, `S_0` disjoint, `1,034/1,109 = 93.24%` on `{2,4,6}`, `742 + 367 = 1,109` (numerical observation only — no unverified isomorphism claimed), `|phat(1..3)|^2 = [0.022407, 0.037954, 0.461291]`. **A1 tightening enforced:** exact 2D LP cap is **`0.500097`** (`r = 0.707175`, slack `+0.038805`), **`0.00700` tighter** than `T2`'s `0.507096`. |
| `15` | `T2` | `M37C-1` (`TH(C_5bar)` `B_0(2)=0` LP) | `Track W` | **`SURVIVES`** | **Reconciled with `Prop T3-4d`:** T2's printed `5×5` `T` independently checks out (`row_err = 0.0`, `stat_err = 2.32e-7`, `pr_eq = 0.911603` vs i.i.d. `0.454941`, `exp(h_KS) = 1.226514`, gap `+0.012996` over `1.213518`, `b0_2 = 4.92e-8` vs eye `0.024435`, `b0_3 = 1.62e-4` [`3.0e-5` at `tol=1e-11`]). `B_0(2)=0` is non-empty; `B_0(2)=B_0(3)=0` remains open. |
| `16` | `T2` | `Kernels K1–K4` | `All (zero-matmul)` | **`SURVIVES`** | `K1` 8-lane SWAR `uint64` verified `49/49` single-byte + `2,000/2,000` random (`d=2,3,6,8`); `K2` `MAG_BIT = [0,1,2,4,4,2,1]` verified (`[0,0,0,0,0,3]->4`, `[1,0,0,0,0,3]->5`, `[1,2,3,0,0,0]->7`). |
| `17` | `T3` | `Thm T3-3a` | `Theta_lin(C_7)` | **`SURVIVES (proved)`** | `rt_Dir*` is **super-multiplicative**, NOT multiplicative: `S41` `(1+opt)^2 = 31.828593 < 32.054436` (M37D `S41_x2` LB); `n_neg = 106/2,141` (`min = -0.473466`); Bochner variant collapses `S41` to `1.000000`. **A1 source-code catch:** `move35c_bt_rtdir_lp_wick.py` line 235 passed `R2_MIN` under label `"Bstar_r2"` (`"Bstar_x2_r4"` likewise); true `BSTAR_2 = [[1,0],[5,0]]` has `n_core_nz = 16, f_0(0) = 5.216755 == vt(Q_H)`. |
| `18` | `T3` | `Disc T3-3b` (`C_7^* = 7^3/vt_7^5`) | `Theta_lin(C_7)` | **`SURVIVES (proved)`** | Exact `0.853355553947` (`ln = -0.158578990734`, `0` prior hits). Exact on `R2_MIN`, `R2_MIN_x2` (`C_7^{*2}`), `T2_R2MIN_Bstar`, `R3_MIN`. Bracketed dead-center on `T3/T4_R2MIN_Bstar` (`[0.853002, 0.853538]`, `[0.847533, 0.854988]`). |
| `19` | `T3` | `Prop T3-3c + Conj T3-3d` | `Theta_lin(C_7)` | **`SURVIVES`** | Reconciles M34B vs M37D: `T_m(R2_MIN, B*)` already locks to `(C_7^*)^{1/(2m)} -> 1.0`, and `T2_S41_B4_diag_r8`'s raw ratio `[0.889769, 0.906818]` sits **below** `S41_r4 = 0.922865`. |
| `20` | `T3` | `Erratum T3-4a` | `Q_H one-way` | **`SURVIVES (proved)`** | **A1 source-code catches:** (a) **`Conv 8 A1`** originally set the **pigeonhole-impossible** single-valued `alpha(C_7^2; Q_Hbar) >= 53` benchmark (`|V(C_7^2)| = 49 < 53`, so `7*49 = 343 < 367`!); (b) `move36b_qh_limits_wick.py` line 183 ran only `40` random trials of `greedy_qh2`, missing **`alpha(Q_H^3) >= alpha(Q_H^2) * alpha(Q_H) = 21 × 4 = 84` (`rate 4.379519`) `> 75`**. Exact `Q_H`: `|S|=26, |N[0]|=27, alpha=4, omega=8`. |
| `21` | `T3` | `Thm T3-4b` | `Q_H one-way` / `Theta = vt` | **`SURVIVES (proved)`** | Multi-valued fiber assignment `u |-> S_u` (`|S_u| in 0..4`) is identically `alpha(G ⊠ Q_H)`, lifting by `×7` to `C_7^5`. `floor(vt_7^2 * vt_QH) = 57 >= 53` (`7 × 53 = 371 > 367`, `57 × 7 = 399`). |
| `22` | `T3` | `Prop T3-4d` | `Track W` | **`SURVIVES`** | **Reconciled with `M37C-1`:** M37C JSON confirms `ker_err_P_in_Yw = 3.3487e-4 > tol = 1e-4` (explaining `0/48`, `e_b2 = 3.439e-4`); `C_5^5[(1^5)]` SCS margins are `+1.96e-5..+4.85e-5` (below `1e-4` noise floor — requires `CLARABEL` `tol=1e-9` audit). |
| `23` | `T3` | `Zero-matmul kernels (T3)` | `All (zero-matmul)` | **`SURVIVES`** | `ADD7/MUL7` LUTs, `720.6 KB` `N=7^8` bitset, `CLOSE_QH` (`uint64`), `38×uint64` `C_7^2 ⊠ Q_H`, `18`-bit implicit `Q_H^3`, and `20×uint64` `C_5^7[T_P]` verified. |
| `24` | `T4` | `Thm T4-1R-a` | `Unrestricted Theta < vt` / `Track W` | **`SURVIVES (proved)`** | 3-line polynomial-type pigeonhole eliminates `|T_n(G)| <= (n+1)^{q-1}` and bypasses Sason's `vartheta'` non-multiplicativity trap completely. Properly states exponential requirement `max_P vt'(T_P)/vt(C_7^n) <= e^{-cn}`. |
| `25` | `T4` | `Thm T4-1R-b` | `H_9/H_12` / `Track W` | **`SURVIVES (proved)`** | Verified exact at both `q=5` and `q=7`: `C_7^7[(1^7)]` has `N=5,040, deg=30 = L_7+1, N(id)∩N(sigma)=0, omega=8, chi_f_bar=630.0`. `q=5`: parity edges `(210,210,300), A_5 deg=7, 5 K_4`s cover `10/12` nbrs, `bfs={0:1,1:12,2:62,3:45}`, no-shift greedy `26` (`27` in `T4`, seed variance). |
| `26` | `T4` | `Thm T4-2a` | `Unrestricted Theta < vt` | **`SURVIVES (proved)`** | Local-ring unit-diagonal `Z/2^8Z` fitting rank collapses mod `2` to Bucket 16 (honest Cycle 19 citation). `49/49` `F_2/F_3` ranks verified exact (`G_27: rk_2=rk_3=7`; `C_5^5[(1^5)]: F_2[I+A]=96, F_3[A]=85`). Cvetković inertia `C_5=[2,9,27,81,243,729]`, `C_7={1:3,2:13,3:63,4:320}` exact. |
| `27` | `T4` | `Prop T4-2b` | `Unrestricted Theta < vt` | **`SURVIVES`** | Cleanly separates dead unit-diagonal rings from non-submodular parity masks, non-unit/multi-modulus constraints, and `Z_7^r` core-support entropy. |
| `28` | `T4` | `Thm T4-BT-Conservation` | `Theta_lin(C_7)` | **`SURVIVES (proved)`** | 2-line Poisson-summation proof: every `BT(M_0, B, m)` lift of a zero-edge-leakage base satisfies `sum_u W_M(u) = F_0^{mk}` exactly (`<= 3.55e-15` at `k=2,3,4`; `2.84e-14` at `r=8` across all 8 `B_4` cases; `BSTAR_2` neg ctrl `+2.744`). |
| `29` | `T4` | `T4-3` (`B_4` flatness prediction) | `Theta_lin(C_7)` | **`WOUNDED`** | **A1 override:** All `24/24` `|core_nz|, H, H_2` numbers verified exact (`B=0: 20,448/7.8960` -> `anti_1515: 23,356/8.3332`, `B4_S41: 23,604/8.1877`), **but `T4` missed that `diag_2222`, `diag_1111`, and `B4_S41` ALREADY RAN in Move 37D's `r8_b4_scan`** with **inverted** 1,000-iter `opt_lb` rank: `anti_1111` (`H=8.2113`) **#1** (`[0.983878, 0.991755]`), `diag_1111` (`8.2151`) **#2** (`[0.983455, 0.990358]`), `B4_S41` (`8.1877`) **#3** (`[0.982882, 0.990838]`), and **`diag_2222` (`8.3182`, predicted `>= 0.9855`!) #13/16 (`[0.981659, 0.989783]`)**. Survives only because `ub = 0.989783 > 0.987848`. |
| `30` | `T4` | `T4-4` (`XOR`-parity / `Z_3` patch) | `H_9/H_12` / `Theta < vt` | **`SURVIVES`** | Non-separable `w`-parity conditioning genuinely breaks `T1-1*-NoGo`'s rank-1 `W_1`; `Z_3` balanced-ternary trit-plane rotation verified. Open falsifier at `H_9^{3,4}`. |

### Explicit Mandatory Override Register (Enforced Across Sections 2–5)

1. **`T4-3` (`WOUNDED`):** Drop the claim that `H` alone predicts the 1,000-iter `B_4` leaderboard; only **`anti_1515`**, **`diag_3333`**, and **tightening** `diag_1515` / `anti_1111` / `diag_2222` / `B4_S41` belong in Move 38.
2. **`T2 M37B-1` (`WOUNDED`) vs `T1`:** Move 38 **must** seed Track M with **both** general Fekete products `(d_1, k_1) × (d_2, k_2)` AND `Unif(Z_7^{d-k}) × I_k`, and **always report `beta = 1` separately from `beta = inf` (`n_cross = 0`)** so `(6,3)` (`1,223.2114` vs `1,205.0703`) and `(6,4)` (`1,219.5873` vs `1,188.7469`) are never conflated.
3. **`T2 Thm T2-M2` proof patch:** `Psi_{d,k}^beta(C_q) <= vt_q^d` for `beta >= u_1` follows from **entrywise** dominance `I + beta A >= I + u_1 A >= 0` on `p in Delta(Z_q^d) subset R_+^N` (not Loewner PSD dominance).
4. **`T2 Obs T2-I1109` tightening:** Exact 2D halfplane intersection yields `LP max|phat(3)|^2 = 0.500097` (slack `+0.038805`), replacing `0.507096`.
5. **`M37C-1` + `Prop T3-4d` reconciliation:** Both are verified — Move 37C's `0/48` was caused by `ker_err_P_in_Yw = 3.3487e-4 > tol = 1e-4`; the `B_0(2)=0` polytope is non-empty (`exp(h_KS) = 1.226514`, `b0_2 = 4.92e-8`), while `B_0(2)=B_0(3)=0` remains open (`b0_3 = 3.0e-5..1.62e-4`).
6. **Three historical source-code / benchmark bugs retired:**
   - **Move 35C** `move35c_bt_rtdir_lp_wick.py:235`: label `"Bstar_r2"` (`"Bstar_x2_r4"`) literally executed `R2_MIN`; true `BSTAR_2 = [[1,0],[5,0]]` has `f_0(0) = 5.216755 == vt(Q_H)`, `rt_Dir* = 0.997177`.
   - **Move 36B** `move36b_qh_limits_wick.py:183`: only `40` random trials of `greedy_qh2`, reporting `alpha(Q_H^3) >= 75` instead of trivial certified product **`21 × 4 = 84`** (`rate 4.379519`).
   - **Conv 8 `A1`** (`05_A1_conv8_redteam_audit.md`): propagated the **pigeonhole-impossible** single-valued benchmark `alpha(C_7^2; Q_Hbar) >= 53` (`|V(C_7^2)| = 49 < 53`, max single-valued lift `343 < 367`). Replaced by multi-valued `alpha(C_7^2 ⊠ Q_H) >= 53` (`<= 57`).

---

## 2. Reconciliation of the Four Post-Move-37 Paradoxes

### Paradox 1 — `Thm T1-1*-NoGo` vs Non-Conic / Multi-Body Escape (`H_9/H_12`, `S3`)
- **Why pair cancellation died (completely closed):** `Thm T1-Krawtchouk-Lock` proves that on `{1,4}^k` **even arbitrarily `S_k`-entangled** positive corrections `Z_k = (d I_{14} - a X_{14})^{⊗ k} + P_k` (`P_k >= 0`) lock identically to `((d+a)^k + (d-a)^k)/2` (`d+a = 3.461553 > vt(H_9) = 3.313539`). `Cor T1-1*-NoGo-AllSeeds` kills every finite-block factorized `Thm T1-1*` seed (`m >= 1`). `Thm T1-PSD-Slack-Gap` pinpoints the exact escape requirement inside `S_+`: `Y_k - Y_1^{⊗ k}` **must be indefinite** and carry nonzero `odd-F_1` mass `>= vt^k - R`.
- **What actually survives:** Two distinct non-pair-cancellation levers:
  1. **`Cay(S_q, M_q^{\ne\emptyset} ⊔ {sigma^{\pm 1}})` (`Prop T1-S5-Cayley-K4` + `Thm T4-1R-b`):** Move 37C's `C_5^5[(1^5)]` is vertex-transitive (`Aut >= D_5 × S_5`), has **no** single-pair involution like `H_9`, exact `omega = 4`, `vt = 120/4 = 30`, simplicial-free cyclic shifts (`N(id) ∩ N(sigma) = ∅`), and **`vt' = 29.001813` (`3.33%` gap = `22×` wider than `H_9`'s `0.15%`)**. Its `q = 7` twin `C_7^7[(1^7)]` (`5,040v, deg=30, omega=8, vt <= 630`) is immediately testable on `wick`!
  2. **Non-separable `w`-parity / balanced-ternary `Z_3` Schrijver patching (`T4-4`):** Breaks the rank-1 `W_1` on `[k]\S` that enabled `X_0`'s Cauchy–Schwarz pairing.
- **Honest gap to `S3`:** Neither `H_9` nor `Cay(S_5, S_{12})` yields an unrestricted global bound `< vt(C_7)` directly (`vartheta'` is not `⊠`-submultiplicative). The **only** global non-conic candidate in our portfolio that bypasses Buckets `16 + 38 + 39` automatically is **Track M** (`Theta_mix(theta)`), while `Thm T4-1R-a` provides the polynomial-type pigeonhole bypass for `vt'` on `C_7^n[T_P]`.

### Paradox 2 — `S1 + S6` Track M Global Jump vs `T4-1` Case A Refutation (`Unrestricted Theta < vt`)
- **Why `(6,1) = 1,258.11 > 367 * vt_7` happened (completely demystified):** `Cor T2-M2a` proves `Psi_{d,1}/vt_7^{d-1} in [3.1099, 3.1679]` and `log_tot_rt(d, 1) <= 0.100650/d -> 0` for **every** fixed `k` (`367 * vt_7 = 1,217.58` sits just above `3 * vt_7^5 = 1,205.83`, so a constant `~3.13` factor from `P_4`-fiber packing clears it effortlessly!).
- **Why Move 37B looked paradoxical (8 suboptimal local minima):** By `Thm T1-TrackM-Supermult-Concavity`, `Psi_{d,k}/vt_7^d` must be non-decreasing in `d` for fixed `k`. Move 37B missed both general Fekete products (`beta = 1`) and `Unif(Z_7^{d-k}) × I_k` (`beta = inf`, `E_dk = 0`):
  - **At `beta = 1`:** `(6,1) >= (2,0)×(4,1) = 1,273.3322` (`+15.22`), **`(6,3) >= (1,0)×(5,3) = 1,223.2114`** (`+18.15`, vs `C23` chord `1,263.83`), **`(6,4) >= (1,0)×(5,4) = 1,219.5873`** (`+89.57`), **`(6,5) >= (1,0)×(5,5) = 1,217.5839`** (`+107.74`).
  - **At `beta = inf` (`n_cross = 0`):** `(6,3) = 33 * vt_7^3 = 1,205.0703`, `(6,4) = 108 * vt_7^2 = 1,188.7469`, `(6,5) = 367 * vt_7 = 1,217.5839`.
  - **At `(2,1)`:** `Prop T2-M2b` resolves the `E_dk = 0.022640` mystery as a degenerate ground-state valley joining `n_cross = 0` and `n_cross = 4`.
- **Why `C_7^6 I_1109`'s `C001 = 0.461291` does NOT break `S1` Case B:** `Obs T2-I1109` proves `coord 5` of `I_1109` puts `93.24%` (`1,034/1,109`) on `{2,4,6}` (`S_2 subset S_4`, `S_0` disjoint) under huge suboptimality `delta_6 = 0.202445`; the exact `Thm T2-C1` 2D LP ceiling at actual `(r_1, r_2)` is **`0.500097`** (`+0.038805` slack). As `delta_n -> 0`, `C_{0,0,1}` snaps back to `u_1^2 = 0.307979`, leaving **`C_{1,1,1}` as the unique unperturbed escape cone**.
- **True open question (`Conj T2-M3`):** At proportional rank `theta = 1/2` (e.g., `(4,2), (6,3), (8,4)`) and `n_cross = 0` vs `beta = 1`, does `Psi_{2m, m} / (alpha_m * vt_7^m)` stay subexponential (`Theta_mix(theta) = Theta(C_7)^theta * vt_7^{1-theta}`), or does multi-fiber packing beat it by `e^{cd}`?

### Paradox 3 — `Theta_lin(C_7)` `B_4` Climb vs `T3-1` Zero Defect Breaks (`Theta_lin(C_7)`)
- **Why Move 34B (`T3-1`) and Move 37D (`rt_Dir*`) do NOT contradict each other (`Prop T3-3c`):** `T3-1` tests the *primal* `L^2` collision floor `7^{-2n/3}` on `n*(D)`-tight defect codes (`n*(D)+r*(D)=3k`), whereas `rt_Dir*(LP)` is a *dual* single-frequency-support LP relaxation on rate-`1/2` `BT` Toeplitz codes.
- **Why `rt_Dir*` climbs toward `1.0` even on trivial towers:**
  1. **Exact `C_7^*` law (`Disc T3-3b`):** On `T_m(R2_MIN, B*)`, `(1 + opt) / F_0^{2m} = C_7^* = 7^3 / vt_7^5 = 0.853355554` (exact at `m = 1, 2`, bracketed at `m = 3, 4`), forcing **`rt_Dir* = (C_7^*)^{1/(2m)} -> 1.0`** at rate `1 - 0.07929/m`!
  2. **Super-multiplicativity (`Thm T3-3a`):** On `S41`, `106/2,141` `Z^c` entries satisfy `1 + ghat < 0` (`min = -0.473`), so even the trivial direct sum `S41 ⊕ S41` jumps strictly: `0.980132 < 0.980999 <= rt_Dir*(S41^2) <= 0.982510 < 1`.
  3. **`BT` mass conservation (`Thm T4-BT-Conservation`):** Every `BT(M_0, B, m)` lift preserves `sum_u W_M(u) = F_0^{mk}` exactly while shattering `|core_nz|` from `20,448` (`77.3%`) up to `23,604` (`89.2%` of random ceiling `26,468.9`).
  4. **Crucial A1 caveat on `T4-3`:** At equal `r = 8`, `T2_S41_B4_diag_r8`'s raw ratio `[0.889769, 0.906818]` still trails `S41_r4 = 0.922865`, and the 1,000-iter `opt_lb` leaderboard is **inverted** vs raw Shannon entropy `H` (`anti_1111` `H=8.2113` #1 vs `diag_2222` `H=8.3182` #13/16). Thus `rt_Dir*` cannot certify `Theta_lin < vt` — resolving `Theta_lin` requires tightening the `r = 8` brackets AND running direct **`Z_7` syndrome-hash `L^2` collision entropy** tests on `C_M`!

### Paradox 4 — `Theta = vartheta` / `Q_H` One-Way / `Track W × B49` (`S4`, `S6`)
- **`Q_H` & `T3-2a` (two bugs cleared, path unblocked):** `T3-2a` (`204/498`) stagnated because it restricted each `u in C_7^2` to a single rigid slice template from `I_33`; Conv 8 `A1`'s single-valued `alpha(C_7^2; Q_Hbar) >= 53` was impossible (`|V(C_7^2)| = 49 < 53`); Move 36B's `Q_H^3 >= 75` missed `21 × 4 = 84`. Replacing single-valued `phi` with **`Thm T3-4b` multi-valued `alpha(C_7^2 ⊠ Q_H)`** opens the exact target **`53 <= |I| <= 57`** (`7 × 53 = 371 > 367` in `C_7^5`), and `Q_H^3` starts at **`84`** (`rate 4.379519`, target `>= 121` for `C23`).
- **`Track W × B49` (Move 37C reconciled):** `M37C-1` and `Prop T3-4d` agree completely: `0/48` was an artifact of `ker_err_P_in_Yw = 3.3487e-4 > tol = 1e-4`. The exact `B_0(2)=0` polytope on `P* = [359,19,8,8,348]/742` is **non-empty** (`Pr[X_1=X_0] in [0, 0.911604]`), with a slow-mixing 2-well vertex at **`exp(h_KS) = 1.226514`** (`+0.012996` above `lambda(P*) = 1.213518`, `b0_2 = 4.92e-8`, `b0_3 = 3.0e-5..1.62e-4`). Whether an extreme vertex hits `< 1.213518` under `B_0(2)=0` (or `B_0(2)=B_0(3)=0`) is a finite `11`-D polytope check! On the constructive side, all 4 non-uniform `C_5^{5,6}[T_P]` are theta-tight; only uniform `C_5^5[(1^5)]` separates `alpha=25 < vt'=29.0018 < vt=30` (with SCS `1e-4` margins needing `CLARABEL` `1e-9` audit), pushing non-uniform strictness testing to **`C_5^7[(3,1,1,1,1)]` (`840v`)** and **`C_5^7[(2,2,1,1,1)]` (`1,260v`)**.

---

## 3. Cross-Chair Synergy Matrix

| Chair Pair | Synergistic Synthesis | Concrete Shared Invariant / Object | Immediate Leverage in Moves 38–40 |
| :--- | :--- | :--- | :--- |
| **`T1 + T4`** | **`Cay(S_q)` Non-Abelian Schrijver Lab** | `C_5^5[(1^5)] = Cay(S_5, S_{12})` (`30` `K_4` cosets, `vt'=29.0018, vt=30`) & `C_7^7[(1^7)] = Cay(S_7, M_7^{\ne\emptyset} ⊔ {sigma^{\pm 1}})` (`N=5,040, deg=L_7+1=30, omega=8, N/omega=630`, simplicial-free) + `Thm T4-1R-a` pigeonhole. | Test `C_5^5` no-shift (`deg=10`) vs full (`deg=12`), `C_7^7[(1^7)]`, and `C_7^{4..6}` near-uniform slices (`M38-P1`). |
| **`T1 + T2`** | **Dual-`beta` Track M Fekete + `P_4`-Fiber Atlas** | `Thm T1-TrackM-Supermult-Concavity` + `Thm T2-M2` (with A1 entrywise-dominance patch) + `Prop T2-M2b` degenerate valley + `P_4` max proper fiber / `P_5` negativity + `8/20` M37B catches split cleanly into `beta = 1` vs `beta = inf` (`n_cross = 0`). | Corrected `d=2..7` Track M sweep seeded with **both** Fekete products and `Unif(Z_7^{d-k})×I_k`, tracking `beta=1` and `beta=inf` separately (`M38-TM`). |
| **`T3 + T4`** | **`BT` Conservation × `C_7^*` Super-Multiplicativity** | `Thm T3-3a` (`S41` `n_neg=106`, super-mult) + `Disc T3-3b` (`C_7^* = 7^3/vt^5`) + `Thm T4-BT-Conservation` (`sum W = F_0^{mk}`) + A1 inversion catch (`anti_1111` #1 vs `diag_2222` #13/16). | Tighten `r=8` brackets on `anti_1515, diag_3333, diag_1515, anti_1111, diag_2222, B4_S41` + test `Conj T3-3d` at `m=3,4,5` + direct `Z_7` syndrome-hash `L^2` collision norm (`M38-TL`). |
| **`T2 + T3`** | **Exact `TH(C_5bar)` `B_0(2)/B_0(3)` Polytope + `C_5^7[T_P]`** | `M37C-1` (`b0_2=4.92e-8, exp=1.226514`) + `Prop T3-4d` (`ker_err=3.35e-4` fix, SCS `1e-4` margins on `C_5^5[(1^5)]`) + `T3-4` `20×uint64` exact `alpha` on non-uniform `C_5^7` types. | Re-solve `TH(C_5bar)` at `1e-12`, enumerate `B_0(2)=0` extreme vertices + `B_0(3)=0` feasibility, audit `C_5^5[(1^5)]` at `1e-9`, solve `C_5^7[(3,1,1,1,1)]` & `[(2,2,1,1,1)]` (`M38-TW`). |
| **`T3` (Solo → `S4`)** | **Multi-Valued `Q_H` Lift & Beyond-`C23` Switching** | `Erratum T3-4a` (`|V(C_7^2)|=49`, `Q_H^3 >= 21×4=84`) + `Thm T3-4b` (`alpha(C_7^2 ⊠ Q_H) in [41..57]`, `7×53=371>367`) -> row-dependent multi-coset transition matrices `M_0..M_{r-1}` (sizes `<= 64`). | `38×uint64` `C_7^2 ⊠ Q_H` (target `>= 53`) + implicit `18`-bit `Q_H^3` `uint8` ILS from `84` (target `>= 121`) (`M38-QH`). |
| **`T1 + T2 + T4`** | **Indefinite / Parity Escape from `T1-1*-NoGo`** | `Thm T1-PSD-Slack-Gap` (`odd-F_1` floor) + `Prop T4-2b` (`XOR`+`popcount` parity mask) + `T4-4` (`w`-parity / `Z_3` balanced-ternary Schrijver patch) + `T2`'s `Thm T2-C1` / `K2` cone census on `C_7^{6..10}`. | `H_9^{3,4}` `w`-parity dual check (`M39-P1`) + `K2` `uint8 Z/256Z` cone histograms on `I_1120, I_3686, I_12143, I_134753` (`M39-S1`). |

*(Cross-chair note on `Obs T2-I1109`: `742 = 359+19+8+8+348` and `367 = 40+327` match `P*` and `|I_367|` numerically; record strictly as an empirical observation pending `I_1120`/`I_12143` histogram check in `M39-S1` — no structural isomorphism is asserted.)*

---

## 4. Distance-to-Proof Scorecard & Explicit Dead-Paths Table

### Distance-to-Proof Scorecard (Active Seams — `S2` Remains Deprioritized)

| Seam / Domain | Scope | Best Live Result | Remaining Proof Step to Break Corridor | Distance |
| :--- | :--- | :--- | :--- | :---: |
| **`S1` + `S6` Track M** | `Unrestricted Theta < vt` | `Thm T1-TrackM-Supermult-Concavity`, `Thm T2-M2` (patched), `(6,1) >= 1,273.33` (`beta=1`), `(6,3) = 1,205.07` (`beta=inf`) | Prove `f(theta) < (1-theta) ln vt_7 + theta ln vt_7` for some `theta in (0,1)` — OR refute `Conj T2-M3` by showing `Psi_{2m,m} / (alpha_m vt_7^m)` stays subexponential while `alpha` stays open. | **Medium–High** (only live global non-conic UB!) |
| **`S1` Case B (`T2-C1`)** | `Unrestricted Theta < vt` | `Thm T2-C1` closed-form `C_{0,0,1}` cap; `I_1109` spike explained (`0.461291 <= 0.500097`) | Prove `C_{1,1,1}` cone-exclusion or global `1D` + `max|phat|^2` bound on `delta_n -> 0` optimal sequences. | **High** (needs `I_1120..I_134753` data first) |
| **`S3` / `H_9/H_12` / `Cay(S_q)`** | `H_9/H_12` & `S3` | `Thm T1-Krawtchouk-Lock`, `Thm T1-PSD-Slack-Gap`, `C_5^5[(1^5)]` (`vt'=29.0018 < vt=30`, `3.33%` gap), `C_7^7[(1^7)]` (`omega=8`) | Prove `max_P vt'(C_7^n[T_P])/vt_7^n <= e^{-cn}` (`Thm T4-1R-a`) OR find indefinite/non-separable dual escaping `T1-1*-NoGo` (`T4-4`). | **High** (testable right now on `C_5^5`, `C_7^7`, `H_9^{3,4}`) |
| **`S4` (`Q_H` one-way & `LB`)** | `Theta = vt` / `Q_H one-way` | `Thm T3-4b` multi-valued lift (`alpha(C_7^2 ⊠ Q_H) <= 57`), `Q_H^3 >= 84` (`rate 4.379519`) | Hit `alpha(C_7^2 ⊠ Q_H) >= 53` (`371 > 367`) or `alpha(Q_H^3) >= 121` (`> C23` rate) and extract non-periodic JSR switching tower. | **Concrete & Actionable** (decisive finite target) |
| **`S6` (`Track W × B49`)** | `Track W` | `M37C-1` `B_0(2)=0` LP non-empty (`exp(h_KS)=1.226514`), `C_5^5[(1^5)]` `alpha=25 < vt'=29.00` | Certify `min h_KS` on exact `B_0(2)=0` (`& B_0(3)=0`) polytope vs `1.213518`; audit `C_5^5[(1^5)]` at `tol=1e-9`; check non-uniform `C_5^7[T_P]` for `alpha < vt'`. | **Short–Medium** (smallest finite problem!) |
| **`Theta_lin(C_7)`** | `Theta_lin(C_7)` | `Thm T3-3a` super-mult, `C_7^* = 7^3/vt_7^5`, `Thm T4-BT-Conservation`, `B4_diag_r8` `[0.985507, 0.987848]` | Tight `r=8` brackets on `anti_1515 / diag_3333 / diag_1515 / anti_1111 / diag_2222 / B4_S41` + move beyond `rt_Dir*` to direct `Z_7` syndrome-hash `L^2` collision entropy. | **Medium** (decisive for `rt_Dir*` ceiling) |

### Explicit Dead-Paths Table (Do NOT Repeat Without Breaking the Named Hidden Assumption)

| Retired / Closed Path | Status / Source | Hidden Assumption That Must Break to Reopen |
| :--- | :--- | :--- |
| Factor-wise `Thm T1-1*` (any finite block `m >= 1`) & positive corrections `P_k >= 0` on `{1,4}^k` | **Closed** (`M37A`, `Thm T1-Krawtchouk-Lock`, `Cor T1-1*-NoGo-AllSeeds`) | `Y_k - Y_1^{⊗ k}` must be **indefinite** (or exit `S_+^n` entirely / use non-separable parity `T4-4`). |
| `T4-1` Case A (full-weight hyperplane decay) | **Refuted** (`M35B`: `C_7^5 [1,1,2,2,3] >= 0.9752`, `1^n -> 1`) | Replaced by `T4-1R` (fixed-type permutation slices) and `T2-C1` (keying-invariant Case B cones). |
| Conv 8 `Prop BT-DirectSum-Gap` strict multiplicativity of `rt_Dir*` | **Disproved** (`Thm T3-3a`, `M37D`: `S41` `n_neg=106`, `S41^2 > S41`) | Only holds when `1 + ghat >= 0` on `Z^c` (e.g., `R2_MIN`), or under `Bochner` (which collapses `S41` to `1.0`). |
| `rt_Dir*` exponential decay on `T_m(R2_MIN, B*)` | **Closed** (`Disc T3-3b`: `C_7^* = 7^3/vt^5` -> `(C_7^*)^{1/(2m)} -> 1`) | Needs a non-`BT` family with `limsup (1/r) ln((1+opt)/F_0^r) < 0` or direct primal `L^2` collision bounds. |
| Raw `H` entropy alone predicting 1,000-iter `B_4` `opt_lb` rank | **Wounded / Refuted at 1,000 iters** (`A1`: `diag_2222` #13/16) | Must converge `r=8` dual/primal gaps tightly before claiming ordering between `anti_1111`, `diag_1515`, `anti_1515`, `diag_2222`. |
| Single-valued `alpha(C_7^2; Q_Hbar) >= 53` benchmark (`Conv 8 A1`) | **Impossible bug** (`|V(C_7^2)| = 49 < 53`, max lift `343`) | Replaced by **multi-valued** `alpha(C_7^2 ⊠ Q_H)` (`<= 57`). |
| Rigid single-slice `T3-2a` `I_33` template blowups (`204/498`) | **Outperformed** (`M36A`) | Optimal `C_7^3` sets spread across `20..26` overlapping `H_3`-cosets; use multi-valued `|S_u| in 0..4`. |
| Local-ring unit-diagonal `Z/2^8Z` fitting rank | **Closed** (`Thm T4-2a` -> mod `2` -> Bucket 16 `7/2 = 3.5`) | Must drop unit-diagonal assumption or use non-submodular parity / multi-modulus / integer-rounding invariants. |
| Raw `F_2`/`F_3` ranks of `I+A` / `A` on `C_q` & `C_5^5[(1^5)]`, and Cvetković inertia on `L_s^{⊗ d}` | **Closed** (`Thm T4-2a`: `C_5^d = 3^d`, `C_7^4 = 320`) | Requires non-separable multi-body operators rather than product `L_s^{⊗ d}` spectral counts. |
| Move 37B `k >= 2` collapse claim at `beta = 1` (`T2 M37B-1`) | **Wounded** (`A1`: `T1` beats `T2` at `(6,3)`/`(6,4)`) | Only applies to `beta = inf` (`n_cross = 0`). |
| `Move 31B` `E_add` / `R_{U^3}` metrics & `S2` (`V_d^{1/d}` quantum `r_{3->4} <= 0.00195`) | **Closed / Deprioritized** (`M31B`, `M32`) | Keying invariance required (`T2-C1`); `S2` deprioritized unless new multi-body quantum bound breaks `C_5^4` KF. |

---

## 5. Ranked Moves 38 / 39 / 40 Executable Blueprint (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`)

> **GLOBAL ZERO-MATMUL ENGINE LAW (HARD CI GATE FOR EVERY SCRIPT):**  
> Every Move 38–40 script must run an AST self-check **before** executing (modeled on `checks/a1_conv9_probes.py`, which passed `16,961` nodes with `violations = []`): **BAN** `ast.MatMult` (`@`), `dot`, `matmul`, `einsum`, `vdot`, `inner`, `outer`, `tensordot`, `kron`, and dense BLAS/LAPACK GEMM.  
> **All computational engines** — adjacency, orbit compression, convolution, radix-7 transforms, syndrome hashing, conflict counting, primal-dual updates, Frank-Wolfe / multiplicative-weights / ILS loops — use **strictly `uint8 Z/256Z` bitshift + XOR + popcount + ternary bitplane/LUT arithmetic**.  
> *(Audit note: final certification checks on tiny `N <= 120` or `25`-variable convex problems — e.g. `TH(C_5bar)` LP or `C_5^5[(1^5)]` `alpha_qc` — pass scalar-built sparse triplets directly to `HiGHS` / `CLARABEL` strictly as an independent external certificate, never via matmul in our engine.)*

### Calibration Compass Gate (Run Before Every Move)
Every Move 38–40 engine must pass on its first run: **`C_5^4` nonlinear keyed-flat** (`M = 25`, `max_err < 1e-13`), **`W32.3`** (`vt(C_7)*vt(Cbar_7) = 7`), **Haemers `G_27`** (`alpha = 7 <= vt = 9`, `rk_2 = rk_3 = 7`), and **`H_8`** (`3.301694`, `F_1 = ∅`).

---

### MOVE 38 — Four Parallel Flagship Strikes (Highest Information-per-Hour on `wick` 32c)

#### Rank 38.1 — **`M38-TM`: Corrected Dual-`beta` Track M Sweep (`d = 2..7`, `Unrestricted Theta < vt`)**
- **Targets:** Paradox 2, `M37B 8/20` catches, `T1` vs `T2` (`M37B-1` override), `Conj T2-M3`.
- **Zero-Matmul `uint8 Z/256Z` / `uint64` SWAR Bit-Layout Spec (`K1` + `K3`):**
  - Pack `L`-coords (`d-k <= 8`) into one `uint64` `wL`, and `Q`-coords (`k <= 8`) into one `uint64` `wQ`: byte `j` stores 7-bit one-hot mask `1 << x_j` in `0x7F` (bit `7` = clean carry guard).
  - Precompute `LUT_U1[0..8]` (`u_1^r`), `LUT_BETA[0..8]` (`beta^r`), and `MOD7_LUT[0..255]`.
  - Branchless closed-neighborhood test (`MASK7=0x7F7F...`, `MASK1=0x0101...`, `MASK6=0x4040...`):
    `l1 = ((w<<1)|((w>>6)&MASK1))&MASK7; r1 = ((w>>1)|((w<<6)&MASK6))&MASK7;`
    `closed = (w|l1|r1)&w2; n_closed = (((closed+MASK7)|closed)&0x8080...80).bit_count();`
    Exact entry fetched only when `n_closed_L == d-k` AND `n_closed_Q == k`: `LUT_U1[n_adj_L] * LUT_BETA[n_adj_Q]`.
  - Quantized `uint8[4]` base-256 unsigned fixed-point accumulator (`Z/256Z` carry-chained byte lanes) for candidate screening + `int64` / scalar-`float64` exact polish; explicit `n_cross` counter (`n_adj_Q > 0`).
- **32-Core Plan & Exact Seed Bank:** Shard `(d, k, beta, seed_id)` across 32 CPU workers. Run **both** **`beta = 1`** and **`beta = u_1^{-(d-k)/k}` (proxy for `beta = inf`, verifying `n_cross = 0`)**. Mandatory seeds: (1) all Fekete products `(d_1, k_1) × (d_2, k_2)`, (2) exact `Unif(Z_7^{d-k}) × I_k`, (3) `P_4`-fiber + `Z_7`-phase-shift perturbations, (4) Move 37B checkpoints. Cover all 8 violated pairs `(4,2),(4,3),(5,1),(6,1),(6,2),(6,3),(6,4),(6,5)` **plus `(7,1),(7,2),(7,3)`**.
- **Sharp Falsifiers:**
  - *Consistency check:* Every `(d, k)` strictly satisfies `Psi_{d,k} >= Psi_{d_1,k_1} * Psi_{d_2,k_2}` at matching `beta`, and `(6,1) >= 1,273.3322` (`beta = 1`), `(6,3) >= 1,223.2114` (`beta = 1`) / `1,205.0703` (`beta = inf`).
  - *Refutes `Conj T2-M3` equality:* Any `n_cross = 0` solution strictly beating `110.0692` at `(4,2)` or `1,205.0703` at `(6,3)` — or `(7,3)` strictly beating `alpha_3 * vt_7^4 = 3,998.41`.
  - *Key `k = 1` test:* Does `Psi_{d,1}/vt_7^d` climb strictly past `0.955 -> 0.96+` at `d = 5, 6, 7` (toward `1.0`) or flatten below `1.0`?

#### Rank 38.2 — **`M38-TW`: Exact `TH(C_5bar)` Polytope Census & `C_5^7[T_P]` (`Track W` / `S6`)**
- **Targets:** Paradox 4, `M37C-1` + `Prop T3-4d` reconciliation.
- **Zero-Matmul `uint8 Z/256Z` Bit-Layout Spec (`K4` + `20×uint64`):**
  - `TH(C_5bar)` `25`-variable `B_0(2)=0` polytope vertices: store nonzero support mask as one `uint32` (`25` bits) + quantized `uint8` entry signature for `XOR` + `bit_count()` deduplication; compute `h_KS`, `||B_0(2)||_F`, and `||B_0(3)||_F` strictly via `5×5×5` scalar loops (`125` ops/vertex).
  - Non-uniform `C_5^7[T_P]` (`[(3,1,1,1,1)]`: `840v`, `14×uint64`/row; `[(2,2,1,1,1)]`: `1,260v`, `20×uint64`/row): pack each word as `7 × 3`-bit symbols in `21` bits of a `uint32`; test `C_5` closed adjacency via `CLOSE5[x] = (1<<x)|(1<<((x+1)%5))|(1<<((x+4)%5))` shift-AND; build packed bitset rows (`200 KB`, L2-resident) and run exact bit-parallel Bron–Kerbosch (`mask & -mask`, `bit_count()`).
- **32-Core Plan:** (1) Re-solve `TH(C_5bar)` at `P* = [359,19,8,8,348]/742` with `CLARABEL` (`tol = 1e-12`), shard `50,000` random LP objectives + adjacent-basis pivoting from `max Pr[=]` across 32 cores; test **both** `B_0(2) = 0` alone AND simultaneous `B_0(2) = B_0(3) = 0`. (2) Re-audit `C_5^5[(1^5)]` `alpha_qc` (`k = 26..30`) with `CLARABEL` (`tol = 1e-9`), closing Move 37C's SCS `1e-4` margin ambiguity. (3) Certify exact `alpha` on `C_5^7[(3,1,1,1,1)]` and `[(2,2,1,1,1)]` before any `vt'` check.
- **Sharp Falsifiers:**
  - *Breaks `Conj T2-W` (strictness path):* Any extreme vertex with `||B_0(2)||_F <= 1e-10` AND `exp(h_KS) < 1.213518` (and check whether `||B_0(3)||_F <= 1e-10` simultaneously).
  - *Tightness evidence:* Exact vertex min `exp(h_KS) >= 1.213518` across full `11`-D basis-pivot closure.
  - *First non-uniform `Track W` gap:* `alpha(C_5^7[T_P]) < vt'(C_5^7[T_P])` on `(3,1,1,1,1)` or `(2,2,1,1,1)`.

#### Rank 38.3 — **`M38-QH`: Multi-Valued `C_7^2 ⊠ Q_H` & Certified-Seeded `Q_H^3` (`Q_H one-way` / `S4`)**
- **Targets:** Paradox 4, `Erratum T3-4a`, `Thm T3-4b` (beyond `C23`).
- **Zero-Matmul `uint8 Z/256Z` Bit-Layout Spec:**
  - `Q_H` (`49v`): `CLOSE_QH[0..48]` as `49`-bit `uint64` (`popcount = 27`, `392` B L1-resident) + `SUB49[(i<<6)|j]` `uint8` LUT (`4 KB`).
  - `C_7^2 ⊠ Q_H` (`2,401v`): `38 × uint64` = `304` B/row (`730 KB` L2-resident!) + `uint8 Z/256Z` `conflict_cnt[2401]`. Bitwise add/remove (`mask & -mask`, `bit_length()-1`, `bit_count()`), tabu-ILS + exact branch-and-bound on high-multiplicity fiber states (`|S_u| in 0..4`).
  - `Q_H^3` (`117,649v`): **implicit** `18`-bit `uint32` packing `a | (b<<6) | (c<<12)` (never materialize dense graph!); adjacency in 3 shifts + 3 ANDs: `((CLOSE_QH[a1]>>a2) & (CLOSE_QH[b1]>>b2) & (CLOSE_QH[c1]>>c2)) & 1`. Maintain `uint8 Z/256Z` `conflict_cnt[117649]` (`115 KB` L1/L2-resident!) updated strictly by iterating the `27` set bits of each `CLOSE_QH` coordinate on `2`-out/`3`-in & `3`-out/`4`-in kicks (`< 50 us/kick`).
- **32-Core Plan:** 16 cores on `C_7^2 ⊠ Q_H` multi-valued `S_u` kick-ILS (seeded from Move 36B's valid `41`-pair hom + random `|S_u| in {2,3,4}` fibers); 16 cores on `Q_H^3` **seeded from exact certified `21 × 4 = 84`**, varying coset-preserving and parity-breaking kicks (`xorshift64` RNG per core).
- **Sharp Falsifiers:**
  - *Beats `C_7^5 = 367`:* `alpha(C_7^2 ⊠ Q_H) >= 53` (`7 × 53 = 371`, max possible `<= 57` -> `399`).
  - *Fixes Move 36B & approaches `C23`:* `alpha(Q_H^3) > 84` (immediate milestone; `>= 96` validates non-product multi-coset gain; `>= 121` beats `C23` rate `4.944147`).

#### Rank 38.4 — **`M38-TL`: Tight `r = 8` `B_4` Brackets, `Conj T3-3d` (`m=3,4,5`), & `Z_7` Syndrome-Hash `L^2` (`Theta_lin`)**
- **Targets:** Paradox 3, `Thm T3-3a`, `Disc T3-3b`, `Thm T4-BT-Conservation`, `T4-3` override.
- **Zero-Matmul `uint8 Z/256Z` Bit-Layout Spec:**
  - Packed `u in F_7^r` in `r` `uint8` lanes (`0..6`) with L1-resident `ADD7[64]` / `MUL7[64]` LUTs (`acc[j] = ADD7[(acc[j]<<3) | MUL7[(u_i<<3) | M_ij]]`) + `ADJ7_MASK[0..6]` (`7`-bit mask).
  - `N = 7^8 = 5,764,801`: `core_mask` packed `1`-bit bitset (`720.6 KB`), `z_mask_h` half-space (`411.8 KB`) — both L3-resident!
  - **Zero-matmul radix-7 Rader butterfly engine:** Each coordinate FFT uses the 6-point cyclic convolution (generator `g = 3 mod 7`: `(1,3,2,6,4,5)`) in fixed-point `int64` / `uint8 Z/256Z`-quantized dual-slack screening for PDHG updates — zero `rfftn`/GEMM!
  - **Direct syndrome-hash `L^2` collision kernel:** Pack `s = H u mod 7` into `uint64` (`3` bits/coord, up to `21` coords/`uint64`) via `ADD7/MUL7` + `<< 3` + `XOR`-mix hashing in `Z/256Z`, computing exact `sum_s cnt(s)^2`.
- **32-Core Plan:** (1) Tighten `r = 8` brackets to gap `<= 0.0005` on **`anti_1515`, `diag_3333`, `diag_1515`, `anti_1111`, `diag_2222`, `B4_S41`** (honoring A1's `T4-3` override!). (2) Test `Conj T3-3d` `(1+opt) == (7^3/vt^5) * F_0^{2m}` on `T_3/T_4/T_5(R2_MIN, B*)` (`r = 6, 8, 10` sparse-core screen). (3) Compute exact `L^2` syndrome-collision surplus on `BT` defect-modulated subspaces.
- **Sharp Falsifiers:**
  - *Breaks `T4-3` entropy hypothesis (converged):* Tight `rt_Dir*(anti_1515) <= rt_Dir*(anti_1111)` or `rt_Dir*(diag_2222) < rt_Dir*(diag_1515)`.
  - *Refutes `Conj T3-3d`:* Tight `T_3` or `T_4` bracket excludes `C_7^* = 0.853355554` (`12.898393` / `31.891197`).
  - *Direct `Theta_lin` break:* Any `BT` subspace with `sum_s cnt(s)^2 * 7^{2n/3} / |S|^2` strictly breaking the `T3-1` `1.0000×` floor.

---

### MOVE 39 — Non-Abelian `Cay(S_q)` Scaling, `H_9^{3,4}` Parity Escape & `S1` Cone Spectrum

#### Rank 39.1 — **`M39-P1`: `C_5^5[(1^5)]` No-Shift, `C_7^7[(1^7)]`, & `H_9^{3,4}` `w`-Parity Escape (`Paradox 1`)**
- **Zero-Matmul Bit-Layout Spec:**
  - `C_7^7[(1^7)]` (`5,040v`): permutation packed in `1 × uint32` (`7 × 3`-bit nibbles = `21` bits); row adjacency `79 × uint64` (`3.1 MB`); `xorshift64` + `popcount` ILS for `alpha` (`<= 630`) + bitwise `D_7 × S_7` orbit-key bucketing (`uint8` cycle-type + Lee-diff histogram) for zero-matmul coordinate-wise multiplicative-weights dual updates over `uint16` edge tables.
  - `H_9^{3,4}` (`2,744v` / `38,416v`): `uint8[3]` `odd-F_1` orbit compressor `(m_u.bit_count(), m_w.bit_count(), ((m_u&m_w)&(s_u^s_w)).bit_count())` + `5`-tuple `uint8` Hamming-weight tag `(w_diag, w_Ep, w_En, w_Ebp, w_Eb0)` + `1`-bit `neg_parity = w_En & 1` (`T4-4` conflict check in 3 bitwise ops: `(w_Ebp|w_Eb0)>0 && w_zero==0 && (w_En&1)==0`). Plus `Z_3` balanced-ternary trit-plane `(t0,t1,t2)` cyclic rotation test.
- **Sharp Falsifiers:**
  - *Shift isolation on `C_5^5`:* Does dropping the `2` cyclic shifts (`deg=10`) push `vt'` back to `30.0`, or keep `vt' < 30.0`?
  - *Scaling of `vt'/vt`:* Does `C_7^7[(1^7)]` shrink (`< 0.9667`) or grow (`> 0.9667`) the `3.33%` relative gap vs `630`, and does `C_5^5[(1^5)]^{⊠ 2}` (`14,400v`, `S_5 ≀ Z_2` compressed) separate `vt'(G^2)^{1/2} < 29.0018`?
  - *`T4-4` escape:* Any parity-global `w`-symmetric dual beating `Thm T1-1*` floor (`3.308928` at `k=2`, `3.309604` at `k=4`) and `vt'(H_9^2)^{1/2} = 3.308651` — OR locking to `O(1/k)`!

#### Rank 39.2 — **`M39-S1`: `K2` `uint8 Z/256Z` Radon Cone Census on `C_7^{6..10}` (`Paradox 2`, `S1`)**
- **Zero-Matmul Bit-Layout Spec (`K2`):** Store `x in I_d` as `uint8[d]` (`0..6`); `MAG_BIT = [0,1,2,4,4,2,1]` 3-bit cone classifier; `s = (sum_j xi[j]*x[j]) & 0xFF` (valid exact without overflow for all `d <= 42` since `6*d < 256`!) -> `MOD7_LUT[s]` (`256` B, zero `%` instruction!) -> `uint32[7]` histogram -> `int64` fixed-point trig LUT (`round(c * 2^20)`).
- **Targets:** `I_1120` (`d=6`), `I_3686` (`d=7`), `I_12143` (`d=8`), `I_134753` (`d=10`) — all weight-1..3 characters + `C_{1,1,1}` sampling on 32c `wick`.
- **Sharp Falsifiers:**
  - Tests whether `I_1109`'s `93.24%` `{2,4,6}` single-coordinate bias is unique to suboptimal `I_1109` or persists in optimal/record sets.
  - Measures `Thm T2-C1` slack `c_cone(eta_k) - max_{C} |phat|^2` across `d = 6, 7, 8, 10` as `delta_n` drops.

---

### MOVE 40 — Proportional-Rank Pinch (`d = 7, 8`), Multi-Coset Switching & Non-Conic Parity Functional

1. **`M40-TM` (`d = 7, 8` Proportional-Rank `Track M` `theta = 1/2` Pinch):** Scale `K3` multi-word `uint64` SWAR to **`(7,3), (7,4), (8,4)`** (`n_cross = 0` vs `beta = 1`) and test `f(theta)` concavity at `theta = 1/3, 1/2, 2/3` against the linear chord `(1-theta) ln vt_7 + theta ln C23`. *Falsifier:* `Psi_{8,4}/(alpha_4 * vt_7^4)` stays `= 1.0000` (confirming `Conj T2-M3` equality) vs `> 1.05` (exponential fiber-packing advantage).
2. **`M40-QH` (Row-Dependent Multi-Coset JSR Tower Beyond `C23`):** Extract `uint8` fiber-overlap transition matrices `M_0..M_{r-1}` (sizes `<= 64`) from the best `M38-QH` (`C_7^2 ⊠ Q_H` or `Q_H^3`) and `M38-TM` witnesses to construct non-periodic, non-Perron lower-bound towers targeting `> 3.2588407547461085` (`C23`, `d = 700`) — and re-test `C_7^3 ⊠ Q_H` (`>= 172` -> `1,204 > I_1198`).
3. **`M40-T1` (Non-Conic `Z/256Z` Multi-Body Parity-Syndrome Functional on `C_7^d`):** Combining `Prop T4-2b` (`XOR` + `popcount` conflict masking) and `M39-P1` results, test whether any non-unit / multi-modulus (`Z/256Z × Z/3Z`) or `w`-parity syndrome cover yields a valid **submultiplicative** upper bound `< vt_7^d` — calibrated strictly against `C_5^4` KF, `W32.3`, `G_27`, and `H_8`.

---

## 6. Cleanliness & Boundary Confirmation

- **Untouched:** `ShannonC7/`, `papers/`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, and all read-only campaigns.
- **Only file written:** `research/08_open_exploration/2026-12-24_convocation9-post-move37-review-board-and-blackboard/memos/06_A2_conv9_blueprint.md`.
- **Both branches of `Theta(C_7)` remain actively targeted:** no arbitrary kill gates, no quit talk, no premature stopping.
