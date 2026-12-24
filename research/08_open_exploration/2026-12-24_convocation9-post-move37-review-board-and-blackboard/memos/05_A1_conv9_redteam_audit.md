# Chair A1 — Adversarial Red-Team Audit & Live Zero-Matmul Falsifier (Convocation 9)

**Auditor:** Chair A1 · **Date:** 2026-12-24  
**Probe script:** [`checks/a1_conv9_probes.py`](../checks/a1_conv9_probes.py) (exit `0`, **`7.34 s`**, single-threaded macOS, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`)  
**Probe JSON:** [`checks/a1_conv9_probes.json`](../checks/a1_conv9_probes.json)  
**AST Zero-Matmul Self-Check:** **`PASS`** (`violations = []`, `16,961` AST nodes — zero `@` / `ast.MatMult`, zero `dot`/`matmul`/`einsum`/`vdot`/`inner`/`outer`/`tensordot`/`kron`, zero `scipy`/`cvxpy`/`sympy`/`ortools`; pure `uint8` `ADD7`/`MUL7` LUTs, `uint64` SWAR shift-XOR-AND-popcount, bit-sliced `F_2`/`F_3` Gaussian elimination, bit-parallel Bron–Kerbosch, and exact scalar loops).

---

## 1. Executive Verdict Tally (30 Audited Items)

| Verdict | `T1` | `T2` | `T3` | `T4` | **Total** |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`SURVIVES (proved)`** | `6` | `3` | `4` | `4` | **`17`** |
| **`SURVIVES`** | `2` | `4` | `3` | `2` | **`11`** |
| **`WOUNDED`** | `0` | `1` | `0` | `1` | **`2`** |
| **`KILLED`** | `0` | `0` | `0` | `0` | **`0`** |

**Top 6 Live A1 Overrides / Bug Catches Required for Chair A2:**
1. **`T4-3` (`WOUNDED`):** All `24/24` entropy/support values are exact, **but T4 missed that `B4_diag(2,2,2,2)`, `B4_diag(1,1,1,1)`, and `B4_S41` ALREADY RAN in Move 37D's `r8_b4_scan`!** Worse, the 1000-iter `opt_lb` ranking is **inverted** vs `H`: `anti_1111` (`H=8.2113`) is **#1** (`[0.983878, 0.991755]`), `diag_1111` (`H=8.2151`) **#2** (`[0.983455, 0.990358]`), `B4_S41` (`H=8.1877`) **#3** (`[0.982882, 0.990838]`), and **`diag_2222` (`H=8.3182`, predicted `>= 0.9855`!) is #13/16 (`[0.981659, 0.989783]`)**. Not `KILLED` only because `ub = 0.989783 > 0.987848`.
2. **`T2 M37B-1` (`WOUNDED`) & `T1` vs `T2` on Move 37B:** T2's headline claim that *"every `k>=2` point at `d=4,6` collapses onto `max(alpha_d, alpha_k·vt_7^{d-k})`"* is **FALSE for `beta = 1`!** T1's general Fekete products strictly beat T2 at **`(6,3)`: `(1,0)×(5,3) = 1,223.2114 > 33·vt_7^3 = 1,205.0703` (`+18.1411`, `1.01505×`)**, **`(6,4)`: `(1,0)×(5,4) = 1,219.5873 > 108·vt_7^2 = 1,188.7469` (`+30.8404`, `1.02594×`)**, plus 4 missed `k=1,2` pairs `(4,2),(5,1),(6,1),(6,2)`. **Conversely**, T1 omitted that `(5,3)/(5,4)` have `E_dk = 0.00756/0.00184 > 0` (`beta = 1`), whereas T2's `Unif×I_k` has `E_dk = 0, n_cross = 0` for **all** `beta >= 0`. Move 38 **must** track `beta = 1` and `beta = inf` (`n_cross = 0`) separately!
3. **`T2 Thm T2-M2` proof patch:** T2 questioned Loewner order `I + A_{C_q} \not\succeq K_{u_1}` for `Psi_{d,k}^\beta <= vt_q^d`. Because `p in Delta(Z_q^d) subset R_+^N`, **entrywise** dominance `I + beta A >= I + u_1 A >= 0` proves `Psi_{d,k}^\beta <= vt_q^d` in 1 line for **all** `beta >= u_1` (incl. `beta = 1`).
4. **`T2 Obs T2-I1109` numerical tighten:** Histogram `[19,40,327,8,359,8,348]` and `742+367=1109` verified **directly from `ShannonC7/Pow6Lower.lean`**, but exact 2D halfplane intersection gives `LP max|phat(3)|^2 =` **`0.500097`** (slack `+0.038805`), **`0.00700` tighter** than T2's `0.507096`.
5. **`T3` vs `T2` reconciliation on `Move 37C` (`M37C-1` + `Prop T3-4d`):** Both are right! Move 37C JSON confirms `ker_err_P_in_Yw = 3.3487e-4 > tol = 1e-4` (explaining `0/48`). Independently checking T2's exact printed `5×5` `T` against `m36c`'s `Z_sub` (`Y_w = Z_sub/(w_i w_j)`, `eigs = [-2.5e-5, 0, 7.3e-5, 21.448, 56.072]`) confirms `row_err = 0.0`, `stat_err = 2.32e-7`, `pr_eq = 0.911603`, `exp(h_KS) = 1.226514` (`+0.012996` above `1.213518`), **`b0_2 = 4.92e-8`** (`eye = 0.024435`), and **`b0_3 = 1.62e-4`** (`3.0e-5` in T2 `tol=1e-11`). Thus `B_0(2)=0` is non-empty, while `B_0(2)=B_0(3)=0` remains open and `exp(h_KS) > lambda(P*)`.
6. **Source-code confirmation of `T3` catches (`Move 35C` & `Move 36B` & `Conv 8 A1`):**
   - `move35c_bt_rtdir_lp_wick.py` line 235 literally passes `R2_MIN` under label `"Bstar_r2"` (`n_core=10, n_Z_nz=6`), and `"Bstar_x2_r4"` also ran `R2_MIN`. True `BSTAR_2 = [[1,0],[5,0]]` has `n_core_nz = 16`, `f_0(0) = 5.216755 == vt(Q_H)`.
   - `move36b_qh_limits_wick.py` line 183 ran only `40` random trials of `greedy_qh2`, missing `alpha(Q_H^2)×alpha(Q_H) = 21×4 = 84 > 75`. Note **`Conv 8 A1`** (hit #8 in `archive_search`) originally set the pigeonhole-impossible single-valued `>= 53` benchmark (`|V(C_7^2)| = 49 < 53`).

---

## 2. Item-by-Item Verdicts

### Chair T1 — `01_T1_conv9_algebraic_operator.md` (`6 proved · 2 survives · 0 wounded · 0 killed`)

| Item | Verdict | Live Evidence / Audit Note |
| :--- | :--- | :--- |
| `Thm T1-Krawtchouk-Lock` | **`SURVIVES (proved)`** | Exact integer check `k = 2..10`: `dual_ev == [2^{k-1}, 0,...,0, 2^{k-1}]` (`k=10: [512, 0,...,0, 512]`). At `H_9` `(3.309673, 0.014, 0.16588)`: `d+a = 3.461553`, excess `+0.148014` over `vt(H_9)`. |
| `Cor T1-1*-NoGo-AllSeeds` | **`SURVIVES (proved)`** | Direct corollary of M37A `Thm T1-1*-NoGo` applied to `G' = G^{\boxtimes m}` with `X_0(G)^{\otimes m}`. |
| `Thm T1-PSD-Slack-Gap` | **`SURVIVES (proved)`** | Pairing with `X_0^{\otimes k}` is exact; `odd-F_1` floor `>= vt^k - R` and indefinite `Y_k - Y_1^{\otimes k}` follow. `H_9` `M2_rt = 3.268946`, `V_raw_tr = 1.06849`, `k=50/100/200`: `k*gap = [-0.02290, -0.02293, -0.02295]`. |
| `Prop T1-S5-Cayley-K4` | **`SURVIVES (proved)`** | Verified exact: `N=120, deg=12, left_cayley_ok=True, inv_closed=True, S12_wt={2:5,4:5,5:2}, N_id_deg={0:2,2:5,4:5}, tri=15, cn_non_nbr={0:45,1:22,2:40}, 30` disjoint `K_4` cosets, `omega=4, vt=30.0`, `Aut >= D_5 × S_5` (`1,200`, left `D_5` and right `S_5` commute, trivial intersection since `Z(S_5)={id}`). |
| `Thm T1-TrackM-Supermult-Concavity` | **`SURVIVES (proved)`** | Exact for any fixed `beta` (Kronecker factorization + `p_* = 1/7` invariance + Fekete). Scope tag clean; **A1 note:** explicitly distinguish `beta = 1` vs `beta = inf` in Move 38. |
| M37B `8/20` violations catch | **`SURVIVES`** | All `8/20` verified: `(4,2):110.5369, (4,3):109.4830, (5,1):383.8035, (6,1):1273.3322, (6,2):1232.8527, (6,3):1223.2114, (6,4):1219.5873, (6,5):1217.5839`. `k=1` ratios `0.90425->0.93738->0.952285->0.954871` confirmed. |
| `P_4`/`P_5` fiber maximality & `(3,1)` | **`SURVIVES (proved)`** | `P_4`: `w=[0.801938,0.356896,0.356896,0.801938]`, `sum = vt_7 - 1` (`diff = 4.44e-16`). `P_5`: `w=[1.801938,-1.445042,2.603875,-1.445042,1.801938]` (`neg=True`). `alpha(C_7 ⊠ P_4) = 6` exact. |
| `S3` status / `M38-T1A/B` / `M39-T1` | **`SURVIVES`** | Honest `S3` status (`0` global Vrana `< vt` claimed). `C_5^4` KF `max_err = 0.0`. Zero-matmul bit layouts sound. |

### Chair T2 — `02_T2_conv9_analytic_fourier.md` (`3 proved · 4 survives · 1 wounded · 0 killed`)

| Item | Verdict | Live Evidence / Audit Note |
| :--- | :--- | :--- |
| `Thm T2-M2` | **`SURVIVES (proved)`** | Lower bound `alpha_k·vt_q^{d-k} <= Psi_{d,k}^\beta` exact for all `beta >= 0`. **Proof patch:** upper bound `<= vt_q^d` holds for `beta >= u_1` via **entrywise** dominance on `R_+^N`, not Loewner PSD dominance. |
| `Cor T2-M2a` | **`SURVIVES (proved)`** | `k=1` `Psi_{d,1}/vt_7^{d-1} = [3.1099, 3.1594, 3.1679, 3.1527, 3.1301]`; `d·log_tot_rt = [0.0647, 0.0489, 0.0462, 0.0510, 0.0582] <= ln(vt_7/3) = 0.100650`. |
| `M37B-1` (4 missed optima + collapse claim) | **`WOUNDED`** | All 4 cited `Unif×I_k` bounds verified true, **but** misses `(4,2),(5,1),(6,1),(6,2)` AND falsely asserts all `k>=2` points at `d=4,6` collapse to `max(alpha_d, alpha_k·vt_7^{d-k})` — refuted at `beta=1` by T1's `(1,0)×(5,3)=1,223.2114` (`+18.1411`) and `(1,0)×(5,4)=1,219.5873` (`+30.8404`). Holds **only** if restricted to `beta = inf`. |
| `Prop T2-M2b` | **`SURVIVES`** | Exact `alpha(C_7^2 \ N[P_4]) = 8` (`8 + (vt_7-1) = 7 + vt_7`). Explains M37B `(2,1)` `E_dk = 0.022640` valley. |
| `Thm T2-C1` | **`SURVIVES (proved)`** | Vertex & adj-pair halfplane bounds exact (`u_1^2 = 0.307979`, `c1_vtx_ub = 0.937332`, `c1_adj_apothem = 0.706663`, `c1_adj_circum = 0.784336`). |
| `Obs T2-I1109` | **`SURVIVES`** | Directly verified from `ShannonC7/Pow6Lower.lean`: `coord 5 = [19,40,327,8,359,8,348]`, `S_2 ⊂ S_4`, `S_0` disjoint, `1034/1109 = 0.932372`, `742+367=1109`, `|phat(1..3)|^2 = [0.022407, 0.037954, 0.461291]`. **Minor correction:** exact 2D LP cap is **`0.500097`** (slack `+0.038805`), vs T2's `0.507096`. |
| `M37C-1` (`TH(C_5bar)` `B_0(2)=0` LP) | **`SURVIVES`** | T2's `5×5` `T` verified: `row_err=0`, `stat_err=2.32e-7`, `pr_eq=0.911603` (iid `0.454941`), `h_KS=0.204176`, `exp=1.226514`, `gap=+0.012996`, `b0_2 = 4.92e-8`, `b0_3 = 1.62e-4` (using `m36c` `Z_sub`, `ker_err=6.99e-5`). Caveat: `B_0(3)=0` still unproved, and `exp > lambda(P*)`. |
| Kernels `K1–K4` | **`SURVIVES`** | `K1` SWAR `uint64` verified **`49/49`** + **`2,000/2,000`**; `K2` `MAG_BIT=[0,1,2,4,4,2,1]` verified (`[0,0,0,0,0,3]->4`, `[1,0,0,0,0,3]->5`, `[1,2,3,0,0,0]->7`). |

### Chair T3 — `03_T3_conv9_equality_constructions.md` (`4 proved · 3 survives · 0 wounded · 0 killed`)

| Item | Verdict | Live Evidence / Audit Note |
| :--- | :--- | :--- |
| `Thm T3-3a` | **`SURVIVES (proved)`** | `S41`: `1+opt=5.641683` (`ratio=0.922865`), `(1+opt)^2=31.828593 < 32.054436` = M37D `S41_x2` LB — disproves Conv 8 multiplicativity! `move35c` line 235 confirmed `"Bstar_r2"` ran `R2_MIN`; true `BSTAR_2` has `n_core_nz=16, f_0(0)=5.216755 == vt(Q_H)`. |
| `Disc T3-3b` (`C_7^* = 7^3/vt_7^5`) | **`SURVIVES (proved)`** | Exact `0.853355553947`, `ln = -0.158578990734`. Exact on `R2_MIN`, `R2_MIN_x2` (`C_7^{*2}`), `T2_R2MIN_Bstar`, `R3_MIN`. `T3/T4` brackets `[0.853002, 0.853538]` and `[0.847533, 0.854988]` contain `C_7^*` (`vt^7/7^3 = 12.898393`, `vt^{11}/7^5 = 31.891197`). `0` prior hits. |
| `Prop T3-3c` + `Conj T3-3d` | **`SURVIVES`** | Reconciles M34B vs M37D cleanly; `T2_S41_B4_diag_r8` raw ratio `[0.889769, 0.906818] < S41_r4 (0.922865)`. |
| `Erratum T3-4a` | **`SURVIVES (proved)`** | `|V(C_7^2)| = 49 < 53` trivial; `Q_H` exact `|S|=26, |N[0]|=27, alpha=4, omega=8`, `21×4 = 84` (`rate 4.379519`) > `75`. `move36b` line 183 confirmed `40`-trial under-seeding. M36B `41`-pair hom and `75`-vert IS both re-verified valid. |
| `Thm T3-4b` | **`SURVIVES (proved)`** | Multi-valued lift `alpha(G ⊠ Q_H)` exact; `floor(vt_7^2 · vt_QH) = 57 >= 53` (`7×53 = 371 > 367`). |
| `Prop T3-4d` | **`SURVIVES`** | Verified M37C `ker_err = 3.3487e-4 > tol = 1e-4` (`e_b2 = 3.439e-4`) and `C_5^5[(1^5)]` SCS margins `+1.96e-5..+4.85e-5`. Cross-linked with T2 `M37C-1`. |
| Zero-matmul kernels | **`SURVIVES`** | `ADD7/MUL7`, `CLOSE_QH` (`uint64`), `38×uint64`, `18`-bit `Q_H^3`, `20×uint64` `C_5^7[T_P]` layouts verified (`N=7^8` bitset `720.6 KB`). |

### Chair T4 — `04_T4_conv9_crossdomain_wildcard.md` (`4 proved · 2 survives · 1 wounded · 0 killed`)

| Item | Verdict | Live Evidence / Audit Note |
| :--- | :--- | :--- |
| `Thm T4-1R-a` | **`SURVIVES (proved)`** | 3-line pigeonhole; bypasses Sason non-multiplicativity; properly states `max_P vt'(T_P)/vt(C_7^n) <= e^{-cn}` requirement. |
| `Thm T4-1R-b` | **`SURVIVES (proved)`** | Verified at **`q=5` AND `q=7`**: `q=7` gives `N=5,040, deg=30 = L_7+1, N(id)∩N(σ) = 0, omega = 8` exact, `chi_f_bar = 630.0`. `q=5`: parity edges `(210,210,300), A_5 deg=7, 5 K_4`s cover `10/12` nbrs, `bfs={0:1,1:12,2:62,3:45}`, no-shift greedy `26` (`27` in T4; minor seed variance). |
| `Thm T4-2a` | **`SURVIVES (proved)`** | Local-ring mod-2 collapse to Bucket 16 exact (honest Cycle 19 citation). **`49/49`** `F_2`/`F_3` ranks verified exact (`G_27: rk_2=rk_3=7`; `C_5^5[(1^5)]: F_2[I+A]=96, F_3[A]=85`). Cvetković inertia `C_5=[2,9,27,81,243,729]` and `C_7={1:3,2:13,3:63,4:320}` exact. |
| `Prop T4-2b` | **`SURVIVES`** | Correctly separates dead unit-diagonal rings from non-submodular parity / core-entropy invariants; no overclaim. |
| `Thm T4-BT-Conservation` | **`SURVIVES (proved)`** | 2-line proof exact; verified `sumW - F_0^r <= 3.55e-15` (`k=2,3,4`) and `2.84e-14` (`r=8`, all 8 `B_4` cases). `BSTAR_2` negative control `+2.744` verified. |
| `T4-3` (`B_4` flatness prediction) | **`WOUNDED`** | All `24/24` `|core_nz|, H, H_2` numbers verified exact (`B=0: 20,448/7.8960` -> `anti_1515: 23,356/8.3332`, `B4_S41: 23,604/8.1877`), **but** missed that `diag_2222`, `diag_1111`, `B4_S41` **already ran in M37D** with **inverted** 1000-iter `opt_lb` rank: `anti_1111` #1, `diag_1111` #2, `B4_S41` #3, **`diag_2222` #13/16 (`[0.981659, 0.989783]`)**! |
| `T4-4` (`XOR`-parity / `Z_3` patch) | **`SURVIVES`** | Non-separable `w`-parity design genuinely breaks `T1-1*-NoGo`'s rank-1 `W_1`; `Z_3` balanced-ternary trit-plane rotation verified. Open falsifier at `H_9^{3,4}`. |

---

## 3. Prior-Art & Scope-Tag Audit (`AGENTS.md` Rule 2)

- `atlas_query.py --search` (`Krawtchouk`, `Cayley`, `local ring`, `Toeplitz`): `0` direct bucket collisions; open seams `S1, S3, S4, S5, S6` match all chairs' scope tags cleanly (`S2` stays deprioritized).
- `archive_search.py` diagnostic checks:
  - `C_q^q[(1^q)]` Lucas/Cayley (`q>=5`), `C_7^* = 7^3/vt^5 = 0.853355554`, `Thm T1-Krawtchouk-Lock`, `M37C-1` `B_0(2)=0` LP `1.226514`, and `Thm T4-BT-Conservation` all show **`0` prior-art duplicates**.
  - **One prior-art bug caught in repo history:** Conv 8 `A1` (`05_A1_conv8_redteam_audit.md`) propagated the single-valued `alpha(C_7^2; Q_Hbar) >= 53` benchmark without catching `|V(C_7^2)| = 49 < 53` — now cleanly retired by `Erratum T3-4a` + `Thm T3-4b`.
  - **Zero scope-tag leaks:** No chair conflated `H_9/H_12`, `Theta_lin`, `Q_H one-way`, or `Track W` with unrestricted `Theta(C_7) < vartheta`.

---

## 4. Mandatory Corrections for Chair A2 (`Moves 38–40` Blueprint)

1. **Track M (`M38-T1A` / `38-T2a`):** Seed with **both** general Fekete products `(d_1,k_1)×(d_2,k_2)` AND `Unif(Z_7^{d-k})×I_k`, **and report `beta = 1` separately from `beta = inf` (`n_cross = 0`)** so `(6,3)` (`1,223.21` vs `1,205.07`) is never conflated!
2. **`B_4` Toeplitz (`WL-T4-3`):** Only **`anti_1515`**, **`diag_3333`**, and tightening **`diag_1515` / `anti_1111` / `diag_2222` (already #13/16 at 1,000 iters!)** belong in Move 38; drop the claim that `H` alone predicts the 1000-iter leaderboard.
3. **`Track W` (`38-T2b` / `T3-4d`):** Re-solve `TH(C_5bar)` at `tol = 1e-12`, run exact vertex census on `B_0(2)=0` **AND** test `B_0(3)=0` simultaneously (since T2's `T` still has `||B_0(3)||_F ~ 3e-5..1.6e-4`), audit `C_5^5[(1^5)]` `alpha_qc` with `CLARABEL` (`tol = 1e-9`), and compute exact `alpha` on non-uniform `C_5^7[(3,1,1,1,1)]` / `[(2,2,1,1,1)]`.
4. **`Q_H` (`T3-4`):** Use **multi-valued** `C_7^2 ⊠ Q_H` (`38×uint64`, target `>= 53` out of `<= 57`) and certified-seeded `Q_H^3` (`18`-bit implicit `uint8 Z/256Z`, start at **`84`**, target `>= 121`).
5. **Paradox 1 (`C_q^q[(1^q)]` & `H_9^{3,4}`):** Test `C_5^5[(1^5)]` no-shift (`deg=10`) vs full (`deg=12`), `C_7^7[(1^7)]` (`5,040v, omega=8, N/omega=630`), and `T4-4` parity-global `w`-symmetric duals on `H_9^{3,4}` — all strictly zero-matmul!
