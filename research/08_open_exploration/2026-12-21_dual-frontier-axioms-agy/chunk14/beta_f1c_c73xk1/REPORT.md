# Team `Beta-F1c-C73xH1-Killshot` — Chunk 14 Report

**Reference parameters (`chunk6/beta_f1c_k4_exact/script.py` / `CLARABEL`):**
- `VARTHETA_C7 = 3.3176672074`, `THETA_LB_C23 = 3.2588407547`, `r_0 = 0.30685758380295836`
- `r_0^3 = 0.028894193924712226`, `r_0^-3 = 34.60902915671006`, `9/r_0^3 = 311.4812624103905` (`u = (1/9)1_81` kill threshold: **`|I| >= 312`**)
- `H_1 = Cbar_9` (`ϑ(C_9) = 4.36008958`, `ϑ(Cbar_9) = 2.06417777`), `K_1 = H_1 ⊠ C_9` (`81` verts, `ϑ(K1bar) = 9.00000040`, `2,430` edges)

**Deliverables (strictly inside `chunk14/beta_f1c_c73xk1/`, zero compiled binaries, zero `__pycache__`, zero `* 2.*` files):**
- [script.py](script.py) (`178.44 s` reproducible run; `py_compile` clean with `-B -W error`; `--verify-only` checks exact `Q^-1` identity, `0` edges on every witness, and certification flags without overwriting `results.json`)
- [results.json](results.json) (strict RFC 8259 JSON, `allow_nan=False`, full witness vertex lists, full IEEE-754 `y*` vectors, all `CLARABEL` residuals)
- C++ sources (all binaries compiled in `mktemp -d` and deleted): [hunt_c73_h1.cpp](hunt_c73_h1.cpp), [hunt_c73_h1_v2.cpp](hunt_c73_h1_v2.cpp), [hunt_c73_h1_bls_v3.cpp](hunt_c73_h1_bls_v3.cpp), [hunt_c73_h1_ys.cpp](hunt_c73_h1_ys.cpp), [hunt_c73_k1.cpp](hunt_c73_k1.cpp), [hunt_c73_c9_and_k1_v2.cpp](hunt_c73_c9_and_k1_v2.cpp)
- Exact quotient MILP script: [quotient_highs_c73h1.py](quotient_highs_c73h1.py)
- Raw JSON receipts: `hunt_c73_h1_out.json`, `hunt_c73_h1_v2_out.json`, `hunt_c73_h1_bls_v3_out.json`, `hunt_c73_h1_ys_out.json`, `hunt_c73_k1_out.json`, `hunt_c73_c9_k1_v2_out.json`, `quotient_highs_out.json`

---

## Executive Summary

| Goal | Target | Exact Verdict | Headline Result |
|---|---|---|---|
| **A (Theorem)** | Exact `max h_{TH(C_9)}(m)` over `H_1`-clique polytope `P_H(N)` (`N = 66..74`) | **EXACT `Q^-1` SIMPLEX THEOREM** | `det(Q) = 4`, `4 Q^-1 = circ([1,-3,-3,1,1,1,1,1,1])`. Every `N <= 70` gives `r_0^3 h <= 0.9932901 < 1` (**no `F1c` cut possible even skewed!**). **Minimum killing `|I|` is `N = 71`** at skewed corner `m=[18,18,5,5,5,5,5,5,5]` (`h = 34.72666733`, **`r_0^3 h = 1.0033991 > 1`**; flat kills at `N = 72`). |
| **A (Hunt)** | `C_7^3 ⊠ H_1` (`3,087` verts, `67 <= α <= 73`) | **`|I| = 67` ceiling held; new record `h = 33.22979450`** | Across DLS, `880M` k-SA steps, `52,360` exact MCS BnB-LNS upgrades, adaptive-penalty k-BLS (`20` distinct `E=1` captures at `K=68`), `y*`-DLS, and 5 quotients: **`0` hits at `|I| >= 68`**, **`30` unique verified `67`/`66`-ISs**. Record `ys_skew70` (`|I|=67`, `m=[8,8,9,9,6,8,3,8,8]`) achieves **`h_{TH(C_9)} = 33.22979450` (`r_0^3 h = 0.9601481`)**, `+0.6068` above Chunk 13 (`32.6230`) and `99.66%` of the exact `N=67` polytope ceiling (`33.3424`). |
| **A (Quotients)** | Exact `HiGHS` MILPs (zero `time_limit` cap) on `C_7^3 ⊠ H_1` quotients | **`9` exact quotient proofs** | Exact theorem: `χ_f(H_1)=9/4 ⇒ Z_7 ≤ 63`. Exact `HiGHS`: `Z7_012 = 42`, `Z7_112 = 63`, `Z7_113 = 56`, `Z7_123 = 63`; `S3_yzx_hp3_yxz_mh = 54`, `S3_yzx_h_yxz_mh = 66`, `D4_r90_h_xymz_mh = 54`, `D4_r90_mh_xymz_h = 60`, `S3_yzx_h_yxz_h = 57`. No `Z_9`-symmetric IS exists (`0` independent orbits). |
| **B** | `C_7^3 ⊠ C_9` (`3,087` verts) & `C_7^3 ⊠ K_1` (`27,783` verts, kill `≥ 312`) | **`C_7^3 ⊠ C_9 ≥ 133`; `C_7^3 ⊠ K_1 ≥ 297` (no `k=3` cut)** | Broke `33×4 = 132` on `C_7^3 ⊠ C_9` with verified **`133`-IS** (`m_b=[14,15,14,16,14,16,15,13,16]`, `h_{TH(Cbar_9)} = 31.00000006`). On `C_7^3 ⊠ K_1`, exact `Z_7` theorem proves `|I| ≤ 280 < 297` (`χ_f(K_1)=81/8`). Both `Z_3` quotients (`d=1,2`) hit full-support (`nz=81`) **`297`-ISs** (`h_{TH(K1bar)} = 33.00000050`, `r_0^3 h = 0.9535084 < 1`). `k-SA` at `K=298` hit `E=2`, `K=300` hit `E=5`, `K=312` hit `E=30`. |

---

## 1. Goal A — Exact `Q^-1` Simplex Theorem on `C_7^3 ⊠ H_1`

`H_1 = Cbar_9` has exactly `12` maximal cliques: `9` `K_4` cliques (`Q_q = {q, q+2, q+4, q+6} mod 9`) and `3` `K_3` cliques (`{0,3,6}, {1,4,7}, {2,5,8}`). Let `Q` be the `9×9` circulant incidence matrix of `Q_0..Q_8`. Then:
- **`det(Q) = 4`** and **`4 Q^-1 = circulant([1, -3, -3, 1, 1, 1, 1, 1, 1])`** (verified exactly in integer arithmetic).
- For any `I ∈ IS(C_7^3 ⊠ H_1)` with `∑ m_h = N`, the slack vector `s = 33·1_9 - Q m ≥ 0` satisfies `∑ s_q = 297 - 4N`.
- Hence `m = Q^-1(33·1_9 - s)` lies in the convex hull of the `9` `D_9`-equivalent profiles **`m^(q)(N) = shift_q(33 - 3t, 33 - 3t, t, t, t, t, t, t, t)`** where `t = N - 66`. For all `66 ≤ N ≤ 77`, every `m^(q)(N)` is nonnegative and satisfies all `12` maximal clique inequalities `≤ 33`, so `conv(P_H(N))` is **exactly** this `9`-vertex simplex.
- By convexity of `h_{TH(C_9)}(m)`:

| `N = \|I\|` | `t` | `a = 33-3t` | `∑ s_q` | Exact Max `h_{TH(C_9)}(m)` | `r_0^3 h` | Kills `F1c`? | Flat `m` `h_{TH(C_9)}` | Flat `r_0^3 h` | `min_eig(M)` |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `66` | `0` | `33` | `33` | `33.00000000` | `0.9535084` | `False` | `31.99336485` | `0.9244225` | `-2.2e-11` |
| `67` | `1` | `30` | `29` | `33.34237319` | `0.9634010` | `False` | `32.46979315` | `0.9381891` | `-1.4e-09` |
| `68` | `2` | `27` | `25` | `33.68564717` | `0.9733196` | `False` | `32.95814087` | `0.9522993` | `-1.3e-09` |
| `69` | `3` | `24` | `21` | `34.03022742` | `0.9832760` | `False` | `33.44268831` | `0.9663008` | `-1.1e-09` |
| `70` | `4` | `21` | `17` | `34.37680588` | `0.9932901` | `False` | `33.92048523` | `0.9801070` | `-1.4e-09` |
| **`71`** | **`5`** | **`18`** | **`13`** | **`34.72666733`** | **`1.0033991`** | **`True` (min!)** | `34.41408930` | `0.9943696` | `-1.0e-09` |
| **`72`** | `6` | `15` | `9` | `35.08249825` | `1.0136805` | `True` | `34.88071666` | **`1.0078497`** | `-5.9e-10` |
| **`73`** | `7` | `12` | `5` | `35.45101706` | `1.0243286` | `True` | `35.38353695` | `1.0224014` | `-3.2e-10` |

**Sharp corollary:** No `I ⊂ C_7^3 ⊠ H_1` with `|I| ≤ 70` (even maximally skewed!) can violate `F1c` at `k = 4`. Skewed `N = 71` (`m=[18,18,5^7]`) is the exact minimum killing size.

---

## 2. Goal A — Exact `HiGHS` Quotient Proofs & Constructive Hunt on `C_7^3 ⊠ H_1`

### Exact Quotient Proofs (Zero `time_limit` Cap)

| Quotient | `n_q` (indep. orbits) | `K_32`/`K_24` Rows | Exact `OPT` (`\|I\|`) | Optimal `m` | Proof Time |
|---|---:|---:|---:|---|---:|
| `Z7_012` (`(x,y+1,z+2,h)`) | `441` | — | **`42`** (`6` orbs) | `[0,0,0,7,14,7,0,7,7]` | `0.269 s` |
| `Z7_112` (`(x+1,y+1,z+2,h)`) | `441` | — | **`63`** (`9` orbs) | `[7,7,7,7,7,7,7,7,7]` | `5.000 s` |
| `Z7_113` (`(x+1,y+1,z+3,h)`) | `441` | — | **`56`** (`8` orbs) | `[7,14,14,7,7,7,0,0,0]` | `20.533 s` |
| `Z7_123` (`(x+1,y+2,z+3,h)`) | `441` | — | **`63`** (`9` orbs) | `[7,7,7,7,7,7,7,7,7]` | `5.715 s` |
| `S3_yzx_hp3_yxz_mh` | `161` | `511` | **`54`** | `[2,8,8,2,8,8,2,8,8]` | `10.40 s` |
| `S3_yzx_h_yxz_mh` | `189` | `511` | **`66`** | `[0,0,0,0,33,33,0,0,0]` | `1.89 s` |
| `D4_r90_h_xymz_mh` | `220` | `444` | **`54`** | `[8,4,0,5,14,14,5,0,4]` | `0.11 s` |
| `D4_r90_mh_xymz_h` | `255` | `432` | **`60`** | `[0,0,0,6,24,24,6,0,0]` | `4.23 s` |
| `S3_yzx_h_yxz_h` *(log only)* | `378` | `1008` | **`57`** | `[10,13,7,4,3,3,3,7,7]` | `184.55 s` |

*(Exact `Z_7` theorem: `gcd(7,9)=1` forces any `Z_7` translation to fix every `H_1` fiber, so `S_q ≤ ⌊33/7⌋ = 4`; with `χ_f(H_1) = 9/4`, `|I| ≤ 7·⌊4·9/4⌋ = 63` exact. No `Z_9`-symmetric IS exists since `g^3` shifts `h` by `±3` while fixing `C_7^3`, creating an `H_1` edge.)*

### Top Certified `C_7^3 ⊠ H_1` Witnesses (`30` Unique Verified `0`-Edge ISs)

| Tag | `\|I\|` | Fiber Profile `m` | `h_{TH(C_9)}(m)` | `r_0^3 h` | `min_eig(M)` |
|---|---:|---|---:|---:|---:|
| **`ys_skew70`** | **`67`** | `[8,8,9,9,6,8,3,8,8]` | **`33.22979450`** | **`0.9601481`** | `-4.3e-10` |
| **`bls68_p4_e1drop`** | **`67`** | `[8,5,5,2,6,7,8,12,14]` | `33.10464608` | `0.9565321` | `-1.2e-09` |
| `bls68_p4_e1drop` | `67` | `[9,5,3,6,7,5,9,11,12]` | `33.00057371` | `0.9535250` | `-4.4e-10` |
| `ys_skew69` | `66` | `[20,20,2,2,3,7,4,4,4]` | `33.00000006` | `0.9535084` | `-1.4e-09` |
| `ys_skew68` | `66` | `[16,16,6,6,3,7,4,4,4]` | `33.00000005` | `0.9535084` | `-7.9e-10` |
| `bls68_p2_e1drop` | `67` | `[7,7,7,8,7,8,12,8,3]` | `33.00000003` | `0.9535084` | `-1.3e-09` |

### Search Effort & `E = t` Obstruction Pattern on Skewed Corners
- **Unconstrained `K = 68`:** v1 `k-BLS` hit `best_E = 1` (`3/3`), v2 `k-SA` ran **`880M` steps** (`best_E = 2`) plus **`52,360` exact MCS coloring BnB-LNS subproblems** (`0` upgrades), v3 adaptive-penalty `k-BLS` ran **`6.94M` steps** hitting **`20` separate `E = 1` states** (`0` hits at `E = 0`).
- **Skewed extreme corners `m = (33-3t, 33-3t, t^7)` (`v3`):**
  - `t = 1` (`|I| = 67`): `best_E = 1` (`2.53M` steps)
  - `t = 2` (`|I| = 68`): `best_E = 2` (`1.92M` steps)
  - `t = 3` (`|I| = 69`): `best_E = 3` (`1.56M` steps)
  - `t = 4` (`|I| = 70`): `best_E = 4` (`709k` steps)
  - `t = 5` (`|I| = 71`, `F1c` killshot): `best_E = 5` (`632k` steps)
  The exact staircase `best_E(t) = t` indicates that the extreme `Q^-1` corners are blocked right at `t = 1` (note: in `t = 1`, `b_2=b_3, b_4=b_5, b_6=b_7` is impossible because `A_1 ∪ {b_3, b_5, b_7, b_8}` would give a `34`-IS of `C_7^3`).

---

## 3. Goal B — `C_7^3 ⊠ C_9`, `C_7^3 ⊠ K_1`, and `u = (1/9)1_81` Survival Test

### Exact Bounds on `C_7^3 ⊠ K_1` (`27,783` verts)
- **Kill threshold:** `u = (1/9)1_81` is knocked out of `D_dyn^(3)(K_1)` iff `α(C_7^3 ⊠ K_1) > 9/r_0^3 = 311.48126241` (**`≥ 312`**).
- **Hamiltonian `C_9` cycle bound (`α(C_7^3 ⊠ K_1) ≤ ⌊9·α(C_7^3 ⊠ H_1)/2⌋`):**
  - If `α_H ≤ 69`: `α_{K_1} ≤ 310 < 312` (`r_0^3 u_81 ≤ 0.995244`) ⇒ **`u = (1/9)1_81` SURVIVES**.
  - If `α_H = 68`: `α_{K_1} ≤ 306 < 312`; if `α_H = 67`: `α_{K_1} ≤ 301 < 312`.
  - If `α_H ∈ {70, 71, 72, 73}`: upper bound is `315, 319, 324, 328` (does not settle `u_81`).
- **Exact `Z_7` translation bound:** `ω(K_1) = 4·2 = 8 ⇒ χ_f(K_1) = 81/8 = 10.125 ⇒ |I| ≤ 7·⌊4·81/8⌋ = 280 < 297`.

### Certified `C_7^3 ⊠ C_9` & `C_7^3 ⊠ K_1` Witnesses (`0` Edges Verified in Python)

- **`C_7^3 ⊠ C_9` (`3,087` verts, `deg = 80`):** **`c73c9_dls_2`** broke trivial `33×4 = 132` with **`|I| = 133`** (`m_b = [14,15,14,16,14,16,15,13,16]`, `h_{TH(Cbar_9)} = 31.00000006`, `r_0^3 h = 0.8957200`).

| Tag | `\|I\|` | `nz` | `max_m` | `r_0^3 \|I\|/9` | `h_{TH(K1bar)}(m)` | `r_0^3 h` | `min_eig(M)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `product_297` | `297` | `9` | `33` | `0.953508` | `33.00000113` | `0.9535084` | `-3.4e-09` |
| `k1_warm297_rev` | `297` | `9` | `33` | `0.953508` | `33.00000113` | `0.9535084` | `-3.4e-09` |
| **`z3_k1_d1`** | **`297`** | **`81`** | `8` | `0.953508` | `33.00000050` | `0.9535084` | `-3.5e-09` |
| **`z3_k1_d2`** | **`297`** | **`81`** | `7` | `0.953508` | `33.00000045` | `0.9535084` | `-3.0e-09` |
| `skew_a08_from_c73c9` | `266` | `18` | `16` | `0.853984` | `31.00000013` | `0.8957200` | `-6.7e-09` |
| `skew_a08_c9_132` | `264` | `8` | `33` | `0.847563` | `33.00000089` | `0.9535084` | `-3.0e-09` |
| `k1_bias_a08` | `252` | `69` | `11` | `0.809037` | `29.99999958` | `0.8668258` | `-1.1e-08` |
| `k1_free_a` | `251` | `75` | `9` | `0.805827` | `30.02530788` | `0.8675571` | `-4.1e-08` |

*(No `k = 3` cut found on `C_7^3 ⊠ K_1`: `k-SA` on full `C_7^3 ⊠ K_1` hit `best_E = 2` at `K = 298`, `best_E = 5` at `K = 300`, `best_E = 30` at `K = 312`; `Z_3` quotients hit `best_E = 6` at `K = 100` (`300`) and `best_E = 34` at `K = 104` (`312`).)*
