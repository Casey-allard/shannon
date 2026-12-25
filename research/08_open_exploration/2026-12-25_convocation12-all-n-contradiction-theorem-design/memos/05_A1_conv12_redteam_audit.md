# Chair A1 Memo — Adversarial Red-Team Audit of Convocation 12 Round 1 (`T1–T4`)

_Chair: **A1 — Adversarial Red-Team Auditor** · Date: 2026-12-25 · Anchor: `origin/main` `486daa4d8` (post-Move 49)_  
_Corridor (unchanged, both `<` and `=` open): `3.258840066218353` (Lean 4) `<= 3.2588407547461085` (`d=700` C23) `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`._  
_Write scope: `checks/a1_conv12_probes.py`, `checks/a1_conv12_probes.json`, and this memo ONLY. Zero other files modified._  
_Local probe receipt: `a1_conv12_probes.py` — pure Python stdlib, **`AST = 0` violations (`18,261` nodes)**, single-threaded (`CUDA_VISIBLE_DEVICES=""`, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `-B -W error`), **`15.426 s`** (initial un-expanded run `6.388 s`), zero warnings._

---

## Executive Tally & Headline Catches

**Strict Verdict Tally (`22` enumerated claims — matches §2 table EXACTLY):**
- **`SURVIVES (proved)`: `8`**
- **`SURVIVES`: `5`**
- **`WOUNDED`: `7`**
- **`KILLED`: `2`**
- **Total: `22`** (`8 + 5 + 7 + 2 = 22`)

**Five highest-severity catches for Chair `A2`:**
1. **`KILLED` — `M-T4-2` Empirical Premise (`>= 80%` in `w_2/n >= 0.564`):** Direct exact DFT measurement shows only **`10.31%` (`I_10`), `31.43%` (`I_33`), `22.27%` (`I_108`), and `47.19%` (`I_367`)** of `E_{B_0}(S_n)` sits at `w_2/n >= 0.564` (vs `randMIS`: `27.83% / 27.80%`)! `T4` also missed direct prior art [`2026-12-19_theory2-theory3-gap-shearer/README.md`](../../2026-12-19_theory2-theory3-gap-shearer/README.md) (`Track A. Binary gap tilings`: `G = 1 - 1_S * 1_{{0,-1}^d}`).
2. **`KILLED` — Naive Route II (`W_B0_frac -> 0`):** All four chairs independently prove and verify the exact `1.032481^n` upper base at `k = ±2` (plus `M=1, n=6` singleton `0.8422 -> 0`, `KF_chiral` deleted `20v` jump `2.8e-31 -> 0.2840`, and `T3-1` product-code / `C_5^{2k}×{0,2}^{\sqrt{n}}` exponential decay).
3. **`WOUNDED` — `T1` `C_7^1` `G_1` Mixing `k=3` vs `k=vt_7`:** `t24=0.153989, t25=0.192021` are **`k=3`** entries (`det Odd = 0.000000`!), NOT the **`k=vt_7`** entries (`t24=0.202907, t25=0.253020`) that give `det Even = +0.051073, det Odd = -0.026852, lmin = -0.081696`. *(With corrected `k=vt_7` and odd-block off-diagonal sign `-t24`, `B_0` power share `0.998915 = 99.891%` IS exact!)*
4. **`WOUNDED` — `T4` `M-T4-1` Minimizer Non-Uniqueness + `mu(s)` Non-Monotonicity + `ext_1`:** `M-T4-1a` itself is **100% PROVED** (`Psi_2(1, u_1) = 7 + vt_7` to `3.55e-15`), **but** `bar_mu_{2,1}(1)` is degenerate (`0.01370` and `0.06365` in our two runs vs T4's `0.04514`; `bar_mu_{2,2}(1) = 0.03035` vs T4's `0.00000`), `mu(s)` **increases** in `s` on `C_7^1 [0.65, 0.95]` and `G_27 [0.205, 0.25], [0.30, 0.60]`, and `ext_1` on the repo's `I_2..I_5` witnesses is **`4, 4, 6, 7`** (not T4's `5, 3, 4, 8`; `min L_{I,0.56} = 0.153418`, not `0.1533`).
5. **`SURVIVES (proved)` — Direct `a = 1` Private-Neighbor Witnesses in `d7_M3686.txt` & `d8_M12143.txt`:** Exact conflict-weight polynomials match `m49b_out.json` to `<= 1.11e-16`, and direct seed checks exhibit explicit `a = 1` deg-1 outside vertices: **`[0,0,0,0,4,3,0]`** (`I_3686`) and **`[0,3,6,1,1,1,2,5]`** (`I_12143`, sharpening `T1/T3`'s `a in {1,2}` and `T2`'s `s^2` guess!).

---

## 1. Mandatory Prior-Art Audit Receipts (`atlas_query.py` + `archive_search.py`)

Executed single-threaded (`CUDA_VISIBLE_DEVICES=""`, `-B -W error`) across every proposed mechanism:

| Query Tool & Term | Hits | Audit Finding |
| :--- | :--- | :--- |
| `atlas_query.py --open-seams` | `6` (`S1–S6`) | `S1` holds `T4-KILL-1` + surviving `s>u_1`; `S2` holds `B49`; `S4` holds `Q_H` + `d=700`. |
| `atlas_query.py --search` (`multi-affine`, `staircase`, `unit-cube`, `tiling`, `dual-scale`, `detachment`, `S4-PIVOT`, `anisotropic`, `quasicrystal`, `Danskin`, `Chunk 23`, `chunk23`) | `0` each (`C_1`: `S1`; `tracial`: `B49 + S1,S2,S4,S6`; `submodular`: `B16 + S3`; `hypercontractivity`: `B09 + S1`) | Zero direct prior-art bucket duplication for `M-T4-1`, `C_1^{opt}`, or `T2-C12-1`. |
| `OBSTRUCTION_MATRIX.json` direct count | **`51` total** | **`49` `closed`**, **`1` `positive-finite-d`** (`Bucket 49`), **`1` `closed-duplicate-diagnostic`** (`Bucket 50`). Brief & `T1` say `"51 closed"` (imprecise). |
| `archive_search.py "cube tiling" --raw` | `8` hits | **CRITICAL MISS BY `T4`:** `research/08_open_exploration/2026-12-19_theory2-theory3-gap-shearer/README.md` (`Track A. Binary gap tilings`: exact `G = 1 - 1_S * 1_{{0,-1}^d}` binary tiling complement!). |
| `archive_search.py "staircase" --raw` | `8` hits | Prior distinct staircases in `stage21`, `stage31` (`UT_k`), `stage32` (`LP_tile` Form B). `M-T4-1` differs (continuous single-coordinate multi-affine concavity of $M_n(\mathbf{t})$). |
| `archive_search.py "chunk23 norm_p2_B0 idempotence" --raw` | `3` hits | Confirmed `Chunk 23` used **`C_7^6_M1118` (`1,118v`)**, NOT `m49b`'s `d6_M1120` (`1,120v`). |
| `archive_search.py "s_c detachment I_3686 I_12143" --raw` | `5` hits | Only `Move 49B` + Conv 12 memos (prior `G_27` `s_c` in Stage 33 `BEAT1_T33_C`). |
| `archive_search.py "Schur surrogate" --raw` | `2` hits | Novel to Conv 12 `T2` (`T1` line 91 states the equivalent condition `<u,Ku>_p <= 2 V_h^2 / (Var_q(a)-E)`). |
| `archive_search.py` (`M-T4-1`, `M-T4-2`, `W_1/2`, `C_1^opt`, `m_n^{qc}`, `M42-B`, `socratic_step23`, `unit-cube`, `C1_opt`, `s-parameterized`) | `0`–`1` hits (`socratic_step23`: Conv 12 `T4` only) | Confirms `M-T4-1` continuous slice theorem, `C_1^{opt}`, and `T2-C12-1` are not previously archived duplicates (`T2-C12-1` still inherits `Thm S29-A1.5`). |

---

## 2. Strict Per-Claim Verdict Table (`22` Claims)

| # | Claim / Mechanism (Chair) | Verdict | Exact Probe Evidence & Audit Note |
| ---: | :--- | :--- | :--- |
| 1 | **`M-T4-1a`:** 4-line anisotropic multi-affine staircase inequality (`T4`) | **`SURVIVES (proved)`** | `f_k(t) = min_{p in Delta}(A_p + B_p t)` is coordinate-wise concave (`-ln M_n` coordinate-wise **convex** — NOT concave; joint convexity not needed). Passed on `C_5^2`, `p=1 KF_chiral` (`Psi=25.0, mus=[0,0]`), `C_7^2` all 7 `s_0` (`Psi_2(1,u_1)=10.317667207394097`, err `3.55e-15` vs `7+vt_7`), kinked 2-var test (`0.2..0.8`), `B_p<0` (`lhs=rhs=-0.236389`), and random `4x4` non-convex pair. *Caveat:* `bar_mu_{n,k}(s_0)` is **non-unique** at degenerate faces (`C_7^2 (1,u_1)`: `0.01370` & `0.06365` vs T4 `0.04514`; `(1,1)`: `0.03035` vs T4 `0.00000`), and `mu(s)` is **NOT** non-increasing in `s` (`C_7^1 [0.65,0.95]`: `0.1487->0.1651`; `G_27 [0.205,0.25]`: `0.4493->0.4871`, `[0.30,0.60]`: `0.2308->0.3750`). |
| 2 | **`M-T4-1`:** All-$n$ contradiction reduction via `Open Lemma T4-1` (`T4`) | **`SURVIVES`** | Deletes `C_1 >= 0` & `G2`, zero false kill on `p=1 KF_chiral`/`I_3^{ch}(f)`, immune to `T4-KILL-1` (`1.0427^{\theta_0 n}` at `s_0=0.60`). Still does **not** bypass the `e^{-o(n)}` non-periodic near-code adversary without proving `Open Lemma T4-1`. |
| 3 | **`M-T4-2`:** Exact `rho_q/2` (`q=5,6,7`), `tau_*=0.563985`, dual-scale conservation & `E_sb[m_L]` identities (`T4`) | **`SURVIVES (proved)`** | `C_5: [0.894427, 0.947214]`, `C_6: [1, 1]`, `C_7: [0.947905, 0.959497, 1.032481]`, `tau_* = 0.563985`, `alpha_* = 0.625996`. Dual-scale error `2.26e-17` (`I_10`) and `2.71e-18` (`I_367`) under unnormalized DFT. `E_sb[m_L]` exact (`I_5: 2.0`, `KF_ch: 1.9025`, `I_3^{ch}: 1.81492`, `I_10: 2.9`; `m_cond={1:0.1777, 2:0.8223}` unweighted vs size-biased `E_sb[m_L]`). |
| 4 | **`M-T4-2`:** Empirical premise `>= 80%` of `E_{B_0}(S_n)` in `w_2/n >= 0.564` & Move 50-T4-2 PASS bar (`T4`) | **`KILLED`** | Directly refuted on `I_10..I_367`: **`10.31%` (`I_10`), `31.43%` (`I_33`), `22.27%` (`I_108`), `47.19%` (`I_367`)** vs `randMIS` **`27.83%` (`C_7^2`), `27.80%` (`C_7^3`)**. Also `c_r` excess over `randMIS` is confounded by `mu_S` (`I_3^3` gives `c_r=0.8333 > I_33` `0.736–0.812`!). Missed prior art `2026-12-19_theory2-theory3-gap-shearer/README.md`. |
| 5 | **`T4` Q3:** `ext_1 = 5, 3, 4, 8, 620, 1261` across `I_2..I_7` & `min L_{I,0.56} = 0.1533` (`T4`) | **`WOUNDED`** | Repo's `I_2..I_5` (`I_10, I_33, I_108, I_367`) have exact `ext_1 = 4, 4, 6, 7` (not `5, 3, 4, 8`; `I_5` splits `a=1:3, a=2:4`). Exact `min L_{I,0.56}` on `I_3686` is `0.153418` (`s^4+s^5`), not `0.1533`. `T4` also did not flag `m49b`'s `C_7^4` `I_10^2` saddle. |
| 6 | **Exact `W_B0_frac` sandwich (`0.947905^n .. 1.032481^n`) & `u_1`-deleted `KF_chiral` jump (`T1–T4`)** | **`SURVIVES (proved)`** | Verified 4/4 on `m49b` (`I_10..I_1120`), Lovász identity err `<= 1.56e-17`. Singleton `M=1, n=6`: `0.842247` (`0.9717^n -> 0`). `n=50/100` (`delta_n=n^{-1/2}`): `[0.0688, 4.940]` / `[0.00475, 24.44]`. `I_5^2` & `KF_chiral` `20v` drop: `0.284037 <= 0.329915` (`0` in `w_2`). |
| 7 | **Product-code decay `T3-1` & `C_5^{2k}×{0,2}^{m_n}` counterexample (`T3`)** | **`SURVIVES (proved)`** | Exact `rho_m`: `I_3: 0.95238`, `I_10: 0.90519`, `I_33: 0.86187`, `I_367: 0.78165`, `I_1120: 0.75125`. `C_5^3 I_5×{0,2}` (`p=5`, `W_B0=0.222222`) and `C_5^5 KF_ch×{0,2}` (`p=1`, `W_B0=0.131148`, `E_B0=0.125`, `E_B0/eta=1.059017`) exact. *(Minor: `E_B0/eta=1.059` is `m=1` only; `m=2` gives `1.0625`.)* |
| 8 | **`T3` effective `w_2`-fraction `alpha approx 0.51` (`I_367`) & `0.39` (`I_1120`)** | **`WOUNDED`** | Inverted `r_2^{n alpha} = E_B0/eta`, **ignoring `r_1/r_0 = 1.012229 > 1`** (`1.0627` at `d=5`, `1.0757` at `d=6`). Direct DFT gives `mean w_2/n = 0.4752` (`I_367` vs `0.5145`, `+0.039` bias), `0.4234` (`I_10` vs `0.4563`), `0.3763` (`I_33` vs `0.4550`, `+0.079` bias!). |
| 9 | **`T3` Galois conjugates, `u_1+u_1^2<1`, & `loc_sadd_cond` confounding audit (`T3`)** | **`SURVIVES`** | `vt_7`: `[3.317667, 1.274127, -11.591794]`, `Q_H`: `[5.216755, 0.295488, -222.512243]`, `1/vt_7`: `[0.301417, 0.784851, -0.086268]`. `u_1^3-2u_1^2-u_1+1=0`, `u_1+u_1^2=0.862937`. `se_M=0.00716/0.00390`, `se_M_nt=0.00121/0.00052`, `coll_max=0.5157/0.7932` (`se_pair=0.000213/0.000080` vs T3 `0.00024/0.00009`). |
| 10 | **`T3` `M50-T3-TRANSITION-WIDTH` & `S4-PIVOT-1/2` (`T3`)** | **`SURVIVES`** | Clean zero-matmul falsifier (`kappa_n`, `E_B0/eta_n`, `d=7,8` nulls) & sound non-$H$-fibered `S4` pivot. *Note:* must add product seeding (fixes `m49b`'s 5 missed suboptimal points, incl. `C_7^5 @ 0.56` which `T3` did not flag!). |
| 11 | **`T2` `C_1^{opt} = 2 V_h^2/<u,Ku>_p + E - Var_q(a)` (`T2`; equiv. `T1` L91)** | **`SURVIVES`** | Exact algebra `C_1 <= C_1^{opt} <= Phi_n` (`AM-GM` + Cauchy–Schwarz on `K|_T >= 0`). Verified `S_62`: `C_1=-0.002049, C_1^{opt}=+0.068514, c^*=1.7844`; `C_7^{2,3,5}` table matches 12/12 entries. *Omitted edge guards:* `T2` omits `V_h=0`; `T1` L91 omits `Var_q(a)-E > 0`. (`T2`'s `40` random `G^{\boxtimes 2}` runs not re-run locally.) |
| 12 | **`T2` `m49b` `C_7^4` `I_10^2` saddle + 5 product-suboptimality catches & `C23` cap table (`T2`)** | **`SURVIVES (proved)`** | All 6/6 verified: `C_7^4` `m4/m2^2=1.000000` (`0.999486` at `0.65`, `supp=100` at `1.0`); `C_7^3@0.60`, `C_7^5@0.56`, `C_7^6@{0.56,0.58,0.60}` strictly beaten by products; `C_7^5@0.60` (`0.0026467`) genuinely beat all products! `C23` caps `1.9781, 0.6690, 0.4054, 0.2293` exact. |
| 13 | **`T2-C12-1` (`m_n^{qc}(s)` synchronous 3-color tracial NPA-2 curve) (`T2` Route III)** | **`WOUNDED`** | Well-defined, exact on `C_5`/`KF_ch`/`I_3^{ch}`/`G_27`, and `s > u_1` random-set immune — **but** remains fixed-level `k=2` `NPA-2`, so **`Thm S29-A1.5`-style $\boxtimes$-supermultiplicativity still applies**, and requires `[EXT-CONIC]`. Demote behind Move 50 zero-matmul falsifiers. |
| 14 | **`T1` `exp206` `Y_1` single-`±3` shell $\mathcal{C}_1$ dissection (`T1` §1.1)** | **`SURVIVES (proved)`** | Exact 2D DFT of rational `cert_alphaq_c7sq_eq_10_exact_Q.json` (`Parseval err 3.34e-6`): `(0,0): 88.931%`, `(0,1): 10.202%` (**`98.877%` of `B_0×comp`!**), `(0,2): 0.116%`, `(1,1): 0.732%`, `(1,2): 0.012%`, `(2,2): 0.008%`; top diffs `(0,3) 28.54%, (1,3) 25.46%, (2,3) 15.39%`. |
| 15 | **`T1` `C_7^1` `G_1` `t`-entries vs determinants (`T1` line 40)** | **`WOUNDED`** | Mixed **`k=3`** entries (`t24=0.153989, t25=0.192021`, which give **`det Odd = 0.000000`**!) with **`k=vt_7`** determinants (`det Even=+0.051073, det Odd=-0.026852, lmin=-0.081696`, which require `t24=0.202907, t25=0.253020`!). *(Corrected `k=vt_7` odd eigvec `[v2,v3,-v3,-v2]` has `B_0` share **`0.998915 = 99.891%`** — exact!)* |
| 16 | **`T1` `Q_H^+` `1+4/vt=1.76676`, `m47c` `Za_B0` keep, & `Cbar_7` anisotropic `W_*` (`T1`)** | **`SURVIVES (proved)`** | `r_const(Q_H)=1.766760` (`1.0775 -> 60.99%`, `Q_H -> 36.24%`, `C_7 -> 35.16%`; `root 4.514` vs `4.811`; `16/49` vs `22/49` vs `3/7`). `m47c` `Za_B0` retention `0.999980 / 0.999972` (`gap_below_vt/ub`). `Cbar_7` `c_2=0.801938, c_3=0.356896`, eigs `[3.317667, 0, 0, 1.841166]` (uniform `u_1=0.445042 -> 2.517834`). |
| 17 | **`T1` recommendation to defer 32c C99/OpenMP ADMM `d=3` `Tracial-NPA_2` (`T1` §2)** | **`SURVIVES`** | Backed by `Thm S29-A1.5`, shrinking `d=3` signed quantum margin (`+0.401%->+0.331%`), and `56M–200M` nnz cost with zero lifting theorem. *(Overrides `T4` Q3.3 suggesting `48A` ADMM first.)* |
| 18 | **`T1-RII` (`Chunk 23` `p_I^2`-in-`B_0` + `R_I` isometry) (`T1` §3.2)** | **`WOUNDED`** | Exact identities, zero false kill on `C_5` (`<= 6.66e-16`), **but** open quantifier barrier under `eps_n n -> inf` (`||u_I||_2/||f_I||_2 = Omega(1)` allows `2p_I u_I + u_I^2` cancellation), mixes `Chunk 23`'s `M1118` with `m49b`'s `M1120` silently, and `d=7,8` remain unmeasured. |
| 19 | **`T1-RIII-A` (`T_s` Markov channel + `P_1(y)`) & `T1-RIII-B` (`T1` §3.3)** | **`WOUNDED`** | Positivity & `P_1|_{I^c} >= 2` on exact `C_5^{2k}` codes hold, **but** coarse-grained KL decays as `M/7^n = 0.474^n`, and `T1-RIII-B` has no closed-form candidate functional yet. Only `P_1(y)` histogram belongs in Move 50 diagnostics. |
| 20 | **Exact `s_c = 1.000000` conflict-weight polynomials on `I_3686` & `I_12143` (`T1–T3`)** | **`SURVIVES (proved)`** | `max_err <= 1.11e-16` vs `m49b_out.json`: `I_3686 = min(s^4+s^5, s^3)` (crossing at `phi^{-1}=0.618034`); `I_12143 = min(2s^5+s^6, s^4+s^5, s^1)`. Direct seed checks found explicit `a=1` private neighbors: **`[0,0,0,0,4,3,0]`** (`d7_M3686.txt`) and **`[0,3,6,1,1,1,2,5]`** (`d8_M12143.txt`). |
| 21 | **Naive Route II (`W_B0_frac -> 0` under `Theta = vartheta`) (`Brief` Q1)** | **`KILLED`** | Refuted by all four chairs & proved here (`1.032481^n` upper base, singleton `0.8422 -> 0`, `KF_ch` `20v` jump `0.2840`, `T3-1` product decay, `C_5^{2k}×{0,2}^{\sqrt{n}}`). Replace with `E_{B_0}/eta_n` + `||u_I||_w`. |
| 22 | **Common Brief / `T1` count of `"51 closed"` obstruction buckets** | **`WOUNDED`** | `docs/OBSTRUCTION_MATRIX.json` has `51` total = **`49` `closed`** + `1` `positive-finite-d` (`B49`) + `1` `closed-duplicate-diagnostic` (`B50`). |

---

## 3. Cross-Chair Discrepancies Caught (Exact Side-by-Side)

| Item | Discrepancy Across `T1 / T2 / T3 / T4` | Ground Truth (`a1_conv12_probes.json`) |
| :--- | :--- | :--- |
| **`m49b` suboptimality** | `T2` caught all `6` (`C_7^4 I_10^2`, `C_7^3@0.60`, `C_7^5@0.56`, `C_7^6@{0.56,0.58,0.60}`); `T1` & `T3` caught only `C_7^4 I_10^2`; `T4` caught **none**. | All `6` verified (`C_7^5@0.60` `0.0026467` genuinely beats all products!). |
| **`I_12143` `s=1` witness** | `T1` & `T3`: `a in {1,2}`; `T2`: `s^2` (footnotes `s^1`); `T4`: claims `ext_1` (`49B` `I_2..I_7` mismatch). | Direct witness **`[0,3,6,1,1,1,2,5]`** in `d8_M12143.txt` has **`a = 1`** (`s^1`). |
| **`I_1118` vs `I_1120`** | `T1` cites `Chunk 23` (`C_7^6_M1118`) alongside `m49b` (`d6_M1120`) without distinguishing them. | Different witnesses (`1,118v` vs `1,120v`); tag explicitly in Move 50. |
| **Move 48A ADMM priority** | `T1` defers 32c ADMM `d=3`; `T4` Q3.3 suggests running `48A` ADMM first; `T2` proposes `[EXT-CONIC]` `T2-C12-1`. | **`T1` is right:** defer `48A` ADMM and `[EXT-CONIC]` behind Move 50 zero-matmul falsifiers. |
| **Route I `s_0` window** | `T4`: `s_0 = 0.60`; `T1`: `[0.560, 0.575]`; `T2`: `(u_1, 0.58]`. | **`T1`/`T2` are right:** `C_7^5 @ 0.60` already collapsed to `Delta=0.0445, Lambda=0.0549`, and `C23` caps avg `Lambda` on `[u_1, 0.60]` at `0.2293`. |
| **Note on own probe** | Initial run hit local saddle on `C_7^2 @ 0.75` (`72/7`) and `0.85` (`10.169` fixed by 25 restarts). | Explicitly flagged: `m49b`'s `C_7^2 @ 0.75 = 0.0970297` (`10.3061`) is strictly lower than `72/7` (`0.0972222`). |
| **`m49b` `u3/l2` sign** | `m49b` JSON lists `-0.3923` (`I_1120`) and `-0.4167` (`I_3686`). | Artifacts of signed 8th root of negative MC cube expectations (true `||f||_{U^3}^8 >= 0`). |

---

## 4. Mandatory Overrides for Chair `A2` (Trajectory Blueprint)

Chair `A2` **MUST** incorporate these seven binding overrides into the final Convocation 12 synthesis and Move 50 design:

1. **Retire naive Route II (`W_B0_frac -> 0`) and `M-T4-2`'s `>= 80%` `w_2/n >= 0.564` PASS gate.** Cite `2026-12-19_theory2-theory3-gap-shearer/README.md` as prior art for binary cube-tiling complements `G = 1 - 1_S * 1_{{0,-1}^d}`. Replace raw `W_B0_frac` with scale-invariant `E_{B_0}(I_n)/eta_n` (and `Chunk 23` `norm_p2_B0`, explicitly separating `M1118` vs `M1120`) as secondary diagnostics only.
2. **Adopt `M-T4-1a` (zero `C_1`, zero `G2`) as the exact proved Route I backbone — with the degeneracy fix:** define `bar_mu_{n,k}(s_0)` as `sup_{p* in Argmin M_n(gamma_k(s_0))}` (or state the inequality for *every* `p* in Argmin`), never claim `mu(s)` is non-increasing in `s`, and state plainly that `M-T4-1` still faces the `e^{-o(n)}` non-periodic near-code adversary unless `Open Lemma T4-1` is proved.
3. **Do NOT use `s_0 = 0.60` as the Move 50 Route I target.** Run a **single unified zero-matmul `wick` 32c CPU Move 50 falsifier (`AST = 0`)** covering:
   - **(a) Product-seeded anisotropic staircase & transition-width sweep (`M-T4-1` + `T1-RI` + `T2` + `M50-T3`)** on `s in [0.557, 0.62]` (plus `Track M` boundary `(1^k, u_1^{n-k})`) across `C_7^{2..8}` — **mandatory:** seed **true `I_108` (`d=4`, NOT `I_10^2`!)** and ALL lower-`d` product states (`p_2^2×p_1`, `p_2×p*`, `p_2^3`, `p*^2`, `p_2^2×p*`, `p_2×p_5`) so `m49b`'s 5 missed minima never recur; report `C_1`, `C_1^{opt}` (with `V_h=0` guard), `Lambda/s`, `kappa_n = (s_{1/2}-u_1)/eps_n`, and `B_n^{0.5}(s_0)`.
   - **(b) Exact 5-graph calibration** (`C_5^2`, `p=1 KF_chiral` `assert periods==1`, `p=1 I_3^{ch}(f)` / `p=5 I_3(f)`, **anisotropic** `Cbar_7^{2,3}` with `c_2=0.801938, c_3=0.356896`, and `G_27`).
   - **(c) Diagnostics on `I_10..I_12143`:** `d=7,8` random-MIS `loc_sadd_cond` nulls (`>= 5` trials each, resolving `49A`'s confound!), `E_{B_0}/eta_n` + exact `mean w_2/n` (no `r_1`-ignoring inversion!), `Chunk 23` `norm_p2_B0` & `R_{B_0}` on `I_1118`, `I_1120`, `I_3686`, `I_12143`, `P_1(y)` histogram, and `ext_1` exact table.
4. **Defer Move 48A's custom 32c ADMM `d=3` `Tracial-NPA_2` build AND demote `T2-C12-1` (`m_n^{qc}(s)`) to secondary `[EXT-CONIC]` diagnostic** — both remain subject to `Thm S29-A1.5` fixed-`k` $\boxtimes$-supermultiplicativity.
5. **Pivot `S4` cleanly off fixed-$H$-fibered `Q_H^+` coset-lifting** onto non-$H$-fibered row-dependent nonlinear substitution JSR (`S4-PIVOT-1`, rotating across all `8` `Q_26` lines) + `d=7,8` `loc_sadd_cond` null check before committing to `S_add`-avoiding nonlinear foliations (`S4-PIVOT-2`).
6. **Record the three factual errata cleanly** in `A2`'s blueprint:
   - `OBSTRUCTION_MATRIX.json`: `49` `closed` + `1` `positive-finite-d` (`B49`) + `1` `closed-duplicate-diagnostic` (`B50`) (not `"51 closed"`).
   - `T1` `C_7^1` `G_1`: `k=3` (`t24=0.153989, t25=0.192021`, `det Odd=0`) vs `k=vt_7` (`t24=0.202907, t25=0.253020`, `det Even=+0.051073, det Odd=-0.026852, lmin=-0.081696`, `B_0` share `99.891%`).
   - `s_c = 1.000000` is a finite-`n` private-neighbor artifact (`a=1` witnesses directly confirmed in both `d7_M3686.txt` and `d8_M12143.txt`), NOT a `C_7`-vs-`C_5` capacity obstruction.
7. **Keep both branches (`<` and `=`) honestly open** and do **not** claim any corridor move from Convocation 12 (`3.258840066218353 <= Theta(C_7) <= 3.3176672073940954`).

---

## 5. Artifacts Written & Hygiene Check
- [`checks/a1_conv12_probes.py`](../checks/a1_conv12_probes.py) (`AST = 0`, `18,261` nodes, pure stdlib)
- [`checks/a1_conv12_probes.json`](../checks/a1_conv12_probes.json) (`15.426 s`, single-threaded `-B -W error`)
- [`memos/05_A1_conv12_redteam_audit.md`](05_A1_conv12_redteam_audit.md) (this file)
- Zero other files touched (`ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, prior campaigns untouched).
