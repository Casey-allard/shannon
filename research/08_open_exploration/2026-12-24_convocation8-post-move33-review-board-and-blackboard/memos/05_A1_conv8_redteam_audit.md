# Chair A1 — Adversarial Red-Team Audit & Live Falsification (Convocation 8)

**Chair:** A1 (*Adversarial Red-Team Auditor & Live Falsifier*) · **Date:** 2026-12-24  
**Audit script:** [`checks/a1_conv8_probes.py`](../checks/a1_conv8_probes.py) · **JSON receipts:** [`checks/a1_conv8_probes.json`](../checks/a1_conv8_probes.json)  
**Run status:** **Exit `0`**, zero warnings (`-W error`), `77.57 s` (+ `< 5 s` surgical follow-up merged under `"surgical_followups"`).  
**Hygiene:** Single-threaded (`OMP_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 -B -W error`), zero `sympy`/`ortools`, zero multiprocessing, dense `float64` `N <= 500`, zero edits outside the 3 assigned files.

---

## 1. Verdict Summary (`24` Audited Items)

| Verdict | Count | Items |
| :--- | :---: | :--- |
| **`SURVIVES (proved)`** | **`15`** | `Prop T1-0`, `Prop T1-1a`, `Prop T1-M0`, `T1-1` (`Thm T1-1`), `T1-2` (`Thm T1-2`), `Thm T2-C0`, `Thm T2-D` (+ Bernstein `G_k`/`s*`), `Disproof T3-1w`, `Thm T3-1b`, `Q_H` invariants, `Thm T3-2a`, `Lemma T4-1a`, `Lemma T4-1b`, `Thm T4-1d`, `Prop T4-2a` |
| **`SURVIVES`** | **`5`** | `T2-1`, `T2-2`, `Prop T3-1c`, `T3-1`, `T4-1` |
| **`WOUNDED`** | **`4`** | `Thm T2-M`, `Prop BT-DirectSum-Gap`, `T3-2`, `T4-2` |
| **`KILLED`** | **`0`** | *(none — zero fatal mathematical breaks, though 1 hidden rediscovery, 1 double arithmetic bug, 1 `mu`-anatomy mismatch, and 1 theta-body duality typo caught!)* |

---

## 2. Master Audit Table (All Bonus Lemmas/Theorems & `T*-1`/`T*-2` Proposals)

| Chair | Item | Verdict | Exact Live Receipt (`a1_conv8_probes.json`) | Key Override / Catch |
| :--- | :--- | :--- | :--- | :--- |
| **T1** | `Prop T1-0` | **`SURVIVES (proved)`** | `emb_exact=true`, dropped `[3,5,8]`, `spec_err=1.78e-15`, `Aut=Z_2`, `rank=6`, `diag[5]+diag[6]-diag_f1[7]=1.04e-7`, `vt'=3.3085185222 == vt(H_9+F_1)=3.3085185183 == vt(P37_12)=3.3085185231` | None. |
| **T1** | `Prop T1-1a` | **`SURVIVES (proved)`** | Exact `sum d*b == 9^k` (`k=1..5`); `n_blks=[2,5,10,20,35]`, `max=[5,20,60,160,420]`, `speedup=[1.0, 2.04, 6.70, 29.99, 174.67]` | Minor rounding: `2.0x` → `2.04x` at `k=2`. |
| **T1** | `Prop T1-M0` | **`SURVIVES (proved)`** | `m0_err_d1=5.55e-16`, `m0_err_d1_J=2.22e-16`, `m0_err_d2k1=4.02e-16` | None. |
| **T1** | `T1-1` (`Thm T1-1`) | **`SURVIVES (proved)`** | Dense `81x81` `Z_2`: `min_eig=-5.03e-9`, `max Z_2[Ebar]=2.71e-19 <= 0`, `diag=10.949846`, `<Z_2, X_2>=10.948433 >= 10.947174`. Exact `k=4`: **`UB=119.95957987` (`ub_rig=119.95958003`, `root=3.309472`, `k_gap=0.016266`)**; `k=30`: `k_gap=0.036501`; `s=a=0.0930764` (`t=3.316679 > vt(H_9)`). 2-copy zero-contam falsifier (`s_2>=a_2`): `t_2=10.979543` (`sqrt=3.313539 > vt(H_9)`) | Minor rounding: `H_9^4` gap cut is **`629.81x`** (not `630.8x`). Clarify dual sign: **`Z_k|_{E_bar} <= 0`** (nonpositive), not nonnegative. |
| **T1** | `T1-2` (`Thm T1-2`) | **`SURVIVES (proved)`** | `(1-u_1)/u_1=0.8019377358` (`err=1.11e-16`); `C_5^4` KF `=625.0` all `k=0..4`; `G_27`: `g=3.333333, E_{1,1}=2.666667`; `C_7(2,1) delta=0.066803`; 100-restart FW `P_2 min_mu_last=0.1620113478` (exact match!), `P_3` 6-restart FW `0.179606 >= 0.172480` | Scope caveat: bridge is exact; still needs all-$d$ `delta_d + E_{d,k} >= c d`. |
| **T2** | `Thm T2-C0` | **`SURVIVES (proved)`** | All 7 odd `q in {5..21}` exact to `<= 2.78e-15`; cone closed forms exact (`diff=0.0`: `0.3079785284, 0.4788937172, 0.6431041321`); adversarial `P_2` LP max matches to `1e-15`; `p_1, p_2*, H_3` cone breakdowns exact | None. |
| **T2** | `Thm T2-D` + Bernstein | **`SURVIVES (proved)`** | All 6 laws verified (`C_5^2, C_5^4 KF, p_1, p_2*, H_3, G_27`); `p_2*`: `H_gap=0.224005 = 0.086375 + 0.137630, M=2, lam2=0.989759`; `G_p2=[1,0.805966,0.695342]`, `G_h3=[1,0.745251^3]`; **`s*=0.3514432647` (`t*=0.456844`, `val*=0.9321504753`)**; `n=6` `0.622192 - 0.600814 = +0.021378` | None. |
| **T2** | `Thm T2-M` | **`WOUNDED`** | `f_3` sum `=vt_7-1` (`err=0.0`), `iso8=8`, `Psi_{2,1}=10.3176672074`, `KKT_gap=1.39e-17`, `H(p49)-ln(Psi)=w_3*H_gap_p4=0.10558995` (`err=4.58e-16`) | **HIDDEN REDISCOVERY:** Part 1 (`P_4` identity & `7+vt_7`) rediscovers Stage 26 Cycle 20 **`Thm U20-2`** (`CYCLE20_UR1PLUS_REPORT.md`); `Thm U22-2` already beat `30+vt_7` with `27+2vt_7=33.635334`. Also `Psi_{3,1}=34.598` unverified vs `Thm U20-2`'s `34.224824`. Part 2 (`S_z` entropy identity) is genuinely new. |
| **T2** | `T2-1` | **`SURVIVES`** | `7/7` `C_5^4` slope-keyed/twisted variants pass (`max_all=1.0, max_1d=1.0`). **`WL-T2-1`:** `C_7^{2,3,4}` `top_xi` are all in **`C_{1,0,1}`** (`0.5485, 0.4716, 0.4806`); on `C_7^4 I_108`, `C_{1,1,1}` carries top total energy (`9.3306` vs `5.9305`) | Finite-`d` caveat: `I_108`'s `top_xi=(1,1,0,3)` in `C_{1,0,1}` hits `0.480645 > 0.478894` (slightly above exact `P_n` ceiling because `delta_4 > 0`). |
| **T2** | `T2-2` | **`SURVIVES`** | Bernstein sandwich `ok=true` on `p_1, p_2*, H_3`; all `P_3` mix checks (`H_3` vs `p_2* x p_1` / `unif`) keep `D_spec >= 0.088126`, `F_3(u_1^2)^{1/3} <= 0.923962` | None (T2 caught its own `K_{u_1} p_I` slip inline). |
| **T3** | `Disproof T3-1w` | **`SURVIVES (proved)`** | `C5_D3: 1.291796x` (`Q(sqrt(5))` err `1.1e-16`), `D_hex: 1.232759x` (`8` pts, `b0_err=2.5e-15`), `C7_rand6: 1.088162x` (`13` pts), `D_3: 0.977927x` (`Q(u_1)` err `1.7e-16`), `P_1: 0.703342x` vs `7^{-1/3}` | Minor: `C5_D3` optimum is non-unique; both T3's `(1,1),(2,4),(4,2),(4,4)` and A1's `(1,1),(1,3),(3,1),(4,4)` satisfy orthogonality `<= 8.33e-17`. |
| **T3** | `Thm T3-1b` | **`SURVIVES (proved)`** | `C5_D3: r*=2, n*=3, max_2col=8/9, ratio_real=0.577709`; `D_hex: r*=3, n*=4, max_3col=17/18, ratio_real=0.644434`; `C7_rand6: r*=3, n*=4, max_3col=17/18, ratio_real=0.568845`; `D_3: n*>4 (max_4col=20/21)` | None. |
| **T3** | `Prop T3-1c` | **`SURVIVES`** | `[3,2]_5: 10/10, max_ratio=0.788854`; `[3,2]_7: 23/23, max_ratio=1.000000` | `[4,3]_5` (`57/57`) not re-enumerated in this run. |
| **T3** | `Prop BT-DirectSum-Gap` | **`WOUNDED`** | `Bstar_r2: E_+*=1.170372, 1+Eh*=vtbar_7=2.109916, rt_Dir*=0.923772`; `Bstar_x2_r4: 1.247371, 4.451747, 0.923772`; `R2_MIN_r4: 1.122188, 0.961131`; `S41_11_ORIG_r4: 1.060463, 5.641683, 0.980132, rt_CS=0.993896, rt_Dir=0.988468` (all `duality_gap <= 5.3e-15`) | **Overrides:** (1) `Bstar_x2_r4` cross-set `mu` mass is **`86.41%` (`11.27%` axes)** for `E_+*` `mu_ep` and **`84.00%` (`12.30%` axes)** for `rt_Dir*` `mu_lp` — NOT `97.49%` (`0.71%` axes)! (2) `move24a`'s `R2_MIN` is `r=4`; the `r=2` base block is `Bstar=[[1,3],[2,2]]`. |
| **T3** | `Q_H` invariants | **`SURVIVES (proved)`** | `|S|=26, |S^c|=22, alpha=4` (`60` with `0`), `omega=8` (`8` with `0`), `11` eigs (`-6.405813..26.0`), `Hoffman=9.686066`, `vt=5.216755`, `alpha(C_7; Q_Hbar)=7` | None. |
| **T3** | `T3-1` | **`SURVIVES`** | Counterexample hunt + `rt_Dir*(LP)` sub-track clean and non-duplicated | Minor typo in §3.2 calibration table: `C_5^2` `B_0` has `(n*, r*) = (2, 2)`, not `(2, 0)`. |
| **T3** | `Thm T3-2a` | **`SURVIVES (proved)`** | `T_3` has `28` compatible shifts; `u21_valid_hom=true`; `c75_lift_size=147` valid IS in `C_7^5` | Notation typo in §4.1: `Q_H` uses `7`-element subgroup `H=<(1,2,3)>`, not `49`-element `H_3`. |
| **T3** | `T3-2` (proposal) | **`WOUNDED`** | `u21`: `U = C_7 x {0,2,4}` gives `alpha(C_7^2; Q_Hbar) >= 21` (`7*21=147` in `C_7^5`) | **Double arithmetic bug in §4.3 falsifier:** `G=C_7^2, H=C_7^3` lives in **`C_7^5` (`d=5`, benchmark `367`, NOT `108`!)**, AND `alpha(C_7^2; Q_Hbar) >= 21` **trivially** (so testing `<= 15` is vacuous/wrong). |
| **T4** | `Lemma T4-1a` | **`SURVIVES (proved)`** | Exact `(vt_q/q)^n`-corrected Step 3 algebra verified | None. |
| **T4** | `Lemma T4-1b` | **`SURVIVES (proved)`** | HiGHS LP on `Z_5, Z_7`: `r<=cos` gives `min max_pi >= 0.500`; `r>cos` matches `Phi_q(r)` within grid step (`<= 0.00026`) | Minor: `25`-pt `theta` grid near `cos(pi/7)` gave `0.5097` vs `0.5006` (grid resolution only). |
| **T4** | `Thm T4-1d` | **`SURVIVES (proved)`** | ALL **5** wt-4 + ALL **4** wt-3 + wt-1/2 orbits of `C_7^4`: `max vt = 106.2311417181 < 108`, `excl_r2 = 0.9878687901` (`0.987869`); `C_5^2=5.0`; double-keying `C_5^4`: `624` `g`-only, **`0` w/ `a^2`, `0` w/ `delta_0`** | **Bonus find:** `G_{(1,1,1,3)}` (`deg=8`) & `G_{(1,1,2,3)}` (`deg=10`, `S_7=1.0`) are **non-isomorphic** Cayley graphs with identical `vt=106.231141718056`! Minor prose slip: table had 6 rows (1 wt-3 + 5 wt-4) under "ALL 5 weight-4 orbits". |
| **T4** | `T4-1` | **`SURVIVES`** | Zero `E_add` / `R_{U^3}` / `RLT-3`; `C_7^{2,3,4}` FFT stats exact (`top_xi` match) | Scope caveat on Case A: iterating constant-factor loss `n -> n - s` `Omega(n)` times requires disjoint support across steps (unproved for overlapping `xi`). |
| **T4** | `Prop T4-2a` | **`SURVIVES (proved)`** | `C_5^2: 1.38e-16`, `C_5^4 KF: 1.42e-16`, `C_7^3 H_3: 2.36e-16` (`H3_mult_max=[3]*6`), `RW(p_1): 4.39e-17 (h_KS=1.527638)` | None. |
| **T4** | `T4-2` | **`WOUNDED`** | `TH(C_5bar)` (`Y_{ij}=0` on `E(C_5)`): **`lambda=1.2135175175`**, `d_opt=[0.501985,0.448240,0.353110,0.325226,0.497913]`, `rank=3`; `TH(C_5)` (`Ebar=0`): **`lambda=2.0225878508`**. `WL-T4-2`: `B_0(2)`-only Markov gives `H=1.245257 < 1.297273`, **but fails `B_0(3)` (`0.125960`)**! | **Duality-body typo:** prose wrote `max_{d in TH(C_5)}` instead of **`max_{d in TH(\overline{C_5})}`** (`Y_{ij}=0` on **edges** of `C_5` — which yields `1.2135175175 <= e^{H(P*)}/2 = 1.227223`!). |

---

## 3. Hidden Rediscovery & Prior-Art Flags (`atlas_query.py` + `archive_search.py`)

1. **`Thm T2-M` (Chair T2) — Rediscovery of Stage 26 Cycle 20 `Thm U20-2`:**
   - `archive_search.py "Bernstein G_k dephasing rho_p P_4 fiber"` immediately surfaced [`CYCLE20_UR1PLUS_REPORT.md`](../../stage26_theta_c7/frontier/cycle20_recovery/CYCLE20_UR1PLUS_REPORT.md) (`Thm U20-2`), which **already proved** the exact `P_4`-fiber identity $\Psi(P_4, L_{u_1}) = \vartheta_7 - 1$ and the exact `12`-vertex ground state $\Psi_{2,1}(C_7) = 7 + \vartheta_7$ (`err < 1e-68`), and [`CYCLE22_UR1PPP_REPORT.md`](../../stage26_theta_c7/frontier/cycle22_recovery/CYCLE22_UR1PPP_REPORT.md) (`Thm U22-2`), which **already shattered** `(3,2) = 30 + \vartheta_7` via Orbit `138` (`27 + 2\vartheta_7 = 33.635334`).
   - **What IS novel in `Thm T2-M`:** only the zero-remainder `S_z` fiber entropy identity `H(p) - ln Psi_{d,k}^inf = D(rho~ || Delta(rho~)) + tr(-S~ ln S~)/Psi_{d,k}^inf`.
2. **All other proposals checked (`T1-1`, `T1-2`, `T2-C0`, `T2-D`, `T2-1`, `T2-2`, `T3-1`, `T3-2`, `T4-1`, `T4-2`):** Zero hidden rediscoveries of Buckets `1–51` or Moves `19–33`; zero banned mechanisms resurrected.

---

## 4. Exact Bugs, Typos, & Scope Corrections Required Before Chair A2 Synthesis

1. **`T1-1` (minor):** Replace "`630.8x` gap cut" with **`629.81x`** (`74.932265 / 0.118976`), and explicitly state `Z_k|_{E_bar} <= 0` (nonpositive) is the Schrijver dual condition.
2. **`Prop T1-1a` (minor):** `k=2` speedup is `2.04x` (`27,721 / 13,591`), not `2.0x`.
3. **`Thm T2-M` (substantive citation/scope):** Cite Stage 26 Cycle 20 `Thm U20-2` (`7 + vt_7`) & Cycle 22 `Thm U22-2` (`27 + 2 vt_7`), and reconcile T2's unverified `(3,1) = 34.598` remark against `Thm U20-2`'s `34.224824`.
4. **`T2-1` (diagnostic caveat):** `C_7^{2,3,4}` witnesses all maximize `|phat|^2` in **`C_{1,0,1}`**, not `C_{1,1,1}` (`I_108` hits `0.480645 > 0.478894` because `delta_4 > 0`); `C_{1,1,1}` dominates **total cone energy** at `d=4` (`9.3306` vs `5.9305`).
5. **`Prop BT-DirectSum-Gap` (substantive numerical fix):** Fix `Bstar_x2_r4` cross-set `mu` mass from `97.49%` (`0.71%` axes) to **`86.41%` (`11.27%` axes)** (`E_+*` `mu_ep`) / **`84.00%` (`12.30%` axes)** (`rt_Dir*` `mu_lp`), and distinguish `r=2` `Bstar = [[1,3],[2,2]]` from `move24a`'s `r=4` `R2_MIN`.
6. **`T3-1` (minor):** Fix §3.2 calibration table row for `C_5^2` (`(n*, r*) = (2, 2)`, not `(2, 0)`).
7. **`T3-2` (substantive falsifier fix):** Replace the vacuous/wrong §4.3 falsifier (`alpha(C_7^2; Q_Hbar) <= 15` vs `108`!) with the true `C_7^5` benchmark (**`367`**, so constant-fiber `Q_H` must achieve **`alpha(C_7^2; Q_Hbar) >= 53`** to beat `367`; trivial `U = C_7 x {0,2,4}` gives `21`, lift `147`). Also change `T = H_3` → **`H = <(1,2,3)>`** (`|H|=7`, not `|H_3|=49`).
8. **`T4-1` / `Thm T4-1d` (minor + scope):** Note the `C_7^4` table has 6 rows (1 wt-3 + 5 wt-4); record the non-isomorphic theta-equal pair `G_{(1,1,1,3)}` (`deg=8`) & `G_{(1,1,2,3)}` (`deg=10`, both `vt = 106.231141718056`); flag disjoint-support requirement for iterating Case A `Omega(n)` times.
9. **`T4-2` (substantive notation fix):** Change `max_{d in TH(C_5)}` → **`max_{d in TH(\overline{C_5})}`** (`Y_{ij} = 0` on **edges** of `C_5`).
