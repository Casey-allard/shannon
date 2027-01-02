# Move 154 · Phase 3 Zero-Shared-Code Independent Audit B Report (`5 / 5` Tracks `ALL_PASS`)

**Chair 7 (`synthesizer-verifier`):** Independent zero-shared-code verification & tightening harness author  
**Campaign:** `research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/` · **Base HEAD:** `f947b19c7` (post-Move 153)  
**Cross-Reference:** Phase 2 Audit A ([`phase2_cross_pollination/CROSS_DOOR_AUDIT_A_AND_FUSION.md`](../phase2_cross_pollination/CROSS_DOOR_AUDIT_A_AND_FUSION.md))

---

## Executive Verdict & Certified Corridor Status

**Certified Corridor (UNCHANGED across all 5 tracks):**
$$3.258840066218353\;[\text{Lean 4}] \;<\; \mathbf{3.25885888404125}\;[\text{Move 152 Ocean}] \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954\;[\text{Lean 4}].$$

Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**. All **5 / 5** Move 154 tracks passed standalone zero-shared-code Audit B replay (`0` imports from `scripts/d*` or `scripts/dna_*`, `0` `__pycache__`, `wick:/home/callard/shannon/scratch/move154_auditb/` emptied & deleted, `0` stray processes). Every Audit A (`#142`, `#147`, `#155`) catch, counterexample, and constructive repair was independently verified, AND Audit B delivered **four major new mathematical upgrades** closing open gaps left by Phase 1/2.

### Master 5-Track Audit B Provenance Table

| Track | Standalone Replay Script (`0` shared imports) | Archived Receipt | Execution Environment / Hygiene | Verdict |
| :--- | :--- | :--- | :--- | :---: |
| **Door 1** (`H2` & Beyond-`3.2623`) | [`phase3_audit/replay_d1.py`](replay_d1.py) | [`auditb_part2a_d1.json`](auditb_part2a_d1.json) | `wick` `4T` (`<= 6T`), peak RSS `2.20 <= 3.0 GiB`, `CUDA=""`, `-B -W error` (`PkgA 8.9s`; full `PkgB + S_2 BM 23m`) | **`ALL_PASS`** |
| **Door 2** (Multilinear & Parity) | [`phase3_audit/replay_d2.py`](replay_d2.py) | [`auditb_part1.json`](auditb_part1.json) | `wick` `1T`, `10.04s`, `CUDA=""`, `-B -W error` | **`ALL_PASS`** |
| **Door 3** (Harmonic & Shadow-Mana) | [`phase3_audit/replay_d3.py`](replay_d3.py) | [`auditb_part1.json`](auditb_part1.json) | Local `1T`, `0.80s`, `CUDA=""`, `-B -W error` | **`ALL_PASS`** |
| **Door 4** (CPU-Only Neural / ML) | [`phase3_audit/replay_d4.py`](replay_d4.py) | [`auditb_part2b_d4.json`](auditb_part2b_d4.json) | Local `1T`, `1.61s`, `CUDA=""`, `-B -W error` | **`ALL_PASS`** |
| **DNA / HGP Scout** | [`phase3_audit/replay_dna.py`](replay_dna.py) | [`auditb_part1.json`](auditb_part1.json) | `wick` `4T`, `184.7s`, peak RSS `0.46 <= 2.0 GiB`, `CUDA=""`, `-B -W error` | **`ALL_PASS`** |

---

## 1. Four Major Audit B Upgrades & Gap Closures (Beyond Phase 1/2)

1. **Decisive Full-Matrix Bracket on `G[S_2]` (`2,566v, 43,951e`) — Settling `#146/#147` Simultaneously (`numerical (primal-dual bracketed)`):**
   - *Context:* Door 1 (`#143`) reported unfolded `FULL_UB = 387.369545` and an unprojected primal-infeasible Boltzmann estimate `380.250055` (`rms_edge = 1.48e-4`); Audit A (`#147`) demanded a genuine primal-feasible certificate for `vt(G[S_2]) > 369.519678` (`Thm 5.1`); Door 4 `P2` (`#146/#153`) tightened the dual UB to `380.198796`, proving `380.250` overshot feasibility.
   - *Audit B Breakthrough:*
     - Unfolded `2,566 × 2,566` `scipy.linalg.eigh` dual optimization slashed Door 1's `387.37` by **`-11.87`** AND Door 4 `P2`'s `380.20` by another **`-4.70`** down to **`CERT_DUAL_UB = 375.499311` (`3.272818^5`)** — proving Door 1's unprojected Boltzmann `380.250` overshot the true $\vartheta(G[S_2])$ by **`> +4.75`**!
     - `X_0`-warm-started rank-160 Burer–Monteiro Augmented Lagrangian (`rms_e_pre = 1.87e-8, max_e_pre = 2.13e-7, raw_pre = 373.673942`) + exact full-matrix `scipy.linalg.eigh` shift `X_feas = (X_0 + delta*I)/(1 + n*delta)` produced the **first rigorous primal-feasible lower bound**: **`CERT_PRIMAL_LB = 372.812808` (`3.268121^5`)** (`max_edge == 0.0` exact on all `43,951` edges, `min_eig_cert = +9.98e-14 >= 0`, `trace == 1.0`).
     - **Settled Bracket:** **`372.812808 (3.268121^5) <= vt(G[S_2]) <= 375.499311 (3.272818^5)`** — rigorously proving `G[S_2]` **DOES escape `Thm 5.1`'s `369.519678`** (`+3.293` certified surplus), while cutting Door 1's claimed headroom (`+10.7..+17.8`) down **`3.5×`** to `+3.29..+5.98`, cementing Door 1's compact **`762v` `d4_pi01_M1120_aug_I108` (`3.30575^4`, `3.4×` smaller and `+0.033` higher in rate!)** as the overwhelming #1 Move 155 lower-corridor target!
2. **Complete Farkas Dual Closure of DNA `Proto 1B`'s Open `ax0_arc5` Gap (`#142` Resolved!):**
   - DNA's `Proto 1B` timed out (`status = 1` at 20s) on `ax0_arc5_{0,1,2,3,4}` because its weak star constraints `y_i <= z_j` left `lp_raw = +330.0710`.
   - Replacing `y_i <= z_j` with the **100% logically identical 16-box clique-strengthened constraint** $\sum_{i \in B_{j,a}} y_i \le z_j$ (`a \in \{-1, 0\}^4`) collapses the **LP relaxation itself** from `+330.0710` straight to **`lp_clq = 0.000000` EXACT** on **ALL 10 / 10** configs (all 9 canonical `d5_M367.txt` DNA rows + Ocean `X_0` `ax0_arc5` `cS = 267`), producing solver-independent verified **Farkas dual certificates** (`max_lam_box = 0`, `min_cover_y / max_budget_z == w_y` to `<= 4.3e-10`) and HiGHS `kOptimal = 0.000000` (`4.84s` on `d5_ax0_arc5`, `5.66s` on Ocean `X_0` `ax0_arc5`), while positive control (`sz2 w_y = 1.5`) yields `lp_clq = +17.68, mip = +0.50`.
3. **Strict Tightening of `S5_core` & All 4 Codimension-2 `r=2` Holography Brackets:**
   - `S5_core` (`1,780v, 19,060e`, exact $C_5$-block + full `1,780×1,780` `sla.eigh`): slashed Door 1's `367.366238` down to **`367.001429` (`3.257869^5 < Ocean`, `block_diff = 1.14e-13`, `10.6s`)** — within `+0.0014` of exact `367`!
   - `d4_pi_d5M367_c4` (`366v, 1,659e`): **`[114.141629, 114.143753]`** (`gap = 0.0021`, `9×` tighter).
   - `d4_pi01_d6M1120` (`733v, 7,608e`): **`[119.290619, 119.290647]`** (`3.304849^4`, `gap = 0.000029`, `91×` tighter!).
   - **`d4_pi01_M1120_aug_I108`** (`762v, 8,262e`, exact `alpha >= 108` verified): **`[119.421051, 119.421232]`** (`3.305752..3.305753^4`, `gap = 0.000181`, `12×` tighter!).
   - **`d5_pi56_d7M3686`** (`710v, 2,011e`, exact `alpha = 367` `HiGHS kOptimal`): **`[368.415108, 368.461006]`** (`3.260374..3.260456^5`, `gap = 0.0459`, `3.5×` tighter!).
4. **Zero-`SCS`-Noise Block-CLARABEL Crucibles & First-Principles GF(2)-RREF Reconstruction of Step 12 `S_21`:**
   - Exact `(Z_7 × S_{mH}) × (Z_7 × S_{mP})` block-diagonalized CLARABEL eliminates `SCS` tolerance noise on `H28 ⊠ P28` (`91.369264 < 93.329779`, kill `-1.960515`), `H28 ⊠ P21` (`+1.58e-6`), and `H35 ⊠ P21` (`+1.55e-6`).
   - Exact 18-row GF(2) RREF + HiGHS (`0.46s`) reconstructs Step 12's exact `21`-term $n=4$ $\mathbb{F}_{16}$ witness `S_21` from first principles, finding trial-0 vertex-row Fano firings (`F_16 = -1` vs `F_81 = +6, F_2401 = +6`) without touching any Door 2 script.

---

## 2. Track-by-Track Zero-Shared-Code Replay Ledger

### 2.1 Track 1 — Team Door 1 (`replay_d1.py` $\to$ `auditb_part2a_d1.json`) — **`ALL_PASS`**

| Target | Claimed / Audit A (`#147`) Target | Independent Audit B Replay Result | Status |
| :--- | :--- | :--- | :---: |
| **`H28_DCB` (`28v, 168e`)** | `vt = 7+vtbar_7`, Double-Class-B, `sum z' = -3.9879`, `Z1` rk `9/29`, `Z2` rk `21/29`, `alpha=9`, `alpha(H28⊠C_7)=28` | 65-digit `mpmath.iv`: `max_edge=8.66e-71`, `max_row=3.55e-69`, `||w_hub||^2=0.397167`, `Z1` `9/29` (`rem=7.9e-70`), `Z2` `21/29` (`rem=5.4e-69`), `sum z' <= -3.987918`, `x_hub^{s2} <= -0.569703`, `HiGHS kOptimal alpha=9, 28` | **EXACT PASS** |
| **`H35_DCB` (`35v, 308e`)** | `vt = 7+vtbar_7`, Double-Class-B, `sum z' = -9.4819`, `Z1` rk `12/36`, `Z2` rk `28/36`, `alpha=9` | 65-digit `mpmath.iv`: `max_edge=8.94e-71`, `||w_hub||^2=0.095750`, `Z1` `12/36`, `Z2` `28/36` (`rem=8.1e-68`), `sum z' <= -9.481878`, `x_hub^{s2} <= -1.354554`, `HiGHS kOptimal alpha=9` | **EXACT PASS** |
| **`P21_PureC7` (`21v, 42e`) & `P28` (`28v, 105e`)** | `vt'(P21) = vt = 7+vt_7`, `min_W_lo = +0.052095 > 0`, `J'(P21) = 4.724460 > 3.175011`, `J'(P28) = 8.612612`, `alpha(P21)=10` | 65-digit `mpmath.iv`: `min_W_lo = +0.0520950836`, `Z1` `10/22`, `Z2` `14/22`, `J'(P21) = 4.7244602832` (`excess >= +1.549450`), `J'(P28) = 8.612612`, `min_W_lo(P28) = -0.075280`, `HiGHS alpha=10` | **EXACT PASS** |
| **`#147` Size-`91` ISs & Gate 0 `vt'` Crucibles** | Explicit 0-conflict `91`-IS on all 3 products; Gate 0 kill on `H28⊠P28` (`-1.9605`); exact `vt'` equality on `H28/H35⊠P21` | Explicit 0-conflict `91`-IS verified on **`H28⊠P21`**, **`H28⊠P28`**, **`H35⊠P21`**; exact block-CLARABEL `vt'(H28⊠P28) = 91.369264 < 93.329779` (`-1.960515`), `H28⊠P21 = 93.329781` (`+1.58e-6`), `H35⊠P21 = 92.886234` (`+1.55e-6`) | **EXACT PASS** |
| **`S5_core` (`1,780v, 19,060e`)** | Independent rebuild & dual UB `<= 367.37 < Ocean` | Exact $C_5$-block + full `1,780×1,780` `sla.eigh`: **`367.001429 = 3.257869^5 < Ocean`** (`block_diff = 1.14e-13`) | **PASS + TIGHTENED** |
| **`G[S_2]` (`2,566v, 43,951e`) Decisive Bracket** | Test whether feasible primal certifies `> 369.519678`; check vs Door 1 `387.37` & Door 4 `380.20` | **`[372.812808, 375.499311]` (`[3.268121^5, 3.272818^5]`)** — **CERTIFIES `> 369.519678`** while slashing UB `-11.87` vs Door 1 & `-4.70` vs Door 4 `P2`! | **PASS + UPGRADE** |
| **`12`-Pitch Braid & `r=2` Holography** | `min_coll = 23` (`1,827,904` pairs); tight brackets on `c4`, `pi01`, `aug_I108` (`alpha>=108`), `pi56` (`alpha=367`), `pi14` | `min_coll = 23` (`0` zeros); `c4: [114.1416, 114.1438]`; `pi01: [119.290619, 119.290647]`; **`aug_I108: [119.421051, 119.421232]` (`79/108`, `alpha>=108`)**; **`pi56: [368.4151, 368.4610]` (`alpha=367 kOptimal`)**; `pi14: DUAL_UB = 120.1621` | **PASS + TIGHTENED** |

### 2.2 Track 2 — Team Door 2 (`replay_d2.py` $\to$ `auditb_part1.json`) — **`ALL_PASS`**

| Target | Claimed / Audit A (`#142`) Target | Independent Audit B Replay Result | Status |
| :--- | :--- | :--- | :---: |
| **`D2-M2''` (`Thm D2-2.1/2.2` & 50-digit $\zeta^\theta$)** | `rk_Q(I-A_{G_27}) = 7`, `3,267` triples, EPR, `G_27 < 9` for $\theta_2 < 0.129150$; subrank floor; 50-digit Gibbs duals | `rk_Q = 7`, `3,267` triples, EPR err `1.75e-14`, `ub(0.10) = 8.5037 < 9`; subrank floor err `<= 1.41e-14`; 50-digit `mpmath.iv`: `W_3 = 1.889882`, `Cbar_7` circulant `3.1251..3.5569 > 2.1099` (all 5 slices), `Simplex_333_w3 = 3.000000`, `Simplex_444_w5 = 4.000000` | **EXACT PASS** |
| **`D2-M1'` (`Thm D2-1.1'` & Vertex-Row Firing)** | `F_{C_3,C_5,C_7}` `-1/0/0`; 15D $q=5$ cex (`-1 -> 0` under `c_i=2`); `G_min|e_1` `+5 -> -1`; `S_21/S_365` `-1` over `F_16` vs `+6` over `F_81, F_2401` | All exact: 15D cex `-1 -> 0` over $\mathbb{F}_{2,3,7,10007}$; `0/600` adversarial violations; `G_min|e_1`: `F_2: +5 -> -1, F_3: +6 -> 0, F_7: +5 -> 0`; first-principles `S_21` (`21` terms, `0.46s`) trial-0 firing **`F_16 = -1` vs `F_81 = +6, F_2401 = +6`** on identical vertex rows; verbatim `S_365` trial-0 firing **`F_16 = -1`** | **EXACT PASS** |
| **`D2-M3'` Refutations** | `exp206` `11,210` entries `v_7=0`, `exp211` `v_7=0`; $C_5^{*3}/\mathbb{F}_5$ `deg 4,5` infeas, `deg 6` rk `15`; local mask `(-2)^n mod p` | Exact match on `11,210` dual entries (`v_7=0`, `exact_const=-61241/61250` has `v_7=2`), `10^{11}`, $C_5^{*3}/\mathbb{F}_5$ rk `15`, local mask `C_5^{*3}/\mathbb{F}_5 = 2`, non-circulant $\overline{C_7}^{*2}/\mathbb{F}_7 = 4$ | **EXACT PASS** |

### 2.3 Track 3 — Team Door 3 (`replay_d3.py` $\to$ `auditb_part1.json`) — **`ALL_PASS`**

| Target | Claimed / Audit A (`#142`) Target | Independent Audit B Replay Result | Status |
| :--- | :--- | :--- | :---: |
| **`Lemma D3-0` & `Q_3` Refutation** | `C_7(u_1)` PSD (`<= 1`), non-PSD `a=0.6` violates, `G_27 I_6 < 9`, `C_7⊠Cbar_7` exact `1`, `mask=47` non-IS `> 1` | `min_eig = 7.20e-17`, `max_ratio = 1.0000000000000002`; `a=0.6` -> `1.0233 > 1`; `G_27` `Q2=7.4118, Q3=8.2349 < 9`; `C_7⊠Cbar_7` `err=6.66e-16`; `mask=47` -> **`1.028776 > 1`** | **EXACT PASS** |
| **Engine 1 (`Thm D3-1* / D3-1**`) + `#142` Refutations** | Exact champion bounds + confirm L18 falsification (`G0_d5` `s=1 < 401.94`) & `S_soft401_lowV` size-artifact (`Delta_NL` larger on soft-edge!) | `C5_2=5.0`, `C5_4_KF=25.0`, `I_33=33.666`, `I_108=108.892`, `I_367=369.050`, `d6_M1120=1128.535`; **`G0_d5` (`s=1`) = `396.0945 < 401.944`** (falsifies L18!); greedy ramp `I_367+k` confirms `S_soft401_lowV` has `V_free=0.09020 < 0.09521` AND **`Delta_NL=0.01492 > 0.01110 = Delta_NL(I_367)`**, staying `> 1` through `k=30` (`M=397, ub=398.80`) | **EXACT PASS + `#142` CONFIRMED** |
| **Engine 2 (`Thm D3-2`) + `#142` Product-Moment Refutation** | `PHASE_LOSS` & negativity identity; confirm `c3+(I_367^{\times 2}) > 0` while `c3_odd(I_367^{\times k}) < 0` with base `1.036210 > 1` | `PHASE_LOSS <= 3.9e-12`, negativity `<= 2.2e-16`; all 6 $C_7$ champions `c3+, c3_odd < 0`; `G0_d5`/`S_soft401_lowV` flip `+`; `I_367+10` still `-`; exact analytic **`c3+(I_367^{\times 2}) = +0.018466 > 0`** (`+105.66` at `k=20`, refuting `c3+<0` universality!), while **`c3_odd(I_367^{\times k}) < 0` for ALL $k \ge 1$** with exact exponential base **`m_{3,+-}^2 / m_{4,+-} = 1.036210 > 1`** | **EXACT PASS + `#142` CONFIRMED** |

### 2.4 Track 4 — Team Door 4 CPU-Only Neural/ML (`replay_d4.py` $\to$ `auditb_part2b_d4.json`) — **`ALL_PASS`**

| Workstream | Audit A (`#155`) Verification Targets | Independent Audit B Replay Result (`1.61s` local 1T) | Status |
| :--- | :--- | :--- | :---: |
| **`P1-Repaired`** (`d4_p1_results.json`) | `12/12` champions `0`-conflict; deep anatomy on new unpolarized $d=6$ record **`M = 1,105`** (`spans`, `free_m0=0`, `tight_m1=175`, `chiral=117,600/117,648`, `V_6=0.206798`, `|I∩(-I)|=2`) | **`12/12` verified `0` conflicts, `0` dupes**; `M=1,105`: `rate=3.21534106`, `V_6=0.20679817`, `spans=[9,12,41,16,41,45]` (`max=45`), `free_m0=0`, `tight_m1=175`, `|I∩(-I)|=2`, exact `B(k,2k,4k)` **`117,600 / 117,648 = 0.99959200`** | **EXACT PASS** |
| **`P2-Repaired`** (`d4_p2_results.json`) | Raw-$\mathbb{Z}_q^{d_0}$ universe membership, `0` intra/cross-cohort conflicts, exact `Fraction` Kraft roots (`C_5`, `U_1352`, `S_2`, `Pi_3`, `Pi_3^2` `1,025`); reconcile `S_2` UB `380.20` | **`5/5` exact `Fraction` Kraft certs PASS**: `C_5` (`2.236067977499`), **`U_1352` (`W={1:32, 2:10720, 3:41203075}`, `r_lo=3.257945156318`, `T_lo=367.044606 > 367`)**, `S_2` (`367`), `Pi_3` (`32`), **`Pi_3^2` `1,025`-IS (`0` conf, `r_lo=3.175318625916`)**; `S_2` UB `380.1988` reconciled cleanly against Audit B's tighter **`[372.812808, 375.499311]`** (`-4.70` tighter) | **EXACT PASS + RECONCILED** |
| **`P3-Repaired`** (`d4_p3_results.json`) | `341 <= 400` params across all regimes; `0`-conflict on all `16` archived raw codes (`C_5^4: 25`, `C_7^{3..7}` Reg A/B `1000/3000`, Reg C `993/2989`) | `len(best_theta) == 341` on all 4 regimes; **`16/16` raw coordinate sets verified `0` conflicts, `0` dupes** (`25`, `30..3000`, `30..2989`) | **EXACT PASS** |
| **`U1-Repaired`** (`d4_u1_results.json`) | `C_5^2` PASS; `0/85` full-support breakouts; `G_43` `deg(0)=42` apex join $K_1 * K_{42}$; `MELODY_49` `539` edges (`#155` typo `196`); `cert_50: ok=False` | `C_5^2` PASS; `0/85` full-support hits across 5 hosts; `G_43 best_hit` exact **`deg(0) = 42`** ($K_1 * K_{42}$); **`MELODY_49` exact `539` edges** (confirming `#155` catch); `Yp/Y0/Y1_mpmath50_ok` all `False` | **EXACT PASS + `#155` CONFIRMED** |
| **`U2-A-Repaired`** (`d4_u2_results.json`) | From-scratch rebuild of `G_min`, `G_27`, `Cbar_7^{*2}`, `C_5^{*3}`, `196v` + exact mod-$p$ GE rank & `0` non-edge errors on all `13/13` `(U, V)` witnesses + `49`-term $\mathbb{F}_7$ $n=4$ circulant (`rk=36`) | **`13/13` exact mod-$p$ `(U, V)` witnesses verified `0` non-edge errors, `100%` nonzero diag, exact GE rank** (highlighting **`C_5^{*3}` `rk=13` over BOTH $\mathbb{F}_5$ & $\mathbb{F}_3$**, `G_27 F_3 r=7`, `196v F_7 r=20`); `196v r=19` `4/4` `best_E=12`; `49`-term $\mathbb{F}_7$ $n=4$ circulant exact `f(0)=1`, `0/80` strong-edge errors, separable `f2 × f2` exact `rk = 6 × 6 = 36` | **EXACT PASS** |
| **`U3-A-Repaired`** (`d4_u3_results.json`) | Exact `Fraction` check on `m=6, 8` codes (`0`-conf, uniform marginals, `Var/m = 3/25`); `I_1^2` `sparse_prover` cex (`0.448 > 0.32`); `#155` `Prop D4-U3.1` & $\mathbb{Q}(\sqrt{5})$ proof | `m=6` (`125`-IS, `sum_z0_sq=270`) & `m=8` (`625`-IS, `sum_z0_sq=2200`): `0` conflicts, exact uniform marginals `s_a = n/5`, exact `Fraction` `Var/m = 3/25`, exact `Prop D4-U3.1` (`23/625 == 16/625 + 1/625 + (2/25)(3/25)`); **`I_1^2` cex exact `56/125 = 0.448 > 0.32 = 8/25`**; flat shadow `|Phi_4 - 1| <= 4.44e-16` confirming `#155`'s $\mathbb{Q}(\sqrt{5})$ repair | **EXACT PASS + `#155` CONFIRMED** |

### 2.5 Track 5 — DNA / HGP Scout (`replay_dna.py` $\to$ `auditb_part1.json`) — **`ALL_PASS`**

| Target | Claimed / Audit A (`#142`) Target | Independent Audit B Replay Result | Status |
| :--- | :--- | :--- | :---: |
| **`Thm D4.1` & `Proto 1C` De Bruijn Dual** | `deg_in <= 3`; `B(Z_7,4)` cover `X_0 = 367`, `U_1352 = 380.548099`, `S_2 = 420.035486` (`3.347011^5`) | Exact 10-digit match: `X_0 = 367.000000` (`0` overloaded), `U_1352 = 380.548099` (`max_viol=0`, `2,829` overloaded under IPM vs `2,853` simplex — basis-dependent count, identical objective), `S_2 = 420.035486` (`3,716` overloaded, `max_load = 1.9238`, `phi_span = 1.1613`) | **EXACT PASS** |
| **`Proto 1B` Splicing MILP (`#142` `ax0_arc5` Gap!)** | Reproduce all 9 `d5_M367.txt` rows & resolve open `ax0_arc5` (`status=1` timeout) | All 9 raw LPs (`+62.1838 .. +330.0710`) + Ocean `X_0` `cS=267` (`+332.7352`) reproduced; **16-box clique strengthening collapses LP to `0.000000` on all `10/10` configs with solver-independent Farkas dual certificates** (`min_cover/max_budget == w_y` to `<= 4.3e-10`) & `HiGHS kOptimal = 0.0` (`4.84s` / `5.66s`); positive control `sz2 w_y=1.5` gives `lp_clq=+17.68, mip=+0.50` | **EXACT PASS + GAP CLOSED** |
| **`Prop D5.1` Part 2 Cex (`#142`), `Proto 2/2B`, `Prop D5.2`** | `C_7 u K_1` strict `J'` excess; `+100..114` tight cross-links (`ker_M=25, psd_W=0`); `M(\gamma)` `n=2` Rayleigh `< 0` | 55-digit `mpmath.iv`: `H = C_7 u K_1` (`w_i/w_7 = 1/2`, `vt(H)w_0 = 0.811948 notin Q`) gives certified **`J'(H) - J'_prop(H) >= +0.4068713484 > 0`**; 25D facially-reduced IRL1 added **`+109` tight cross-links** (`vt_diff = 4.44e-9`, `ker_dim_M = 25`, `sv_ker_min = 0.1921`, exact GLS KKT **`lin_dim_W_exact = 0`**); `Prop D5.2` $\lambda_{\pm 3}$ err `2.51e-16`, $n=2$ Rayleigh `-0.0470637748 == -4\gamma^2\sin^2(\pi/7)` (`err = 1.1e-16`) | **EXACT PASS + `#142` CONFIRMED** |

---

## 3. Mandatory Phase 4 Reconciliation Checklist (Zero-Overclaim Enforcement)

When writing `MOVE154_REPORT.md`, updating `README.md`, `memory/WORKING_STATE.md`, `docs/SOCRATIC_NOTEBOOK.md`, and `research/campaigns.json`, enforce **all 10 verified Audit A + Audit B reconciliations**:

1. **Corridor UNCHANGED:** `3.258840066218353 [Lean 4] < 3.25885888404125 [Move 152 Ocean] < Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (both `<` and `=` remain OPEN).
2. **`G[S_2]` Unified Bracket:** Replace Door 1's `387.37` / unprojected `380.25` AND supersede Door 4 `P2`'s `380.20` with Audit B's rigorously certified full-matrix bracket **`372.812808 (3.268121^5) <= vt(G[S_2]) <= 375.499311 (3.272818^5)`** (`numerical (primal-dual bracketed)`, rigorously escaping `Thm 5.1`'s `369.52` while showing `3.5×` smaller headroom than Door 1 originally claimed).
3. **`S5_core` & `r=2` Holography Brackets:** Record Audit B's tightened `sla.eigh` brackets: `S5_core <= 367.001429 (3.257869^5 < Ocean)`, `d4_pi01_d6M1120: [119.290619, 119.290647]`, **`d4_pi01_M1120_aug_I108: [119.421051, 119.421232] = 3.305752^4 (alpha >= 108)`**, **`d5_pi56_d7M3686: [368.415108, 368.461006] (alpha = 367)`**.
4. **Door 1A Repairs:** Note `Thm D1-A2` 2-word ONR fix (`H` / `G ⊠ B`, not complements), exact `alpha = 91` proof on all 3 products (`H28⊠P21`, `H28⊠P28`, `H35⊠P21`) fixing Table §2.3's JSON mismatch, and exact `vt'(H ⊠ P21) = vt'(H)(7+vt_7)` identity.
5. **Door 2 Repairs:** Record independent-copies proof repair for `Thm D2-1.1'` (`c_i = 2`), note `S_21` vs `S_23` provenance, and keep `G_min` `deg=4` SOS strictly `numerical` (`SCS_fallback`).
6. **Door 3 Refutations & Sharpened Open Lemma:** Retire L18 (`G0_d5` `s=1` gives `396.09 < 401.94`), record `S_soft401_lowV` size-artifact diagnosis (`Delta_NL` larger on ghosts), retire `c3+ < 0` universality (`I_367^{\times 2} = +0.0185 > 0`), and promote **`c3_odd`** (negative on all $I_{367}^{\times k}$, exact exponential base `1.036210 > 1`) as the surviving `Open Lemma L-D3-2` target.
7. **Door 4 Fixes:** Record `M = 1,105` exact anatomy (`tight_m1 = 175`, `chiral = 117,600/117,648`), fix `MELODY_49` edge count (`539`, not `196`), tag `U1` `G_43` hits as apex join $K_1 * K_{42}$ (`cert_50: ok=False`, `numerical`), highlight `U2-A`'s cross-door landmark **`C_5^{*3}` `rk = 13` over BOTH $\mathbb{F}_5$ & $\mathbb{F}_3$**, keep `sparse_prover` formally `refuted` (`I_1^2: 0.448 > 0.32`), and record Audit A `#155`'s repaired $\mathbb{Q}(\sqrt{5})$-basis proof of `Prop D4-U3.1`.
8. **DNA Scout Repairs & Closure:** Tag `Proto 1C` as `numerical (primal-dual bracketed)` flow ceiling (not packing rate), upgrade `Proto 1B` `ax0_arc5` to **CLOSED (`10/10` exact Farkas dual `LP=0`)**, record repaired `Prop D5.1` (`\vartheta(H) w \notin \mathbb{Q}^V`, counterexample $C_7 \sqcup K_1$), and record `Prop D5.2`'s symmetric-part PSD wording fix.
9. **Move 155 Top 3 Launch Priorities:** (1) Vertex-level `m=2` (`d=8`) AVX-512 BLS + wildcard-`*` tree search on **`762v` `d4_pi01_M1120_aug_I108`** (`3.30575^4`, $\vartheta^2 \approx 14,261 \gg 12,722$); (2) Binary resolution of Double-Class-B crucible **`H28_DCB ⊠ (7K_1 ⊔ C_7) <=?_co H28_DCB ⊠ P21_PureC7`** (`392v -> 588v`); (3) AVX-512 adversarial red-teaming of Door 3 **`c3_odd`** (`L-D3-2`) + 6-edge SAT repair on `U2-A` `196v r=19` (`E=12`) + non-product / 4-way ($P_4, C_4$) spectral fittings past Door 2's $\mathrm{SL}_N^3$ plateau.
10. **Repo Hygiene Gate:** Verify `repo_health.py`, `research_index.py --check`, `atlas_query.py --check`, zero `__pycache__`, zero binaries, zero `scratch/` leftovers before any Phase 4 commit/push.
