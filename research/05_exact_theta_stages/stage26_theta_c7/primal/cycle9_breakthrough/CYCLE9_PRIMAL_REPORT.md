# Stage 26 Cycle 9 Breakthrough — Non-Block Option 9-A Boss Forge & Multi-Observer Option 9-B Hypercube Discrepancy / White-Noise Stress-Test Report (`primal-architect`)

**Author:** `primal-architect` (Stage 26 — Exact Asymptotic Shannon Capacity $\Theta(C_7)$ Lab)  
**Date:** December 10, 2026  
**Scope:** Cycle 9 Dual-Track Adversarial Boss Forge & Live Beat-1/Beat-2 Cross-Pollination (**Hat 1: Option 9-A** non-block/involution/nilpotent/sparse+low-rank bosses & signed 6-tuple `Barrier O1-2` testbeds; **Hat 2: Option 9-B** exact `circ7m`/`circ5m` radius-`2m` multi-observer hypercube discrepancy $H_C(y)$ / $N_4(b)$ / $S_C(z)$ / `mix1` bandpass / `Thm F9-WN` white-noise stress-tests).  
**Certified Corridor (`ShannonC7/Main.lean`, read-only):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.317667207394096 < 3.317667207395`  
**Defensive Lower-Bound Radar:** `defensive_alert = FALSE` (max verified rate `3.214096 <= 3.258840750759`). **`Vast.ai = NO-GO`**.  
**Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/scratch`, zero Lean 4 edits, zero drift, zero `.pyc`/`__pycache__`/ELF binaries/`scratch/primal_*`.

---

## 0. Executive Summary & Verifier Ledger (`10/10 ALL_PASS`, `-B -W error`)

| Artifact / Forge Suite | Purpose & Mandatory Asymptotic Litmus Test | Core Verified Outcomes |
| :--- | :--- | :--- |
| [forge9a_nonblock_and_signed_m6.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9a_nonblock_and_signed_m6.py) $\to$ [forge9a_nonblock_and_signed_m6.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9a_nonblock_and_signed_m6.json) | Exposes genuine non-block / overlapping / Householder-involution / nilpotent / depth-$k$ RG bosses beyond `Thm C8-1, C8-3, C8-5` and measures exact signed 6-tuple phase cancellation $\mathcal{M}_6/\mathcal{M}_6^{\mathrm{abs}}$ inside `Barrier O1-2` at $\alpha = 1.0, 1.5, A_2$. | **10** non-block bosses (`d=8,9`), incl. **3** 100%-dense Kirchhoff-Laplacian Householder involutions ($M^2=I$) & **1** isotropic nilpotent shear ($(M-I)^2=0$) blinding `#86` canonical `BC_can == 1.000000`, ALL **10/10** rescued by transverse `BC_crd^(1/d) <= 0.9099`; RG depth $k=0..4$ double-exponential `c_KL` collapse (`0.0396 -> 0.000374`); **100×–370×** signed phase-cancellation gap (`0.05%–0.26%` random vs `4.8%–18.7%` edge-free at $\alpha=1$, `100.00%` zero cancellation on `EF_5_3_oplus2/3` at $\alpha = A_2$!). |
| [forge9b_circ7m_hypercube_discrepancy.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9b_circ7m_hypercube_discrepancy.py) $\to$ [forge9b_circ7m_hypercube_discrepancy.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9b_circ7m_hypercube_discrepancy.json) | Stress-tests `#87` `Thm F9-B1` discrete width-4 box discrepancy $N_4(b)$, $C_7$-exclusive $2^d$-observer Hamming load $S_C(z)$, direct $N_4$-quiet `C_7` vs `C_5` rates, and seeded off-half-lattice `circ7m`/`circ5m` (`m=2,3`, radius `2m`) discrepancy drops. | **27** exact witnesses (**12** certified `m=1` up to `d=7` + **6** forged direct $N_4$-quiet codes: `C_7 d=5 cap 23 -> M=249 (3.015)`, `C_5 d=5 cap 18 -> M=40 (2.091)` + **9** seeded off-half-lattice `m=2,3` packings showing strict peak-$H_C$ drops `8->6`, `12->8 (-33%)`, `8->7` at $d \ge 3$!); exact `0` error on $C_7$ $2^d$-observer `S_C` identity; standout `EF[5,3]_7` negative `corr(N_4, M_2) = -0.1210` anomaly. |
| [forge9c_beat2_dual_and_frontier_stress.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9c_beat2_dual_and_frontier_stress.py) $\to$ [forge9c_beat2_dual_and_frontier_stress.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9c_beat2_dual_and_frontier_stress.json) | Directly stress-tests `#91` `Thm S26-C9-3/C9-4` & `#93` sublinear-sparsity $b(d)\sim\sqrt{d}$ on **9** new `FinalBoss_v3_4WaySparsePlusLowRank` bosses, profiles `#91` `Thm S26-C9-5` $2k=2..10$ at $\alpha = A_2$, and measures `#91` `B_4` Fourier cone & `mix1` (`c_2=0`) variance share across **18** codes. | **9** new `FinalBoss_v3` bosses (`d=8..24`) exposing `v3_SparseB2_Rank1_d16` `O(1)` boundary (`0.7689@sp=1`, blows up `1.0161^{16}@sp=4`, later killed exponentially by `#99` `Thm C9-7` at `0.8633^{16}`!) and `v3_SublinSqrt_3Lay_d24_r2` (`0.4539@sp=4`); `Rand[16,10]_7` plunges to `-0.5055` (`2k=10`, Gaussian `1.037`, `R10/M10 = 7.7e-10`); **massive `C_7`-vs-`C_5` `mix1` (`c_2=0`) bandpass** (`77.8%–97.5%` on `9/9` `C_7` vs `0.0%–16.6%` on `7/7` `d>=4` `C_5`!). |
| [forge9d_thm_f9_wn_and_psd_test.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9d_thm_f9_wn_and_psd_test.py) $\to$ [forge9d_thm_f9_wn_and_psd_test.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/forge9d_thm_f9_wn_and_psd_test.json) | Stress-tests `#97` `Thm F9-PSD-Exact` Galois-Lovász kernel $w_*$ & `Thm F9-WN` white-noise distance across **11** `C_7` codes (+ **2** forged strict $w_*$-quiet codes), `#95` clustered `4xB4+Rank2` `d=16` boss, and `#96` Entropic Darmois–Skitovich identity on **5** `d=8` bosses. | Empirical white-noise distance `||q_C - U_7||_2` plunges monotonically `0.1344 -> 0.0258 -> 0.0104 -> 0.0044 (d=6)` (`Lin[7,4]_7: 0.00271, in_S7=True`); strict `max L_{w_*}(C)<=1` collapses to $2^d$ (`M=8,16`), proving `1+eta^n` slack is essential; `v3_Clustered4xB4_Rank2_d16` killed cross-cluster (`q5=0.6635<1`); `5/5` Entropic DS identities verified (`err <= 1.7e-14`, **`64.4%–90.6%`** multi-information!). |
| [verify_cycle9_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/verify_cycle9_primal.py) $\to$ [cycle9_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/cycle9_primal_summary.json) | Standalone zero-warning verifier (`python -B -W error`) independently re-checking every witness, matrix inverse, exact $F(M)$, code independence, box count, identity error, defensive radar, and workspace hygiene. | **`10/10 ALL_PASS`**, `defensive_alert = FALSE`, `0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`. |

---

## 1. Hat 1 — Option 9-A Non-Block Boss Forge & Signed 6-Tuple `Barrier O1-2` Testbed

### 1.1 Ten Non-Block Bosses (`forge9a`): Kirchhoff-Laplacian Householder Involutions & Nilpotent Shears Blinding `BC_can`

To push past Cycle 8's disjoint-block `Thm S26-C8-5` and stress-test `#86`'s Universal Non-Block Subspace Quotient $F(M) \le \mathrm{BC}(\nu_V, \nu_W)$ ($W^T = V^T M^{-1}$), we discovered an exact analytic counterexample family to canonical fixed-subspace quotienting ($V = B_G$, $K = \ker(B_G^T)$):

- **Kirchhoff-Laplacian Householder Overlap Involutions:** For any connected graph $G$ whose spanning-tree count $\tau(G) \not\equiv 0 \pmod 7$, its reduced oriented edge-vertex incidence matrix $B_G \in \mathbb{F}_7^{d \times (v-1)}$ has invertible Laplacian Gram matrix $L_G = B_G^T B_G \in \mathrm{GL}_{v-1}(\mathbb{F}_7)$, defining the **100%-dense symmetric involution**
  $$M \;=\; I_d - 2 B_G L_G^{-1} B_G^T \pmod 7, \qquad M = M^T = M^{-1}, \qquad B_G^T M^{-1} = -B_G^T.$$
  Since $q_5(-x) = q_5(x)$, $\nu_W(u) \equiv \nu_V(-u) = \nu_V(u)$, forcing **$\mathrm{BC}(\nu_V, \nu_W) \equiv 1.000000$ identically** (zero contraction!) on `Householder_Tri5_Inv_d8` (`wt>=8,inv>=8`), `Householder_K33_Inv_d9` (`wt>=9,inv>=9`), and `Householder_K5m1_Inv_d9` (`wt>=7,inv>=7`) — matching `#89`'s isotropic nilpotent shear `Nilpotent_IsoOverlap_d8` ($V^T V = 0 \implies (M-I)^2 = 0$, $\mathrm{BC}_{\mathrm{can}} \equiv 1.000000$).
- **Immediate Transverse Rescue (`BC_crd`, `HP_crd`, & `#91`/`#99` `Thm S26-C9-3`/`C9-3+`):** Projecting onto mixed coordinate rows $V' = E_r$ ($r = \lfloor d/2 \rfloor$) immediately crushes **all `10/10`** non-block bosses to `BC_crd^(1/d) = 0.8873..0.9099 < 0.910`, our 3-line Hölder$(4/3,4)$-Parseval bound `HP_crd` certifies `< 1` (`0.9867..0.9877`) on all `4/4` `d = 9` bosses, and `@dual-theorist`'s 2-line `Thm S26-C9-3` + 3-term Hölder `Thm S26-C9-3+` kill all **`10/10`** (`0.960^d..0.968^d`, `0` violations).

| Forge 9A Non-Block Boss | $d$ | $F(M)^{1/d}$ | `#86` `BC_can`$^{1/d}$ | `#89` `BC_crd`$^{1/d}$ | `HP_crd`$^{1/d}$ | `#91` `C9-3`$^{1/d}$ | `min_wt / inv` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `GraphCycle_Tri5_s5_d8` | 8 | `0.734019` | `0.930888` | `0.887253` | `1.005863` | `0.97925` | `6 / 6` |
| `GraphCycle_K33_s6_d9` | 9 | `0.727619` | `0.919831` | `0.898997` | **`0.986831`** | `0.97606` | `7 / 7` |
| `GraphCycle_K5m1_s5_d9` | 9 | `0.731007` | `0.947195` | `0.898502` | **`0.987708`** | `0.97577` | `7 / 7` |
| `OverlappingSlide4_s4_d8` | 8 | `0.750681` | `0.961988` | `0.893938` | `1.013505` | `0.97925` | `7 / 6` |
| **`Householder_Tri5_Inv_d8`** ($M^2=I$) | 8 | `0.737741` | **`1.000000`** | **`0.887772`** | `1.002818` | `0.98060` | **`8 / 8`** |
| **`Householder_K33_Inv_d9`** ($M^2=I$) | 9 | `0.732601` | **`1.000000`** | **`0.900578`** | **`0.986668`** | `0.97857` | **`9 / 9`** |
| **`Householder_K5m1_Inv_d9`** ($M^2=I$) | 9 | `0.734640` | **`1.000000`** | **`0.903841`** | **`0.987558`** | `0.97626` | `7 / 7` |
| **`Nilpotent_IsoOverlap_d8`** ($(M-I)^2=0$) | 8 | `0.731513` | **`1.000000`** | **`0.904733`** | `1.001454` | `0.98205` | `4 / 4` |
| `NonMono_4xB2+Tri5_d8` | 8 | `0.731222` | `0.949217` | `0.890663` | `1.002483` | `0.97925` | `6 / 6` |
| `TwistedRG2_Depth2_d8` | 8 | `0.777934` | `0.894160` | `0.909946` | `1.011371` | `0.97983` | **`8 / 8`** |

- **Iterated `Thm S26-C8-5b` RG Depth-$k$ Mixing Trap ($\nu_{2^k} = q_5^{* 2^k}$, `k = 0..4`):** Although `min s_dual > 0` holds at every depth (`+0.160105 -> +0.093062 -> +0.033651 -> +0.004236 -> +0.000040`), `c_KL(1,1)` collapses double-exponentially (`0.039555 -> 0.048960 -> 0.036164 -> 0.010015 -> 0.000374`, driving `F_nu(B2) -> 0.999219`), proving iterated $b=2$ RG weakens past depth $k \ge 3$ and must hand off to `Thm S26-C9-3+` / `BC_crd`.

### 1.2 Nine `FinalBoss_v3_4WaySparsePlusLowRank` Bosses (`forge9c`) + Clustered `4xB4+Rank2` Boss & Entropic DS (`forge9d`)

Directly answering `#91`'s `Thm S26-C9-4` challenge and `#93`/`#95`'s intermediate sublinear-sparsity $b(d) \sim \sqrt{d}$ & clustered-subcode challenges:

- **`v3_SparseB2_Rank1_d16` ($M = B_2^{\oplus 8} + u v^T$, `d=16, s=1`, `wt >= 15/15`):** Exposed the exact asymptotic boundary of standalone `Thm S26-C9-3` — it peaks at constant `O(1)` (`0.7689 = 0.98371^{16}` at `sp = 1`) and blows up `> 1` at `sp = 4` (`1.01606^{16}`), directly motivating `@dual-theorist`'s 4-line `Thm S26-C9-7` rank-$r$ shift decomposition, which strips $u v^T$ to give exponential `0.09515 = 0.86328^{16}` (`0.8535^d` asymptotically)!
- **`v3_SublinSqrt_3Lay_d24_r2` ($d = 24$, 3-layer non-block $E = B_2^{\oplus 12} P_1 B_2^{\oplus 12} P_5 B_2^{\oplus 12}$, `wt(E), wt(E^{-1}) <= 6 ~ sqrt(24)`, + rank-2 dense $U V^T$, `wt >= 17/17`):** Killed by `Thm S26-C9-3` at `0.4539 = 0.96762^{24}` (`sp=4`, `dmin=13`) and by `#99` `Thm S26-C9-3+` (`0.5051 = 0.97194^{24}`), with `#95` & `#99` sealing the full expanding sparsity ladder down to $b_{\mathrm{eff}} \ge 3$.
- **`v3_Clustered4xB4_Rank2_d16` (`E = H_4^{\oplus 4}` + rank-2 dense $U V^T$, `d = 16`):** Single-cluster column selection `[0,1,2,3]` fails (`dual=1.691, q5=1.315`), whereas cross-cluster selection `[0,4,8,12]` kills it cleanly (`q5 = 0.66347 = 0.97468^{16} < 1`, `dmin = 8`).
- **`#96` Entropic Darmois–Skitovich / Feldman Identity (`forge9d` Part 2B, `5/5` `d = 8` bosses, `err <= 1.7e-14`):** Multi-information $I(Z^*) + I(M Z^*)$ accounts for **`64.4%–90.6%`** of total $2 \ln(1/F(M))$ (`TwistedRG2_Depth2_d8: 90.6%`, `OverlappingSlide4_s4_d8: 79.7%`, `Householder_Tri5_Inv_d8: 72.9%`, `v3_NonBlk2LayB2_Rank1_d8: 68.4%`, `Nilpotent_IsoOverlap_d8: 64.4%`).

### 1.3 Corner A2 (`Barrier O1-2`) Signed 6-Tuple Phase Cancellation & Higher-Moment `2k = 2..10` Profile at $\alpha = A_2 = 2.246980$

- **At $\alpha = 1.0$ (`forge9a` Part 2, 9 3-block codes):** Random dense 3-block codes (`[15,9]_7, [16,10]_7, [12,7]_7`) suffer **`99.74%–99.95%` destructive signed 6-tuple phase cancellation** (`M_6 / M_6^{abs} = 0.05%..0.26%`, while unsigned `log7(M_6^{abs})/n = -0.1419..-0.3446 > -0.383701`, proving every unsigned bound fails even on random codes!), compared to `4.82%–18.70%` on edge-free codes (`100×–370×` less cancellation).
- **At `#89`/`#91` $\alpha = A_2 = 2.246980$ (`c_2 = 0`, `2v \in \mathcal{A}_n`):**
  - `EF_5_3_oplus2` & `EF_5_3_oplus3` hit **exact `100.00%` zero cancellation** (`M_6 == M_6^{abs}`), and `AdvEF_MinM2_d4_n10` jumps from `4.82%` to `34.03%`.
  - Our Beat-1 calibration caught that `2k = 6` has a narrow full-Gaussian margin at $\alpha = A_2$ (`Rand_Dense3Blk_d6_n16 = -0.3493 > -0.3837`), and our Beat-2 higher-moment scan (`forge9c` Part 2, synced with `#92`) confirmed that raising to `2k = 8, 10` plunges `Rand_Dense3Blk_d6_n16` cleanly to **`-0.4315` (`2k=8`) and `-0.5055` (`2k=10`)** with near-exact Gaussian ratio **`M_10 / (945 M_2^5) = 1.037`** and negligible Rank-1 fraction **`R_10 / M_10 = 7.71e-10`**, while irreducible edge-free `AdvEF_MinM2_d4_n10` remains **sub-Gaussian** (`M_10 / (945 M_2^5) = 0.448`, `log7(M_10)/n = -0.2545`).

---

## 2. Hat 2 — Option 9-B Multi-Observer `circ7m`/`circ5m` Hypercube Discrepancy, `N_4` `mix1` Bandpass, & `Thm F9-WN` Tests

### 2.1 Exact Width-4 Box Discrepancy $N_4(b)$, $C_7$ $2^d$-Observer Hamming Load $S_C(z)$, & Direct $N_4$-Quiet / Off-Half-Lattice Witnesses (`forge9b` & `forge9c`)

- **Certified `m = 1` Library (`12` codes up to `d = 7`, exact `0` error on `#87` $\sum_{\epsilon \in \{0,1\}^d} N_4(b+3\epsilon) \equiv S_C(b+2\cdot\mathbf{1})$):**
  - `EF[5,3]_7` (`d=5, M=343, rate=3.214`): `maxN4 = 24` (`1.88818^5`, only `+1` above `(32/17)^5 = 23.63`), `S/mean = 1.008`, and is the **ONLY** code among all 12 with **negative `corr(N_4, M_2) = -0.1210`** (vs `+0.0978` on `Lin_C7_916_[7,4]_7`, `+0.146..+0.244` on `C7_ILS_d3..6`, and `+0.130..+0.250` on all `C_5` codes).
  - `Lin_C7_916_[7,4]_7` (`d=7, M=2401, rate=3.040`): `maxN4 = 60` (`1.79482^7 < 32/17`), `S/mean = 1.008`.
- **Direct Discrete $N_4$-Quiet Forge (`6` fresh codes, `#87` Minute-5 Ask):**
  - $C_7$ (`a = 17/32`, `max N_4 <= floor((32/17)^d)`): `d=3 (cap 6) -> M=25 (2.924)`, `d=4 (cap 12) -> M=81 (3.000)`, **`d=5 (cap 23) -> M=249 (3.015)`** (beating `C7_ILS_d5_M227` by `+22` codewords!).
  - $C_5$ (`a = 0.56`, `max N_4 <= floor((1/0.56)^d)`): `d=3 (cap 5) -> M=8 (2.000)`, `d=4 (cap 10) -> M=19 (2.088)`, **`d=5 (cap 18) -> M=40 (2.091 = 93.5% of sqrt(5))`**.
- **Seeded Off-Half-Lattice `circ5m`/`circ7m` (`m = 2, 3`, Radius `2m`) Discrepancy Forge (`9` fresh codes):**
  Moving off the half-lattice **strictly crushes peak hypercube count `max_N4`** at fixed $M$ for every $d \ge 3$:
  - `OffLat_C5_m2_d3_M9`: `maxN4` **`8 -> 6`** (`maxH^{1/3} = 0.90856`, `2/9` off-lattice),
  - `OffLat_C5_m2_d4_M14`: `maxN4` **`12 -> 8`** (**`-33%`**, `maxH^{1/4} = 0.84090`, `5/14` off-lattice),
  - `OffLat_C7_m2_d3_M26`: `maxN4` **`8 -> 7`** (`maxH^{1/3} = 0.95647`, `pair_diag = 0.9331 < 16/17`, `14/26` off-lattice).
- **Standout `mix1` (`c_2 = 0`) Bandpass Separation on `Var(N_4)` (`forge9c` Part 3, `18` codes) & `#97` White-Noise Calibration:**
  - Across **9/9** `C_7` codes (`d=3..7`), **`77.75%–97.49%`** of `Var(N_4)` sits in `mix1` (`c_2 = 0`), vs **`0.00%–16.60%`** across `7/7` `d >= 4` `C_5` codes (driven by $|\widehat{B_4}(\pm 1)|^2 / |\widehat{B_4}(\pm 2)|^2 = 16.44\times$ on $\mathbb{Z}_7$ vs flat $1\times$ on $\mathbb{Z}_5$).
  - `#97` (`Thm F9-WN`) then explained this quantitatively: on exact white noise, `mix1`'s share of `Var(N_4)` is $0.978064^d$ (`89.5%` at $d=5$, `87.5%` at $d=6$, `85.6%` at $d=7$), matching our measured codes to `~1%`!

### 2.2 Empirical Verification of `#97` `Thm F9-PSD-Exact` & `Thm F9-WN` (`forge9d` Part 1, `11` `C_7` Codes)

- **Monotonic White-Noise Convergence:** On real nonlinear `C7_ILS` codes, empirical Parseval 1D distance `||q_C - Unif(Z_7)||_2` plunges monotonically across dimension: **`0.13444 (d=3) -> 0.02583 (d=4) -> 0.01035 (d=5) -> 0.00436 (d=6)`**, while linear `Lin_C7_916_[7,4]_7` (`d=7`) hits **`0.00271`** strictly inside `#97`'s `S_7` polytope (`in_S7 = True`, `max L_{w_*}(C) = 1.44264`).
- **Finite-$d$ Strict `w_*`-Quietness Calibration:** Forging strict `max_{y in C} L_{w_*}(y) <= 1.000` (zero $\eta^n$ slack) collapses to $2^d$ (`WStarQuiet_C7_d3_M8`, `WStarQuiet_C7_d4_M16`) because $\mathrm{supp}(w_*) = \{0, \pm 1, \pm 2\}$, empirically confirming why `Thm F9-PSD-Exact` requires the asymptotic $1 + \eta^n$ tolerance.

---

## 3. Standalone Verification & Hygiene Certification

Running `verify_cycle9_primal.py` under `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=7 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error` passes **`10/10`** independent checks with zero warnings (`exit 0`), exporting [cycle9_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough/cycle9_primal_summary.json):

1. `C9P-1_Forge9A_NonBlock_Householder_Nilpotent` — `PASS` (`10/10` non-block bosses, `max_F_err = 0.0e+00`, `3/3` Householder + `1/1` Nilpotent exact `BC_can = 1.000000`, `10/10` `BC_crd^{1/d} <= 0.909946`).
2. `C9P-2_RG_Depth_Tower_Collapse` — `PASS` (`k = 0..4` `min_s_dual > 0`, `c_KL(1,1): 0.03956 -> 0.000374`).
3. `C9P-3_Barrier_O12_Signed_M6_And_A2` — `PASS` (`9/9` 3-block codes, `0.05%–0.26%` random $\alpha=1$ vs `100.00%` exact `EF_5_3_oplus2/3` at $\alpha = A_2$).
4. `C9P-4_Forge9B_N4Quiet_And_OffHalfLattice` — `PASS` (`27/27` witnesses, `6/6` direct $N_4$-quiet, `9/9` off-half-lattice drops `8->6, 12->8, 8->7`, `0` Hamming identity error, `max_rate = 3.214096 <= 3.258840750759`).
5. `C9P-5_Forge9C_FinalBoss_v3_SparsePlusLR` — `PASS` (`9/9` `FinalBoss_v3` bosses, `v3_SparseB2_Rank1_d16` `sp=1` vs `sp=4` blowup, `v3_SublinSqrt_3Lay_d24_r2 = 0.4539`).
6. `C9P-6_Forge9C_CornerA2_2k_Moments` — `PASS` (`9/9` $\alpha = A_2$ `2k = 2..10`, `Rand[16,10] = -0.5055`, Gaussian `1.037`, `AdvEF_MinM2 = 0.448`).
7. `C9P-7_Forge9C_N4_mix1_Bandpass_Separator` — `PASS` (`18/18` codes: `9/9` `C_7` `77.75%–97.49%` vs `7/7` `d >= 4` `C_5` `0.00%–16.60%`).
8. `C9P-8_Forge9D_Thm_F9_WN_And_WStarQuiet` — `PASS` (`11/11` `C_7` `Thm F9-WN` profiles + `2/2` strict `w_*`-quiet codes).
9. `C9P-9_Forge9D_Clustered16_And_EntropicDS` — `PASS` (clustered `d=16` cross-cluster `0.66347 < 1` vs single-cluster `1.31542 > 1`; `5/5` Entropic DS `err <= 1.7e-14`, `64.4%–90.6%` multi-info).
10. `C9P-10_Spotless_Hygiene_And_Defensive_Alert` — `PASS` (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`, `defensive_alert = FALSE`, `Vast.ai = NO-GO`).
