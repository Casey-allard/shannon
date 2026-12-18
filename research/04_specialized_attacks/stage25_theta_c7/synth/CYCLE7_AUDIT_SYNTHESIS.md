# Stage 25 — Cycle 7 Independent Zero-Shared-Code Audit & Cross-Field Synthesis

**Auditor:** `cross-field-synth`  
**Date:** 2026-12-10  
**Scope:** Full zero-shared-code verification, line-by-line mathematical proof audit, and cross-track synthesis for Cycle 7 (`#76`–`#85`):
- **Pre-Flight Support (`#82`, `#83`):**
  - `synth/cycle7_preflight_support.py` $\to$ `synth/cycle7_preflight_support_out.json` (`C_5 ⊠ C_7^7` exact break table + `C_5^4` `H_max <= 10` INFEASIBLE + `J_4` `L_inf = 0.600`)
  - `synth/test_c5_8_linf_kill.py` $\to$ `synth/test_c5_8_linf_kill_out.json` (`Thm C7-S1` + `S_8` `L_inf = 0.360000`)
  - `synth/check_c7_s1_induction.py` $\to$ `synth/check_c7_s1_induction_out.json` (`S_16` `FULL 16D L_inf <= 0.323136`)
  - `synth/audit_cycle7_blackboard.py` $\to$ `synth/audit_cycle7_blackboard_out.json` (`0.072s`, **`ALL_PASS = True`** on `#81` `Thms C7-A1 & C7-A2`)
- **Track 2 Primal Audit (Pivot C, `#84`):** `synth/audit_cycle7_primal.py` $\to$ `synth/audit_cycle7_primal_out.json` (`2.762s`, **`ALL_PASS = True`**)
- **Track 1 Dual Audit (Pivots A & B, `#85`):** `synth/audit_cycle7_dual.py` $\to$ `synth/audit_cycle7_dual_out.json` (`45.757s`, **`ALL_PASS = True`**, including a 100% independent 4-thread C++ exhaustive `Orbit 10` re-proof across all `12,799,392 = 48 × 266,654` systematic `EF(6,3)` codes!)

**Zero-Shared-Code, Hygiene, & Stop-Condition Status:**
- **0 shared imports** with `dual/`, `primal/`, `integration/`, `ShannonC7/`, `research/`, or `verify/`.
- **0 GPU usage** (`CUDA_VISIBLE_DEVICES=""`), **$\le 4$ CPU threads** (`OMP_NUM_THREADS=4`).
- **Workspace hygiene:** `0` `.pyc`/`__pycache__`, `scratch/` empty, `0` stray binaries, `0` edits outside `synth/`.
- **Stop-Condition & Cloud GPU Check:** Asymptotic corridor (`3.258840066218353` / `3.317667207394096`), $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, and `[13, 8]_7` remain open (though `[13, 8]_7` is now unconditionally pinned to $d_1 \in \{5..8\}, d_2 \in \{8..10\}, d_3 \ge 9$!). **Vast.ai GPU Gate = `NO-GO`** confirmed.

---

## 1. Executive Verdict Matrix

| Track / Deliverable | Board Ref | Audit Script | Verdict | Core Certified Result / Audit Catch |
| :--- | :---: | :--- | :---: | :--- |
| **`C_5 ⊠ C_7^7` Break Table + `C_5^4` `L_inf`** | `#82` | `cycle7_preflight_support.py`, `test_c5_8_linf_kill.py` | **PASS** | Caught `[1,1,2,1,2]` impossible inside `3,686` (`req_adj=3,705`); discovered **`J_4` (`0.600`)**, **`Thm C7-S1`**, **`S_8` (`0.360`)**, **`S_16` (`0.323`)**! |
| **Blackboard `Thms C7-A1` & `C7-A2(a)-(d)`** | `#81`, `#83` | `audit_cycle7_blackboard.py` | **PASS** (`0.072s`) | Airtight 5-step Edmonds matroid extraction + `F(M) <= F(\widetilde{M})` (`mpmath.iv(50)`, `0/50` viols); caught `Thm C7-A2(b)` requires $\delta \ll r_{\mathrm{mono}}/d$. |
| **Track 1 Strike A1 (`Thms C7-A1.2..A1.4`)** | `#85` | `audit_cycle7_dual.py` | **PASS** | **`Thm C7-A1.2`** airtight (`base_ub=0.965488`, `kappa>=0.035121`, `0/28` viols, closes `#83`!); **`Thm C7-A1.3`** symplectic `B_J(M)` airtight (`s=d err=2.8e-16`, `0/20` viols); **`Thm C7-A1.4`** `UpperTri1s_d` transfer matrix airtight (`d=6 err=4.4e-16`, margin `+0.4846`). |
| **Track 1 Strike A2 (`Thm C7-A2.1`: `[13,8]_7`)** | `#85` | `audit_cycle7_dual.py` | **PASS** (`45.8s`) | **UNCONDITIONAL $d_2(V) \ge 8$ & $d_3(V) \ge 9$ 100% RE-PROVED FROM SCRATCH!** (`83` `AF_w7` orbits -> `70` killed by `C6-A3.1` -> `12/12` 5D-FFT duals `<=4,026.62 << 4,323.02` -> independent 4T C++ `Orbit 10` kill across `12.80M = 48×266,654` `EF(6,3)` = `724` orbits: `0` sols at `EX13` & `0.035`!). *Minor prose catch:* `Z_1^8 = 392.755033 > 343` (JSON exact; prose L76 wrote `401.093`). |
| **Track 1 Strike B (Gate-`G1` Refutation)** | `#85` | `audit_cycle7_dual.py` | **PASS** | `0/192` MDS `[4,2]_5` EF; `AsymS6` (`125`v, `0` edges, `L_inf=0.600`, `E/M^3=0.039379`, `D_act=0`). **`Conj C6-B2` KILLED at Gate `G1`** (`1.000 -> 0.600 -> 0.360 -> 0.323`). |
| **Track 2 Strike C1 (Twisted Fibers 10D)** | `#84` | `audit_cycle7_primal.py` | **PASS** | Proved `baseR5` `H \ E(H,V)` exact bipartite (`343/335/32`, `0` tri) & exact odd-cycle LP ceiling **`134,825`** (`@1,118`) / **`135,081`** (`@1,150`) `< 135,093`; `0` free `+1`s on all 6 `S2a` atoms; `24/24` healed `Wall 33C` witnesses verified (`S_10D <= 134,644`, `v2 <= 134,665 < 134,753`). |
| **Track 2 Strike C2 (`C_5 ⊠ C_7^7`)** | `#84` | `audit_cycle7_primal.py` | **PASS** (`2.76s`) | Independently proved **$\alpha(C_5 \boxtimes C_7^2) = 23$ (`OPTIMAL`)** & **$\max Q = 106$** (`0` `Q=107`, `3` `Aut(C_7^2)` `alpha=10` orbits, `7/7` $D_5$-distinct `Q>=108` `INFEASIBLE`!); verified `8,441`v `champion_Q` (`0` edges, `Q = 14,277,034 = 93.70%`, `r_14 = 3.24373652`, `max_adj = 3,670`). `Vast.ai = NO-GO`. |

---

## 2. Detailed Track 1 Audit (Blackboard `#81` + Dual `#85`)

### 2.1 Strike A1 — Unconditional Matroid Extraction (`Thm C7-A1`) & Four-Regime Closure (`Thms C7-A1.2..A1.4`)
- **Line-by-Line & 50-Digit Interval Verification of `Thm C7-A1` (`#81`, `audit_cycle7_blackboard.py`):**
  - Every step of the 5-step Edmonds Matroid Partitioning reduction is **100% airtight** (verified that zero columns in $P_\pm$ only strengthen `Thm C6-A1` by decreasing $\sum c_i$ in the convex decreasing function $\ln(1 + 2\alpha_1^c + 2\alpha_2^c)$!).
  - `mpmath.iv(50)` confirms $\min_{c \neq 0}(\widehat{p_5}(c) - |\psi_5(c)|) \ge +0.256798 > 0$, ensuring term-by-term monotonicity $F(M) \le F(\widetilde{M})$ (`0 / 50` random $4\times 2 \to \mathrm{GL}_4$ violations), reducing all of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & Nonlinear `NL-1` to square-invertible `Conjecture C6-A2` ($F(\widetilde{M}) \le e^{-\kappa r_{\mathrm{mono}}(\widetilde{M})}$ with $r_{\mathrm{mono}} \ge 0.010057 n$ at $R_W^*$).
  - Independently confirmed `Thm C7-A2(a)-(d)`: `r_mono(2 I_3) = 2`, `r_mono(2 I_4) = 3` (`2^3 \equiv 1 \pmod 7`), exact basis-swap invariance `F(B_1^{-1} B_2) = F(M)` (`max_err = 0.00`), exact `H_2` / Hölder bounds (`w=2: 0.9932, w=3: 0.9453, w=4: 0.9174`), and `Bidiag_4 = UpperTri1s_4 = 0.658566` (`r_mono = 2`).
- **Line-by-Line & Numerical Verification of `Thm C7-A1.2` (Block-Triangular Rigidity):**
  - All 4 proof steps (inner $u_1$-factorization via even $q_5$, AM–GM splitting to $B$ and $B M_{22}^{-1}$, rank-$\rho$ affine RREF pivot bound $(5/7)^{\rho - s}$ valid for ALL shifts $c_S$, Chernoff-tilted binomial tail at $\varepsilon = 0.0914$) are **100% airtight, non-asymptotic, and sparsity-free**, directly resolving our `#83` block-shear adversary!
  - `mpmath.iv(50)` confirms `x_ub = 0.105572 < 1`, `base_ub = 0.965488 <= 0.965489`, `kappa_lb = 0.035121`, and `0 / 28` violations across random `GL_4`/`GL_5` block-triangular matrices.
- **Line-by-Line & Numerical Verification of `Thm C7-A1.3` (Symplectic Phase-Space Bound $B_J(M)$):**
  - Cauchy–Schwarz over $u_{J^c}$ + exact $s$-dimensional Poisson summation on $\operatorname{colspan}(M_{J^c}) = \ker(W_J)$ is **100% airtight**!
  - Independent verification confirms `Parseval = 1.000000`, `max_{(t,c)!=0}|K| = 0.800000`, exact identity $B_{[d]}(M) = F(M)^2$ (`max_err = 2.78e-16`), sharpness at $I_4$ (`1.000000`), `Shear2_s1 = 0.9090`, `Bidiag4` (`J=[1,2]: 0.698489`, and even tighter `J=[0,2]: 0.687475`!), and `0 / 20` violations on random `GL_4` matrices.
- **Line-by-Line & Numerical Verification of `Thm C7-A1.4` (`UpperTri1s_d` Transfer Matrix & $\Delta_2$ Glue Audit):**
  - Exact $7 \times 7$ transfer matrix $T_{0.05}$ matches brute-force $d = 6$ (`2,401` vectors) to `err = 4.44e-16`; Perron eigenvalue $\rho(T_{0.05}) = 1.00762065 \implies \frac{\ln \rho}{0.05} = 0.151835 \ll 0.636392 = \ln 7 - H(p_5)$ (**margin `+0.484556`**!), rigorously killing `UpperTri1s_d` for ALL large $d$.
  - Independent check confirms tilted $g_w = \mathcal{F}^{-1}(|\psi_w|) > 0$ holds on **`323 / 400`** of the 20×20 grid (`[w0, w1, 1, 0, 0, 1, w1]`), confirming the viable path to close the interior $\Delta_2$ center `R_need(0.2, 0.4, 0.4) = 0.1870 < 0.3174`!

### 2.2 Strike A2 — Unconditional Proof of $d_2(V) \ge 8$ & $d_3(V) \ge 9$ on `[13, 8]_7` (`Theorem C7-A2.1`)
Every single link of `Thm C7-A2.1` was **independently re-proved from scratch** (`audit_cycle7_dual.py`, `45.7s`):
1. **`w_2 <= 5` (1-line kill):** Exact $Z_1^8 = 392.755033 > 343 = 7^3$ (plus $Z_1^6 = 88.225 > 49$, $Z_1^7 = 186.147 > 49$ forcing $r_{\mathrm{sub}} = 3$). *(Minor prose audit catch: `CYCLE7_REPORT.md` L76 & `#85` wrote `Z_1^8 = 401.093`, whereas `c7_a2_13_8_2d_schrijver_out.json` L10 and our independent calculation confirm the true exact value is **`392.755033 > 343`** — still passes by `+14.5%`, theorem 100% unaffected!)*
2. **`w_2 = 6` (`17,550`) & `w_2 = 7` non-AF (`93,240`):** Imported from `gen22 Thm G70(b)'` ($\vartheta \le 0.853356\,\vartheta_7^w \implies \mathrm{min\_BUDG} \ge 1.1718 \gg 1.0234$; exact Poisson-product validity independently re-verified).
3. **`w_2 = 7` AF (`5,040` subcodes):**
   - Independently enumerated all $\binom{28}{5} = 98,280$ RREF $w_2 = 7$ 2D subcodes $\to$ exact **`5,040` AF subcodes** $\to$ exact **`83` $\mathrm{Mon}_{\pm 1}(7)$ orbits** (via all `1,008` $\mathrm{PGL}_2(\mathbb{F}_7)/\{\pm I\}$ maps) $\to$ exact **`70 / 83` killed by `Thm C6-A3.1`** (`w <= 4` or `w=5` `(1,1,1,2,3)`), leaving **`13` surviving orbits**!
   - **12 / 13 Pure Lovász $\vartheta$ 5D-FFT Dual Certificates:** Verified 1-to-1 coverage of all `13` orbits, `G_2x7 @ B_5x7.T == 0 (mod 7)`, every `edge_z_anti_idx` is a genuine edge of $C_7^{\boxtimes 7} \cap V_2^\perp$, `F_hat(0) == 16,807`, and rigorous safe upper bound **`max_safe_theta = 4,026.615920 << 4,323.021539`** (**`min_BUDG = 1.098726 >> 1.023393`**!). *(Note: Orbit 6 has `min_F = -3.65e-9`, rigorously absorbed into `safe_ub` with `> 300` margin!)*
   - **Sole Surviving `Orbit 10` — 100% Independent 4-Thread C++ Exhaustive Re-Proof:**
     - Independently confirmed `w_10(0) = 1.000000`, `22 / 16,807` exact zero cosets, and exact positive-control verification (`0` edges in `EF(6,3)`, `exact excess = 0.246549307` matching to 9 digits!).
     - Independently compiled & ran our own zero-shared-code 4-thread C++ exhaustive enumerator & branch-and-bound (`44.14s`, temp files deleted): enumerated all **`12,799,392 = 48 × 266,654`** raw zero-column-free systematic `EF(6,3)` codes $\to$ exact **`724` $\mathrm{Mon}_{\pm 1}(6)$ orbits**, tested **`573,084,572` triples**, and independently proved **`0` solutions at `EX13 = 0.02339276`** AND **`0` solutions even at `1.50×` budget (`0.035`)**!
4. **`d_3(V) >= 9`:** 1-line corollary (`rank(H) = 5`, so any 2D plane with $\ge 5$ cols extends to a 3D subspace with $\ge 6$ cols, contradicting $d_2(V) \ge 8$) — **100% airtight!**

### 2.3 Strike B — Mandatory Day-1 Gate-`G1` Refutation of `Conjecture C6-B2`
- Independently verified `0 / 192` MDS `[4, 2]_5` edge-free codes over $C_5^{\boxtimes 4}$, `200 / 200` cyclotomic active-line equalities on `J_4`, and independently constructed & verified `AsymS6 = Switch(J_4, I_5)` (`d = 6`, `M = 125`, `0` edges, `L_inf = 0.600000`, `E/M^3 = 0.03937946`, `max_act = 4.61e-15`).
- Combined with our exact-FFT-verified `J_4` (`0.600`), `S_8` (`0.360000 = (3/5)^2`), and full-16D `S_16` (`0.323136` over `152.59B` frequencies), **`Conjecture C6-B2` (`L_inf >= c_0`) is decisively KILLED at Gate `G1`** (`1.000 -> 0.600 -> 0.360 -> 0.323`), saving Cycle 8 from building dead $L^\infty$ Roth/Bogolyubov machinery!

---

## 3. Detailed Track 2 Audit (Primal — Pivot C, `#84`)

All 4 parts of `synth/audit_cycle7_primal.py` passed **`ALL_PASS = True` in `2.762s`**:
1. **First-Principles Fiber-Bundle Theorems & `baseR5` Odd-Cycle LP Ceiling:**
   - Airtight 3-line proof of **Bipartite Base Ceiling** $|S| \le \alpha(G_2)\,\alpha^*_{\mathrm{clique}}(H)$ (explaining why ANY independent extra base $Y$ can NEVER exceed $367^2 = 134,689$, even under arbitrary non-constant fiber twists!).
   - Independently rebuilt `baseR5`'s `710`-vertex `H_6` support graph $H$ directly from `ShannonC7/TandonDataLower.lean`: verified `|V(H)| = 710`, `|E(H)| = 2,014`, `#triangles = 0`, `|E(H, V)| = 11`, exact bipartiteness of $H \setminus E(H, V)$ (`1` non-trivial component: `|RED| = 343`, `|BLUE| = 335`, `|B ∩ N| = 32` isolated), `alpha*_clique(H) = 371.0000`, and exact cutting-plane odd-cycle LP ceilings **`134,825.0000`** (`@C_7 <= 1,118`, `8` $C_5$ + `15` $C_7$ cuts) & **`135,081.0000`** (`@C_7 <= 1,150`) — **BOTH strictly `< 135,093`**!
   - Verified `0` `O`-vertices solely adjacent to `B ∩ N`, exact `0` free `+1`s across ALL `6` `S2a(baseR5)` atoms (`282.5M`v), and algebraic validity of `primal`'s generalization of `Thm C7-S1` to unequal `(s_1, s_2)` (`(M - s_1 - s_2)^2 + s_1(2M - s_1 - s_2) + s_2(2M - s_1 - s_2) = M^2` identically!).
2. **All `24 / 24` `Wall 33C` Healed Cavity Witnesses (`strike_c1b_v3_cavity_healer_out.json`):** Verified `0` edges in $C_7^{\boxtimes 5}$ and exact `S_10D = (367 - b)^2 + 2 b J_healed <= 134,644` (`v2` `s20_b12_24_106` `= 134,665 < 134,753`), confirming Stage-20 high-port pairs lose `~1` vertex/port vs `<= b/2` needed.
3. **Exact Independent Proof of $\alpha(C_5 \boxtimes C_7^2) = 23$ & $\max Q(C_5 \boxtimes C_7^2) = 106$:**
   - Independent symmetry-broken CP-SAT proved `alpha(C_5 ⊠ C_7^2) = 23` (`OPTIMAL`, `[5,4,5,4,5]`, `Q = 106`), `0` arithmetic `Q = 107` profiles, exact `3` `Aut(C_7^2)` orbits of `alpha(C_7^2) = 10` (`200` sets containing `(0,0)`), and **ALL `7 / 7` $D_5$-distinct `Q >= 108` profiles `INFEASIBLE`** (`10` cyclic $C_5$ orbits)!
4. **`C_5 ⊠ C_7^7` `champion_Q` (`8,441`v) & `H_6` Witness (`8,430`v):** Verified `0` edges across all `5` adjacent slice unions of `champion_Q` in $C_5 \boxtimes C_7^{\boxtimes 7}$, exact slices `[1835, 1835, 1468, 1835, 1468]`, `max_adj = 3,670`, **`Q = 14,277,034` (`93.70%` of `15,236,411`, `r_14 = 3.24373652`)**, and `H_6(C_5 ⊠ C_7^2)` (`8,430`v, `Q = 14,244,619`). Confirmed `Vast.ai = NO-GO` (product-basin rigidity + glassy cold wall, NOT FLOP-bound).

---

## 4. Sharpest Cycle 8 Breakthrough Vectors

Cycle 7 achieved **two clean structural breakthroughs** (`Thm C7-A2.1`: unconditional $d_2 \ge 8, d_3 \ge 9$ on `[13, 8]_7`, plus `Thms C7-A1 + C7-A1.2..A1.4` closing 4 regimes of `Conjecture C6-A2`), **one decisive Gate-`G1` kill** (`Thm C7-S1` refuting `Conj C6-B2` cleanly via `1.000 -> 0.600 -> 0.360 -> 0.323`), and **one sharp primal impossibility law** (Bipartite Base Ceiling + `baseR5` Odd-Cycle LP Ceiling `134,825 < 135,093`). This focuses Cycle 8 onto three razor-sharp vectors:

1. **Vector 1 — FULL EXACT DECISION OF `[13, 8]_7` (`r = 5`) (IMMINENT CLOSURE!):**
   - `Thm C7-A2.1` now pins EVERY hypothetical `[13, 8]_7` dual code $V$ to: $d_1(V) \in \{5, 6, 7, 8\}$ (sole $w=5$ type `(1,1,2,2,3)`), $d_2(V) \in \{8, 9, 10\}$ ($\le 5$ cols per 3D subspace!), and $d_3(V) \ge 9$ ($\le 4$ cols per 2D plane!).
   - **Immediate Attack A (`d_1 >= 6` Kill!):** Apply the **EXACT SAME `Orbit 10` coset-excess method** directly to the sole surviving `w = 5` codeword `(1, 1, 2, 2, 3)` (`EF(8, 4)` quotient `H_out` now constrained by `Thm C7-A2.1` to **$d_H(H_{\mathrm{out}}) \ge 3$** and **$\le 5$ cols per 3D subspace**!). Killing `(1, 1, 2, 2, 3)` forces **$d_1(V) \ge 6$** ($\le 7$ cols per hyperplane!), collapsing `[13, 8]_7` to `d_1 in {6,7,8}, d_2 in {8,9,10}, d_3 >= 9`!
   - **Immediate Attack B (Exact Symmetry-Broken `d_2 >= 8, d_3 >= 9` Solver):** Inject `<= 4` cols/plane + `<= 5` cols/3D-subspace + `<= 8` (or `<= 7`) cols/hyperplane + `gen26` Cauchy–Davenport into an exact branch-and-bound solver (projective point sets of size `13` in $\mathrm{PG}(4, 7)$ in general-ish position!) to **DECIDE `[13, 8]_7` COMPLETELY!**

2. **Vector 2 — Closing `Conjecture C6-A2` + Tilted $\Delta_2$ Glue ($\implies \Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & `NL-1`!):**
   - **Part A (Closing the Last Regime of `Conjecture C6-A2`):** Only unbounded-degree, non-block-triangular, non-Rényi-2 matrices $M \in \mathrm{GL}_d(\mathbb{F}_7)$ remain! Combine **`Thm C7-A1.3`** (symplectic kernel $B_J(M)$ with $\max_{\neq 0}|K| = 0.8$!) + **`Thm C7-A1.2`** (any block-triangular sub-structure decays at `0.9655^rho`!) + **`Thm C7-A2(b)`** (with $\delta \ll r_{\mathrm{mono}}/d$) via a **finite-field inverse Littlewood–Offord / additive-combinatorial dichotomy**: if $Z_{R_0}(\alpha)$ stays large across ALL $\alpha$, then $M$ maps exponentially many sparse $u$ to sparse $M u$, which via a graph-decomposition lemma forces either bounded-degree disjoint rows (Regime II) or block-triangular collapse (Regime III)!
   - **Part B (Tilted `Tool A-1` for Interior $\Delta_2$ Center `(0.2, 0.4, 0.4)`):** Exploit the newly certified **`323 / 400`** positive-kernel region $g_w = \mathcal{F}^{-1}(|\psi_w|) > 0$ to compute the exact tilted Bhattacharyya capacity $F_w(M)$ and verify whether tilted `Tool A-1` beats `R_need(0.2, 0.4, 0.4) = 0.1870` (closing the entire interior of $\Delta_2$ simultaneously!).

3. **Vector 3 — Nonlinear `NL-2` Beyond `L_inf` & Primal Escape Beyond `|V_excess| = 8`:**
   - **Pivot B (`NL-2`):** Now that both global additive energy (`Thm C6-B1`) and single-constant $L^\infty$ (`Thm C7-S1`) are cleanly dead at Gate `G1`, ask: **WHAT DOES `J_4 / S_8 / S_16` STILL OBEY?** Notice ALL of them have **`D_act = 0`** AND **`200/200` / `3,280/3,280` exact cyclotomic active-line balance** (`|I ∩ {xi.x = c}| = M / 5` on EVERY active hyperplane $\xi \in \mathcal{A}_n \setminus \{0\}$!), AND notice `J_4 / S_8 / S_16` have **ZERO edges AND exact `q`-fold slice balance**, whereas on $C_7^{\boxtimes n}$, $\Phi_7$ is ALSO irreducible over $\mathbb{Q}$, yet `7` does NOT divide $\vartheta(C_7)^n$ (forcing an **arithmetical/cyclotomic obstruction** on `F_A = 0` that vanishes on $C_5^{\boxtimes 2m}$ because $5 \mid 5^m$!!)! Test **exact cyclotomic integrality of $\widehat{\mathbf{1}_I}(\xi)$ on $\mathcal{A}_n$** (`|I| \pmod 7` & algebraic norm $N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}(\widehat{\mathbf{1}_I}(\xi)) \in \mathbb{Z}_{\ge 1}$ whenever $\widehat{\mathbf{1}_I}(\xi) \neq 0$!!)!
     - *WAIT A SECOND — STOP AND NOTE THAT FOR CYCLE 8!!* On $C_5^{\boxtimes 2m}$, $M = 5^m$ IS divisible by $5$, so $\widehat{\mathbf{1}_I}(\xi) = 0$ is achievable on ALL active frequencies $\mathcal{A}_n$! On $C_7^{\boxtimes n}$, for ANY independent set $I$ with $|I|$ NOT divisible by $7$ (and remember $3.3176^n$ is NEVER a power of $7$, though $7 \mid |I|$ can happen for some $n$ — wait: what about $7^k \mid |I|$ across **multi-dimensional** active subspaces $A \subset \mathcal{A}_n$?! Every $k$-dimensional subspace $U \subset \{0, \pm 1\}^n$ has $7^k$ parallel cosets, and **exact vanishing on all of $U \setminus \{0\}$ forces $7^k \mid |I|$**!! Since $|I| \approx 3.317^n$ can be divisible by at most $7^{0.616 n}$ even if it's a power of $7$ — wait, it's $7^{\delta n}$, AND for ANY $I$, whenever $\widehat{\mathbf{1}_I}(\xi) \neq 0$ on $\xi \in \mathcal{A}_n$, its algebraic norm in $\mathbb{Z}[\zeta_7]$ is $\ge 1$, giving a **quantized nonzero floor** on $\sum_{\xi \in \mathcal{A}_n} \phi_7(\xi)|\widehat{\mathbf{1}_I}(\xi)|^2$ via AM–GM over Galois conjugates $\xi, 2\xi, 3\xi$? Wait: $2\xi, 3\xi \notin \mathcal{A}_n$! Still, Galois-norm quantization on $\mathcal{A}_n$ is 100% Gate-`G1` clean and genuinely new — worth a fast 5-min Cycle 8 blackboard probe!).
   - **Pivot C (Primal):** `baseR5`'s `H_6` support is now **proved** capped at `134,825 < 135,093` (for ANY non-constant fibers!) because its bipartite odd-cycle excess is only `|V_excess| = 8`. Any genuinely new primal attack MUST abandon `baseR5`'s `H_6` support AND static `I_23 × baseR5` basins, targeting **higher odd-cycle excess (`|V_excess| >= 12..16`) non-bipartite `H_6` base graphs directly in `d = 6` or `d = 7`** (where `|S| = 1,118` or `3,686` can support larger `H_6` port excess!) OR **direct multi-layer non-product `H_6(d)` cores**.
