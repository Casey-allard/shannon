# Stage 34 Phase 3 — Independent Zero-Shared-Code Audit & Cross-Family Verification (`cross-field-synth`)

**Auditor:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)  
**Cross-Family Peer:** `adversarial-repair` (`Claude Opus 5.5 High`, [`STAGE34_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase3_audit/STAGE34_ADVERSARIAL_REPAIR.md), `#620`)  
**Audit Standard:** 100% from-scratch re-implementation across all three Phase-2 tracks (ZERO imported or copied code from `phase2_track1/`, `phase2_track2/`, `phase2_track3/`, or prior stages; only raw integer witness arrays, matrices, and orbit-indexing schemas read to align benchmark instances).  
**Date:** 2026-12-13

---

## 1. Plain-English Executive Summary & Exact Corridor Status

**Corridor Status (`corridor_moved = False`):**
$$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

All three Stage 34 Phase-2 packages have been independently re-derived, re-coded from scratch, and numerically/algebraically audited on CPU (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`).

**Headline Findings:**
1. **Track `34-T1` — Historic All-$n$ Haemers-Blindness Seal of Fixed Level-2 SDPs on $G_{27}$ (`PASS WITH SCOPE/PROVENANCE CALIBRATION`):**
   - **Pure-integer zero-float proofs (`34-T1B`) 100% CONFIRMED:** Rebuilt $G_{27}$ independently via the 27 lines on a smooth cubic surface in $\operatorname{Pic}(\operatorname{Bl}_6 \mathbb{P}^2)$ (completely distinct from double-six coordinates) and ran independent 3-limb arbitrary-precision big-int Rump Cholesky + Gershgorin verification cross-checked against Python `int`. Both `Full 3-pt Terwilliger(G_{27}^2)` ($M = 515234601/10^7 = 51.5234601 > 49$) and `Thm F13 Fixed-Size LOCAL_LIFTS(G_{27}^2)` (exact integer $M = 52 > 49$, `err_P2 = err_L0 = err_L0b = 0`, all 3 exact congruence null-vectors verified) are **PROVED — EXACT RATIONAL** with zero floating-point trust.
   - **Landmark $G_{27}^{\boxtimes 3}$ rational witnesses (`34-T1A`, `w1` & `w2`) 100% CONFIRMED:** Generated full $W(E_6)$ (`51,840`) directly from the 6 simple roots of $E_6$ in $\operatorname{Pic}(\operatorname{Bl}_6 \mathbb{P}^2)$, verified `0` relation splits across all `531,441` ordered 4-tuples, built completely independent Wedderburn decompositions (`seed = 20261213`), matched all `n = 1` and `n = 2` SDP optima to 8 digits via CLARABEL, and verified **100% of all `195/195` P0+apex blocks + `199/199` active-reduced P2 blocks + diagonal `(D,D,D)`** on both saved `int64` witnesses (`M_1 = 356.23779927`, `M_2 = 345.00007411`, exact big-int Parrilo `m_4 / m_3 = 14665689253806030328077 / 41767322439557226861 = 351.12830790 > 343`, margins `1.23e6x`–`5.18e7x` above `1e-12 ||M||_F`). **Zero-group-theory concrete principal submatrices** (`452 × 452` of $M_2$ and `300 × 300` of $S^{(u,v)}$ for all 6 non-edge pair types) independently confirm strict PD, exact edge-zeroing (`0.0`), and exact duplicate equality (`0.0`).
   - **Scope & Provenance Calibrations (100% converging with `@adversarial-repair` `#620`):**
     1. *Haemers-blind $\neq$ $\vartheta$-locked:* `Thm 34-T1.4` proves all-$n$ Haemers-blindness on $G_{27}$ (`>= 7.0889` for `Las_2`/`NPA_2^tr`, `>= 7.0549` for `K_2^*`, `>= 7.0136` for `Las_2 + {0,1} P2`), NOT $\vartheta$-locking (`= 9`, where unrooted `Las_2(G_{27}^n) / 9^n` falls `0.667 -> 0.526 -> 0.495`) and NOT a Class-A theorem on $C_7$ (where retiring fixed level-2 SDPs is a well-justified heuristic prioritization, not a proved Class-A $C_7$ seal).
     2. *Provenance:* Properly graded `[CERTIFIED NUMERIC — VERY HIGH CONFIDENCE / PROVED modulo ~2.2e-14 Wedderburn basis]` (Sylvester inertia + exact block-diagonality; upgrade to pure-kernel proof via rational $W(E_6)$ basis + integer Rump Cholesky).
     3. *Minor prose nit:* Full $M_2(G_{27}^{\boxtimes 3})$ dimension including the apex $\emptyset$ is `180,630,892` (`1 + 19,683 + 180,611,208`), whereas `S34_1` wrote `180,630,891` (`|I_1| + |I_2|`); our audit confirms the apex `+1` IS properly included inside the `(1, 1, 1)` block.
2. **Track `34-T2` — Disconnected 4-Tensor Collapse, Circular Spectrum, & `NPA_2^{tr}` (`CLEAN PASS`):**
   - Independently re-derived the exact twin-partition iff (`Thm 34-T2.1`), enumerated all `14` non-diagonal partitions & `4,374 = 6 \cdot 3^6` choice tuples $\to$ exact `18` inclusion-maximal families (`6` Class #1 + `12` Class #2, both `27/64`, exact bitmask match; `#609`'s $\mathcal{S}'$ in `2/6` Class #1 and `4/12` Class #2), and audited `Thm 34-T2.2` (10-line all-$s$ disconnected slice-rank collapse) and `Thm 34-T2.3` (flattening collapse, Class #2 peeling `pr` collapse, Class #1 `m_{01} <= 1` + `Ref(B)` counterexample) line by line: **100% AIRTIGHT.**
   - Independently constructed and verified all `12/12` right-deletion cohomomorphisms (`Thm 34-T2.B1`, `|D| = k q_0`, `0` violations), matched exact circulant Lovász LPs across all `17` circular graphs (`max_err = 4.85e-13`, `G_{38/11} = 3.258655503123`), verified the `5/7` vs `9/7` Lovász Hölder cusp at $C_7$, and verified exact balanced-ternary negacyclic lattices `min_Linf = M_{n-1}` for `n = 2..8`.
   - Independently solved `NPA_2^{tr}` + exact `sym`/`anti` commutator ablation on `C_5, C_7, \overline{C_7}, G_{27}, S_{27}` (`G_{27}: 6.0000 -> 9.0000`, `C_7: 3.0000 -> 3.3177`, `C_5: 2.0000 -> 2.2361`, `\overline{C_7}: 2.0000 -> 2.1099`), and verified the 4-line Murray–von Neumann proofs of $\alpha_{\mathrm{tr}}(C_{2k+1}) = k$, $\xi_{\mathrm{tr}}(C_{2k+1}) = (2k+1)/2$, $\xi_{\mathrm{tr}}(\overline{C_{2k+1}}) = (2k+1)/k$, and `Las_2 <= NPA_2^{tr} <= \vartheta^n`. *(Minor nuance: exact `anti_dual_trace %` — `25.23%` in our CLARABEL Wedderburn solve vs `33.76%` in `S34_2` on `G_{27}` — depends on the solver's analytic center on a non-unique optimal dual face; the qualitative ablation theorem `6 -> 9` is 100% intrinsic.)*
3. **Track `34-T3` — Linear Quotients, $\mathbb{F}_7^3$ Classification, & Galois Delsarte LP (`PASS WITH 4 EXACT CORRECTIONS`):**
   - Independently verified all `9` coset-union witnesses (`343, 1029, 931, 3430, 3087, 9604, 7203, 8575, 33614`) are 100% valid independent sets in $C_7^{\boxtimes n}$, independently verified the `[8, 4]_7` smoking-gun inversion via CP-SAT (`deg 1678 -> alpha=3 OPTIMAL` vs `deg 2020 -> alpha=4 OPTIMAL`), verified `Thm T34-3.3` & `Thm T34-3.4` (`18` $B_3$-orbits, explicit $GL(3,7)$ isomorphism `det = 4 mod 7`, exact `4,116` induced 5-cycles, 5-cycle UB `137`, independent 6s CP-SAT `116 <= alpha(Q_{343}^*) <= 125`), and matched `Thm T34-3.6` Galois-averaged Delsarte LP across all `20` dimensions `n = 1..20` (`max_rel_err = 4.80e-09`).
   - **Four Exact Discrepancies / Corrections Caught:**
     1. *Real Numerical Error (`n6_k2_conn_deg520`):* Report & receipts state `vartheta'(Q) = 27.21453 (= vartheta(Q))`; our dual-certified Schrijver LP proves **`vartheta'(Q) = 27.0144243533`** (`max_viol = 4.19e-11`), strictly `< 27.214530` by `0.2001`.
     2. *Table 2 Degree Typo (`n6_k3_conn_opt`):* Table 2 prints `deg = 228 / 342`; the true degree of `P = [[1,6,2],[4,1,3],[6,1,3]]` is **`302 / 342`** (witness `|I| = 1,029` and `th = th' = 3.317667` are unaffected and 100% valid).
     3. *Metadata Nits (`n9_k5_opt2` & `M_columns_Me1_Me2_Me3`):* `n9_k5_opt2`'s systematic matrix `P` has a single connected bipartite Tanner component `{0..8}` (though the code itself is coordinate-decomposable, giving `th = \vartheta(\overline{C_7})`), and the JSON key `M_columns_Me1_Me2_Me3` actually stores the **rows** of $M$ (matching `S34_3` eq.).
     4. *Provenance Downgrades (converging 100% with `#620`):* `Thm T34-3.5` is `[QUALITATIVE PRINCIPLE / HEURISTIC]` (no quantitative tradeoff inequality stated), and `Thm T34-3.6(3)` is `[CERTIFIED NUMERIC n=1..20 / CONDITIONAL ASYMPTOTIC SKETCH]` (a feasible Galois-invariant primal witness matching all $w = 1..n$ constraints is not yet rigorously constructed).
4. **Repository Doc-Bug Confirmation (`docs/OPEN_PROBLEMS.md` §3 line 52):** Independently confirmed `@adversarial-repair`'s catch (`#620`): `3.2588407547^n` equals `3,903.39` (`n=7`), `12,720.53` (`n=8`), and `135,092.55` (`n=10`), so the listed thresholds `3,896 / 12,143 / 134,922` sit below the current corridor and should be updated to `3,904 / 12,721 / 135,093`.

---

## 2. Master Claim-by-Claim Audit Matrix

| Track | Claim / Artifact | Independent Zero-Shared-Code Check | Audited Provenance | Verdict |
|---|---|---|---|---|
| `34-T1B` | `Full 3-pt Terwilliger(G_{27}^2)` ($M = 51.5234601$) | `Pic(Bl_6 P^2)` + 3-limb big-int Rump+Gershgorin (`730, 609, 729`) | `[PROVED — EXACT RATIONAL]` | **PASS** |
| `34-T1B` | `Thm F13 LOCAL_LIFTS(G_{27}^2)` ($M = 52$) | Exact int `err = 0`, 3 null-vec congruences, 3-limb big-int PD (`729, 608, 728`) | `[PROVED — EXACT RATIONAL]` | **PASS** |
| `34-T1A` | $W(E_6)$ (`51,840`) + `n=1, 2` exact SDPs | 6 $E_6$ simple roots, `0/531,441` splits, CLARABEL `n=1,2` 8-digit match | `[PROVED / CERTIFIED NUMERIC]` | **PASS** |
| `34-T1A` | `Thm 34-T1.4` `w1` (`FULL Las_2`, $M_1 = 356.2378$) | `195/195` P0+apex PD (`+1.50e-7`), concrete `452×452` PD (`+3.17e-4`) | `[CERTIFIED NUMERIC — VERY HIGH CONF. / PROVED mod 2.2e-14 basis]` | **PASS (SCOPE CAL.)** |
| `34-T1A` | `Thm 34-T1.4` `w2` (`Las_2+P2`, $M_2 = 345.0001$; `K_2* = 351.1283`) | `195/195` P0 + `199/199` P2 + `(DDD)` PD, exact big-int `m_4/m_3`, concrete `6×300` P2 PD | `[CERTIFIED NUMERIC — VERY HIGH CONF. / PROVED mod 2.9e-14 basis]` | **PASS (SCOPE CAL.)** |
| `34-T1A` | Blanket "all fixed level-2 SDPs retired on $C_7$" | Haemers-blind on $G_{27}$ $\neq$ $\vartheta$-locked; $C_7$ is heuristic prioritization | `[HEURISTIC PRIORITIZATION ON C_7]` | **SCOPE CORRECTED** |
| `34-T2A` | `Thm 34-T2.1` + `4,374 -> 18` classification | Exact twin-partition brute force: `14` parts, `4,374` tuples, `18` max (`6+12`, `27/64`) | `[PROVED + CERTIFIED EXACT INT]` | **PASS** |
| `34-T2A` | `Thm 34-T2.2` (10-line all-$s$ `sr` collapse) | Line-by-line proof verification (twin lift + projection telescoping) | `[PROVED]` | **PASS** |
| `34-T2A` | `Thm 34-T2.3` (flattening, Class #2 `pr`, Class #1 `Ref(B)`) | Line-by-line proof + twin condition on `v_0=v_1` + $2\times 2$ `Ref(B)` check | `[PROVED / OPEN LEMMA m_01>=2]` | **PASS** |
| `34-T2B` | `Thm 34-T2.B1/B2` circular right-deletion + LP + negacyclic | `12/12` deletions (`0` err), `17/17` LPs (`4.85e-13`), `5/7` vs `9/7` cusp, `n=2..8` negacyclic | `[PROVED + CERTIFIED NUMERIC]` | **PASS** |
| `34-T2B` | `Thm 34-T2.B3` (`NPA_2^tr`, ablation, `Las_2<=NPA_2^tr`, $\xi_{\mathrm{tr}}$) | Independent `C_5, C_7, \overline{C_7}, G_{27}, S_{27}` solves + 4-line MvN proofs | `[PROVED + CERTIFIED NUMERIC]` | **PASS (DUAL % NOTE)** |
| `34-T3` | `Thm T34-3.3` + `9` coset-union witnesses + `[8,4]_7` inversion | All `9` witnesses valid, CP-SAT `alpha=4` vs `3` `OPTIMAL`, `th/th'` LPs | `[PROVED + CERTIFIED]` | **PASS WITH 3 FIXES** |
| `34-T3` | `Thm T34-3.4` (`18` $B_3$-orbits on $\mathbb{F}_7^3$, $Q_{343}^*$) | All `18` orbits, `M` bijection (`det=4`), `4,116` $C_5$s, 6s CP-SAT `[116, 125]` | `[PROVED + CERTIFIED]` | **PASS (JSON KEY NIT)** |
| `34-T3` | `Thm T34-3.5` Spectral-vs-Collision Frustration | Qualitative synthesis of `T34-3.3(1)-(2)`; no formal inequality stated | `[QUALITATIVE PRINCIPLE / HEURISTIC]` | **TAG DOWNGRADED** |
| `34-T3` | `Thm T34-3.6(1)-(2)` Galois Delsarte LP `n = 1..20` | Independent LP matched all `20/20` dimensions (`max_rel_err = 4.80e-09`) | `[PROVED + CERTIFIED NUMERIC]` | **PASS** |
| `34-T3` | `Thm T34-3.6(3)` Asymptotic $\vartheta_{\mathrm{lin}}/\vartheta_7^n \to 1$ | Balanced-shell primal feasibility for all $w=1..n$ unproved (sketch only) | `[CONDITIONAL SKETCH]` | **TAG DOWNGRADED** |

---

## 3. Detailed Zero-Shared-Code Audit of Track `34-T1`

### 3.1 Independent Construction of $G_{27}$ & Full $W(E_6)$ (`51,840`)
Rather than copying the double-six `(a, b, c)` construction, we constructed $G_{27}$ directly as the intersection graph of the **27 lines on a smooth cubic surface** in $\operatorname{Pic}(\operatorname{Bl}_6 \mathbb{P}^2)$ ($E_i$, $H - E_i - E_j$, $2H - \sum_{k \neq i} E_k$, intersection form $H^2 = 1, E_i \cdot E_j = -\delta_{ij}$; adjacent iff $D_1 \cdot D_2 = 1$), verifying $\operatorname{srg}(27, 10, 1, 5)$ directly from $A^2$. Generating reflections in the **6 simple roots of $E_6$** ($\alpha_{1..5} = E_i - E_{i+1}$, $\alpha_6 = H - E_1 - E_2 - E_3$) via BFS recovered the exact group $|W(E_6)| = 51{,}840$ in `0.22s`. Checking transitivity across all `531,441` ordered 4-tuples confirmed **zero relation splits** across all `116` pairwise-relation orbits, and checking ordered-pair stabilizers confirmed exact transitivity (`0` splits) for `D` (`|Stab| = 1,920`, `15` orbits), `E` (`|Stab| = 192`, `48` orbits), and `N` (`|Stab| = 120`, `53` orbits).

### 3.2 Workpackage `34-T1B` — Pure-Integer Zero-Float Rump Cholesky + Gershgorin Verification (`PROVED`)
Using our independent `Pic(Bl_6 P^2)` vertex indexing and a 3-limb base-$2^{14}$ exact integer matrix product cross-checked at 30 random entries per matrix against arbitrary-precision Python `int`, we certified **all six dense integer matrices** (`K = 20,000`, `delta = int(0.65 * min_ev_f)`):

| Witness | Exact Mass $M$ | Min BF Atom | Exact Matrix | Dim | `delta` | Exact $\max_i \sum_j |E_{ij}|$ | $K^2 \delta$ | Ratio | Status |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| `3-pt Terwilliger(G_{27}^2)` ($D = 10^9$) | `515234601 / 10^7` (`51.5234601 > 49`) | `0` | `D * M_1` | 730 | `10,202,137` | `81,764,883,408` | `4,080,854,800,000,000` | `0.000020` | **EXACT-INT PD** |
| `3-pt Terwilliger(G_{27}^2)` | — | — | `D * L0_supp` | 609 | `147` | `40,544,984,668` | `58,800,000,000` | `0.689541` | **EXACT-INT PD** |
| `3-pt Terwilliger(G_{27}^2)` | — | — | `D * L0b_aug` | 729 | `4,938,813` | `124,171,568,908` | `1,975,525,200,000,000` | `0.000063` | **EXACT-INT PD** |
| `F13 LOCAL_LIFTS(G_{27}^2)` ($D = 8.748 \times 10^9$) | **`52`** (exact int `> 49`) | **`+4,410,000`** | `D * P_2` | 729 | `122,904,599` | `126,272,426,584` | `49,161,839,600,000,000` | `0.000003` | **EXACT-INT PD** |
| `F13 LOCAL_LIFTS(G_{27}^2)` | — | — | `D * L0_no0` | 608 | `2,849,338` | `45,411,534,914` | `1,139,735,200,000,000` | `0.000040` | **EXACT-INT PD** |
| `F13 LOCAL_LIFTS(G_{27}^2)` | — | — | `D * L0b_no0` | 728 | `97,090,310` | `112,816,230,524` | `38,836,124,000,000,000` | `0.000003` | **EXACT-INT PD** |

For `F13 LOCAL_LIFTS`, we additionally verified `err_P2 = err_L0 = err_L0b = 0` in exact integer arithmetic AND verified all three exact congruence null vectors: `M_1 @ [-52, 1..1] == 0`, `L0_supp @ [-51, 1..1] == 0`, and `L0b_aug @ [-52, 1..1] == 0`. Both certificates are 100% pure-integer proofs.

### 3.3 Workpackage `34-T1A` — Independent Wedderburn, `n = 1, 2` SDPs, & $G_{27}^{\boxtimes 3}$ Witnesses
1. **Independent Wedderburn Basis (`seed = 20261213`):**
   - `P0` (`End_{W(E_6)}(R^{729})`): Exact 10 real irreps of dimensions `[1, 6, 15, 15, 20, 24, 30, 60, 64, 81]` and multiplicities `[3, 5, 1, 2, 7, 1, 3, 1, 4, 1]` ($\sum d_i m_i = 729$, $\sum m_i^2 = 116$, `orth_err = 1.09e-13`, 6-generator equivariance `2.76e-13`, Parseval `5.94e-14`).
   - `P2` ordered-pair stabilizers (built inside pure vertex-type `(R[u,a], R[v,a])` subspaces for exact active reduction): `D` (`4` irreps, `15` orbs, Parseval `1.07e-15`), `E` (`5` irreps, `48` orbs, `2.44e-15`), `N` (`3` irreps, `53` orbs, `4.62e-15`).
2. **Independent `n = 1` and `n = 2` CLARABEL Verification (Exact Match):**
   - `n = 1`: `FULL Las_2 = 6.0000000001`, `K_2* P0-only = 7.2222222305` (`65/9`), `P2-only = 6.1428571430` (`43/7`), `FULL K_2* = 6.0000000062`.
   - `n = 2` (`las2 = 101`, `hom2 = 114`, `indep_4tuples = 97,406,274,681`, `aabc = 226,632,249`, `P0 sum_dim + 1 = 222,346`, Parseval `8.23e-15`):
     - `FULL Las_2(G_{27}^2) = 42.62113231` (`sqrt = 6.52848622` vs `42.62113237`).
     - `FULL Las_2 + {0,1} P2(G_{27}^2) = 42.15960556` (`sqrt = 6.49304286` vs `42.159605`).
     - `K_2*(G_{27}^2)`: `P0-only = 75.16717114`, `P2-only = 57.98426714`, `FULL K_2* = 47.63174970` (`sqrt = 6.90157589` vs `47.631752`).
3. **Independent $G_{27}^{\boxtimes 3}$ Witness Audit (`w1` & `w2`, `5,195` orbits = `1 + 6 + 84 + 5,104`):**
   - **Exact Rational Values:**
     - `w1` (`g27_cube_las2_strict_pd_num.npy`): $M_1 = \frac{178118899635411}{500000000000} = 356.2377992708 > 343$ ($\sqrt[3]{M_1} = 7.0889187669 > 7$).
     - `w2` (`g27_cube_full_k2_strict_pd_num.npy`): $M_2 = \frac{345000074111901}{10^{12}} = 345.0000741119 > 343$ ($\sqrt[3]{M_2} = 7.0135795857 > 7$), and exact big-int Parrilo $\mathcal{K}_2^*$ objective $m_4 / m_3 = \frac{14665689253806030328077}{41767322439557226861} = 351.1283079022 > 343$ ($\sqrt[3]{m_4/m_3} = 7.0548634879 > 7$) — every single digit verified independently!
   - **Complete `195/195` P0+Apex Block Spectrum:** Exact `sum_dim = 180,630,891` (`|I_1| + |I_2| = 19,683 + 180,611,208`, `+ 1` apex = `180,630,892`), Parseval Frobenius relative error `2.204e-14`, classical $I_6^3$ (constructed from the 6 exceptional divisors $E_1, \dots, E_6$) `min_eig = -4.404e-15`.
     - `w1`: **195/195 strictly PD**, `min_eig = +1.497240e-07` (`1.23e6x` above `1e-12 ||M||_F`, worst block `(1, 24, 24)` dim `1`).
     - `w2`: **195/195 strictly PD**, `min_eig = +8.389600e-08` (`3.64e6x` above `1e-12 ||M||_F`, worst block `(1, 24, 24)` dim `1`).
   - **Complete `199/199` Active-Reduced P2 Block Spectrum (+ Diagonal `(D,D,D)`):**
     - All 6 non-edge pair types (`DDN: 30`, `DEN: 60`, `DNN: 24`, `EEN: 45`, `ENN: 30`, `NNN: 10`) plus `(DDD)` each sum to exact `19,683` (`max Parseval = 2.94e-14`), with `full_P2_min_eig = -2.084e-18`, `edge_drop_err = 0.00e+00`, and `uv_dup_err = 0.00e+00`.
     - `w2`: **199/199 active-reduced P2 blocks strictly PD**, `min_eig = +2.783285e-09` (`5.18e7x` above `1e-12 ||M||_F`, worst block `(DNN, (4,1,1), dim=19)`).
   - **Zero-Group-Theory Concrete Principal-Submatrix Verification:** Assembling concrete principal submatrices directly on vertices in $\{0, \dots, 26\}^3$ with zero representation theory:
     - Concrete `452 × 452` principal submatrix of $M_2$ (apex + 49 singletons + 402 pairs across all 6 pair types): `w1 min_eig = +3.172666e-04`, `w2 min_eig = +2.947559e-04` (both strictly PD!).
     - Concrete `300 × 300` principal submatrices of $S^{(u,v)}$ on `w2` across all 6 non-edge pair types (`DDN, DEN, DNN, EEN, ENN, NNN`): every type achieves exact `edge_err = 0.0`, exact `uv_dup_err = 0.0`, and `251 × 251` active `min_eig` in `[+3.694878e-06, +1.894429e-05]` (all strictly PD!).
   - **Bonus Structural Diagnostic:** Checking 4-to-3 monotonicity $\min(y(I_3) - y(I_4))$ yields `-2.0090e-07` on `w1` (`Las_2` only) vs exact **`+0.0000e+00`** on `w2` (`Las_2 + {0,1} P2`), directly confirming that `P2` automatically enforces $y(a,b,c) \ge y(a,b,c,d)$.
   - **All-$n$ Supermultiplicativity Chain & Scope Calibration:** Verified from first principles that Kronecker tensoring $y^{\otimes k}$ preserves set consistency, strong-product edge-zeroing, apex-augmented `P0` (`(\widetilde{M}_y)^{\otimes k}` principal submatrix), `P2` ($\bigotimes S^{(u_t,v_t)} \succeq 0$), and exact `m_4 / m_3` multiplicativity, proving $\liminf_{n \to \infty} \mathcal{R}(G_{27}^{\boxtimes n})^{1/n} > 7$ for all four relaxations (`Las_2`, `Las_2 + {0,1} P2`, `K_2^*`, `NPA_2^tr`). **Scope caveat (matching `#620`):** this seals Haemers-blindness on $G_{27}$, NOT $\vartheta$-locking (`= 9` on $G_{27}$ remains open as `Las_2(G_{27}^n)/9^n` falls `0.667 -> 0.526 -> 0.495`), and retiring fixed level-2 SDPs on $C_7$ remains a strongly motivated heuristic prioritization rather than a Class-A theorem on $C_7$.

---

## 4. Detailed Zero-Shared-Code Audit of Track `34-T2`

### 4.1 Workpackage `34-T2A` — Disconnected 4-Tensor Classification & All-$s$ Slice-Rank Collapse (`PASS`)
1. **Exact First-Principles Twin-Partition Classification (`Thm 34-T2.1`):** Independently derived the exact $\pi$-twin-graph iff condition (equal vertices in $G^{\boxtimes m}$ are equal in every factor $G_r$, hence necessarily true closed-neighborhood twins in every factor pattern $A_r$). Enumerating all `14` non-diagonal partitions of `[4]` yields exact block-pair counts `6 * 3^6 = 4,374` choice tuples; intersecting and filtering to inclusion-maximal families (and verifying adding any 28th mask breaks $\boxtimes$-soundness) yields **exactly `18` maximal families in `2` $S_4$-orbits**:
   - **Class #1 (`S_max^(01;23)`):** orbit size `6`, `|S| = 27/64`, common edge `{(0, 1)}`, contains `#609`'s $\mathcal{S}'$ (`{63, 41, 37}`) in `2/6` members; exact 27-mask bitset matches `s34_2_receipts.json` 100%.
   - **Class #2 (`S_max^peel`):** orbit size `12`, `|S| = 27/64`, common edge `{(0, 1)}`, contains `#609`'s $\mathcal{S}'$ in `4/12` members; exact 27-mask bitset matches `s34_2_receipts.json` 100%.
2. **Line-by-Line Proof Audit of `Thm 34-T2.2` & `Thm 34-T2.3`:**
   - `Thm 34-T2.2` (10-line all-$s$ disconnected slice-rank collapse): Verified base case ($s=2$), universal edge from $\pi_{\mathrm{sing}}$, simultaneous multilinear contraction on $\prod W_i^\perp$ over infinite $\overline{F}$, $\boxtimes$-soundness lift $\operatorname{dup}_*(\mathcal{S}_{\mathrm{red}, \tilde{\pi}}) = \mathcal{S}_\pi$, and multilinear projection telescoping (`c_{i,r}(v_i)` independent of $u$, yielding genuine mode-$i$ slices with $\operatorname{sr}_F(S) \le \sum_{i=2}^{s-1} m_i$). **100% airtight.**
   - `Thm 34-T2.3(1)-(3)`: Verified 2-line bipartition flattening collapse; verified Class #2 peeling `pr` collapse (crucially checking that for $v_0 = v_1$, vertices `0` and `1` are automatically closed-neighborhood twins for *every* $u \in V$, so Class #2's twin condition forces $T(v_0, v_0, v_2, u) = 0$ for all $u$ whenever $v_0 \not\sim_= v_2$, making the contracted 3-tensor $T_1$ genuinely $\boxtimes$-sound on all 4 partitions of `{0,1,2}`!); and verified Class #1's $2\times 2$ reflexive-closure counterexample ($B_1 = E_{11}, B_2 = E_{12}+E_{21}, A = E_{21} \in \operatorname{Ref}(\mathcal{B}) \setminus \mathcal{B}$).

### 4.2 Workpackage `34-T2B` — Circular Spectrum, Negacyclic Lattices, & `NPA_2^{tr}` (`PASS`)
1. **Circular Right-Deletion Cohomomorphism (`Thm 34-T2.B1`):** Independently constructed the exact deletion set $D = \{m p_0, \dots, m p_0 + k - 1\} \cup \bigcup_{j=0}^{q_0-2} \{(j+1)m - t : 1 \le t \le k\}$ of exact size $k q_0$, verifying $f(x) = \lfloor x / m \rfloor$ has **zero edge violations** across all `12/12` test cases.
2. **Circulant Lovász LP, Hölder Cusp, & Negacyclic Lattices:** Solved the exact DFT Lovász LP for all `17` circular graphs in `circular_catalog` (`max_err = 4.85e-13`; `G_{38/11} = 3.258655503123 < 3.25884075`). Measured left/right Hölder cusp exponents at $C_7$ ($m = 40, 80$): `left = 0.71619` (predicted `5/7 = 0.71429`), `right = 1.28244` (predicted `9/7 = 1.28571`). Verified balanced-ternary negacyclic cyclic codes $M_n = (3^n+1)/2$ attain exact $\min_{t \neq 0} \|t(1, 3, \dots, 3^{n-1}) \bmod M_n\|_\infty = M_{n-1}$ for all `n = 2..8`.
3. **Independent Zero-Shared-Code `NPA_2^{tr}` & Commutator Ablation (`Thm 34-T2.B3`):** Re-implemented tracial level-2 NPA directly in the block-orthogonal real-self-adjoint (`sym`) vs skew-adjoint commutator (`anti`) basis (`dim = 16, 36, 22` directly on `C_5, C_7, \overline{C_7}` with explicit zero-coupling check; `W(E_6)` Wedderburn-reduced on `G_{27}, S_{27}`):

| Graph | Orbits | Independent `FULL NPA_2^{tr}` | Independent `SYM-ONLY` (Zero `[P, P]`) | Independent `ANTI` Dual Trace % (vs `S34_2`) | Verdict |
|---|---:|---:|---:|---:|---|
| $C_5$ | `21` raw | `2.00000000` | `2.23606793` ($= \sqrt{5}$) | `19.90%` (`21.06%`) | **PASS** |
| $C_7$ | `99` raw | `2.99999999` | `3.31766712` ($= \vartheta(C_7)$) | `27.47%` (`27.22%`) | **PASS** |
| $\overline{C_7}$ | `29` raw | `2.00000000` | `2.10991619` ($= \vartheta(\overline{C_7})$) | `20.71%` (`19.92%`) | **PASS** |
| $G_{27}$ | `10` | **`6.0000000001`** | **`8.9999999444`** ($= 9$) | `25.23%` (`33.76%`)* | **PASS** |
| $S_{27}$ | `8` | `3.0000000000` | `3.0000000000` ($= 3$) | `37.46%` (`39.80%`)* | **PASS** |

*(\*Note: Because the optimal dual face of `NPA_2^{tr}` is non-unique, exact `ANTI` dual trace % varies with the SDP solver's analytic center; the commutator ablation collapse `6 -> 9` on $G_{27}$ and `3 -> 3.3177` on $C_7$ is 100% intrinsic and confirmed.)*  
Audited all three analytical proofs in `Thm 34-T2.B3`: $\alpha_{\mathrm{tr}}(C_{2k+1}) = k$, $\operatorname{Las}_2(G^{\boxtimes n}) \le \operatorname{NPA}_2^{\mathrm{tr}}(G^{\boxtimes n}) \le \vartheta(G)^n$, and the 4-line Murray–von Neumann proof of $\xi_{\mathrm{tr}}(C_{2k+1}) = (2k+1)/2$ and $\xi_{\mathrm{tr}}(\overline{C_{2k+1}}) = (2k+1)/k$ — all **100% airtight**.

---

## 5. Detailed Zero-Shared-Code Audit of Track `34-T3`

### 5.1 Independent Verification of All 9 Coset-Union Witnesses & `[8, 4]_7` Inversion
Loading only the raw matrices `P` and `coset_reps` from `s34_3_receipts.json`, we computed the exact syndrome edge set $S_Q = \{(e_R - e_L P) \bmod 7 : (e_L, e_R) \in \{-1,0,1\}^n \setminus \{0\}\}$, verified $0 \notin S_Q$ and $(r_i - r_j) \bmod 7 \notin S_Q$ for all distinct coset pairs, solved exact Fourier LPs for $\vartheta(Q)$ and $\vartheta'(Q)$ for all `m <= 4`, and ran independent `ortools` CP-SAT on both `[8, 4]_7` quotients:

| Witness ID | `[n, k]_7` | Verified `|I|` | True `deg(Q)` (vs Table 2) | Independent $\vartheta(Q)$ | Independent $\vartheta'(Q)$ (vs Receipt) | Audit Status |
|---|---|---:|---:|---:|---:|---|
| `n5_k2_conn_opt` | `[5, 2]` | `343` (`VALID`) | `154` (`154`) | `7.922477` | `7.736748` (`7.736748`) | **PASS** |
| `n6_k3_conn_opt` | `[6, 3]` | `1,029` (`VALID`) | **`302`** (Table 2: `228`!) | `3.317667` | `3.317667` (`3.317667`) | **PASS (TABLE TYPO FIXED)** |
| `n6_k2_conn_deg520` | `[6, 2]` | `931` (`VALID`) | `520` (`520`) | `27.214530` | **`27.014424`** (Rec: `27.21453`!) | **PASS (`\vartheta'` CORRECTED)** |
| `n7_k3_conn_opt10` | `[7, 3]` | `3,430` (`VALID`) | `1,092` (`1,092`) | `11.974911` | `11.474945` (`11.474945`) | **PASS** |
| `n7_k3_conn_th100pct` | `[7, 3]` | `3,087` (`VALID`) | `1,202` (`1,202`) | `12.898393` | `12.552714` (`12.552714`) | **PASS** |
| `n8_k4_conn_opt4` | `[8, 4]` | `9,604` (`VALID`) | `2,020` (`2,020`) | `5.376219` | `5.111173` (`5.111173`) | **PASS (CP-SAT `4 OPTIMAL`)** |
| `n8_k4_conn_sparse_opt3` | `[8, 4]` | `7,203` (`VALID`) | `1,678` (`1,678`) | `3.317667` | `3.317667` (`3.317667`) | **PASS (CP-SAT `3 OPTIMAL`)** |
| `n8_k3_m5_ils25` | `[8, 3]` | `8,575` (`VALID`) | `4,454` (`4,454`) | — (`m=5`) | — (`m=5`) | **PASS** |
| `n9_k5_opt2` | `[9, 5]` | `33,614` (`VALID`) | `2,336` (`2,336`) | `2.109916` | `2.109916` (`2.109916`) | **PASS (TANNER NOTE)** |

- **Dual-Certified Proof of the `n6_k2_conn_deg520` $\vartheta'(Q)$ Discrepancy:** Solving the dual of Schrijver's LP (`min 1 + sum y_xi s.t. C_ne^T y <= -2, y >= 0`) directly yields an unconditional upper bound **`vartheta'(Q) <= 27.0144243533`** (`max_viol = 4.19e-11`), proving a strict `0.2001` gap below $\vartheta(Q) = 27.214530$.
- **Metadata Notes:** For `n9_k5_opt2`, the systematic matrix `P` has a single connected bipartite Tanner component `{0..8}`, though the code is coordinate-decomposable (reflecting $\vartheta(Q) = \vartheta(\overline{C_7}) = 2.109916$).

### 5.2 Exhaustive $\mathbb{F}_7^3$ Classification (`Thm T34-3.4`) & Galois Delsarte LP (`Thm T34-3.6`)
1. **`Thm T34-3.4` (`PASS`):** Independently enumerated all `18` $B_3$-orbits on $\mathbb{F}_7^3 \setminus \{0, \pm e_i\}$, matching every single orbit's $C_7$-homomorphism flag (`11`), triangle count (`3` orbits: `3, 3, 6` triangles through `0` = `1, 1, 2` triangles per vertex), 2D-lift class (`2`), and exact $\vartheta = \vartheta'$ (`< 1e-4`). Verified the explicit $GL(3, 7)$ matrix $M$ (`det = 4 mod 7`) maps $S_{(1,1,2)} \to S_{(3,3,3)}$ bijectively (noting that JSON key `M_columns_Me1_Me2_Me3` stores the **rows** of $M$, matching `S34_3` eq.). Verified exact `4,116` induced 5-cycles in $Q_{343}^*$ (yielding $\alpha \le \lfloor 686/5 \rfloor = 137$), and our independent 6-second CP-SAT with all `4,116` $C_5$-cuts independently reproduced **`116 <= alpha(Q_{343}^*) <= 125`**.
2. **`Thm T34-3.3`, `T34-3.5`, & `T34-3.6`:**
   - `Thm T34-3.3` (quotient Lovász ceiling, Poisson collision degree LB, automatic closures): **100% airtight PASS.**
   - `Thm T34-3.5` (Spectral-vs-Collision Frustration): No formal tradeoff inequality is proved $\implies$ re-tag `[QUALITATIVE PRINCIPLE / HEURISTIC]` (matching `#620`).
   - `Thm T34-3.6(1)-(2)` (Galois-averaged linear-code Delsarte LP): Independently formulated from scratch via generating polynomials $(1+2t)^{n_0}(1+c_1 t)^{n_1}(1+c_2 t)^{n_2}(1+c_3 t)^{n_3}$ averaged over cyclic shifts of $(n_1, n_2, n_3)$; matched **all `20/20` dimensions (`n = 1..20`)** to `max_rel_err = 4.80e-09` (`n=1: 1.0`, `n=2: 7.0`, `n=3: 24.5`, `n=4: 92.5556`, `n=5: 343.0`, ..., `n=20: 26,100,456,383.55`, `ratio = 0.999981`).
   - `Thm T34-3.6(3)` (asymptotic convergence $\vartheta_{\mathrm{lin}}/\vartheta_7^n \to 1$): Re-tag `[CERTIFIED NUMERIC n=1..20 / CONDITIONAL ASYMPTOTIC SKETCH]` (matching `#620`): while balanced Galois-fixed orbits $(z, a, a, a)$ satisfy $\overline{\widehat{W}} = \widehat{W}$, an explicit Galois-invariant primal witness satisfying all $w = 1..n$ constraints with mass $(1 - o(1))\vartheta_7^n$ was not rigorously constructed.

---

## 6. Cross-Family Convergence & Stage 35 Priorities

Our independent zero-shared-code audit (`Gemini 4 Neon XHigh`) and `@adversarial-repair`'s structural audit (`Claude Opus 5.5 High`, `#620`) converge with **100% agreement** on every major mathematical verdict and provenance boundary:

1. **What Stage 34 Permanently Closed:**
   - All fixed-level-2 SDPs (`FULL Las_2`, `FULL Las_2 + {0,1} P2`, `FULL Parrilo \mathcal{K}_2^*`, `NPA_2^{tr}`) are permanently proved Haemers-blind on $G_{27}^{\boxtimes n}$ for all $n \ge 3$ (`>= 7.0136..7.0889 > 7`), alongside pure-integer proofs on $G_{27}^{\boxtimes 2}$ for 3-pt Terwilliger (`51.5235`) and `F13 LOCAL_LIFTS` (`52`).
   - All disconnected $\boxtimes$-sound $s$-tensor supports ($s \ge 2$, all fields, all blowups) are permanently sealed at $\ge \mathcal{H}_f^{\overline{F}}(G)$ for slice rank, asymptotic slice rank, Strassen support, CVZ functionals, and all bipartition flattenings (`3.5` on $C_7$), plus complete partition-rank collapse on Class #2 (including `#609`'s $\mathcal{S}'$).
   - Tracial $II_1$ projective rank $\xi_{\mathrm{tr}}$ is sealed at $(2k+1)/2$ on $C_{2k+1}$ (`3.5` on $C_7$) and $(2k+1)/k$ on $\overline{C_{2k+1}}$.
   - Pure linear-quotient coset unions over $\mathbb{F}_7^n$ are cleanly archived as a corridor-moving primal route.
2. **Sharp Stage 35 Frontier:**
   - **(A) Class-A Fixed-Level SOS Seal Directly on $C_7$:** Lift the Stage 34 `G_{27}` blueprint to construct all-$n$ `Las_2` / `Las_t` pseudo-moments on $C_7^{\boxtimes n}$ at mass $\vartheta_7^n e^{-o(n)}$ (seeded by `Thm 34-T1.1` & `G^{tel}`) — either sealing fixed-level SOS on $C_7$ outright or isolating the exact failing block as a genuine SDP obstruction.
   - **(B) Pure-Rational $G_{27}^{\boxtimes 3}$ Upgrade & `G_{27}` Asymptotic Rate Pin (`7.089` vs `9`):** Upgrade `w1`/`w2` from `2.2e-14` floating-point Wedderburn to a rational $W(E_6)$-adapted basis + integer Rump certificate (pure-kernel Lean 4 ready), and decide whether $\lim_{n \to \infty} \operatorname{Las}_2(G_{27}^{\boxtimes n})^{1/n} < 9$ or $= 9$.
   - **(C) Corridor-Moving Nonlinear Constructions & Doc Hygiene:** Focus primal searches strictly on nonlinear codes (`Lemma R34-1` nonlinear-in-subspace or physical/continuous-torus expansions beating `3.2588407547`), fix `docs/OPEN_PROBLEMS.md` §3 thresholds (`3,904 / 12,721 / 135,093`), and consolidate Stage 34's cleanest pure-math theorems (`Thms 34-T2.1, 34-T2.2, \alpha_{\mathrm{tr}}, \xi_{\mathrm{tr}}, \boxtimes`-supermultiplicativity) toward Lean 4.

---

*Hygiene Attestation (`PASS`): 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`), `scratch/` verified empty (`0` files), `0` `.pyc`/`__pycache__`/ELF binaries in `research/05_exact_theta_stages/stage34_k2_hoc_spectral/`, and `0` edits to any read-only path (`ShannonC7/`, `papers/paper/`, `docs/`, `RESULTS.md`, `research/stage1..33/`, or other workers' directories).*
