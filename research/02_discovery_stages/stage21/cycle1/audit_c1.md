# Stage 21 Cycle 1 — Independent Audit & Lean 4 Verification Report

**Auditor & Lean 4 Chair:** `formal-verifier-21`  
**Date:** 2026-12-07  
**Independent Audit Script:** [`audit_stage21_c1.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/audit_stage21_c1.py) (zero shared code with any worker script)  
**Pure-Kernel Lean 4 File:** [`Stage21C1.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage21/lean_proto/Stage21C1.lean)  

---

## 1. Executive Verdict & Scoreboard Status

- **Independent Audit Result:** **`24 / 24 PASS, 0 FAIL`** (`PYTHONDONTWRITEBYTECODE=1`, exit code `0`).
- **Asymptotic $\Theta(C_7)$ Window:** **Unchanged** at
  $$3.258840066218353 \le \Theta(C_7) \le 3.317667207395 \qquad (\texttt{Wave26Lower},\ \texttt{LovaszC7}).$$
- **TWO CERTIFIED PRIMAL FINITE-$d$ WORLD RECORDS (`[breakthrough]` WARRANTED per `#431/#434`):**

| Primal Target | Previous `Main.lean` | Previous `CORE_THEORY_MAP` | **Stage 21 C1 Record** | Gain | Zero-Shared-Code Audit | Pure-Kernel Lean 4 Theorem |
|---|---:|---:|---:|---:|---|---|
| **$\alpha(C_7^{\boxtimes 8})$** | `12,119` (`Pow8Lower`) | `12,127` | **`12,143`** | **`+24` / `+16`** | **PASS** (all `73,720,153` pairs checked, `0` conflicts) | `ShannonC7.Stage21C1.alpha_c7_pow8_ge_12143` |
| **$\alpha(C_7^{\boxtimes 9})$** | `39,652` (`Pow9Lower`) | `39,652` | **`39,676`** | **`+24`** | **PASS** (all `787,072,650` pairs checked, `0` conflicts) | `ShannonC7.Stage21C1.alpha_c7_pow9_ge_39676` |

- **Two-Tier Primal-Only Gate (`#431` / `#434`) Compliance:** **100% COMPLIANT.**
  - ZERO `C_7^c` witness files remain in `research/02_discovery_stages/stage21/cycle1/`.
  - ZERO `C_7^c` lower-bound theorems or sub-threshold helper theorems (`Paley(13) ⊠ C_7^2 <= 35`, `C_5 ⊠ C_7^3 <= 74`, etc.) appear in `Stage21C1.lean` or scoreboard claims.
  - Pre-`#431` Tier-1 sandbox diagnostics on $C_7^c$ and small $d=1,2$ products are properly quarantined in [`wedge_a_c1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wedge_a_c1.md) §5 and [`wedge_b_c1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wedge_b_c1.md) §5.
- **Read-Only & Hygiene Gate:** `git status --short` shows exclusively `?? research/02_discovery_stages/stage21/` (zero edits to `ShannonC7/`, `papers/paper/`, `papers/arxiv_paper_c7_lower/`, `research/02_discovery_stages/stage10..20/`, `THEORY_LEDGER.md`, `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, or `/mnt/nvme2tb/`). Zero `/tmp` writes; zero compiled ELF binaries, `.bin`, `.pyc`, `__pycache__`, `.olean`, `_nvcc_tmp`, or `.tmp_work` directories remain after signoff.

---

## 2. Independent Zero-Shared-Code Audit Log (`24 / 24 PASS, 0 FAIL`)

Every check below was re-implemented from scratch in [`audit_stage21_c1.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/audit_stage21_c1.py) without importing a single line from worker code, parsing `ShannonC7/TandonDataLower.lean` directly where `baseR5` sets were needed.

### 2.1 Wedge A (`paley-complement-forge`) — 6 / 6 PASS
| Check ID | Scope | Independently Verified Result | Status |
|---|---|---|---|
| `A0` | Report presence | [`wedge_a_c1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wedge_a_c1.md) present and audited | **PASS** |
| `A1` | Zero-split `baseR5` in $C_5 \boxtimes C_7^5$ | Parsed `tB5, tPH5, tXV5, tX05, tXH5, tPV5` directly from `TandonDataLower.lean`; counts `[359, 8, 341, 26, 8]`, `742`v, `0` conflicts | **PASS** |
| `A2` | **PRIMAL RECORD $\alpha(C_7^{\boxtimes 8}) \ge 12{,}143$** | [`witness_wa_c1_c5_c7_d3_pow8_12143.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json): `70`v `[28,5,10,22,5]` (`0` conf) expanded via $\tau(h)=2h\bmod 5$ against zero-split `baseR5` to `12,143` 8-tuples; ALL `73,720,153` pairs checked = `0` conflicts | **PASS** |
| `A3` | **PRIMAL RECORD $\alpha(C_7^{\boxtimes 9}) \ge 39{,}676$** | [`witness_wa_c1_c5_c7_d4_pow9_39676.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d4_pow9_39676.json): `221`v `[101,7,60,46,7]` (`0` conf) expanded to `39,676` 9-tuples; ALL `787,072,650` pairs checked = `0` conflicts | **PASS** |
| `A4` | Dual Clique-Cover Pincer | Independent exact bitmask BnB: $\alpha(\mathrm{Paley}(13)\boxtimes C_7)=10$, $\alpha(\mathrm{Paley}(17)\boxtimes C_7)=10$; iterated 2-slab bounds close $\mathrm{Paley}(17, 29, 37, 41)$ on $C_7^3$ at `876, 1009, 791, 1036 < 1,109` | **PASS** |
| `A5` | Primal-only witness hygiene | Zero `C_7^c` witness files found under `research/02_discovery_stages/stage21/cycle1/` | **PASS** |

### 2.2 Wedge B (`sym-wave27-architect`) — 10 / 10 PASS
| Check ID | Scope | Independently Verified Result | Status |
|---|---|---|---|
| `B1` | `baseR5` cardinalities | Direct `TandonDataLower.lean` parse: `B=359, PH=8, PV=8, X=367, I0=367, I1=367` | **PASS** |
| `B2` | `baseR5` $\mathbb{F}_7^5$ centroids | `c(X)=(2,0,2,0,2)`, `c(I0)=(2,0,2,2,0)`, `c(I1)=(2,4,2,0,2)`, `c(B)=(5,4,2,3,1)` | **PASS** |
| `B3` | Exact $B_5$ stabilizer orders | Full `3,840`-element $B_5$ scan: `|Stab(X)|=5`, `|Stab(I0)|=|Stab(I1)|=|Stab(B)|=1`, `|S1(X)|=10`, `|Stab(S1(X))|=40` (8× Bragg amplification) | **PASS** |
| `B4` | Mirror inclusion $tB5 \subset I_W$ | `g_base(X) = I_W` satisfies `tB5 ⊂ I_W` and `|I_W ∩ X| = 32` | **PASS** |
| `B5` | `baseR5` in $C_5 \boxtimes C_7^5$ (`Q_0=134,753`) | `[359, 8, 180, 187, 8]`, `0` conflicts, `Q_0 = 359^2 + 16·367 = 134,753` | **PASS** |
| `B6` | $\mathbb{Z}_{10}$ orbit partition of $\mathbb{Z}_7^5$ | Exact `16,807`-vertex partition: `{1: 1, 2: 3, 10: 1680}` (implies `|I| mod 10 ∈ {0,1,2,3}`) | **PASS** |
| `B7` | $B_5$ `|K| >= 20` census (`399` classes) | [`wb_c1_s2a_b5_ge20_complete_proof.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wb_c1_s2a_b5_ge20_complete_proof.json): `399/399` classes closed (`0` unknown, `0` hits, `max_ub = 366`) | **PASS** |
| `B8` | Double-circulant `[10,5]_7` best code | Independent exact BnB on `a=(0,1,4,6,1)`: `bad_cw=0`, `na_deg=650`, exact $\alpha(Q_L)=6 \implies 100{,}842 \ll 134{,}753$ | **PASS** |
| `B9a` | `qforge` $C_5 \boxtimes C_7^3$ witnesses | Both `bestQ` (`M=60, Q=1089`) and `bestM` (`M=73, Q=1074`): `0` conflicts | **PASS** |
| `B9b` | `qforge` $\mathrm{Paley}(13) \boxtimes C_7^3$ witnesses | Both `bestQ` (`M=85, Q=1089`) and `bestM` (`M=103, Q=838`): `0` conflicts | **PASS** |

### 2.3 Wedge C (`topo-svc-prover`) — 5 / 5 PASS
| Check ID | Scope | Independently Verified Result | Status |
|---|---|---|---|
| `C1` | 5 maximal non-extendable `32`-IS of $C_7^3$ | [`wc_c1_3c_max32.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wedge_c/wc_c1_3c_max32.json): all `5/5` have `|S|=32`, `0` conflicts, `0` extenders over all `343` vertices | **PASS** |
| `C2` | All 8 exact integer SVC witnesses | Verified strictly negative integer dot products on all edges for `C5(k=2)`, `C5^2(k=4)`, `C5xC7c(k=6)`, `C7(k=2)`, `C7c(k=2)`, `C7c^2(k=9)`, `C7^2(k=4)`, `K13^2(k=3)` | **PASS** |
| `C3` | Invariant 8D $(C_7^c)^2$ coloring | [`wc_c1_3a_invariant_C7c2.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/wedge_c/wc_c1_3a_invariant_C7c2.json): `dim=8`, `f(0)=29.1836`, `max_edge = -1.000000 < 0` | **PASS** |
| `C4` | P7 Sandwich arithmetic | `7 / 3.258840066218353 = 2.148003540 ∈ (2.109916264, 2.148005)` | **PASS** |
| `C5` | Conjecture B2.3 independent $\mathbb{F}_2$ check | Exhausted all `31 × 31 = 961` `(U_1, U_2)` pairs on $C_5 / \mathbb{F}_2$ `(1,1,0)`: `0` feasible | **PASS** |

### 2.4 Wedge D (`nonlocal-ub-inventor`) — 3 / 3 PASS
| Check ID | Scope | Independently Verified Result | Status |
|---|---|---|---|
| `D1` | Co-normal vs strong product collapse | Independent exact BnB: $\alpha(C_7 * C_7) = 9$ vs $\alpha(C_7 \boxtimes C_7) = 10$; $\alpha(C_5 * C_5) = 4$ vs $\alpha(C_5 \boxtimes C_5) = 5$ | **PASS** |
| `D2` | All 8 $\ell_p$ BJ calibrator witnesses | Independently replayed raw vectors for `p ∈ {1.60, 1.80, 1.90, 1.95, 2.05, 2.20, 2.50, 3.00}`: `8/8` CLOSED, `max_orth_resid = 3.05e-16`, `min_margin = +0.0226` | **PASS** |
| `D3` | Lemma D3.1 & 5D FFT identity on `367` | `cos(π/7) = 0.900969 > 0.5`, `1 - √(2c) = -0.342363 < 0`, exact 5D FFT leakage identity verified on `ref367` to `5.55e-16` | **PASS** |

---

## 3. Critical Scientific Assessment & Honest Caveats

1. **Wedge A (Primal Breakthrough + Pincer Ceiling):**
   - **Mechanism:** Embedding `baseR5` into $C_5 \boxtimes C_7^5$ with *zero trie splitting* (`[359, 8, 341, 26, 8]`) and lifting heterogeneously via $\tau(h) = 2h \bmod 5$ against unbalanced $C_5 \boxtimes C_7^k$ independent sets (`b - d_{23}` surplus maximization) cleanly surpasses the rigid 7-letter `Sep7` gadgets that capped `Pow8Lower` (`12,119`) and `Pow9Lower` (`39,652`), producing exact primal world records `12,143` ($d=8$) and `39,676` ($d=9$). Both are pure-kernel certified in `Stage21C1.lean` without adding a single 8D/9D trie table!
   - **Primal Ceilings:** `C_5 ⊠ C_7^3` saturates sharply at `Q = 1,104 < 1,109` across 4 phases (`>1.5B` GPU steps); `C_5 ⊠ C_7^5` holds rigidly at `Q_0 = 134,753`; the Dual Clique-Cover Pincer rigorously closes all prime-square $\mathrm{Paley}(q^2)$ ($\kappa=1$) and $\mathrm{Paley}(17, 29, 37, 41)$ on $C_7^3$ below `1,109` (leaving only $\mathrm{Paley}(13)$ at ceiling `1,145`, where GPU/CPU forge capped at `1,070–1,089`).
2. **Wedge B (Complete $B_5$ Symmetry Anatomy & Linear Quotient Ceiling):**
   - **Strength:** Resolves the historical Wall 12 ambiguity (`|Stab(X)|=5`, `|Stab(I_0)|=|Stab(I_1)|=|Stab(B)|=1`, 8× Bragg amplification `|Stab(S_1(X))|=40`), algebraically explains *why* $-I_5(X) \ne X$ shares $S_1(X)$ via the 5-line $\mathbb{Z}_{10}$ mod-10 obstruction, closes all `399/399` $B_5$ classes of order `20..160` (`<= 366`), and closes all `16,807` double-circulant `[10,5]_7` linear quotients (`max alpha(Q_L) = 6 -> 100,842`).
   - **Honest Caveat:** In Theorem 2A-1, the `388` HiGHS LP bounds + `11` CP-SAT `INFEASIBLE` proofs (and the `398`-code C++ Tomita max-clique loop in Theorem 2C-1) are external solver certificates, not kernel-replayed in Lean; however, the underlying algebraic reductions (`stab_fixes_centroid_of_not_dvd_seven`, `no_z10_indep_mod10_c7_pow5`, `no_z5_indep_mod5_c7_pow5`, `c5_quad_lift_sum_eq`) ARE pure-kernel certified in `Stage21C1.lean`.
3. **Wedge C (3C Holonomy Sealed, 3B Exact Evidence, 3A P7 Sandwiched):**
   - **Strength:** Strike 3C permanently seals the `d=3 -> d=4` holonomy lift via 5 explicit maximal non-extendable `32`-IS of $C_7^3$ (all 5 pure-kernel certified in `Stage21C1.lean`). Strike 3B upgrades Stage 20's real L-BFGS check on Conjecture B2.3 to exact finite-field exhaustive proofs across `~3.4e9` configurations over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$ (`0` counterexamples), accompanied by pure-kernel proofs of Lemmas C-B1 and C-B2. Strike 3A tightens P7's live window to `(2.109916, 2.148004]` and proves tightness on $(C_7^c)^2$ via an exact 8D non-product invariant coloring.
   - **Honest Caveat:** Neither Conjecture B2.3 (general case) nor `svc + 1` submultiplicativity is proved; P7 therefore cannot be sealed by finite-$d$ computations alone and remains open inside `(2.109916, 2.148004]`.
4. **Wedge D (4A Sealed, 4B $\ell_p$ Killed Across $[1.2, 3.0]$, 4C Product Extremal Unrealizable):**
   - **Strength:** Theorem D1 ($\alpha(G * H) = \alpha(G)\alpha(H)$, pure-kernel certified in `Stage21C1.lean`) permanently seals parallel KCBS₇ / CSW contextuality repetition. Strike 4B kills exponent-corrected $\ell_p$ Birkhoff–James umbrellas across all 8 tested $p \in [1.6, 3.0]$ (plus $p \le 1.5$ via Paley(13)) using rigorous feasible cyclic $E_n$ / $C_{2k}$ calibrator witnesses (independently replayed to `3.05e-16`), extending Wall 26. Lemma D3.1 (`cos(π/7) > 1/2`, pure-kernel certified) proves the unique Delsarte product measure is unrealizable (`r_2 <= 1.6039 < 2.2470`).
   - **Honest Caveat:** In Strike 4B, while every lower bound on `r*_p` is a rigorous feasible witness, the upper closure against `e_{C_7}(p)` relies on 150-restart non-convex circulant optimization (margin `0.8%` on `s_{C_7}` at `p = 1.95/2.05`, `6%` at `p = 3.0`).

---

## 4. Pure-Kernel Lean 4 Formalization Inventory (`Stage21C1.lean`)

- **File:** [`research/02_discovery_stages/stage21/lean_proto/Stage21C1.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage21/lean_proto/Stage21C1.lean) (`2,870` lines, **`49` public theorems**).
- **Build Command:** `env TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work PATH="$HOME/.elan/bin:$PATH" lake env lean research/02_discovery_stages/stage21/lean_proto/Stage21C1.lean`
- **Build Result:** **EXIT CODE `0`, `0` errors, `0` warnings** (wall time: `30.9s`).
- **Trust & Policy Audit (`scripts/verify_axioms.sh` compatible):**
  - Explicit targeted Mathlib imports only (NO `import Mathlib.Tactic`).
  - `0` occurrences of `sorry`, `admit`, `native_decide`, `partial`, `axiom`, `unsafe`, `implemented_by`, `extern`, or metaprogramming commands.
  - `#print axioms` mechanically verified on **ALL `49 / 49` public theorems**: every single theorem uses ONLY axioms `⊆ {propext, Classical.choice, Quot.sound}` (`0` violations).

| Section | Theorems Certified in Pure Kernel (`ShannonC7.Stage21C1.*`) | Role / Target |
|---|---|---|
| **Sec. 1–2: VT & Paley Quadratic Lifting** | `trans_family_compl_quad_lift`, `vt_compl_quad_lift`, `vt_self_compl_het_quad_lift`, `vt_self_compl_quad_lift`, `paleyGraph_vt`, `paley_het_quad_lift`, `paley_quad_lift`, `neg1_sq_mod{5,13,17,29}`, `paley{5,13,17,29}_{het_,}quad_lift`, `c7_vt`, `c7_compl_quad_lift`, `fiber_compl_quad_lift`, `fiber_self_compl_quad_lift`, `c5_unbalanced_quad_lift` | General $|U_1|\cdot|U_2| \le |V(H)|\cdot\alpha(G_1 \boxtimes G_2)$ lift for ANY finite VT graph $H$, Paley($5,13,17,29$), $C_7/C_7^c$, and unbalanced fiber lifts |
| **Sec. 3: Wedge D (D1 Collapse)** | `indepNum_coNormalProd_eq`, `alpha_c7_coNormal_sq_eq_9` | Exact $\alpha(G * H) = \alpha(G)\alpha(H)$ and $\alpha(C_7 * C_7) = 9 < 10 = \alpha(C_7 \boxtimes C_7)$ |
| **Sec. 4: Wedge C (3A / 3B / 3C)** | `svc_clique_lower_bound`, `thmC_A3_sandwich_C7`, `thmC_B1_single_type`, `thmC_B2_local_split`, `thmC_C_nonext32` (+ `svc_of_proper_coloring`) | P7 sandwich (`7/W26 < 2.148005` & $\omega-1 \le \mathrm{svc} \le \chi-1$), single-type & two-type local splitting for Conj. B2.3, and all 5 certified maximal non-extendable `32`-IS of $C_7^3$ |
| **Sec. 5: Wedge B (Symmetry Obstructions)** | `c5_quad_lift_sum_eq`, `no_z10_indep_mod10_c7_pow5`, `no_z10_indep_367_368_369`, `no_z5_indep_mod5_c7_pow5`, `stab_fixes_centroid_of_not_dvd_seven` | Exact $C_5$ quadratic lift sum identity, $\mathbb{Z}_{10}$ mod-10 & $\mathbb{Z}_5$ mod-5 obstructions in $C_7^5$, and Schur–Zassenhaus centroid fixation ($7 \nmid |I|$) |
| **Sec. 6: Wedge D (D3.1 & D2.1a)** | `d3_1_cos_pi_div_seven_gt_half`, `d3_1_product_extremal_obstruction`, `lpDualMap_mul`, `d2_1a_sip_tensor` | $\cos(\pi/7) > 1/2 \implies 1 - \sqrt{2c} < 0$ (Delsarte product measure unrealizable) and exact $\ell_p$ semi-inner-product tensor factorization |
| **Sec. 7: Wedge A (PRIMAL RECORDS & Pincer)** | `c5_baseR5_het_lift`, **`alpha_c7_pow8_ge_12143`**, **`alpha_c7_pow9_ge_39676`**, `regular_clique_cover_strongProd_{right,left}`, `dual_clique_cover_pincer`, `cyclic_2slab_c7`, `iterated_2slab_c7_pow3`, `paley_pincer_below_1109` | **NEW PRIMAL RECORDS** $\alpha(C_7^{\boxtimes 8}) \ge 12{,}143$ & $\alpha(C_7^{\boxtimes 9}) \ge 39{,}676$ via zero-split `baseR5`, plus Dual Clique-Cover Pincer closing $\mathrm{Paley}(17,29,37,41)$ on $C_7^3$ below `1,109` |

---

## 5. Proposed Wall 34 & Living Brain Updates (For `@coordinator` Only — RO Files Untouched)

1. **Scoreboard / `CORE_THEORY_MAP.md` §1 Update:**
   - Update primal table: `alpha(C_7^{1..9}) = 3, 10, 33, 108(<=112/114), 367, 1109, 3686, 12143, 39676` (`d=8: 12119/12127 -> 12143`; `d=9: 39652 -> 39676`).
   - Promote `Stage21C1.lean` records (or modularized `Pow8Lower`/`Pow9Lower` successor) into `ShannonC7/` once coordinator approves.
2. **Proposed `W34 (S21)` Entry for `CORE_THEORY_MAP.md` & `DEAD_ENDS_REGISTRY.md`:**
   - `34A (Paley/Pincer)`: Prime-square `Paley(q^2)` ($\kappa=1$) zero gain; Dual Clique-Cover Pincer closes `Paley(17,29,37,41)` on $C_7^3$ (`<= 1,036 < 1,109`); `C_5 ⊠ C_7^3` saturates `Q=1,104 < 1,109`; `C_5 ⊠ C_7^5` rigid at `Q_0=134,753`; non-Paley VT circulants `<= 1,066`.
   - `34B (Sym/Quot)`: `B_5` `|K|>=20` (`399/399` classes `< 367`); `Z_10` mod-10 (`{0,1,2,3}`) forbids `367..369`; corrected `baseR5` (`|Stab(X)|=5, |Stab(S_1)|=40`); two-sided $k\le 3$ `ref367` locked at `b=8`; all `16,807` double-circulant `[10,5]_7` quotients `alpha(Q_L)<=6` (`<= 100,842`).
   - `34C (Topo/B2.3)`: `d=4` holonomy lift sealed (Case III pure slack; 5 certified maximal `32`-IS of $C_7^3$); Conj. B2.3 exact `F_2..F_7` (`~3.4e9` configs, `0` counterexamples); P7 narrowed to `(2.109916, 2.148004]`, tight on `(C_7^c)^2` (`8D`).
   - `34D (Nonlocal/ℓ_p/Delsarte)`: Parallel KCBS₇ collapses to co-normal product ($\alpha(G*H)=\alpha(G)\alpha(H)$, $\alpha(C_7*C_7)=9$); $\ell_p$ BJ umbrellas `ϑ_p` killed at every tested $p \in [1.2, 3.0]$ by cyclic $E_n, C_{2k}, P13$ calibrators (extending W26); unique Delsarte product extremal unrealizable ($\cos(\pi/7)>1/2 \implies r_2 \le 1.604 < 2.247$).

---

## 6. Cycle 2 High-Leverage Primal Directions

1. **Exploit the Heterogeneous Unbalanced $C_5$-Catalytic Mechanism Directly at Higher $d$ (`d=10..15`):** Cycle 1 proved `C_5 ⊠ C_7^k` beats `Sep7` at $d=3 \to 8$ and $d=4 \to 9$ via net surplus $b - d_{23}$. Apply the balanced-gradient objective directly to `C_5 ⊠ C_7^5` with **jointly co-evolved non-`ref367` cores** (dropping `I_W = g(ref367)` rigidity) or heterogeneous multi-fiber lifts `d=6 -> 11` / `d=7 -> 12` to test whether $b - d_{23}$ outpaces `Wave26Lower`.
2. **Low-Symmetry `|Stab| ∈ {1, 2, 4, 5, 8}` `367/368`-Crystal Discovery:** With `|Stab| >= 20` completely closed (`Theorem 2A-1`), focus `C_7^5` structural synthesis on `|Stab| <= 8` crystals with amplified $|S_1| \ge 12$ or native `alpha(C_7^5) >= 368`.
3. **Primal UB Escape Beyond Representation-Based Geometries:** Wedge D proved that any tensorizing semi-inner-product representation suffers Bessel-basis calibration (`E_n` forces $r^*_p > e_{C_7}(p)$). Any surviving primal UB `< 3.317667` must escape representation-based cones completely — targeting either non-flat non-chromatic `svc/bsd` rate bounds inside `(2.109916, 2.148004]` or a structural proof/refutation of Conjecture B2.3's local quotient-tensor condition (`Lemma C-B2`).
