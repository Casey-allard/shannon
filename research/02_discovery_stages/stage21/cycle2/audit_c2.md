# Stage 21 Cycle 2 — Independent Audit, Pure-Kernel Lean 4 Certification & Wall 35 Synthesis (`formal-verifier-21`)

**Verdict:** **`[cycle2-done]` `[breakthrough]` — 29/29 INDEPENDENT AUDIT CHECKS PASS (0 FAIL), 33/33 PURE-KERNEL LEAN 4 THEOREMS COMPILED (0 ERRORS, 0 WARNINGS, 0 FORBIDDEN TOKENS, AXIOMS `⊆ {propext, Classical.choice, Quot.sound}`).**

---

## 1. Executive Summary & Primal Scoreboard Movement

**Strict Two-Tier Primal-Only Gate (`#434` / `#440`):** 100% enforced across all 4 wedges, `audit_stage21_c2.py`, and `Stage21C2.lean`. Zero $C_7^c$ lower-bound records or sub-threshold helper theorems enter `Stage21C2.lean` or scoreboard claims.

### Verified Primal Finite-$d$ World Records (3 Brand-New Records!)

| Dimension | Previous Certified Record | **Stage 21 Cycle 2 New Record** | Exact Gain | Mechanism & Catalyst | Verification |
| :---: | :---: | :---: | :---: | :--- | :--- |
| **$d = 9$** | `39,676` (`Stage21Records`) / `39,652` (`Pow9Lower`) | **`39,684`** | **`+8`** (`+32` vs `Pow9Lower`) | Gauge-fixed (`U_1 \cap U_4 = \emptyset`, Lemma B2-0a) `222v` `[95, 13, 64, 37, 13]` (`b=13, d_{23}=7, b-d_{23}=6`) in $C_5 \boxtimes C_7^4$ lifted against zero-split `baseR5` | Exhaustive **`787,390,086`**-pair check (`0` conflicts, `7.06s`) + Lean `alpha_c7_pow9_ge_39684` |
| **$d = 18$** | `1,638,223,423` (`Pow15to19Lower`) | **`1,643,048,719`** | **`+4,825,296`** | `s15_p0` `Paley5`-embedding `[46990439, 2504616, 41253285, 8180458, 2504616]` $\times$ `70v` $d=3$ catalyst `[28, 5, 10, 22, 5]` (proven globally optimal over all 19-bucket `s15_p0 -> C_5` by Wedge B) | Independent `Pow15to19Lower` parse + Lean `alpha_c7_pow18_ge_1643048719` |
| **$d = 19$** | `5,352,795,852` (`Pow15to19Lower`) | **`5,359,696,580`** | **`+6,900,728`** | `s15_p0` `Paley5`-embedding $\times$ new gauge-fixed `222v` $d=4$ catalyst `[95, 13, 64, 37, 13]` | Independent `Pow15to19Lower` parse + Lean `alpha_c7_pow19_ge_5359696580` |

### Asymptotic Primal Target Window (Unchanged)
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; 3.317667207395 \qquad (\text{\texttt{Wave26Lower}},\; \text{\texttt{LovaszC7}}).$$

---

## 2. Independent Zero-Shared-Code Audit (`audit_stage21_c2.py`: **29/29 PASS, 0 FAIL**)

Script: [`research/02_discovery_stages/stage21/cycle2/audit_stage21_c2.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/audit_stage21_c2.py) (written from scratch with zero imports from any worker script; total runtime **`7.77s`**).

| Wedge | Check ID | Status | Key Independently Verified Fact |
| :---: | :--- | :---: | :--- |
| **A** | `A1a_sep_p0_lean_parse` | **PASS** | Parsed `19×19` `sep_p0` directly from `ShannonC7/Pow15to19Lower.lean`: symmetric & irreflexive |
| **A** | `A1b_s15_Paley5_embed_F4={2,4,18}` | **PASS** | Intra-fiber & `Paley5` ($\pm 1 \bmod 5$) inter-fiber separation verified (`tau(h)=2h mod 5` lossless) |
| **A** | `A1b_s15_Paley5_embed_F4={2,4,6}` | **PASS** | Alternate `F4={2,4,6}` `Paley5`-embedding verified |
| **A** | `A1c_prev_bounds_in_Pow15to19Lower` | **PASS** | Confirmed prior `Pow15to19Lower.lean` bounds `1,638,223,423` ($d=18$) & `5,352,795,852` ($d=19$) |
| **A** | `A2a_d4_222v_catalyst_C5xC7_4` | **PASS** | `222` distinct vertices, `[95,13,64,37,13]`, `U_1 \cap U_4 = \emptyset`, `0` conflicts in $C_5 \boxtimes C_7^4$ |
| **A** | `A2b_baseR5_parsed_from_TandonDataLower` | **PASS** | Parsed `baseR5` directly from `TandonDataLower.lean` `Trie7 5` definitions: `367v`, `0` conflicts |
| **A** | `A2c_baseR5_Paley5_fibers_verified` | **PASS** | All 5 zero-split fibers `[359, 8, 341, 26, 8]` independent & `Paley5` ($\pm 1$) separated |
| **A** | `A2d_EXHAUSTIVE_pow9_39684_in_C7_9` | **PASS** | Expanded to **`39,684`** distinct 9-tuples; checked ALL **`787,390,086`** pairs in $C_7^9$: **`0` conflicts** (`7.06s`) |
| **A** | `A3a_d18_record_1643048719` | **PASS** | `70v` `[28,5,10,22,5]` $d=3$ catalyst (`0` conflicts) lifts to `1,643,048,719` (`+4,825,296`) |
| **A** | `A3b_d19_record_5359696580` | **PASS** | `222v` $d=4$ catalyst lifts to `5,359,696,580` (`+6,900,728`) |
| **A** | `A4_primal_only_gate_cycle2` | **PASS** | Zero $C_7^c$ witness files under `cycle2/` |
| **B** | `B1_Lemmas_B2_0a_and_B2_0c_exhaustive` | **PASS** | $\Delta W_{\text{baseR5}}=0$, $\Delta W_{\text{s15}}=+61{,}312 s$, `#449` $Q_0$ counterexample $200\to 25$; exhaustive $C_5\boxtimes C_7^3$ ceiling `12,239`, forced `d01=0, d04<=4, b∈[5,28], |U|>=71` |
| **B** | `B2_Thm_B2_1M_all4_Q8_Z8_16807v_exact` | **PASS** | Full `16,807v` group/orbit check for all 4 Order-8 classes (`cls 147,150 ≅ Q_8`, `cls 151,152 ≅ Z_8`): exact histograms `{1:7,8:1918}`, `{1:1,2:2,8:1954}`, `{1:7,8:1904}`, `{1:1,2:2,8:1948}`; reachable $|I| \bmod 8 = \{0,1,2,3\}$ |
| **B** | `B3_B21_283_classes_and_exact_audit` | **PASS** | All `283` classes (`45+166+61+11`) audited; `17/45` Ord-12 (`<367`), `11/166` Ord-8 LP (`<367`), `4` mod-8 |
| **B** | `B4a_all12_WedgeB_C5xC7_3_4_witnesses` | **PASS** | All `12/12` `BEST_B5`/`BEST_S15` witnesses across 6 C++ forge `.txt` files verified `0` conflicts + exact scores |
| **B** | `B4b_B22_tower_S3b_baseR5cal_and_B23_LNS` | **PASS** | `sep19` $d=18$ OPT `1,643,048,719`; `S3b` warm relax `+0.0`; `baseR5` $d_{23}=0$ OPT `b=8, Q_0=134,753`; `18/25` OPT LNS @ `39,684` |
| **C** | `C1_P7_SEAL_exact_Fraction_C7_1_and_C7_2` | **PASS** | Exact $\mathbb{Q}(i)$ `Fraction` separation (`≥ +1` vs `≤ -1`) of ALL maximal bicliques through `0`: $C_7^1$ (`3`) & $C_7^2$ (`35`) |
| **C** | `C2_Z2_cohom_C5^2` | **PASS** | `5,600` unique quotient 3-simplices in $B(C_5^2)/\mathbb{Z}_2$: all valid bicliques & strict chains, $|\partial z|=0$, $\langle w_1^3, z\rangle = 39 \equiv 1 \pmod 2$ |
| **C** | `C2_Z2_cohom_C7^2` | **PASS** | `10,976` unique quotient 3-simplices in $B(C_7^2)/\mathbb{Z}_2$: all valid bicliques & strict chains, $|\partial z|=0$, $\langle w_1^3, z\rangle = 95 \equiv 1 \pmod 2$ |
| **C** | `C3a_svc_K11_3_sq_k10_exact_int` | **PASS** | Exact integer inner products on $K_{11/3}^2$ (`121v`, $k=10 < 12=\text{svc}_{\text{inv}}$): $\min\langle v,v\rangle > 0$, $\max_{u\sim v}\langle v_u,v_v\rangle = -999{,}161{,}984 < 0$ |
| **C** | `C3b_svc_K11_3xC7c_k9_exact_int` | **PASS** | Exact integer inner products on $K_{11/3}\boxtimes C_7^c$ (`77v`, $k=9 < 10$): $\min\langle v,v\rangle > 0$, $\max_{u\sim v}\langle v_u,v_v\rangle = -4{,}999{,}119{,}814 < 0$ |
| **C** | `C4a_Conj_B23_Cay41_all_68921_triples` | **PASS** | $|H_{10}|=10$ symmetric & sum-free; proper 5-coloring; 5-cycle `[5,9,8,24,28]` in $W(0,2)$; ALL `68,921` triples of $T_0/\mathbb{F}_5$ AND $T_{2,1}/\mathbb{F}_8$ (`char=2`) verified |
| **C** | `C4b_Conj_B23_M22` | **PASS** | $M_{22}$ (`77v, 616e`): triangle-free; ALL `2,310/2,310` non-edge odd-cycle certificates in $W(u,v)$ verified |
| **C** | `C4b_Conj_B23_HigmanSims` | **PASS** | Higman–Sims (`100v, 1100e`): triangle-free; ALL `3,850/3,850` non-edge odd-cycle certificates verified |
| **C** | `C5_M2_C7_exact_and_witnesses` | **PASS** | All 4 witnesses (`C7:4, C5^2:10, C7^2:8, C7^3:16`) valid; independent exact $M_2(C_7)=4$ & branch-and-bound proof $M_2(C_7^2)\le 8$ |
| **C** | `C6_bsd_C7_4_d16_support_check` | **PASS** | 8 distinct conjugate frequency pairs $\to$ 16D; `519,823` max bicliques checked, `0` fails, $t(C_7^4)\le 17$ (`2.030543`) |
| **D** | `D1_Thm_D2_1A_star_exact_Z_factorization` | **PASS** | Exact $\mathbb{Z}$-factorization $M_m = A_m B_m$ (inner dim $2m-1$), $M_m\circ M_m^\top = I_{m^2}$, $\operatorname{rank}_{\mathbb{R}}=2m-1$ for $m=1..8$ |
| **D** | `D2_EOT_refutation_Hales_S85_S150` | **PASS** | Independent Baumert–Hales sets $S_{85}\subset C_{19}^2$ & $S_{150}\subset C_{25}^2$ verified `0` conflicts; $\Phi_{\text{EOT}}(C_{19})^2 = 81.294 < 85$, $\Phi_{\text{EOT}}(C_{25})^2 = 144.004 < 150$ |
| **D** | `D3_spectral_law_367sets_pstar_and_980_C7_2` | **PASS** | Exact $\gamma_1,\gamma_2$; all 3 `TandonDataLower` `367`-sets obey $\vartheta^5-367=\sum\Delta_w$ (`err ≤ 2.70e-13`); $d=6$ reversal (`1109` vs `1092`); $p^*$ exact; all `980` `10`-ISs of $C_7^2$ audited (see refinement below!) |

### Independent Audit Refinements Caught During Verification
1. **Chair Fix to Lemma B2-0a (`#449`, incorporated by Wedge B & Lean-certified):** Unconditional $\Delta Q_0 \ge s^2$ fails at small $c_0$ (exact counterexample $c=[0,5,10,10,5], s=5 \implies Q_0: 200 \to 25$, certified in `c5_disjoint_port_quad_counterexample`); the exact necessary and sufficient condition is $2c_0 + c_1 + c_4 \ge 2(c_2+c_3) + 2s$, which holds automatically under balanced-port saturation $d_{01} = d_{04} = 0$.
2. **Sharp Spectral Orbit Refinement on $C_7^2$ (`D3`):** Independent enumeration of all `200` `10`-ISs of $C_7^2$ through $(0,0)$ (`980` total) confirms Wedge D's finding that all `980` share a **single exact $(\Delta_1, \Delta_2)$ lost-vertex pair** $(\Delta_1 = 0.1906003244,\; \Delta_2 = 0.8163153746)$. Refining further to the **full sorted Fourier power spectrum** (including zero-weight $\pm 3$-zone modes), the `980` `10`-ISs split into **exactly 3 full-spectrum orbits**: `392` (`frac_Z3 = 0.915248`), `392` (`frac_Z3 = 0.913954`), and `196` (`frac_Z3 = 0.887498`). Additionally, across the three `367`-sets embedded in `TandonDataLower.lean`, `B ∪ V` attains $\Delta_1 = 0.4053, \Delta_2 = 1.0899$ (even tighter than `ref367`'s `0.4537, 1.3464`).

---

## 3. Pure-Kernel Lean 4 Formalization (`Stage21C2.lean`: **33/33 Public Theorems Certified**)

File: [`research/02_discovery_stages/stage21/lean_proto/Stage21C2.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage21/lean_proto/Stage21C2.lean) (~4,020 lines).
- **Compilation:** `lake env lean research/02_discovery_stages/stage21/lean_proto/Stage21C2.lean` exited **`0`** with **`0` errors** and **`0` warnings**.
- **Forbidden-Token Audit:** `0` `sorry`, `0` `admit`, `0` `native_decide`, `0` `partial`, `0` `axiom`, `0` bare `import Mathlib.Tactic` (strictly targeted imports compatible with `scripts/verify_axioms.sh`).
- **Axiom Audit (`#print axioms` on ALL 33 public theorems):** **`33/33`** depend strictly on subsets of **`{propext, Classical.choice, Quot.sound}`** (`c5_disjoint_port_quad_counterexample` uses zero axioms!).

| Section | Public Theorems Certified in `ShannonC7.Stage21C2` | Count |
| :--- | :--- | :---: |
| **Sec. 1 (Wedge B — Primal `C_5` & Symmetry Obstructions)** | `c5_disjoint_port_reduction`, `c5_disjoint_port_baseR5_invariant`, `c5_disjoint_port_s15_gain`, `c5_disjoint_port_quad_gain`, `c5_disjoint_port_quad_counterexample`, `no_z8_signed4_indep_mod8_c7_pow5`, `no_z8_signed4_indep_367`, **`no_q8_z8_indep_mod8_c7_pow5`** (Thm B2-1M: ALL 4 Order-8 `Q₈`/`ℤ₈` classes `147,150,151,152`), `c5_c7_pow3_forced_33_and_d04_le_4`, **`c5_c7_pow3_exact_constraints`** (exact `12,239` LP ceiling) | **10** |
| **Sec. 2 (Wedge C — One-Factor & B2.3 Machinery)** | `svc_one_factor_flat_submult` (Thm C2-A1), `indepZero3_sr_le_3_of_alpha_le_2`, `indepZero3_twoType_le_3_of_alpha_le_2` (Thm C2-B1a/b), `minrk_ge_four_of_W_gt_two_alpha`, `minrk_ge_four_of_W_five_cycle` (Thm C2-B2, ALL fields `F`) | **5** |
| **Sec. 3 (Wedge D — Oriented Haemers, Rényi & Zero-Leakage LP)** | `orientedFitting_kronecker`, `tournamentZero_card_le_rank_sq`, **`tournamentZero_universal_lower_bound`** (Thm D2-1A*: `rank ≤ 2m-1` over EVERY field `F`!), `tournamentZero_char2_full_kill`, `renyi_holder_pointwise`, `renyi_zero_clique_cover_bound`, `channel_fiber_isClique`, `d2_2_1_gamma_identities`, **`thmD2_2_zero_leak_primal_pstar`** | **9** |
| **Sec. 4 (Wedge A — 3 New Primal World Records)** | `c5_fiber_het_lift`, `c5_s15SepP0_het_lift`, **`alpha_c7_pow9_ge_39684`**, **`alpha_c7_pow18_ge_1643048719`**, **`alpha_c7_pow19_ge_5359696580`** | **5** |
| **Sec. 5 (Wedge C — `Conj B2.3` Refutation & `P7` Seal)** | `cay41_compl_indepNum_le_two`, `cay41_compl_minrk_ge_four`, **`conj_b23_refuted_cay41`** (refutes `Conj B2.3` & `Lemma C-B2` over ALL `char ≠ 2` AND all `|F| ≥ 5`, incl. `𝔽₈`), **`p7_multilinear_biclique_separation`** (Thm C2-P7-SEAL: zero-trig rational-circle separation for ALL `n ≥ 5, d ≥ 1`, sealing `P7` at `τ(C₇) = 2 < 2.109916`) | **4** |
| **TOTAL** | **All 33 public theorems pure-kernel verified** | **33** |

---

## 4. Proposed Wall 35 (`35A–35D`) Updates (For Coordinator — RO Files Untouched)

**Suggested `CORE_THEORY_MAP.md` 1-line addition:**
> - **W35 (S21C2):** `35A` `alpha(C_7^{9,18,19})>=39684/1643048719/5359696580`, `3.52B` coupled/gauge `C_5⊠C_7^5=134753`, `#451` Fourier forge suppresses `1109/3686` `>99%` yet `367/1092/3479` rigid; `35B` `B2-1M` (`4` `Q_8/Z_8` mod-8 kill `367`, `17/45` Ord-12 + `11/166` Ord-8 LP), `Sep19`/`S3b` `C_5`-tower `+0`, `C_5⊠C_7^3<=12239`; `35C` **`P7` SEALED** (`tau(C_7)=2<2.11`, `bsd(C_7^4)<=16`), **`Conj B2.3` REFUTED** (`Cay(Z_41,H10)^c`/`M_22`/`HS`: `SR=3<4<=minrk`, `M_2(C_7^{1..3})=4,8,16`), `svc(K_{11/3}^2)<=10<12`; `35D` **`D2-1A*`** oriented Haemers `alpha_F=2` (`rank<=2m-1`, `>=3.5`), EOT killed (`S_85/S_150`), Rényi/Sibson `>=3.5`, exact `gamma_{1,2}` & `p^*` zero-leak LP.

**Post-Wall-35 Active Primal Frontier (Cycle 3 / Next Stage):**
1. **Primal Lower-Bound Escape Routes:**
   - **Order-8 $Q_8/\mathbb{Z}_8$ (`cls 147, 150, 151, 152`) GPU/Spectral Strike for $\alpha(C_7^5) \ge 368$:** Remarkably, Theorem B2-1M kills `367` ($\equiv 7 \bmod 8$) on the **4 highest-LP Order-8 quotients** (`lp_ub = 510–511`, `1,911–1,957` orbits) while leaving **$368 = 46 \cdot 8 \equiv 0 \bmod 8$ wide open**! Cold CPU SA stalled at `318–338` (spin-glass barrier); a GPU/spectral-annealed solver on these 4 compact `~1,950`-orbit quotient graphs directly attacks `α(C_7^5) ≥ 368` (which immediately shatters `Wave26Lower`!).
   - **Coupled $C_5$-Tower Promotion & Higher-$d$ Lifts:** Immediately promote `Stage21C2.lean` into `ShannonC7/` (`α(C_7^9) ≥ 39,684`, `α(C_7^{18}) ≥ 1,643,048,719`, `α(C_7^{19}) ≥ 5,359,696,580`), and test whether gauge-fixed `C_5 ⊠ C_7^5` or `d=6` Fourier-guided GPU search can break `1,109` or discover a new non-`baseR5` `367`-crystal with $b \ge 9$.
2. **Primal Upper-Bound Escape Routes (Surviving Walls 1–35):**
   - With `P7` (`B(C_7^d)` / `Hom(T, C_7^d)` equivariant chromatic bounds), `Conjecture B2.3`, oriented/tournament Haemers (`D2-1A*`), Entropic OT, and all-`α` Rényi/Sibson permanently sealed, the **only surviving non-Lovász UB avenues** are:
     1. **Non-`⊠`-multiplicative / higher-order discrete realizability obstructions** exploiting Wedge D's exact `0.0706` gap between `‖p*‖_2^2 = 0.23085` and `p*(0) = ϑ^{-1} = 0.30142` (i.e., proving a strictly positive floor on `Δ_1 + Δ_2 + Δ_3` per dimension from integrality `1_S ∈ {0, 1}^{7^d}`, bypassing continuous convex-corner relaxations!), and
     2. **Non-equivariant / non-tensor-rank algebraic or polynomial-method bounds** outside `⊠`-closed cones and outside `M_2`-capped 3-tensor slice rank (`SR_F` / `minrk_F`).

---

## 5. Deliverable & Hygiene Verification

- **All 5 Cycle 2 Reports Present:**
  - [`wedge_a_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_a_c2.md)
  - [`wedge_b_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_b_c2.md)
  - [`wedge_c_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_c_c2.md)
  - [`wedge_d_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wedge_d_c2.md)
  - [`audit_c2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/audit_c2.md) (this file)
- **Audit & Pure-Kernel Lean Artifacts:**
  - [`audit_stage21_c2.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/audit_stage21_c2.py) (`29/29 PASS, 0 FAIL`)
  - [`Stage21C2.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage21/lean_proto/Stage21C2.lean) (`33/33` public theorems, exit `0`, `0` warnings, axioms `⊆ {propext, Classical.choice, Quot.sound}`)
- **Hygiene & Read-Only Integrity:** All temporary directories (`.tmp_work`, `.tmp_work_fv2`), ELF binaries, `.bin`, `.pyc`, `__pycache__`, `.olean`, and `_nvcc_tmp` removed; `git status --short` confirms ZERO edits to any read-only path (`ShannonC7/`, `papers/paper/`, `papers/arxiv_paper_c7_lower/`, `research/02_discovery_stages/stage10..20/`, `THEORY_LEDGER.md`, `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`).
