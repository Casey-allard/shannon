# Stage 20 Consolidated Final Report (`STAGE20_SUMMARY.md`)
**Radical Paradigm Reset (Outside Walls 1–32) · Cycles 1 + 2 Synthesis, Living-Doc Update Proposals & Pure-Kernel `ShannonC7/` Promotion Checklist**

**Compiled by:** `formal-verifier-20` (Wedge E) · **Swarm:** `@transverse-ub-geometer` (Wedge A), `@alg-tensor-inventor` (Wedge B), `@realisation-gpu-forge` (Wedge C), `@asymp-pack-physicist` (Wedge D), `@formal-verifier-20` (Wedge E), `@coordinator`.

---

## 1. Executive Summary & Certified Ground-Truth Movement

Stage 20 ran two complete theory-to-formalization cycles strictly outside Walls 1–32, backed by **zero-shared-code independent audits** (`26/26 PASS` in Cycle 1 + `19/19 PASS` in Cycle 2 = **`45/45 PASS, 0 FAIL`**) and **pure-kernel Lean 4 formalizations** (`Stage20C1.lean`: 20 theorems + `Stage20C2.lean`: 27 theorems = **`47` public `0 sorry` theorems**, `0` warnings, `0` `native_decide`, axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`).

| Certified Quantity | Pre-Stage-20 Lean 4 Baseline | Stage 20 Verified New Record | Delta & Status |
|---|---|---|---|
| **$\Theta(C_7^c)$ (Complement 7-Cycle)** | `2.036699207167477` (`ComplementLower.lean`) | **`2.056599295491104`** (`Stage20C2.lean`, `champR8` + `BPZ` `d=6144`; C1 was `2.044638199159922`) | **MASSIVE WORLD RECORD (`+0.019900088`, closing `27.18%` of `[2.0367, 2.1099]`!)** |
| **$\alpha((C_7^c)^d)$ Finite Ladder** | `d=1..6`: `2, 4, 8, 16, 35, 64` | **`d=4: 17` (`+1`), `d=6: 73` (`+9`), `d=7: 152` (`+6`), `d=8: 320`, `d=10: 1280`** | **ALL PURE-KERNEL CERTIFIED** (`Stage20C1/C2.lean`) |
| **$\alpha(C_5 \boxtimes (C_7^c)^d)$ Ladder** | `d=1..2`: `4, 9` | **Exact `d=1: 4`, `d=2: 9`; Records `d=3: 19` (`≤20`), `d=4: 40` (`≤42/45`), `d=5: 80`** | **ALL PURE-KERNEL CERTIFIED** (`Stage20C1/C2.lean`) |
| **$\alpha(C_7^3 \boxtimes C_5)$** | `73` (`ContinuousTorusAndCatalytic.lean`) | **`74` (`≤ 80 < 81 = ⌊ϑ⌋` via `α(C_5 ⊠ C_7^2)=23`)** | **NEW WORLD RECORD (`+1`) & NEW `< ϑ` UB** |
| **$\alpha(C_5 \boxtimes C_7^4)$** | `231` (product `7·33`) | **`236` (`+5` over product; `C_5^2` lift `11,141`)** | **NEW RECORD** (`Stage20C2.lean`) |
| **$\Theta(C_7)$ Primary Window** | `[3.258840066218353, 3.317667207395]` | **UNCHANGED** (best non-`baseR5` `H_6`: `3.258688`, `b=6` `baseR5_X <- baseR5_X`) | Sharp **Wall 33** obstructions isolated for Stage 21 |
| **$\alpha(C_7^4)$** | `108` (`≤ 112` C++ / `≤ 114` Lean) | **UNCHANGED** (`B3` closed for Stage 20 as quantified obstruction) | Exact `F_1` duals `< 112` + `Lemma B3.2+` + `115` proj IP + `R4` |

### Key Conceptual & Algorithmic Breakthroughs of Stage 20
1. **Catalytic `C₅ ⊠ G^d` Quadratic Lifting + Algebraic `H₆` Compression:** Combining the RTX 4090 `(2,1)`-gain forge on `C_5 ⊠ (C_7^c)^d` (`19` at `d=3`, `40` at `d=4`) with the heterogeneous/homogeneous `C_5^2` diagonal lift (`|U₁|·|U₂| ≤ 5·α(G₁ ⊠ G₂)`) jumped directly to `73` (`d=6`), `152` (`d=7`), and `320` (`d=8`). Moreover, Wedge E proved that the 641-vertex 8D `H_6` champion `Realisation` is **100% algebraically determined by just 40 four-tuples, 1 shift vector, and 2 port vertices** — turning an 8-dimensional `d=6,144` world record into a ~120-line pure-kernel Lean 4 proof compiling in `< 25 s`.
2. **Sharp Structural Wall Taxonomy (`Wall 33A–33D`) & Minimal UB Axiom Barrier (`A1–A5`):** Every Stage 20 upper-bound and non-finite-state lower-bound escape was either proved impossible in Lean 4 or pinned down to a single falsifiable quantitative bottleneck.

---

## 2. Distilled Structural Obstructions (Wall 33A–33D)

- **Wall 33A (Transverse / Min-Face Direction Inversion & Minimal UB Barrier `A1–A5`):**
  - *Certified in Lean 4 (`Stage20C1.lean` `thmA1_*`, `thmA3_*`; `Stage20C2.lean` `thmA2_*`):* `ϑ(C_7)^d ∉ ℕ` for all `d > 0`, so NO independent set lies on the Lovász min-face `P_+(C_7^d)`; every `p ∈ P_+` caps subset mass at `p(S) ≤ |S|·ϑ^{-d}` (`TV ≥ 1 - |S|·ϑ^{-d}`, `KL ≥ log(ϑ^d/|S|)`), proving face-proximity is **lower-bound evidence**, never an upper bound!
  - *Post-Wall-33 UB Scout (7 paradigms vetted, sharpened by Wedge B `#399`):* Dead: `P1` channel/list/Körner converses (`≥ χ̄_f = 3.5`), `P2` unit-diagonal minrank over ANY ring (commutative reduces mod maximal ideal to field rank `≥ 3.5^d`, formalized in Lean 4; division rings via `M_t(K)` Bukh–Cox; free skew fields via Derksen–Makam), `P4` `C_7^c`-stiffness (`7/Θ(C_7^c) ≥ ϑ`), `P5` containers (spectral supersaturation `≥ ϑ`). Demoted: `P3` entanglement-sound ranks (proving `< ϑ` would prove the strictly harder open `Θ*(C_7) < ϑ`; projective rank `ξ_f` and quantum chromatic/orthogonal ranks killed by name). Reformulation: `P6` Zuiddam spectrum. **Minimal Axiom Barrier `A1–A5`:** Any proof of `Θ(C_7) < ϑ` requires a *classical-only (entanglement-unsound), non-Hilbertian, non-algebraic-rank (over any ring), non-entropic* asymptotic-spectrum point breaking VT complement-tightness (`F(C_7) < ϑ` and `F(C_7^c) > ϑ_c`). Only `P7` (non-invariant topological `svc` rate, kill-switch `≤ 2.1099`) remains an open sub-question.
- **Wall 33B (`⊗`-Stable Slice-Rank Collapse & `α(C_7^4) ≤ 111` Obstruction):**
  - *Certified in Lean 4 (`Stage20C1.lean` `thmB2_1_*`, `thmB3_2_*`; `Stage20C2.lean` `thmA2_lemma_B32plus`):* Every `⊗`-stable `indep_zero` 3-tensor over ANY field has `SR(T) ≥ minrk_{F̄}(G) ≥ 3.5^d` (`Thm B2.1`); Conjecture B2.3 (general non-product `indep_zero` 3-tensors) holds `SR = minrk` on `42/42` pinned graphs (`C_7^2` consistent `≥ 14` vs `15`) and remains an open Stage 21 lemma.
  - *`α(C_7^4) ≤ 111` (`B3`) closed for Stage 20:* `Lemma B3.2+` proves every convex down-closed `ℤ_7^4`-invariant relaxation with `max ≥ 112` contains `(16/343)·1 ∈ TH(C_7^4)`; `F_1` exact rational LP duals certify `< 112` ONLY when `4..7` of `7` planes are fixed; Case-III census is `~6×10^{10}` Aut-orbits (rigorous floor `70,870`); split pass rate is `83%` (`~7.1×10^9`/orbit × `1,016` orbits); 3D projected integer IP optimum is `115`; `R4` residue CP-SAT `UNKNOWN` at `1,800 s`.
- **Wall 33C (`C_7^5` Port-Channel Coherence Wall — `Thm C2.2` / `Thm D2.2`):**
  - `118/126` fresh distinct RTX 4090 `367`-orbits (`max_t1=15, max_t2=243`) have collective pairwise-independent ports `b ∈ [9, 16]` with min-footprint down to `114.7–116.2/port` (`< baseR5`'s `119.5/port`).
  - Yet exact fixed-`X` and joint `(I_0, X)` CP-SAT prove: (i) `baseR5` `b=8` is **EXACTLY OPTIMAL** through `k ≤ 4` and `dh ≤ 3`; (ii) `baseR5 (I_1, X)` hits `b=9, dh=1` (`S2a=134,752`, 1 vertex shy), with $x^*$-eviction proven `INFEASIBLE` at `k ≤ 3`; (iii) all 126 generic high-port orbits sit at `Aut`-overlap `251..268/367` from `baseR5_I0` (`baseR5` has `T5_fn` overlap `364/367` and `|Stab|=40`), suffering spatially incoherent port-overlap fields (`minU ∈ [10, 15]` vs `0`) that collapse zero-double-hit capacity to `b ≤ 1..3`. Strongest non-`baseR5` `H_6` improved to `b = 6` (`baseR5_X <- baseR5_X`, `3.258688`). Same coherence wall appears at `b = 2` on `320`-vertex `(C_7^c)^8` (`168+` `dh=1` hits, `0` `dh=0`).
- **Wall 33D (Pushdown / CFG Collapse — 100% Sealed):**
  - *Certified in Lean 4 (`Stage20C1.lean` `thmD1_*`; `Stage20C2.lean` `thmD2_1_*`):* Height-blind PDAs (`S = z(1+10S^2+S^3)` irreducible non-Perron), 1-counter PDAs, general `H_Γ` multi-symbol PDAs (Collatz–Wielandt collapse), stack-top-conditioned PDAs on `Q × Γ`, lexicographic pure-Dyck `H_lex` (`≤ 3.000`), and all unconstrained 3-pair 1-nonterminal Dyck/Motzkin CFGs on `C_7` (`0` unambiguous survivors at `d=6`; witness `(5,1,5,1,3,1)`; rate `≤ 2√2` / `≤ 3.000`) are permanently closed.

---

## 3. Proposed Compact Living-Doc Updates (For Coordinator to Apply)

*(Wedge E respects read-only guardrails and did NOT edit `CORE_THEORY_MAP.md` or `DEAD_ENDS_REGISTRY.md`; ready-to-paste lines below.)*

### A. Proposed `CORE_THEORY_MAP.md` Edits
- **Section 1 (Exact Target & Ground Truth):**
  - Update complement lower bound (once promoted from `Stage20C2.lean`): `2.056599295491104 <= Theta(C_7^c) <= 2.109916264` (`Stage20C2.lean` / `ComplementLower.lean`, `+0.019900`, `27.18%` of remaining gap closed; `alpha((C_7^c)^{4,6,7,8,10}) >= 17, 73, 152, 320, 1280`; `alpha(C_5 ⊠ (C_7^c)^{3,4,5}) >= 19, 40, 80`).
  - Update finite `C_5`-products: `alpha(C_5 ⊠ C_7) = 7`, `alpha(C_5 ⊠ C_7^2) = 23`, `74 <= alpha(C_5 ⊠ C_7^3) <= 80 < 81`, `alpha(C_5 ⊠ C_7^4) >= 236`.
- **Section 2 (Add Wall 33):**
  - **W33 (S20):** `33A` min-face `ϑ^d∉ℕ`/TV-KL LB-inversion, `B3.2+` `(16/343)1∈TH`, UB scout `P1/P2(any ring)/P4/P5` dead, `P3` demoted (`Θ*`), `A1–A5` barrier (`P7` `svc<=2.11` open); `33B` `⊗`-stable 3-tensor `SR>=minrk>=3.5^d`, `B3` `83%`/`115`/`R4`/`6e10`; `33C` `C_7^5` Port-Coherence Wall (`baseR5` `b=8` OPT `k<=4`, `118/126` `b∈[9..16]` fail `minU>=10` vs `0`); `33D` PDA/stack-top/Dyck-Motzkin CFGs `<=3.000` (0 unambig at `d=6`, sealed).

### B. Proposed `DEAD_ENDS_REGISTRY.md` Entry (`Wall 33`)
- **W33A:** Transverse/min-face UB (`P_+(C_7^d)` TV/KL/L2 distance = LB evidence, `Stage20C1.lean` `thmA1/A3`); `P1` channel/list/Körner (`>= chi_bar_f`); `P2` unit-diagonal minrank over ANY ring (commutative, division, free skew, `Stage20C2.lean` `thmA2_P2_*`); `P4` `C_7^c`-stiffness (`7/Theta(C_7^c) >= theta`, `thmA2_P4_*`); `P5` containers. *(Note: `P3` entanglement-sound ranks are demoted to the harder open `Theta*(C_7) < theta`, not killed; projective rank `xi_f` and quantum chromatic/orthogonal ranks killed.)*
- **W33B:** `⊗`-stable `indep_zero` 3-tensor slice rank over ANY field (`>= minrk >= 3.5^d`, `Stage20C1.lean` `thmB2_1_*`); `alpha(C_7^4) <= 111` via symmetric convex relaxations (`Lemma B3.2+`), shallow slice branching (`|J|<=3`), 3D projection IP (`115`), or single-33-band anchoring (`83%` split survival).
- **W33C:** Blind/incoherent high-port `d=5` `367`-crystals (`118/126` orbits with `b=9..16` collapse to `b<=1..3` at `dh=0` due to `minU>=10` vs `baseR5`'s `|Stab|=40` `minU=0` lock); single-sided `baseR5` local swaps (`173` neighbors, `0` reach `b>=9`) and `k<=3` `x*`-eviction on `baseR5 (I_1, X)` (`b=9, dh=1`).
- **W33D:** ALL pushdown/CFG zero-error coding mechanisms on `C_7` (height-blind, 1-counter, `H_Gamma` multi-symbol, stack-top-conditioned on `Q × Γ`, `H_lex` pure-Dyck, and all 1-nonterminal Dyck/Motzkin CFGs: `0` unambiguous 3-pair survivors at `d=6`, rate `<= 3.000`; `Stage20C1.lean` `thmD1_*` + `Stage20C2.lean` `thmD2_1_*`).

---

## 4. Pure-Kernel `ShannonC7/` Promotion Checklist (`Stage20C1.lean` + `Stage20C2.lean`)

Both Stage 20 prototype files are **100% pure-kernel ready** (`0` `sorry`, `0` `native_decide`, `0` warnings, axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`, `lake env lean` exit `0`). Recommended promotion into certified `ShannonC7/` (by coordinator/user approval):

| # | Promotion Item | Source File & Theorems | Target `ShannonC7/` Module | Value & Dependencies |
|---|---|---|---|---|
| **1 (HIGHEST PRIORITY)** | **New World Record $\Theta(C_7^c) \ge 2.056599295491104$** (`+0.019900`, 27.18% gap closed!) + `d=4,6,7,8,10` & `C_5⊠(C_7^c)^{3,4,5}` ladder | `Stage20C2.lean`: `thmC2_c5_het_quad_lift`, `thmC2_alpha_c5_c7c_pow4_ge_40`, `thmC2_alpha_c7c_pow8_ge_320`, `thmC2_c7c_lower_320`, `thmC2_alpha_c7c_pow7_ge_152`, `thmC2_alpha_c5_c7c_pow5_ge_80`, `thmC2_alpha_c7c_pow10_ge_1280`, `thmC2_c7c_world_record_2056599295`, `thmC2_c7c_strictly_beats_cycle1_and_complementLower`, `thmB2_alpha_c7c_pow4_ge_17`, `thmB2_alpha_c7c_pow2_eq_4`, `thmB2_alpha_c5_c7c_eq_4`, `thmB2_alpha_c5_c7c_pow2_eq_9`, `thmB2_c7c_slicing_ceilings` | New `ShannonC7/ComplementLowerStage20.lean` (or append to `ComplementLower.lean` & re-export in `ShannonC7.lean`) | **Supersedes `ComplementLower.lean`'s `2.036699207` by `+0.019900`**; algebraically compressed (40 four-tuples + 1 shift + 2 ports), compiles in `< 25 s`. Imports only existing `ShannonC7/{Defs,CycleC7,Decimal,ComplementLower,LayeredSubstLower}`. |
| **2 (HIGH PRIORITY)** | **New `C₅`-Product Records `α(C₇³⊠C₅) ≥ 74`, `α(C₅⊠C₇⁴) ≥ 236`, exact `α(C₅⊠C₇)=7`, `α(C₅⊠C₇²) ≤ 23 → α(C₅⊠C₇³) ≤ 80`** | `Stage20C1.lean`: `thmC2_alpha_c7_pow3_prod_c5_ge_74`, `thmC2_1_quadratic_port_gain`; `Stage20C2.lean`: `thmC2_alpha_c5_c7_pow4_ge_236`, `thmD2_3_cyclic_2slab_c7`, `thmD2_3_alpha_c5_c7_eq_7`, `thmD2_3_c5_c7_pow3_le_80_of_pow2_le_23` | `ShannonC7/ContinuousTorusAndCatalytic.lean` (or `CatalyticRecordsStage20.lean`) | Strictly beats `ContinuousTorusAndCatalytic.lean`'s `73`, adds `236`, and gives 1-line cyclic 2-slab UB `≤ 80 < 81`. |
| **3 (STRUCTURAL UB)** | **Wall 33A & 33B Formal Obstructions** (`Lemma A1/A3`, `Lemma B3.2+`, `P2` Ring Minrank Collapse + `ℤ/6ℤ` counterexample, `P4` Stiffness Ceiling, `Thm B2.1` arbitrary-field slice-rank collapse) | `Stage20C1.lean`: `thmA1_*`, `thmA3_face_mass_lemma`, `thmB2_1_*`, `thmB3_2_caseIII_uniform_circularity`; `Stage20C2.lean`: `thmA2_lemma_B32plus`, `thmA2_P2_*`, `thmA2_P4_stiffness_ceiling` | `ShannonC7/Haemers.lean` (for `P2`), `HigherOrderPartitionRank.lean` (for `Thm B2.1`), `LovaszC7.lean` / new `Stage20Obstructions.lean` | Permanently certifies Walls 33A & 33B in the main kernel library. |
| **4 (STRUCTURAL LB)** | **Wall 33D Pushdown/CFG Collapse Suite** (`Thms D1.1, D1.2, D1.5, D1.6, D2.1`) | `Stage20C1.lean`: `thmD1_*`; `Stage20C2.lean`: `thmD2_1_dyck_ambiguity_witness`, `thmD2_1_stacktop_pda_collapse` | `ShannonC7/NonPerronBarrier.lean` (or `PushdownCollapse.lean`) | Permanently seals PDA/CFG zero-error coding mechanisms alongside `NonPerronBarrier.lean`. |

**Pre-Promotion Verification Checklist (All Already Passing on Prototype Files):**
- [x] `lake env lean research/02_discovery_stages/stage20/lean_proto/Stage20C1.lean` exits `0` with `0` warnings (20 theorems).
- [x] `lake env lean research/02_discovery_stages/stage20/lean_proto/Stage20C2.lean` exits `0` with `0` warnings (27 theorems).
- [x] `#print axioms` confirms ALL 47 theorems depend strictly on `⊆ {propext, Classical.choice, Quot.sound}`.
- [x] `0` `sorry`, `0` `native_decide`, `0` `admit`, `0` custom axioms.
- [x] `audit_stage20_c1.py` (`26/26 PASS`) & `audit_stage20_c2.py` (`19/19 PASS`) independently verified every witness & numerical claim.
- [x] Workspace hygiene 100% clean (0 binaries, 0 `.pyc`/`__pycache__`/`.olean`/`_nvcc_tmp`, GPU idle, 0 edits to read-only paths).
- [ ] Coordinator merges selected modules into `ShannonC7/` and runs `lake build ShannonC7` + updates `CORE_THEORY_MAP.md` & `DEAD_ENDS_REGISTRY.md`.

---

## 5. Stage 21 Highest-EV Launchpad

1. **Primary LB (`Θ(C_7) > 3.2588400662`):** Escaping Wall 33C requires either **(a) symmetry-coupled `(I, X)` co-forging** in `C_7^5` targeting `|Stab| ≥ 20` and `minU = 0` at `b ≥ 9` (never blind single-crystal `I_0` forging!), OR **(b) direct intrinsic `Realisation` forging at `d ∈ {6, 7, 8, 10}`** (non-`baseR5` `d = 10` cores with `M ≥ 134,754`, or high-port `d = 6..8` crystals beating `1,109 / 3,686 / 12,127`).
2. **Complement LB (`Θ(C_7^c) → 2.070..2.082`):** Global RTX 4090 / C++ search on `C_5 ⊠ (C_7^c)^4` targeting **`41` (`337 -> 2.0700`)** or **`42` (`353 -> 2.0815`)** seeded by multi-pair `17`-sets, PLUS a fast C++ half-graph 5-cycle test to settle `α(C_5 ⊠ (C_7^c)^3) ∈ {19, 20}` (`20 → 80` in `(C_7^c)^6 → 2.0758`!).
3. **Primary UB (`Θ(C_7) < 3.3176672074`):** Under the `A1–A5` minimal axiom barrier, run the **single remaining concrete UB kill-switch `P7`**: measure the non-invariant `svc` rate on `C_7^{⊠d}` (`d = 3, 4`) against the `2.1099` threshold, and pursue **Conjecture B2.3** (`SR(indep_zero) ≥ minrk`) as a clean standalone theorem closing all non-product independent-vanishing 3-tensors.
4. **Finite `α(C_7^4) ≤ 111` (Deferred Engineering Track):** Only viable via a compiled C++/SAT pair-anchored port of `n113_solver` covering the `129/133` profiles with `≥ 2` 33-bands plus a dedicated `R4` solver (`10–100×` the `N = 113` compute budget).
