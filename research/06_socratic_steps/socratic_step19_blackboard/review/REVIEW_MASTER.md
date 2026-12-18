# Master state of the Θ(C₇) programme — from the full-program review (2026-12-15)

Written by the lead from the saved reader digests in this directory. Every claim below cites a digest, and
through it the primary file. Statuses are as the primary files state them, never upgraded.

## 0. Coverage — read this first

The review was stopped by a usage limit. What this document rests on:

| Slice | Digest | State |
|---|---|---|
| 01 `upper_attack_v6` gen 1–12 | — | **not read** |
| 02 `upper_attack_v6` gen 13–24 | 02 | thin (109 lines, chronology only) |
| 03 Stage 26 dual / frontier, CORE_THEORY_MAP, PLAN | 03 | per-file notes; targeted scan only |
| 04 Stage 26 integration / primal / synth | 04 | **full digest, read in full** |
| 05–06 `c7_new_math` cycles 1–38 | 05, 06 | chronology only; targeted scan |
| 07 `c7_frontier_v2` and side campaigns | — | **not read** |
| 08 Stages 7–16 and charters | 08 | chronology only; targeted scan |
| 09 Stages 17–20 (21–24 missing) | 09 | **sections 3–5 read in full** |
| 10 Stages 25, 27 | 10 | chronology only; targeted scan |
| 11 Stages 28–30 | — | **not read** |
| 12 Stages 31–33 | 12 | chronology only; targeted scan |
| 13 Stages 34–36 | 13 | thin (276 lines); targeted scan |
| 14 Stages 37–38 | 14 | chronology only; targeted scan |
| 15 Stages 39–41 | 15 | **audit sections read in full** |
| 16 Socratic Steps 12–19 | 16 | **adversarial audit of Step 19 read in full** |
| 17 Top-level docs, Lean, papers, searches | 17 | not yet read by the lead |
| 18 Material outside the repo | — | **not read** |

**Update 2026-12-16:** the lead has since read slices 01, 07, 11, 18 and slice 17's registry and chronicle directly; see `LEAD_READ_NOTES.md` (including the duplication table).

So this is a partial master state. Anything not listed below may still be in the unread slices.

## 1. Certified state

- **Corridor:** 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Unchanged by every stage and step.
- **Lean lower bounds are understated in the handoff** (digest 04 §0.5 item 1).
  - `CLAUDE.md` and the handoff quote 3.258840066218353 from `ShannonC7/Main.lean`.
  - Stage 26 has Lean-kernel-checked theorems at 3.2588407505 (`ShannonC7.mixed700_lower` and variants), stated in the repository's own capacity definition.
  - These live under `research/05_exact_theta_stages/stage26_theta_c7/synth/kernel700/` and `synth/cycle5_review/`, not in `ShannonC7/`, and their build needs external pinned sources.
- **α(C₇⁴):** 108 ≤ α ≤ 114 (Lean). The figure 112 is a Tier-II computation that was never replayed, and summaries quoting "≤ 112" overstate it. The claim "α(C₇⁵) = 367 exactly" in the cycle-22 documents is wrong: 367 is a lower bound.

## 2. The biggest cross-cutting finding: the Galois obstruction was found at least seven times before Step 19

Step 19 presented the positive conjugate 1.2741 of ϑ(C₇) as new. It is not. Each earlier encounter used it
locally and recorded why that local use fails.

| Where | Form | How it ended |
|---|---|---|
| `ShannonC7/NonPerronBarrier.lean` (cited Stages 20, 25, 26) | Conjugates [3.3177, 1.2741, −11.5918]; ϑᵈ ∉ ℕ; no finite nonnegative integer transfer matrix attains ϑ | **Lean-certified.** A certified special case of the Step-19 theme (digest 03 l.42) |
| Stage 17 `cyclotomic_r1` (GCLP Thm 2.2) | The three Galois channels L^{(r)}, r = 1, 2, 3; positive-conjugate no-tiling, pointwise | Pointwise only |
| Stage 17 R3.2 (nonnegative G-LSCE rigidity) | Two channels force f = 1_I for f ≥ 0. **At d = 2, the three channels force any signed real f to be {0,1}** (Vandermonde) | Lean 0-sorry in two-channel form; "Door C1''" (prove ρ₊* < 1) left open |
| Stage 17 F1.2 (kernel blindness) | An energy averaged over the Lovász gauge is blind exactly along L^{(1)}f ≡ 1; adding the conjugate gauges removes the blindness | Lean 0-sorry; used only in energies later killed by "Wall 30" |
| Stage 20 Lemma A1 | No independent set lies on the min-face because ϑᵈ is irrational | Lean 0-sorry |
| Stage 26 cycle 1 U-B2b | Pointwise norm floor on the Lovász potential | Killed because the σ₂ conjugate has mean 2.6039ⁿ = (ϑ/1.2741)ⁿ. **The repair — conditioning on low-weight neighbour counts — was never run** |
| Stage 26 cycles 8–16 | Three conjugate kernels u₁ = 0.555, A₂ = 2.247, a₃ = −0.802; each equals 1 on every independent set; two-temperature Gibbs identity with KL = 0.18690550; ξ ↦ 2ξ as the Galois 3-cycle | Norm/trace integrality useless by magnitude (2.71ⁿ) |
| Stage 26 cycles 17, 20 | Galois non-flatness. The one-observer version (U5) and every fixed-r version (D20-2) are satisfiable to exponential accuracy; the **break is exactly at r ≥ n/2** | "Any use of the conjugate must be global" |
| `c7_new_math` cycles 5, 11 | Galois-symmetric LP (invalid; real codes are strongly Galois-asymmetric); minimal polynomial stated | — |

**Consequence for Step 19 (digests 04 §0.4a, 09, 16 B.9).** R7–R8′ restate, as a statement about *proof
formats*, what Stage 26 cycles 17–20 proved about observers: every fixed-order use of the conjugate fails.
**Three global uses were proposed and never executed:**
1. **An averaged product/height formula over all places of ℚ(cos 2π/7)** (Stage 26 `integration/CYCLE17_QUORUM_BLACKBOARD.md` §2, item 4b). Never evaluated. Seat α's "places of ϑ" identity in round 8 is a fragment of it.
2. **The three-channel idempotence system at proportional order** (Stage 17 R3.2(b) works at d = 2; Door C1'').
3. **Conditioned norm floors** (Stage 26 cycle 1 repair). Δ's J and J′ are conditioned versions; they were never connected to this.

## 3. Families sandwiched between Θ and ϑ (under-used, mostly from Stages 18, 19, 26)

- **Θ_COP(α):** Θ ≤ Θ_COP(α) ≤ ϑ for α ∈ (u₁, 1], with Θ_COP(u₁) = ϑ and Θ_COP(1) = Θ (Stage 18, Motzkin–Straus). OQ1: is Θ_COP(α) < ϑ for some α?
- **Θ_mix(θ) (Stage 26, cycle 21):** Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ, and "**Θ(C₇) < ϑ ⟺ ∃θ : Θ_mix(θ) < ϑ**" (Thm U21-2a). **Whether θ ↦ log Θ_mix(θ) is affine was never asked.**
- **Θ_cat (Stage 19):** capacity with unlimited free Lovász-umbrella side coordinates. Θ_COP(α) ≤ ϑ^{1−t}Θ_cat^t.
  - **Exact catalysis point, Lean 0-sorry:** 1/m(w_{u₁}^{C₇} ⊗ w₁^{C₇}) = **7 + ϑ(C₇)**.
  - Chord Conjecture B4 ⟺ Θ_cat = Θ.
- **Values in ℤ + ℤϑ:** 7 + ϑ, 27 + 2ϑ, 359 + 2ϑ + …, and Step 19's ϑ(G₉) = 1 + ϑ(C₇). Mixed kernels evaluate some fibres by ϑ and the rest by α. **These families and the Step-19 Galois entropies J, J′ have never been put side by side.**
- **Interpolation barrier** (`c7_new_math` cycle 23 Prop B23.2; Stage 37–38): on a vertex-transitive graph every log-convex interpolation between two spectral points collapses to the geometric mean. Round 7's F_c = ϑ^{1−c}(σϑ)^c has exactly this geometric-mean form, but σϑ is not a spectral point. Not yet connected.
- **Chromatic bridge (Stage 19):** lim χ(G^{⊠d})^{1/d} = |V|/Θ(G). So Θ(C₇) < ϑ ⟺ χ(C₇^{⊠d}) ≥ (2.109916+ε)ᵈ infinitely often. The strict-vector-colouring rate question is open, "leaning ≥ 2.11".
- **Axiom barrier A1–A5 (Stage 20):** a spectral point F with F(C₇) < ϑ must break F(G)F(Ḡ) = |V| on C₇, be entanglement-unsound, and be none of Gram/PSD/cone, rank over any field or finite commutative ring, ε-error capacity, entropy or polymatroid. "No known object satisfies A1–A5."

## 4. The optimal face and hypothesis (H×)

- **Stage 26 face theorem:** the optimal diagonals of ϑ(C₇ⁿ) have affine dimension 7ⁿ − 5ⁿ − 2n. Fragments elsewhere were never connected to it:
  - Stage 26 cycle 22: the 4-vertex symmetric face of ϑ(C₇²), and **Z_Bridge2**, a rank-12 PSD form over ℤ[s₇] that **vanishes on the whole face and is positive (+0.469 to +0.695) on every tested real code**. That is the shape a gap proof needs; there is only finite-n evidence.
  - The F15 fibre-Schrijver map sends codes near the face with 9–21% "non-Perron leakage" on every C₇ code, against 0% on C₅.
- **Evidence for (H×):** S26-C10-2DSeal (among 2-D edge-supported PSD kernels the product (u₁, u₁²) is the unique optimum, with explicit KKT); the checksum-layer theorem; full-Lovász linear quotients with ϑ(Q)·|U| = ϑᵈ.
- **Evidence against, on product-like but non-product graphs:**
  - On G_M = Cay(F₇ᵈ, S_M) (Stage 26 cycles 14–15), the optimal Schrijver duals put up to 60.5% of their weight on frequencies the product dual zeroes, with ϑ′ < ϑ strictly.
  - A [7,3]₇ multi-subspace quotient has a strict Lovász gain of +0.232227 over the product value. Its dual certificate was never examined.
  - F10-Lin-M2 is refuted on EF[5,3]₇: coordinatewise Galois mixing is not a symmetry of a linear code. This is a product-rule failure under Galois mixing, the same phenomenon as G₉.
- **Earlier gadgets:**
  - C7_ear_9 (Stage 26 cycle 2): 9 vertices, ϑ = 4.298084, ϑ(complement) = 2.109916. Not the same graph as G₉; never compared.
  - H₇ = C₇² ∪ E_(2,2): vertex-transitive, ϑ′ = ϑ⁷², α = 9, Θ ≥ 9.165. A strict-gap certificate Θ(H₇) < ϑ′(H₇) is *not* Galois-obstructed and was never attempted.

## 5. Lasserre level 2 — corrected record

- The limit L∞ is open, Stage 38 Q1. The lower end is 3.2721 (A41-4), **conditional on A41-1**: the off-block residual bound δ_b was never computed.
- **The n = 4 brackets are single-pipeline.** Independent from-scratch solves stop at n = 3. The C₇³ signed bracket is [34.0651, 34.2001] by audit and [34.0522, 34.1138] by M1.
- **Lemma A39-1 (Stage 39 audit):** a level-2 point whose pair moments vanish on every pair with a coordinate difference ±1 has value ≤ 3ⁿ. Any primal achieving ϑ must put pair mass on *mixed* pairs. gen18–gen20's primal programme "was capped at rate 3 from the start".
- Earlier blackboards (Stage 26 cycles 8, 9, 11) list "Las₂⁺ sealed at ≥ ϑ" without a source. They conflict with the open Q1 and should not be cited.
- Stage 26 cycle 13 has a different relaxation, a Terwilliger level-2 floor 35^{1/3} = 3.27107. Not to be conflated with the full Las₂.
- G₂₇ step ratios 6 → 7.104 → [8.46, 8.63] are "consistent with a rate of 9 and with a limit near 8.8" (Stage 39 audit). Round 8's clique sandwich shows ℓ_n/ϑⁿ is non-increasing on G₂₇ anyway.

## 6. Soundness battery for any new mechanism (all on disk)

- **R15 achievable-rate test (Stage 26 cycle 10):** if the argument still goes through at R = 3.2588, it is wrong. It must visibly use D_act = (ϑ/R)ⁿ − 1 → 0.
- **Ghosts:**
  - the X_Lov^{⊗d} product ghost;
  - Bern(ϑ/7);
  - the 2-atom one-point law (F1-B(b));
  - dispersed white-noise codes (F9-WN);
  - the {0,3}^{o(n)} product trap;
  - OA(M_d, d, 2, 2) corner ensembles (multipole decay);
  - the PAIR_LP 56/17 prefix array;
  - TOLERANCE sets at rate 10/3;
  - Γ-2 (round 7).
- **Calibration harnesses:** W32.3, C₅ over-kill, G₂₇, the 8–9 graph suite (`synth/cycle8..10_*/preflight_suite.py`).
- **Exact test sets:** all 980 ten-codes of C₇² and all 16,672,544 thirty-three-codes of C₇³ (1,016 orbits).

## 7. Step 19 status after the adversarial audit (digest 16 §B.9)

- **Complete and independently audited:** R7, R8 (formal statement), R8′ and the odd-cycle classification, BD (with Ω's finiteness), Γ-1/Γ-2 within scope, β1, γ-6.
- **Conditional or numerical:**
  - G1/G2 (numerical ϑ(core) = ϑ²);
  - R9–R11 as applied to any real gadget (admissibility);
  - R12;
  - Δ3–Δ5 (Slater; the density step; never red-teamed);
  - β2, β3, β6 (rest on (H×), checked numerically);
  - **the G₉ J-defect** (PSLQ identification, numerical (H×), and one inaccurate solve);
  - γ-4 (an unanswered red-team question);
  - ω-1 (a lemma cited from memory);
  - α-1(d).
- **The "F_c is spectral iff the code bound holds" claim is correct only for its value on C₇**, not as a function on all graphs (digest 16). No seat flagged this.
- **Wrong and still unmarked in the files:** r7 §18 (C₉ fill), the r7 §5 scope bullets, r7 §12 (weakened admissibility), r7 §14's expectation, round7_derivation §3 (Gmix).

## 8. Things the summaries get wrong (selected; full lists in digests 04 §0.5, 09, 15, 16)

1. "Next options" lists in syntheses are unreliable. In Stage 26 cycles 11–16 every recommended lever was killed at minute 1 of the next cycle, often by an archive citation the synthesis had missed.
2. ALL_PASS audits certify the claimed numbers, not optimality ("exact Ψ₃,₂ = 30+ϑ" was superseded by ≥ 27+2ϑ).
3. "Zero shared code" audits shared inputs. Real independence came only from `synth/cycle5_review/check_physical.py`.
4. Finite non-PSD bounds on α(C₇ᵈ) were headlined as rates. The same method gives α(C₅³) ≤ 11.178 < 5^{3/2}, so it is not submultiplicative.
5. The lower-checkpoint gates in cycles 6–18 use 3.258840750759, not today's 3.2588407547.

## 9. Unfinished threads that bear on deciding Θ (lead's ranking, judgement)

1. **The global Galois use.** The averaged height/product formula over the places of ℚ(cos 2π/7), at proportional order r ≥ n/2, which is exactly where D20-2 says fixed-r versions break. Combine with Stage 17's three-channel idempotence (exact {0,1}-forcing at d = 2) and Step 19's J/J′.
2. **Z_Bridge2 generalised:** a PSD form vanishing on the whole optimal face of ϑ(C₇ⁿ) and positive on codes, made tensor-stable. Test on Stage 26's face description and the C₇³ code library.
3. **The interpolation families** Θ_mix, Θ_COP, Θ_cat. Is log Θ_mix affine in θ? Compare the ℤ + ℤϑ values with J and J′ on G₉.
4. **(H×) on G_M Cayley graphs and the [7,3]₇ strict-gain quotient:** the concrete non-product Lovász duals already on disk. Do they contain a Galois-twisted excess face (the residual door of round 8)?
5. **H₇:** a vertex-transitive graph where a strict-gap certificate is not Galois-obstructed. A cheap testbed for any gap mechanism before C₇.
6. **Lasserre-2:** close A41-1, and build a mixed-pair primal (Lemma A39-1) on n = 3, 4 using the 1,016-orbit library.

## 10. What is not yet known from this review

Slices 01, 07, 11 and 18 are unread. Slices 02, 03, 05, 06, 08, 10, 12, 13 and 14 have only been scanned. Slice
17 (Lean inventory, dead-ends registry, seal table) has not been read by the lead. In particular, the
reference preprints outside the repo and the `c7_frontier_v2` seminars (which held the 3-wave syzygy proposal)
are not covered.
