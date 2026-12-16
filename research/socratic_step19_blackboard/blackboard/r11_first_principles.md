# r11 — First-principles blackboard: what a deciding mechanism must do, and where it can still live (lead, 2026-12-16)

Done by the lead alone, with no agents and no computation. It uses `review/REVIEW_MASTER.md` for history. Every
"kill" below gives its reason. Every "hypothesis" is marked as one.

## 1. The real problem, stated physically

- An independent set of C₇^{⊠n} is a packing of disjoint 2×…×2 boxes in ℤ₇ⁿ, equivalently unit cubes in (ℝ/3.5ℤ)ⁿ (Lean, `ContinuousTorusAndCatalytic.lean`).
- Volume gives M ≤ 3.5ⁿ. The true rate is in [3.2588, 3.3177], so the *covered fraction* (Θ/3.5)ⁿ → 0. **At capacity the packing is exponentially sparse.**
  - The question is not how to fill space. It is how fast density must decay with dimension because 3.5 is not an integer: the per-dimension efficiency Θ/3.5 lies in [0.9311, 0.9479].
- **Spectral form of Lovász (exact, every independent set).** Let p(ξ) = |ĝ(ξ)|²/(7ⁿM) be the code's spectral probability measure, and Λ_ξ = Π λ_{ξ_i} with λ = (2.110, 1.692, 0.753, 0) by class (0, ±1, ±2, ±3). Then
  **E_p[Λ] = 1**, with the zero frequency contributing exactly μ := M/ϑⁿ.
  - Lovász's bound is μ ≤ 1.
  - Θ = ϑ needs only μ_n = e^{−o(n)}. So **near-capacity codes may put almost all spectral mass away from the Lovász-optimal (±3) structure.** That one fact is behind every dilution kill.

## 2. What any mechanism deciding Θ(C₇) must satisfy (each forced by a proved result)

| # | Requirement | Forced by |
|---|---|---|
| S1 | Act on log μ at exponential scale. Sizes of algebraic numbers are useless (Liouville scale) | Stage 36 T1.4; r9 |
| S2 | Couple ≥ 2 Galois orbits non-separably (≥ 3-point) | Γ-1–Γ-4; r9 addendum |
| S3 | Use coupling of order proportional to n (r ≥ n/2) | Stage 26 D20-2; Stage 17/18 conditioning collapse; γ-2 |
| S4 | Survive dilution: only statistics on Ω(n) coordinates jointly | Stage 26 cycle 3 MARGINAL_DILUTION; F9-WN; K17-1 |
| S5 | Not a fixed-degree PSD/cone, rank, entropy/polymatroid, or ε-error functional | Stage 20 A1–A5; seal families 1–3 |
| S6 | Exact (no loss) on C₅; consistent with W32.3 and G₂₇ | calibration quartet |
| S7 | Not a finite vertex-transitive relation certificate (if aiming at Θ = ϑ) | R7–R8′ |

## 3. Leads from the review killed by reasoning today

- **Face-annihilating PSD forms (generalising Z_Bridge2).** Averaging over translations keeps such a form PSD and zero on the (translation-invariant) optimal face, and does not lower its minimum over codes. So WLOG it is circulant with Ẑ ≥ 0. Stage 26's construction gives optimal X with X̂ > 0 on all of Z_n, so Ẑ is supported on R (no ±3 coordinate). That is a Delsarte weighting. Its value on codes is controlled by R-energy, which §1 shows is unconstrained at exponential scale. **Delsarte-level; fails S1/S4.**
- **Three-channel idempotence (Stage 17).** 3 Galois equations against n distance classes: determined only at n ≤ 2; lifted, it follows from the edge zeros (r10 §1). **Fails S3.**
- **Averaged Galois height; group-ring norm** (r9). **Fail S1 and S2 respectively.**
- **Integer three- and four-point counts** (r10): repeats Stage 26 cycles 2–3 (`CYCLE2_MIXED_CUBIC.md`, `synth/cycle3_incidence`). Not new.

## 4. Where a mechanism can still live

**4.1 The one first-principles target history left open: amortised gluing loss** (Stage 26 `dual/cycle3_box_gluing/README.md`, cycle 3; restated in cycles 11–23; never attacked as an all-n statement).

- **Exact identity.** α(C₇^{⊠m} ⊠ H) = 2^{−m} max_Y (Σ_s|Y_s| − Σ_x d_m(J_x)), where d_m is a box-packing deficit inside each suffix's signature J_x.
- **Target.** liminf of the average of D_{2j} = 49 − 4A_{2j+2}/A_{2j} strictly above 49 − 4ϑ² = 4.9723 ⇒ Θ < ϑ. Lovász already gives ≥ 4.7453.
- **Equivalent labelling form (m = 1, lead).** A code in C₇^{n+1} is a map x ↦ R_x ∈ Ind(C₇) on suffixes x ∈ ℤ₇ⁿ, with weight |R_x| ∈ {0, 1, 2, 3}. For adjacent x ~ x′, R_x ∪ R_{x′} must be independent and disjoint.
  - A_{n+1} = max Σ_x |R_x|.
  - A label of size 3 forces all 3ⁿ − 1 neighbours to ∅. A label {a, a+2} allows only the singletons {a+4} or {a+5} on neighbours.
  - The loss is how often "heavy" labels block their neighbourhoods.
- Against the requirements: it is S3-compliant by construction (whole suffix space), and S4-relevant (the loss is a joint statistic). The open problem is to bound the loss **from the geometry of C₇ⁿ itself**: the identity is graph-independent, and it is exact (zero loss) for the complement-prefix graph.

**4.2 Hypotheses (new; each must still be checked against the unread review slices 01, 07, 11, 18)**

- **H1 — label-transport bound** [HYPOTHESIS].
  - In the labelling form, heavy labels (|R| = 3) can occupy only an independent set of suffixes, and each one kills a 3ⁿ-box.
  - Claim to prove: the average label weight over x is at most (ϑ/7)·(something < 3.5 per step) *uniformly in n*, by a transport argument that moves weight from heavy labels to the boxes they kill.
  - First check: compute the optimal label distribution for n = 1, 2 exactly (A₂ = 10, A₃ = 33), and see whether the heavy/light trade-off is already strictly inside Lovász.
- **H2 — loss is forced by odd cycles in signatures** [HYPOTHESIS].
  - For m = 1 the deficit d₁(J) counts odd runs of J ⊂ ℤ₇. A suffix that is in all 7 bags contributes 1 (7 is odd), and that is the C₇-specific parity (on C₅ the analogous count is what perfect codes avoid).
  - Claim: in any near-capacity code a constant fraction of suffixes have a full or odd signature, at every scale.
  - This is a **parity-of-7** statement, not a Galois one. It would explain C₇ against C₅ by oddness of the run structure, and would have to fail for C₉ only if Θ(C₉) = ϑ(C₉).
- **H3 — Galois enters through the labels** [HYPOTHESIS, speculative].
  - The label alphabet Ind(C₇) with the "far" relation is a small fixed graph 𝒦. Its Lovász-type weighting has values in ℚ(cos 2π/7).
  - If the label process of a near-capacity code had to be Lovász-optimal on 𝒦 at every scale, R8-type conjugate positivity would constrain it, as a *process* rather than a finite certificate. That could satisfy S7's escape and S3 together.

## 5. Plain status

No new mechanism is proved. The requirements S1–S7 are now explicit and sourced. Three review leads are closed by
reasoning. The best-defined open first-principles target is the amortised gluing loss, with three hypotheses
attached. Of these, H1 can be checked exactly at n = 1, 2 in seconds.

## 6. H1 and H2 checked against exact values and prior files (lead, 2026-12-16)

**H1 is killed in per-step form; amortised, it is the README's target.**
- Any per-step form A_{n+1} ≤ c·A_n with c < ϑ is false at n = 1: α(C₇²)/α(C₇) = 10/3 = 3.3333 > ϑ = 3.3177. Both values are exact (Lean).
- So label weight cannot be pushed inside Lovász step by step. Only an amortised statement can hold, and that is exactly `dual/cycle3_box_gluing/README.md`'s mean-loss target. H1 adds nothing.

**H2 is already in the box-gluing files.**
- The README states d₁(J) is exactly the number of odd components of J ⊂ ℤ₇.
- `SLACK_HOLONOMY.md` already maximises the odd-cycle count over permitted matchings to certify loss for any seven-bag configuration. Its physical calibration uses the 33-code, with bag sizes (9,10,9,10,9,10,10).
- H2 restates that programme.

**The labelling form** is the classical description of α(G⊠H) by Ind(H)-valued maps, credited in the README to Hales and to Alipour–Gohari–Taziki. Not new.

**Net for r11.** Requirements S1–S7 and the three kills in §3 stand. Of the hypotheses in §4.2, H1 and H2 are not new. **H3 is the only untested item**: the Galois constraint acting on the label *process* across scales rather than on a finite certificate.

**Lesson recorded.** The prior-art check must cover the *sibling files* of a source, not just the file found. I read the box-gluing README but not `SLACK_HOLONOMY.md` before stating H2.

## 7. H3 tested (lead, 2026-12-16) [KILLED by reasoning; prior results identified]

H3 said the Galois constraint could act on the *label process* of a near-capacity code across scales.

- **Finite-state version is already settled.**
  - Stage 17 (automaton–catalytic bijection, quasicrystal R3.1; soundness Lean 0-sorry): Θ(G) = sup over strongly connected labelled automata of their Perron roots. So a finite-state label process across scales is exactly such an automaton, and its rate is a Perron number.
  - `ShannonC7/NonPerronBarrier.lean` (Lean-certified: `exists_larger_abs_root_of_int_poly`, `lovaszCubicPoly_irreducible`): ϑ(C₇)'s minimal polynomial has a root of larger modulus, so no finite nonnegative integer transfer matrix has Perron root ϑ.
  - So finite-state processes cannot attain ϑ exactly. But Perron numbers are dense in [1, ∞), so they can approach ϑ arbitrarily closely. **No gap below ϑ follows.**
- **Exact-optimality version fails S1.** H3 needed the label frequencies to be *exactly* Lovász-optimal at every scale. At exponential scale only μ_n = e^{−o(n)} is needed. Approximate optimality is enough, and rational frequencies approximate the irrational optimum to any accuracy.
- **Infinite-state processes** carry no constraint beyond the code itself.

**Net for r11.** All three hypotheses of §4.2 are closed:
- H1 false per step; amortised it is the box-gluing target;
- H2 already in `SLACK_HOLONOMY.md`;
- H3 = Stage 17 + NonPerronBarrier, and it fails S1.

What stands from r11 is the requirements list S1–S7 and the plain target: **a lower bound on the amortised box-gluing loss above 4.9723, derived from the geometry of C₇ⁿ.** Every Galois-flavoured route tried so far fails S1 (exactness or size), S2 (orbit-separable) or S3 (fixed order). A deciding mechanism is more likely to be geometric-combinatorial, acting on the box-gluing loss, than arithmetic.
