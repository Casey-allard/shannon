# Round 6 framing — what kind of mechanism could settle Θ(C₇)

Lead, 2026-12-15. Written after the user's correction: Step 19 rounds 1–5 drifted into nudging the
lower bound (pentagon/H₆ codes, 367.45 per letter). That stops here. This note asks what *type* of
mathematics could decide the question, using only what the repo already records. Every repo claim
carries its source. My own synthesis is marked **[lead synthesis]** and has not been audited.

## 1. Where the problem came from

- Shannon (1956) defined zero-error capacity Θ(G) = lim α(G^{⊠n})^{1/n} and settled every graph on
  at most 5 vertices except C₅. His upper bound is the fractional clique cover χ̄_f, which is 7/2 on C₇.
- Lovász (1979) built ϑ to settle C₅. Haemers (1979) showed ϑ is not always tight
  (G₂₇ = srg(27,10,1,5): Θ ≤ 7 < 9 = ϑ). That is our positive control.
- C₇ is the smallest odd cycle whose capacity is unknown. The repo's certified corridor is
  3.2588407547 (C23, d = 700) ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074
  (`docs/OPEN_PROBLEMS.md` §1, `docs/HANDOFF_CLAUDE_STEP19.md` §1).

## 2. Why C₅ closed and C₇ did not

C₅ closed through a *finite coincidence*:
- a multiplicative upper bound (ϑ);
- an exact certificate with ϑ(C₅)² = 5, an integer;
- one code at n = 2 that meets it.

In spectrum language: C₅ ≅ C̄₅, and the diagonal code of C₅ ⊠ C̄₅ forces F(C₅)² ≥ 5 for every spectral
point F.

C₇ has none of these features (repo facts):
- ϑ(C₇) = 7/ϑ(C̄₇), where ϑ(C̄₇) is a root of the irreducible cubic x³ − 7x² + 7x + 7.
  Its conjugates are 3.3177, 1.2741 and −11.5918 (`c7_new_math/cycle17/critic/critic_packing.md`,
  `stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md` White Space 8).
- So no finite power can meet ϑ exactly. No finite nonnegative transfer matrix (periodic or
  finite-state family) reaches it (`ShannonC7/NonPerronBarrier.lean`). No fixed-(k,m) cohomomorphism
  C₇^k ⊠ K̄_r ≤ C₅^{2m} ⊠ K̄_a pushes below it (Thm P17-1a).
- C₇ is not self-complementary. The complement pair gives only F(C₇)·F(C̄₇) ≥ 7, and ϑ meets that with
  equality (the W32.3 lock: `ShannonC7/ComplementDuality.lean`).

**[CORRECTED 2026-12-15, see `r7_tight_fill.md` §0]** The next bullet overstates: Seat S's Prop S6-4 shows a finite ⊔-relation could certify Θ = ϑ.

**[lead synthesis, superseded]** The C₅ mechanism, finite certificate meeting finite code, is provably unavailable
on the Θ = ϑ side for C₇. Whichever answer is true, the proof needs an ingredient of a different kind:
- **Θ = ϑ** needs a *limit* object: codes, or a non-constructive existence argument, with rate → ϑ
  along an aperiodic family. No finite object can witness it.
- **Θ < ϑ** can in principle be witnessed finitely: one new multiplicative invariant evaluated on C₇,
  as Haemers did for G₂₇. That invariant, however, must lie outside every family the repo has sealed
  (§4).

## 3. The exact reformulation (repo, audited)

- Strassen–Zuiddam duality: Θ(C₇) = min over the asymptotic spectrum Δ(𝒢) of F(C₇).
- Stage 34, Thm 34-T2.1 (`stage34_k2_hoc_spectral/beat1/BEAT1_T34_2_W323_SPECTRAL.md` §2.1), using
  Vrana log-convexity:
  - The log-image 𝒦(C₇, C̄₇) is compact and convex.
  - **Θ(C₇) = ϑ(C₇) iff the vertical line x = ln ϑ₇ supports 𝒦.** Equivalently, the wedge
    W = {x < ln ϑ₇, x + y ≥ ln 7, y ≤ ln(7/3)} contains no spectral point.
  - Θ < ϑ iff a one-sided spectral path leaves ϑ with d/dt ln F_t(C₇) < 0.
  - A two-sided smooth path through ϑ can lower C₇ only if it also lowers C̄₇ below ϑ(C̄₇) and keeps C₅
    fixed to first order.
- Every spectral point known in the literature lies on one segment: from ϑ = (3.3177, 2.1099) to
  χ̄_f = H_f^𝔽 = (3.5, 7/3), over every field and division ring (Thm 34-T2.2). The wedge is empty of all
  known points.

## 4. What each answer requires, and what is already sealed

### Branch B: Θ < ϑ, a new spectral point inside the wedge

Necessary properties (repo):
- F(C̄₇) > 2.1099 (complement sacrifice, W32.3), and F(C̄₇) ≤ min(F(C₅), 7/3).
- It must pass G0: it has to use exact zero-conflict and integrality, not just density.

Families already shown ≥ ϑ or ≥ 3.5 on C₇ (handoff §3A; Stages 34, 37, 41):
- every ⊗-closed PSD/copositive cone, including ϑ′, ϑ⁺ and 3-point relaxations;
- fixed-level Las_k / NPA;
- every field, ring, tracial or vN rank;
- partition, slice and flattening tensor ranks of every order;
- Schatten O_p (Γ_p ≤ 2 on odd cycles);
- 2-point and 3-body Fourier, Cohn–Elkies, Whole-Cube and Wilson-loop bounds;
- low-degree and low-support polynomial methods.

**[lead synthesis]** The one worked example of the needed behaviour is Haemers on (G₂₇, S₂₇):
- H_f(G₂₇) ≤ 7 < 9 = ϑ, while H_f(S₂₇) ∈ [27/7, 4.5] > 3 = ϑ(S₂₇)
  (Stage 34 calibration table).
- The point is *complement-asymmetric*: it beats ϑ on G and pays for it on Ḡ.
- Its source is algebraic accident: G₂₇ has a rank-7 fitting matrix coming from the 27 lines on a
  cubic surface.
- The repo proved C₇ has no such accident over any field or division ring, and none in any tensor-rank
  form.

So the open Branch-B question is not "find a stronger relaxation". It is:

> **What non-linear-algebraic structure could make a multiplicative, monotone invariant
> complement-asymmetric on (C₇, C̄₇) in the Haemers direction?**

The repo names the surviving shapes without having built any of them:
- growing-degree (deg ≍ n), non-univariate SOS, or non-SOS points (Stage 41 §3);
- char ≠ 2 affine, pole-excluding obstructions on H_f^ℂ(C̄₇^{*n}), building on the literal
  2 ∈ I₆(M_{G_min}) from Step 16 (handoff Avenue 1);
- "Universe II" classical-only invariants (1RSB/OGP, transport, hypercontractivity), needed if the
  tracial capacity equals ϑ (Stage 29 Branch B).

Status of Las₂: Stage 41 bounds its limit at L_∞⁺(C₇) ∈ [3.2721, ϑ]. That is undecided, not ≥ ϑ.
It was retired because the finite trend points to ϑ (Conj L_∞, Stage 39 §1.3). It was not refuted.

### Branch A: Θ = ϑ, the wedge is empty

Necessary properties (repo):
- The witnessing family must be aperiodic and infinite-state (NonPerron).
- It must meet the extreme statistical "laws" in Stage 29 White Space 8, Branch A, which come from the
  Stage 27 Universe-III anatomy.
- Per Stage 36's stop list, simple random processes fail: umbrella rounding ≤ 3ⁿ; stationary,
  Gaussian and nibble fields ≤ 2.4715ⁿ.
- Lattices jam near 3.21 (Step 18). Single- and two-frame codes plateau near 3.26 (Steps 18–19).

**[lead synthesis]** Constructions like the ones Step 19 built cannot decide Branch A, because the
target is a limit. A Branch-A *proof* needs one of two things:
- **(A1)** a non-constructive existence theorem, α(C₇ⁿ) ≥ (ϑ − o(1))ⁿ, built on a measure aligned with
  the Lovász umbrella; or
- **(A2)** a structural theorem about Δ(𝒢) that empties the wedge using an *infinite* family of relations.
  Any finite set of relations is blocked by the irrationality in §2.

One concrete probe toward A2 seems never to have been run. Stage 34 Beat 1 proposed the
Strassen-ratio squeeze ρ(C̄₇/C₅): test cohomomorphisms C̄₇³ ≤ 2C₅² ⊔ K₁ and C̄₇⁴ ≤ 2C₅³. In Phase 2 the
label 34-T2A was reused for tensor work, and I found no record of the cohomomorphism test being executed.

## 5. What this means for the next round

- Step 19 rounds 1–5 (pentagon sandwich, H₆/P* codes, zone ceilings) are lower-bound engineering.
  Their verified results stand, but they decide neither branch. They are closed as a direction.
- A next round should attack the mechanism question directly:
  - **Branch B seat.** Find the source of complement-asymmetry on (C₇, C̄₇). Calibrate on G₂₇/S₂₇
    (it must reproduce Haemers' asymmetry) and on C₅ (it must stay ≥ √5). Every proposal must say which
    §4 seal it escapes, and why.
  - **Branch A seat.** Decide whether an A1-type existence argument is even consistent with the
    Stage 29/36 laws and caps. Or find the obstruction that says Branch A needs something stronger.
  - **Spectrum-geometry seat.** Map how much of the wedge explicit relations can remove: run the
    ρ(C̄₇/C₅) test and mixed relations among C₅, C₇, C̄₇ and G₂₇. The goal is evidence on which branch
    is true, not bounds.
- Each seat runs `scripts/archive_search.py` with its own phrasing and primitives before proposing
  anything.
