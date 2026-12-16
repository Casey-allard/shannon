# construct_synth — Step 21 Branch A construction-mechanism synthesis (task-10)

Seat: `construct-synth`. Date: 2026-12-16. Repo: wick `/home/callard/shannon` at `bb2c058`, no commits, all writes inside this directory.

Sources read: `00_BRIEF.md`, `00_REVIEW/{STATE_SYNTHESIS,ATTACK_PLAN,REVIEW_AND_INGESTION_PLAN}.md`; Step 20 `04_SYNTHESIS_BRANCH_A.md`, `seat_psiN.md`, `seat_psiC.md`; Step 16 Track 1 `TRACK1_REPORT.md` (Thm 16-B1); Step 19 `r3_pentagon_reduction_digest.md`, `r3_mechanism_theorist.md`, `r3_literature_weighted_pentagon.md`, `r8_coupling.md`; Step 19 `L1_linear_state.md`; Stage 37 archaeology M6 (polymorph laws); discovery_v5 Stage 1 (108 atlas); qpsi pilot; archive_search for every ingredient.

## 0. TL;DR

**No new decision of Θ.** Five mechanism sheets and three cheap probes; all probes are negative or structural, none breaks a record.

1. **Probe P1 — keyed coset-union codes (M1), exhaustive at d=4 / sampled at d=5.** [Numerical]
   * d=4: all 3,651 subspaces enumerated (1,472 edge-free), 18 symmetry orbits. Best keyed code size = **105 = 7·15** (record α(C₇⁴)=108). Size histogram over edge-free subspaces: 49:664, 70:24, 98:624, 105:160. No keyed code reaches or beats 108.
   * d=5 (sampled): every edge-free [5,3]₇ code has quotient connection set of size 48 = 7²−1, i.e. H(E)=F₇²∖{0}; quotient is complete; α=1; 343. Six random edge-free [5,2]₇ codes give quotient α∈{3,4,6,7}; max size 343 < 367.
   * So keying beats the best *linear* code at d=4 (105 vs 49) but not the record; at d=5 it ties the best linear size 343 and does not approach 367.
2. **Probe P2 — is Q-Ψ strength-blindness only a block-product (product-fake) artifact?** [Numerical] **No.**
   * Reimplemented the Delsarte type-LP and verified V(d,T)=ϑᵈ for T≤Tmax(d)=[0,1,1,2,3,3,4,4,5,6,6,7] (d=1..12), matching the pilot.
   * A *block-product* type law over a partition of d (each block itself an LP-feasible law that vanishes on weights ≤T) reaches ϑᵈ only while the largest block needed is small. The minimal required block size is 1 at T=0, then grows, and hits **d** at T=3 (d=6,7), T=4 (d=10,11), T=4 (d=12→12) etc. (full table §3.2). Bounded blocks (≤6) explain only T ≲ d/4, whereas Tmax≈0.6d.
   * Hence for the top-strength cells the LP optimum is an **indecomposable, genuinely non-product type law**. The Q-Ψ “growing-strength nonlinear OA blueprint” is therefore not just a product-fake ghost; this *strengthens* the blueprint (an actual construction would need a global object).
3. **Probe P3 — Fourier/OA-strength profile of the four exact optima (10, 33, 108, 367).** [Numerical]
   * Exact strength is 0 for all four (|S| not divisible by 7), no zero frequency type at all.
   * But low-weight Parseval mass collapses with d: weight-1 share 0.04898 → 0.01007 → 0.000185 → 0.000137 (d=2..5); weight-2 share 0.74694 → 0.24101 → 0.02623 → 0.00224. The optima are converging (fast) to growing-strength OAs: **the Q-Ψ blueprint is what the data already do**.
   * Conservation law checked: Σ_m w(m)Q_m/(ϑᵈ|S|) = 1.000000000003 (d=5), i.e. ≤3e-12, for all four sets.

**Recommendation.** M1 (keyed coset-OA) is the only mechanism with an exact scalar loss functional and a concrete algebraic search space; its small-n ceiling is measured and negative. M2 (nonlinear algebraic OA) is its OA-first twin. M4 (weighted-pentagon fixed-type corner) is a real reduction to a recognised external open problem and is the one route that would break C23 (not Θ=ϑ) if won. M3/M5 are exploratory. None of the five has a first step that this seat believes can fail cheaply beyond what is listed in §3.

## 1. What the record fixes (the constraints every mechanism must respect)

Let S ⊂ ℤ₇ᵈ be independent in C₇^{⊠d}, E={0,±1}ᵈ∖{0}, ρ=|S|/ϑᵈ, Ŝ(ξ)=Σ_{x∈S} exp(2πi ξ·x/7), w(ξ)=∏ μ(ξ_i), μ(0)=1, μ(±1)=u₁=0.80194, μ(±2)=u₂=0.35690, μ(±3)=0. Core = {ξ : no ±3 coordinate} (support of w).

- **Corridor**: 3.25884075 ≤ Θ(C₇) ≤ ϑ = 3.31766720739. Branch A (Θ=ϑ) needs ρ_d = e^{−o(d)}.
- **Conservation law** [Proved, discovery_v5 §4.1, = Thm 16-B1]: Σ_{ξ∈Core} w(ξ)|Ŝ(ξ)|² = |S|²(1/ρ−1); equivalently Σ_m w(m)Q_m = ϑᵈ|S| with Q_m=Σ_{type m}|Ŝ|². Branch A ⇔ weighted Core energy o(|S|²).
- **Q-Ψ (Step 21 pilot + my reimplementation)**: B_d-symmetrised Delsarte type-LP with spectral vanish on all frequency types of Hamming weight ≤T keeps value **ϑᵈ** for T=0..Tmax(d), Tmax = 0,1,1,2,3,3,4,4,5,6,6,7 for d=1..12; infeasible at Tmax+1. No 2-point LP-level strength contradiction exists.
- **Keyed Core-Sum identity** [Proved, Thm 16-B1, special case; Step 12]: for S=L+K (L linear, K a set of coset reps, S independent, |S|=|L||K|):
      |S| = ϑᵈ / (1 + Σ_{ξ∈L^⊥∩Core∖0} w(ξ)|K̂(ξ)|²/|K|²).
  The bracket is the *exact* loss functional of a keyed code.
- **Product-fake lemma** [Proved, Ψ-N N6.3]: a pair law that is a tensor product of bounded-block feasible laws with value ϑᵈ cannot be realised beyond Π α(block) → exponential loss. So mechanisms must be global / growing block size.
- **Idempotence** [Proved]: Ŝ∗Ŝ = 7ᵈŜ (since 1_S=1_S²). Consequence: if supp(Ŝ) is additively closed then it is a subgroup of ℤ₇ᵈ (exponent 7), hence S is a union of cosets of a subgroup — i.e. exactly a keyed code S=L+K. Cancellation-free spectral support therefore = the keyed family of M1; non-keyed families live where Ŝ(ξ) is a *cancellation* among products.
- **NonPerronBarrier** [Lean]: no finite nonnegative integer transfer matrix has Perron root ϑ^d; a branch-A family must be aperiodic or growing-state.
- **Exact small-n structure**: 980 max 10-sets (d=2); 16,672,544 max 33-sets / 1,016 orbits (d=3); 486 orbits of 108 (d=4); 32 non-isomorphic 367-codes (d=5), all dominating, all obey (k010,k110,Q1)=(20+t,550−4t,10−t), t=0..5; peeling I6=3·367+8, I7=10·367+16, I8=33·367+16. Exact strength 0 at all four record sizes (§3.3).
- **Weighted pentagon** [Thm D2]: Θ_w(P*) ≤ Θ_w(H₆) ≤ 322+Θ_w(Q), P*=C₅[359,19,8,8,348]; ϑ_w(P*)=367.58856 (5th root 3.2589102 > C23); α_w(P*^m)=367, 134753, 49475407 (m=1,2,3). Equivalent to the external open question C(C₅;p)=λ(C₅;p) for non-uniform p.

## 2. Mechanism sheets (>=3; fields as requested)

Tags: [Proved] = from the record / a short proof here; [Numerical] = this seat's computation; [Idea] = proposal.

### M1 — Keyed coset-OA: S = L + K with a nonlinear Fourier-annihilating key

- **Statement** [Idea]. For growing d choose a linear L ⊂ F₇ᵈ with L∩E=∅ and dual distance T+1 (so L is an OA of strength T), and a key K ⊂ F₇ᵈ (a set of coset reps) whose quotient image is independent in the Cayley graph Γ_L on Q=F₇ᵈ/L (connection set B_L = cosets meeting E). Then S=L+K is independent and
      ρ = 1 / (1 + Σ_{ξ∈L^⊥∩Core} w(ξ)|K̂(ξ)|²/|K|²).
  Mechanism: use Q-Ψ to pick T≈τd (τ up to Rao wall ≈0.6); pick L a q-ary linear OA of dual distance T+1 at the best available rate; pick K to be a *weighted Fourier annihilator* of L^⊥∩Core (ideally L^⊥∩Core is a small Galois-closed set), while K stays independent in the quotient graph. The nonlinearity is in K: it is what lets a code have OA strength beyond the linear Singleton bound T ≤ d−k = 1−R (a linear OA has T≤d−k).
- **Hidden assumption broken**. (a) “OA strength is tied to rate by Singleton/Rao for the constructions we have” — nonlinear keyed OAs are not covered by Singleton. (b) “optimal constructions can be taken to be subspaces” (the Θ_lin / Davenport box). (c) “bounded-block products suffice” (product-fake): K must be global.
- **Nearest prior art**. Thm 16-B1 (keyed Core-Sum); Step 12 basis-free Core-Sum; Lemma A36-1 / Thm 36-T3.1 keyed-flat C₅⁴ (the C₅ proof of concept: zero-rate-loss keys annihilate all nonzero modes); Q-Ψ; Stage 39 T4 hole-graph programme; L1_linear_state (Θ_lin=7^{1−1/δ}).
- **Cheapest first falsifier (executed, P1)** [Numerical]. Exhaustive over all keyed codes with linear L at d=4: max **105** (record 108). At d=5 sampled: max **343** (record 367). An analytic continuation: prove Σ_{L^⊥∩Core} w|K̂|² ≥ cᵈ for all edge-free L, K (e.g. by AM-GM + Galois norm integrality of K̂); or enumerate d=5 completely and d=6 partially.
- **What success would imply**. A keyed family with Σ_{L^⊥∩Core} w|K̂|²/|K|² = o(1) gives ρ=1−o(1) → Θ(C₇)=ϑ (Branch A), with an explicit two-part construction (L fixed by an algebraic code, K given by a nonlinear key). Failure (Σ≥cᵈ for every keyed family) would close the only construction family with an exact loss functional.
- **Weakest point**. The small-n trend is negative and strong (best keyed 105 vs 108; 343 vs 367); the key must both annihilate all dual Core words and remain independent, which is a possibly empty conjunction.

### M2 — Nonlinear algebraic OA (strength beyond Singleton): Kerdock/Gray/AG lifts

- **Statement** [Idea]. Build the growing-strength OA directly (not via a key): q-ary nonlinear OA families (Z₄-linear Kerdock/Preparata Gray images, Delsarte–Goethals, algebraic-geometry codes with nonlinear twists) whose dual distance is τd while size is ϑᵈ; then “clean” independence by a character twist / template absorption.
- **Hidden assumption broken**. That an OA of strength τd and size ϑᵈ must come from a linear code (Singleton: τ≤1−R). Rao's bound allows τ≲0.64 at |S|=ϑᵈ whereas linear codes can only have τ ≤ 1−log₇ϑ=0.384. Nonlinear OAs (Kerdock-type) are the classical precedent for beating linear OA bounds.
- **Nearest prior art**. Stage 15 `pos1_lb_nonlin.md` (Z₄₉ Kerdock/Preparata, Galois-ring GR(7²,r), Gray maps); Stage 14 random quadratic perturbations; Stage 25 “Kerdock pairs totally unimodular”; classical q-ary Kerdock/Preparata, Delsarte–Goethals, AG codes.
- **Cheapest first falsifier**. For small q=7 Gray/Kerdock-type codes compute the exact dual distance (= OA strength) and compare size×strength with the Rao/linear frontier; a single family with (τ,R) beyond Singleton and τ>0 is a signal. Also: search small d≤5 for any nonlinear OA of strength 1 and size 7^k (the exact optima have strength 0, sizes 10/33/108/367).
- **What success would imply**. An OA (strength τd, size ϑᵈ) that is also independent is exactly Branch A. An OA alone is a template, not an independent set: the “cleaning” step is the same hard problem.
- **Weakest point**. OA strength alone says nothing about independence in C₇^{⊠d}; the known nonlinear OA wins (Kerdock etc.) are for Hamming distance, not for the forbidden-difference set E.

### M3 — Idempotence-closure / cancellation spectral design

- **Statement** [Proved observation + Idea]. Fourier idempotence Ŝ∗Ŝ=7ᵈŜ. If supp(Ŝ) is additively closed it is a subgroup, so S is a coset-union and lives in the keyed family M1; **every non-keyed Branch-A family must use cancellation** among the convolution products. Hence the design space splits into (i) keyed/subgroup-support (M1) and (ii) cancellation designs: frequency patterns where the values at high-leverage frequencies are *differences* of positive contributions (Gauss-sum/character-phase style), e.g. |Ŝ|² from a quadratic character, or an “almost difference set” with the forbidden-difference set E excised. A useful LP-level spinoff is to add *quadratic* (idempotence-implied) inequalities to the Q-Ψ type-LP, e.g. Cauchy–Schwarz on Ŝ=Ŝ∗Ŝ/7ᵈ, |Ŝ(ξ)|² ≤ 7^{−d} ((|Ŝ|²)∗(|Ŝ|²))(ξ).
- **Hidden assumption broken**. “The only feasibility conditions on the Fourier spectrum are the linear Delsarte ones.” The Q-Ψ type-LP (even with strength) is only 2-point; idempotence is quadratic and is invisible to it.
- **Nearest prior art**. r8 §3 (idempotence as the only class-mixing code constraint; §6.1 killed its Fourier-shell form); r14 orientation-resolved idempotence; Stage 11 pos1_e2; `c7_frontier_v2` nonlinear idempotent-convolution syzygy; Stage 26 S26-C1.
- **Cheapest first falsifier**. Add the type-averaged Cauchy–Schwarz/idempotence inequalities to the Q-Ψ LP at d≤8 and see whether the strength-blind value ϑᵈ survives (most likely yes: it is a weak inequality) — and if it drops, MR gets a linear lever. Alternatively check the exact optima Q_m: their low-weight mass does not vanish (§3.3), so any inequality that forces low-weight mass to 0 would be refuted by the data.
- **What success would imply**. A type-level consequence of idempotence that holds for 0/1 sets and fails on the LP optimum would be a new, non-Delsarte linear inequality → potentially a Branch-B proof. A cancellation construction with ρ=1−o(1) is Branch A.
- **Weakest point**. sup(Ŝ) is the full group for all four exact optima (no zero types), so closure is vacuous on them; idempotence bites only through magnitudes, and no sharp, tensor-stable inequality is known (r8 §6.1).

### M4 — Weighted-pentagon fixed-type corner: a type-dependent port construction

- **Statement** [Idea, reduced to an external open problem]. By Thm D2 the letter route is exactly as open as: is C(C₅;p)=λ(C₅;p) for a non-uniform type p (equivalently Θ_w(C₅;p)=ϑ_w(C₅;p))? A construction mechanism: at the ϑ-optimal type p* of the heavy pentagon (p_heavy→1) the capacity is determined by a corner derivative: Θ_w(P_K)−K → e^κ, κ=∂_ρ[C(C₅;p_ρ)−h(ρ)] at ρ=0⁺, and ϑ (Marton) gives κ_ϑ=ln(4−2√2)=0.1584 (r3 mechanism theorist). The construction task is therefore: **attach sparse light “port” letters adjacent to the two heavy letters of C₅ and choose their type so that the port insertion has net gain e^{κ_ϑ} per unit weight**. Concretely, build codes whose letter-type profile is p_ρ (not uniform) by block substitution; the fixed-type capacity C(C₅;p) is the quantity to match.
- **Hidden assumption broken**. “The uniform type is the only relevant type” and “the weighted pentagon is just C₅ with weights” (not vertex-transitive; Lovász's √5 mechanism needs uniform type). A type-dependent construction would be genuinely new (C(C₅,p) is unknown for every non-uniform full-support p: Tuncel et al. 2009; Charpenay–Le Treust–Roumy 2023/25, checked again by lit-scout).
- **Nearest prior art**. Thm D2 sandwich; r3_mechanism_theorist corner reduction (Conjecture CORNER); Vrana G-join (log Θ(C₅[q]) = max_p [C(C₅;p)+Σp_i log q_i]); Marton 1993; P*=C₅[359,19,8,8,348] (ϑ_w=367.58856; α_w at m=1,2,3 = 367, 134753, 49475407, i.e. rate 367.110, 99.87% of ϑ).
- **Cheapest first falsifier**. On the small test bed P₂=C₅[2,1,1,1,2] (7 vertices): compare λ(C₅;p) (Marton, a tiny convex programme) with α_w(P₂^m)^{1/m} for m=3,4 (record: α_w(P₂³)=31; best m=4 is 100 with upper 122; √α_w(P₂²)=√10=3.1623 vs ϑ_w=3.19656). A strict gap at m≤4 that persists is evidence against C=λ. Also compute the corner derivative ∂_ρ of the Marton value and of the best finite-m rates.
- **What success would imply**. Matching λ at the ϑ-optimal type for all weighted pentagons would give Θ_w(P*)=ϑ_w(P*)=367.58856 → 5th root 3.2589102 > C23: **the corridor would break** (not Θ=ϑ: this is a lower-bound gain inside Branch B's letter route). Conversely, a strict fixed-type gap C(C₅;p)<λ for some p would be a proof of Θ(C₇)<ϑ (Branch B) via the D2 sandwich.
- **Weakest point**. This is an externally recognised open problem; no new construction has been exhibited; finite-m weighted codes stall at 99.87% of ϑ_w and “short-cycle families cap ≤367.5164”.

### M5 — Exact-polymorph defect-charge extrapolation (peel / glue / transfer)

- **Statement** [Idea]. The exact optima are not generic: all 32 d=5 367-codes are dominating sets obeying the exact linear law (k010,k110,Q1)=(20+t,550−4t,10−t), t=0..5; the d=6,7,8 records obey the unified peeling formula I6=3·367+8, I7=10·367+16, I8=33·367+16; the d=4 108-set lives in 486 orbits with a rigid asymmetry (485/486 trivial stabiliser) and always a saturated 10-slab; d=3 has 1,016 orbits / 16.67M sets. Mechanism: treat the defect parameter t as a conserved charge and build a growing-state transfer/tiling (compose boundary states of exact polymorphs). A family whose defect density t/d → 0 would give rate → ϑ.
- **Hidden assumption broken**. “Exact optima are random-like and carry no usable invariant” (Stage 29 Ceiling-1/2 says they look random to low-order statistics) — the linear polymorph laws say the opposite at the finite-n level. A charge-based tiling would evade the finite-state NonPerron barrier by letting the boundary-state alphabet grow with d.
- **Nearest prior art**. Stage 37 archaeology §2.5 / §4 M6 (polymorph linear conservation law, unified peeling); `SOCRATIC_LEDGER.md` (sprint5) status; Stage 29 Ceiling; discovery_v5 Stage 1 (108 atlas).
- **Cheapest first falsifier**. Check whether the d=6 1109-code (3·367+8) can be decomposed into 367-polymorphs with a t ∈ {0..5} charge; compare its (k010,k110,Q1) law with the d=5 line; check whether the 486 108-orbits' “3,365 polymorph signatures” (k010∈[17,32]) sit on a line analogous to (20+t,550−4t,10−t). If the charge density does not decrease with d, kill the mechanism.
- **What success would imply**. A defect-charge transfer operator with vanishing charge density is a Branch-A construction; a linear charge invariant that upper-bounds the loss would be a new (integrality-type) proof direction.
- **Weakest point**. Most speculative; the peeling recursion alone has rate 3 (I6=3·367+8), and the record shows every bounded-block gluing keeps ≥96% of the excess inside the intermediate's own ϑ (Ψ-C gluing-loss accounting).

### Considered and not promoted

- **Random template + absorption (Rödl nibble)**: the conflict hypergraph is 2ᵈ-uniform with codegree/degree ≈ 1/2; nibble hypotheses fail (Ψ-C §6c, Stage 28 Thms 3B.1–3B.2 random-reservoir absorption collapse).
- **Direct algebraic varieties / quadrics**: level sets have constant density ~1/7 → conflict count |S|²|E|/7ᵈ huge; independence needs density (ϑ/7)ᵈ. Not viable.
- **Catalytic product surplus**: α(C₇²⊠C₅)=23>10√5 gives only Θ≥√(23/√5)=3.207; no lifting to all d (its rate is governed by Θ(C₇)²Θ(C₅) anyway).
- **Difference-set / bent designs**: a difference set has every difference λ>0 times, so it cannot be independent (λ must be 0 on E); a partial difference set with E excised is M3, no known instance.

## 3. Probes — details and numbers

All scripts are in this directory; all ran on wick CPU-only (CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS≤2), python 3.12 .venv. JSON outputs beside them. No writes outside `construct_synth/`.

### 3.1 P1 — keyed coset-union classification (`probe_keyed.py`, `probe_keyed_d5.py`, `probe_keyed_out.json`, `probe_keyed_d5_out.json`)

Definitions: E={0,±1}ᵈ∖{0}; Q=F₇ᵈ/L; B_L = {cosets meeting E}; Γ_L = Cayley graph on Q with connection B_L. S=L+K is independent iff K̄ is independent in Γ_L (exact; checked by construction). α(Γ_L) computed by CP-SAT (OR-Tools), with x_0=1 (Γ_L vertex-transitive).

**d=4 exhaustive** (all subspaces by RREF): total subspaces 3,651 (dim1 400, dim2 2,850, dim3 400, dim4 1); edge-free L: dim1 360, dim2 1,112, dim3 0, dim4 0. Under coordinate permutations × sign flips (order 384): dim1 8 orbits, dim2 10 orbits. Keyed size = 7^k · α(Γ_L).

    histogram over edge-free subspaces: 49: 664 | 70: 24 | 98: 624 | 105: 160
    best: 105 = 7·15, k=1, L = <(1,1,1,2)> (orbit count 32), |B_L|=72, status OPTIMAL.

(No keyed code reaches 108. Note it beats the best linear code at d=4: 49.)

**d=5 sampled** (random H, kernel edge-free):

    h=2 (|L|=7^3=343): 25 random edge-free [5,3]_7 codes, all |B_L|=48 = 7^2-1, quotient complete, alpha=1 -> |S|=343.
    h=3 (|L|=7^2=49): 6 random edge-free [5,2]_7 codes: |B_L| in {146,188,202,216,228}, alpha in {3,4,6,6,7,7}
       -> |S| in {147,196,294,343}; best 343 = 7^2*7.

Interpretation: at d=5 every sampled keyed code has |S|≤343<367; the [5,3] quotient is *complete* (α=1), so no keyed extension of a [5,3] code exists at all. (The statement “H(E)=F₇²∖{0} for every edge-free [5,3]_7” is verified on 25/25 random samples, not exhaustively here.)

### 3.2 P2 — Q-Ψ LP block-product analysis (`probe_lp_blockproduct.py`, `probe_lp_blockproduct_out.json`)

Reimplemented the type-LP of the pilot (Krawtchouk type matrix; row-scaled HiGHS; same K-normalisation). Reproduced V(d,T)=ϑᵈ exactly (rel. err ≤ 2.3e-13) for d≤10 and T≤Tmax; boundary cells none at d=11 T=7 and d=12 T=8,9 (my run: infeasible; pilot had unresolved numeric status 4 there).

    Tmax(d) for d=1..12: 0,1,1,2,3,3,4,4,5,6,6,7

Block-product value: BP_b(d,T) = max over partitions of d into parts ≤ b of Π V(part,T). (Each block's law vanishes on its own types of weight ≤T; then the product law vanishes globally on weight ≤T and has value ΠV.) Minimal b with BP_b(d,T) = ϑᵈ:

    d=4:  T=1->2, 2->4
    d=5:  T=1->3, 2->5, 3->5
    d=6:  T=1->2, 2->6, 3->6
    d=7:  T=1->3, 2->7, 3->7, 4->7
    d=8:  T=1->2, 2->4, 3->8, 4->8
    d=9:  T=1->3, 2->5, 3->9, 4->9, 5->9
    d=10: T=1->2, 2->5, 3->5, 4->10, 5->10, 6->10
    d=11: T=1->3, 2->6, 3->6, 4->11, 5->11, 6->11
    d=12: T=1->2, 2->4, 3->6, 4->12, 5->12, 6->12, 7->12
    (T=0 -> b=1 for all d: the 1-D product law is optimal at T=0.)

So block-product (product-fake) laws reach the Q-Ψ optimum only for T up to ~d/4 (bounded blocks ≤6: only T≤3 at d=10,11,12). For the top-strength cells the optimum is an **indecomposable** type law (min block = d). Q-Ψ strength-blindness is therefore *not* a mere block-product artifact at high T: the LP genuinely admits non-product high-strength type laws.

### 3.3 P3 — Fourier/OA-strength profile of the exact optima (`probe_optima.py`, `probe_optima_out.json`)

Sets: the four certificate witnesses in `external/c7_proof_bundle/certificates/witness_k{2,3,4,5}_*.json`. Q_m = Σ_{type m} |Ŝ(ω)|² from an FFT of 1_S; total Σ_m Q_m=7ᵈ|S| (checked); w-mass share = Σ_{type m}Q_m / total.

    d  |S|   rho      w1       w2       w3       w4       w5       strength  type-law entropy  support
    2   10  0.9085  0.04898  0.74694    -        -        -          0          0.923          8/10
    3   33  0.9037  0.01007  0.24101  0.65271    -        -          0          0.860         16/20
    4  108  0.8914  0.00019  0.02623  0.39140  0.53721    -          0          0.788         30/35
    5  367  0.9131  0.00014  0.00224  0.05226  0.51046  0.41307     0          0.710         49/70

- exact strength 0 for all four (no zero frequency type); consistent with |S| not divisible by 7.
- low-weight mass collapses fast: weight-1 is 4.9% (d2) → 0.014% (d5); weight-2 74.7% → 0.22%. The optimum is already close to a growing-strength OA at d=4,5: that is the Q-Ψ blueprint in the data.
- conservation: Σ_m w(m)Q_m/(ϑᵈ|S|) = 1.000000000003 (d5) and within 3e-12 for all four.

## 4. Novelty ledger (archive_search done for every ingredient; nearest prior named)

- [Numerical, new] exhaustive d=4 keyed-coset-union census (all 3,651 subspaces; 18 orbits; max 105<108); d=5 sampled keyed census (max 343<367; [5,3] quotient complete).
  Nearest prior: Thm 16-B1; Lemma A36-1 keyed-flat C₅⁴; [5,3]_7 in `L1_linear_state.md`. The keyed template itself is Ψ-C's, not new; the census is.
- [Numerical, new] Q-Ψ block-product/min-block table. Nearest prior: Q-Ψ pilot; product-fake lemma (Ψ-N N6.3); no prior computation of this decomposition.
- [Numerical, new] weight-mass profile of the four exact optima (record claimed “near strength-2 OA” for d=4; this quantifies it across d and verifies conservation). Nearest prior: discovery_v5 Stage 1 (108 atlas), cycle14 algebra (OA t=2 origin), Step 16 Track1 table.
- [Proved, elementary] additively-closed supp(Ŝ) ⇒ subgroup ⇒ coset-union/keyed. Nearest prior: r8 §3 (idempotence), statement is the elementary conditional form; no prior exact statement found.
- [Idea] mechanism sheets M1–M5: frameworks synthesised from the recorded primitives; none is claimed as a new theorem. M1 = Ψ-C's keyed template + Q-Ψ; M4 = r3 corner reduction; M5 = Stage 37 polymorphism.
- No duplication flags: archive_search for “keyed core-sum”, “orthogonal array strength”, “idempotence Fourier”, “weighted pentagon fixed-type” gave only the cited intra-project sources.

## 5. What remains / recommended next steps (cheap, ordered)

1. **Complete d=5 keyed enumeration** (only sampled here): canonicalise all edge-free subspaces of F₇⁵ under the sign/perm group; the size-343 ceiling is very likely exact. If so, record “keyed coset-union ≤ 343 < 367 at d=5”. Cost: one sitting.
2. **Add idempotence-implied inequalities to Q-Ψ** (M3): the averaged Cauchy–Schwarz |Ŝ(ξ)|² ≤ 7ᵈ⁻¹((|Ŝ|²)∗(|Ŝ|²))(ξ); solve the resulting quadratic-constrained type-LP numerically at d≤8 and see whether ϑᵈ survives. If it drops, MR has a new linear lever.
3. **M2 OA-first test**: compute the OA strength of a small q=7 Z₄-linear/Gray Kerdock-type code and compare with the linear Singleton frontier. This is the cheapest way to see whether a nonlinear OA beyond Singleton even exists at q=7.
4. **M4 corner test**: on P₂ = C₅[2,1,1,1,2], compute λ(C₅;p) and compare with α_w(P₂^m)^{1/m} for m≤4 — a cheap test of whether C(C₅;p)=λ(C₅;p) could ever be attained by a construction.
5. **Kill M1 analytically if possible**: prove Σ_{L^⊥∩Core} w(ξ)|K̂(ξ)|² ≥ cᵈ for all edge-free L and all quotient-independent K (use w's product structure + norm integrality of K̂). For the top-strength cells the LP optimum is not block-product (P2), so a proof must use the restriction to coset-unions (non-convex) somewhere.

## 6. Files

    README.md                    this file
    probe_keyed.py               d=4 exhaustive keyed census (CP-SAT, orbit-reduced) -> probe_keyed_out.json
    probe_keyed_d5.py            d=5 sampled keyed census -> probe_keyed_d5_out.json
    probe_lp_blockproduct.py     Q-Psi LP + block-product analysis -> probe_lp_blockproduct_out.json
    probe_optima.py              Fourier/OA-strength profile of 10/33/108/367 -> probe_optima_out.json

(The stale `probe_keyed.log` is a 12-byte leftover from an abandoned first B&B attempt; ignore it.)
