# WALL AUTOPSY — FINAL

**Seat:** cartographer · **Date:** 2026-12-17 · **Anchor:** origin/main dd2e436
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954.

**Status key.** [P] proved for all n (or exact); [N] numerical, finite range only; [U] assumed / never tested; [R] refuted; [O] open.

This is the assumption → escape map for the closed families of `docs/REASSESSMENT_2026-12-17.md` §2 and `research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md`, cross-read against the Step-22 assumption ledger (A1–A18), the Round-6 ledger (A19–A36) and the archive. It proves no new bound. §4 is the exact list requested as *where the wall is not proven*.

## 0. One screen: five different things are being called "closed"

The no-go map mixes:

- **T (all-n theorem)** — e.g. θ(C₇)=θ exactly, fractional Haemers = 3.5, DNN θ-tight on the mixed-LM row (CT-A), NonPerronBarrier (with its corrected scope).
- **N (finite numerical check)** — e.g. Q-ψ strength-blind to d≤12, θ-ceiling d≤4, fixed-level Las₂ at n≤4, the d=3 bias test.
- **I (inventory)** — e.g. "all known spectral points are ≥θ", "all known constructions are 5D-core gluings". A1 is explicitly only about *the known list* (`ASSUMPTION_LEDGER.md:5`); A5 ("the list is exhaustive", `:9`) was never tested.
- **A (absence)** — "no engine", "marginal realizability has no realization", "no construction reaches θ".
- **U (untested)** — the entry appears in the no-go list but no computation exists (SDPI / entropy-power), or its scope was corrected later (NonPerron; symmetry-lossless).

Only T is a wall. The load-bearing assumptions that the closed-list wording does not establish are H1–H6 in §1. The sharpest single point is H1: **fixed-level Lasserre is not closed — the fixed-level θ-ceiling (Conj L∞) is an open Class-A target, and finite-n data provably cannot decide it.**

## 1. Six load-bearing assumptions that are NOT established (the holes)

### H1 — "fixed-level Lasserre is closed" rests on the open Conj L∞ (not a theorem)

- Receipt: "Fixed-level SDP/Lasserre … no fixed-level bound beats the LP rate" (`REASSESSMENT:31`).
- What exists: L₁=θ; L₂∈[3.27208497, θ] unconditional (A41-1, cf. `PHASE4_SYNTHESIS` §2); τ=(2,3,≥3,≥3); τ(2)=3 numerically only (Las₃(C₇²)∈[10,10.000025]).
- The limit question Lₜ := lim_n Lasₜ(C₇ⁿ)^{1/n} is a conjecture: *Conj L∞* says Lₜ=θ for every fixed t (`research/05_exact_theta_stages/stage39_residual_frontier/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S39.md:47`). It was **not** proved. Stage 41's Lemma S41-1 [PROVED] shows finite data cannot settle it: the same finite values admit supermultiplicative extensions with different limits (`research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S41.md:50–58`).
- The "fixed-level SOS seal" — lim_n Lasₜ(C₇ⁿ)^{1/n}=θ for every fixed t — is still called "the Class-A theory target"; "Fixed-level-2 SDPs are deprioritized … [HEURISTIC]. Their C₇ rate is [OPEN]" (`research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase3_audit/STAGE34_ADVERSARIAL_REPAIR.md:113`; `:41,199`).
- Load-bearing: if Lₜ<θ for any t then AG-1 gives Θ≤Lₜ<θ at once. If Lₜ=θ for all t, the convex/SOS ladder is a true no-go. Both directions remain.
- Escape: prove one Lₜ<θ (then a new upper bound) or prove Conj L∞ (an all-n pseudo-moment family); θ-rank: any Θ<θ proof forces τ(n)→∞.

### H2 — the θ-ceiling is verified only at d≤4, numerically; d≥5 and all-d are open

- `REASSESSMENT:21,30` says "θ-ceiling (numerical) … d=2,3,4". d=4 is itself [N]: a 35-type LP at d=4 = θ⁴ (HiGHS, 1−4.7e−15) plus a floating-point 2-vertex DNN certificate (eigmin −2.8e−12) (`STEP23_SYNTHESIS.md:9`).
- The ledger has A19 = "[Numerical] d=2,3; d≥4 open; per-d only, not an all-d theorem" (`round6/cross_theory/README.md:82`).
- There is no d≥5 computation and no all-d argument. Even an all-d θ-ceiling would kill only the scalar-profile linear-in-a family, not bound Θ (A34, `cross_theory:97`).
- Escape: a d≥5 failure is a non-DNN copositive profile witness (`cross_theory:135`); a proof is a no-go for that family only.

### H3 — Q-ψ strength-blindness is only d≤12, and the values are numerical

- 54 optimal cells at d=1..12 equal θ^d (max relative deviation 3.0e−13), dual bounds θ^d+8.6e−9; two boundary cells are exactly infeasible in Q(α); but "no exact primal/dual certs in Q(α) for T>0; no analytic reason for strength-blindness; d≥13 untested" (`STEP21_SYNTHESIS.md:31,36`; `:112`).
- So "Delsarte/Q-ψ type LP is closed" is a finite grid [N], not an all-d theorem. A5 (catalog completeness) does not cover it.
- Escape: a feasible (d,τ), d≥13, with value < θ^d e^{−cd}; or an analytic continuum LP statement.

### H4 — SDPI / entropy-power: the nonlinear all-n inequality was never executed

- Reassessment §2 lists "entropy/SDPI" among the closed families. The record says H22-011 (nonlinear entropy-power / SDPI) is "raised (not executed) … deferred" (`HYPOTHESIS_LEDGER.md:17`); "not executed | low priority" in Rounds 3 and 4; and "Door 5 was never executed" (`round6/archive_synth/README.md:91–97`).
- What is proved: exact 1-D SDPI constants (s*(U±3)=cos²(π/7)=0.811745) and that linear/entropy inequalities are θ-tight. The genuinely nonlinear, tensorizing object (H4) was never written or evaluated (`phase0/information-theory/README.md:28,41`).
- So this is a closure without a test: [U], not [N] or [P].

### H5 — symmetry-lossless (A12) is false for the mixed-LM QP and untested elsewhere

- A12: "Symmetric (D₇≀Sₙ-invariant) optimization captures the extremum (averaging is lossless)" (`ASSUMPTION_LEDGER.md:16`).
- A31: **[Refuted for mixed-LM]** — p*(2,1) is not class-constant (15-point support); the type-symmetrized kernel gives min energy ≥1/α₂ (bound ≤10; no gain) (`round6/cross_theory/README.md:94`).
- Averaging is valid for convex SDPs (a feasible point averages to a feasible point). It is not valid for the nonconvex problems in the same list: the mixed-LM QP, the P1 minimizer, the θ-ceiling maximisation over q. Every symmetric ansatz for those is testing only an invariant sector.
- Escape: a symmetry-broken q at d≤4 is a cheap direct test of a θ-ceiling counterexample; similarly re-check the 'symmetric 4-parameter' RG restriction (stat_mech H22-010).

### H6 — the NonPerron barrier was over-scoped: it excludes only exact attainment by one finite automaton

- Reassessment §1: "No finite-state/periodic construction reaches θ (NonPerron barrier)" (`REASSESSMENT:18`). The record's own correction: "NonPerronBarrier scope. It rules out a *single* finite automaton whose growth rate *equals* ϑ. It says nothing about sup_n α(C₇ⁿ)^{1/n}, which is approached by periodic constructions by definition" (`research/05_exact_theta_stages/stage33_c7_exact_solution/00_ADVERSARIAL_DIRECTION_AUDIT.md:56`; also `STAGE33_REPORT.md:129`).
- By Fekete, Θ=θ requires only a sequence with rates →θ (periodic constructions can do that); the barrier cannot exclude it. "Linear codes cap at 7^{3/5}" is likewise a theorem about linear codes only.
- Escape: a growing-state / aperiodic / infinite Bratteli construction, or any sequence; this is exactly the zero-cost hole.

## 2. Assumption → escape map for the closed families (one row each)

| closed family | actual receipt (scope) | load-bearing assumption | status | escape if the assumption fails |
|---|---|---|---|---|
| Lovász θ / Schrijver θ | θ=3.317667 exact | none inside the family; "no spectral point <θ" needs A5 (catalog completeness) | T; closure I | a new asymptotic-spectrum point (Face I) |
| fractional Haemers / projective rank / θ_α / Vrana / fcc / linear-algebraic ranks | H_f=3.5 all characteristics; θ_α≥θ; values ≥θ | individual values are theorems; "these exhaust the multiplicative parameters" = A5 | T values; I closure | new point; nonabelian/projective object |
| Delsarte LP (plain) | =θ^n for all n | none: exact LP duality | T; uses only two-point data (see TP below) | — |
| Delsarte type-LP + OA strength (Q-ψ) | 54 cells d≤12 = θ^d; no exact T>0 cert; d≥13 untested (`STEP21_SYNTHESIS:31,36`) | strength-blindness for all d | N; U for d≥13 | (d≥13,τ) with value <θ^d·e^{−cd} |
| scalar-profile / moving-subspace θ-ceiling | d=2,3 [N]; d=4 [N] (DNN cert, eigmin −2.8e−12); d≥5 untested | θ-ceiling ∀d (A19); "this family is the relevant one" | N/U; A34 says even ∀d would not bound Θ | d≥5 counterexample = non-DNN copositive profile witness |
| DNN cone for mixed-LM (CT-A) | λ_DNN(M_{d,k}) ≤ θ^{−d} ∀d,k [P]; equality d≤2 | "every escape must leave the DNN cone" = A36 [Idea] | T for the row; global claim U | non-DNN copositive (Parrilo ≥2) or noncommutative moment |
| fixed-level Lasserre / SOS / θ-rank | L₁=θ, L₂∈[3.27208497,θ]; τ=(2,3,≥3,≥3); finite Las values | Conj L∞ (Lₜ=θ ∀ fixed t) | O/U; "no fixed-level bound beats LP rate" is N | Lₜ<θ ⇒ Θ<θ by AG-1; any Θ<θ proof forces τ(n)→∞ |
| entropy / SDPI / entropy-power / hypercontractive / log-Sobolev / Rényi | linear inequalities θ-tight; exact 1-D SDPI constants | nonlinear all-n SDPI was never executed (H22-011) | U | write and test the inequality; fail on d=2 optimizer kills |
| 1RSB / real-space RG / Lee–Yang | 1RSB gap computed n≤3 (finite); RG only 4-parameter symmetric-circulant decimation; Lee–Yang numeric | the chosen small ansatz/order parameter is the general phenomenon | N only | a non-perturbative or symmetry-broken object |
| arithmetic / valuation / height / Galois / 7-adic | D_int(7,2)=10; D_pc(7,2)=10; candidates ≥θ | "only arithmetic tooth is integrality"; D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; no all-n theorem | T/N + O | L_pc<θ would give Θ<θ |
| additive / topology / Lefschetz / polynomial method / slice rank / containers | exact invariants; no bound relation; minrank≥3.5ⁿ | no extraction mechanism (A, not a theorem) | A/U | an invariant that is a multiplicative spectral point |
| bias / R0 / support-conditional | d2 BC 10.535<θ² but >α₂; d3 uniform bias dichotomy killed; support-cond 10.441; bias max-multiplicative | a bias proof needs a fixed δ>0; phase diagram Θ=supδ Θδ is open; d3 numeric | N, R (uniform only); O phase diagram | δ_n→0 phase diagram; n-dependent threshold |
| tracial NC / quantum | TN2=10.30137, TN3=35.24366, TN4≥121.148858 (99.9972% θ⁴); θ⁴ ceiling NOT a theorem | "the limit is θ by extrapolation"; no all-n upper bound | N; no ceiling T | an all-n upper bound L_NC<θ |
| mixed-LM | (E′) theorem; finite d beats θ^d; DNN θ-tight; d6 endpoint Ψ66=1109 vs 1213.59; all Ψ KKT (A25) | all-d upper bound (UB); affineness (L_int) | O; L_int open; no all-d UB | a (UB) ∀θ₀; or new Θ_lo>3.278704 falsifier |
| Li O(C₇) cheap fits | O(C₇)≤4 proved; O_p≈3.5 numeric; cheap Hermitian fits 5.48–5.80; full indefinite-S SDP untested | the cheap Hermitian ansatz is all of Li's O(C₇) | N only | O(C₇)<θ open; full indefinite-S SDP |
| Branch A / NonPerron / linear-code cap / MR | NonPerron excludes only a single finite automaton attaining θ exactly; linear codes ≤7^{3/5}; no MR construction | "no sequence approaches θ" is false/untested | U/O | growing-state / aperiodic construction; MR consistency |
| compression / shifting | no order on Z₇; support condensation refuted d3,d5 | no order is a property of one proof method | A | a different ordering or compression |

## 3. Assumptions never tested (the audit list explicitly requested)

| tag | assumption in one sentence | what is actually established | the test that would settle it |
|---|---|---|---|
| **C — convexity / conic completeness** | every sound all-n bound is the value of a cone program of the listed convex type; if a convex relaxation is θ-tight, no bound can be <θ. | weak duality for each program; CT-A is a theorem about ONE cone (λ_DNN≤θ^{−d} on the mixed-LM row). There is no completeness theorem for conic relaxations. | exhibit a sound non-conic / non-DNN certificate (a copositive certificate outside DNN; Parrilo level ≥2); λ_DNN=θ^{−d} is a screening oracle (CT-A). |
| **FL — fixed level** | a fixed level t (independent of n) suffices, and lim_n Lasₜ(C₇ⁿ)^{1/n}=θ. | t=1 = θ only (Delsarte). t=2: L₂∈[3.27208497,θ]; Conj L∞ open; finite data cannot decide (S41-1). | θ-rank τ(3); an all-n pseudo-moment family; Lₜ<θ ⇒ Θ<θ. |
| **AP — abelian / projective** | the abelian Fourier (character) basis captures all multiplicative spectral data; projective twists add no point. | abelianization of the tracial moment SDP = Delsarte θ^d; only noncommutative/quadratic-state rungs beat θ. Fractional Haemers/projective rank values at C₇ =3.5. No classification; no nonabelian-rep or 2-cocycle search. | construct a θ-like point from a projective representation / twisted group algebra; or prove every point is in the abelian closure. |
| **SL — symmetry lossless** | the D₇≀Sₙ-invariant ansatz reaches the extremum (A12). | true for convex SDPs by averaging; **false for mixed-LM** (A31, p*(2,1) has 15-point support); untested for P1's Qn, the θ-ceiling over q, RG. | symmetry-broken q at d≤4 for the θ-ceiling; re-check the 4-parameter RG restriction; solve a small nonconvex QP without symmetry. |
| **PS — product structure** | optimal families are products/gluings of small blocks (A7); P1 block saturation. | P1 is FALSE on (.595688,1]; at n=3, s=.60 the 33-code branch has value .02860464 < m₁m₂=.02862346 (conditional on m2*≥.09319576). No tensorization inequality for the minimum was found. | the actual non-product n=3..5 minimizers (they exist at .60); an all-n structure theorem. |
| **TP — two-point** | two-point constraints (Delsarte) suffice; ≥3-point information is unnecessary. | Delsarte LP=θ^n all n; strength-blind d≤12; 3-point counts sit inside level-2 Lasserre and are correlated .99915 (Phase 1); no separate separator. | a genuine k-point (k≥3) inequality not contained in level-2 PSD/counts; i.e. MR. |
| **MR — marginal realizability** | marginal realizability is the only non-convex necessary condition; "no realization" is a fact. | E5: block marginals of a θ-tight sequence converge to Pₖ. No existence, no obstruction; the Λ normalization is missing. A consistent family qₖ∈Pₖ is the MH-1 finite test (Phase 5). | solve {q₂∈P₂, π₁q₂=q₁}/consistency at k=2 after recovering Λ: infeasible ⇒ Θ<θ; consistent family ⇒ Branch A object. |
| **SG — spectral-gap equivalence** | Θ<θ is equivalent to a spectral-gap opening, or a spectral-gap argument for K proves LC. | For C₇ the Hoffman (spectral) bound equals θ: 7(−λmin)/(2−λmin)=θ; LC spectral identity Φₙ=Θₙ+2Σcⱼ²(1/λⱼ−1) is [P]. But K has NO uniform gap (λmax<1=.9886 at .60; λmin=.0025); cⱼ=0 on the bottom of the spectrum is numerical only (lc-proof §4.1, §5). | produce an actual gap/certificate; the identity is exact but gives no sign. |
| **UB — uniform bias threshold** | any bias proof needs a fixed δ>0 at rate→θ. | d=3: 33-codes span bias .546–.766 vs θ-face .7435 (numeric) ⇒ uniform BDC false; Θ=supδ Θδ phase diagram open; δ can →0. | n-dependent δₙ phase diagram; a proof of one half. |
| **FS — finite state** | NonPerron excludes all constructions that are periodic / finite-state. | only excludes a single finite automaton whose growth rate equals θ exactly; by Fekete sequences approach θ (corrected). | growing-state / infinite Bratteli / aperiodic sequence. |

## 4. WHERE THE WALL IS NOT PROVEN — exact list

Each item is a statement that the closed-list wording needs but that is NOT proved. None is used above as a bound.

- **W1.** For every fixed t≥2: limₙ Lasₜ(C₇ⁿ)^{1/n}=θ (Conj L∞). At t=2, 3.27208497 ≤ L₂ ≤ θ; equality is open.
- **W2.** The θ-ceiling for d≥5, and hence for all d, for scalar-profile/moving-subspace families. d≤4 is [N] only (floating-point certificates), d≥5 untested.
- **W3.** Q-ψ strength-blindness for any d≥13 (and an analytic all-d statement). d≤12 is a numeric LP grid.
- **W4.** "Every spectral point f∈Δ(𝒢) has f(C₇)≥θ." This is an inventory (A1/A5), not a classification theorem.
- **W5.** "Every sound all-n upper bound is the value of a listed conic relaxation." No completeness theorem; CT-A covers one DNN cone only (and A36 is [Idea]).
- **W6.** "No sequence of codes (or constructions) has rate θ." NonPerron only excludes exact equality by one finite automaton; Fekete says finite-n optima realize Θ as a limit; aperiodic/growing-state sequences are not excluded.
- **W7.** A uniform θ-rank bound, or τ(3). τ=(2,3,≥3,≥3); τ(2)=3 is numeric; τ(3) is blocked by the 15,444² block (65 isotypic blocks); L₂≥3.27208497 is unconditional.
- **W8.** The tracial all-n ceiling TNₙ≤θⁿ. n=4: 121.148858 < θ⁴=121.152193 (99.9972%). θ⁴ is not a theorem; no all-n upper bound exists.
- **W9.** Mixed-LM: affineness (L_int) open; no all-d (UB); d=6 endpoint fails (Ψ66 1109 vs 1213.59); d=7 cliff; Ψ values are local KKTs (A25).
- **W10.** Arithmetic: D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; L_pc<θ not proved; no all-n integrality tooth.
- **W11.** char-7: M2 open (H_f^{F7}(C₇²)≤12.245829 / O_idem≤10276/979 / 4-fold rank≤48); no n=3 rise proved.
- **W12.** Bias phase diagram (δ→0) open; d=3 kills only the uniform dichotomy; no all-n BU_δ.
- **W13.** SDPI / entropy-power nonlinear all-n inequality: never executed (H22-011, Door 5).
- **W14.** 1RSB, real-space RG, Lee–Yang: the negative checks are finite-n or special-ansatz, not theorems (1RSB gaps n≤3; RG only 4-parameter symmetric-circulant).
- **W15.** Marginal realizability: neither a consistent family qₖ∈Pₖ nor a finite-k inconsistency is proved (MH-1; Λ definition missing).
- **W16.** Li O(C₇)<θ: open; only cheap Hermitian fits evaluated (5.48–5.80); O(C₇)≤4 proved; O_p(C₇)≈3.5 numerical.
- **W17.** "No construction exists at all" (Branch A): no theorem; linear-code cap 7^{3/5} covers linear codes only; "all known constructions are 5D-core gluings" is inventory.
- **W18.** The spectral-gap equivalence: no uniform spectral gap for K (λmax<1 is .9886 at .60); cⱼ=0 on the bottom spectrum is numerical. The exact spectral identity does not give a sign.
- **W19.** "All known spectral points are ≥θ" is only about the known list; A1 is false in general after Li's O family (which the record notes).

## 5. Assumption → escape (one line each; the map in shortest form)

- catalog completeness A5 → a new point of the asymptotic spectrum (Face I).
- fixed level → Lₜ<θ for some t (then Θ<θ by AG-1); else an all-n θ-ceiling; any Θ<θ proof forces τ(n)→∞.
- θ-ceiling d≤4 → d≥5 counterexample = non-DNN copositive profile witness.
- Q-ψ d≤12 → a (d≥13, τ) gap.
- symmetry-lossless → symmetry-broken minimizer (A31 is the existence proof that it can happen).
- abelian → noncommutative / degree-3 tracial moment (known gain) or nonabelian representation / cocycle.
- product structure → the actual non-product minimizers at .60 (P1 false); an aperiodic/growing-state construction.
- two-point → a k≥3 point inequality outside level-2; marginal realizability (MR).
- marginal realizability → the finite consistency test EXCH-θ (MH-1); k=2, then k=3.
- spectral-gap → no uniform gap; need structural orthogonality of cⱼ (or C_m≥0) — the all-n LC target.
- uniform bias δ → δₙ→0 phase diagram; n-dependent threshold.
- finite state → growing-state / infinite Bratteli construction.
- fixed-level → (same as FL).

## 6. Controls and calibration (do not break these while testing an escape)

- G1/C5: a candidate must not over-kill C₅ (Θ(C₅)=√5, α(C₅²)=5). C5's θ is attained at n=2 — no strictness theorem can be proposed for all vertex-transitive graphs.
- G27: Θ(G₂₇)≤7<9=ϑ(G₂₇) — positive control for genuine gap; any all-n bound must separate it (Haemers-blind ≠ θ-locked: Las₂(G₂₇ⁿ)/9ⁿ = 0.6667, 0.5262, 0.4887 at n=1..3; going to 9 is Conj L∞, not proved).
- W32.3 complement-sacrifice window: any point with Φ(C₇)<θ forces Φ(C̄₇)∈(2.109916264, √5], while Φ(C₅)=√5. Do not over-kill C₅; a point must obey f(C₇)f(C̄₇)≥7.
- G0 / null A38-3: a flat random ghost must not be counted as a witness; exact zero-conflict `{0,1}` codes must be separated from positive-conflict flat random ghosts.

## 7. Smallest live tests of the assumptions (for the lead's tournament)

1. **Symmetry-broken θ-ceiling check** (H5): at d=2 or 3, optimise the θ-ceiling functional over q without imposing Q- or B-symmetry; compare to θ^d. Cheap; if a counterexample appears it is immediately a new copositive profile witness.
2. **Q-ψ d=13** (H3): a single boundary LP cell (d=13, T=...) tests whether strength blindness breaks; cheap.
3. **exact θ-ceiling d=4 certificate** (H2): rational P,N in Q(ζ₇) instead of the floating DNN certificate.
4. **SDPI H4 first evaluation** (H4): write the nonlinear inequality and evaluate it on the exact d=2 optimiser; fail ⇒ kill; equality on C5 required.
5. **MH-1 EXCH-θ** (W15): recover the Λ normalization; at k=2 solve consistency q₂∈P₂; any infeasibility ⇒ Θ<θ.
6. **θ-rank τ(3)** (W7): the 423-block B₃-trivial type-Lasserre relaxation or χ=0-only block; if value =33, τ(3)=3; if >33 inconclusive.

## 8. Files and line anchors

- `docs/REASSESSMENT_2026-12-17.md`: 18 (NonPerron sentence), 21 (θ-ceiling), 28–38 (families), 31 (fixed-level), 37 (mixed-LM), 48–49 (θ-rank), 54 (verdict).
- `research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md`: 8–10 (P1 false), 11 (LC), 13–14 (θ-rank blocks), 15 (obligation), 31 (τ(3)).
- `research/06_socratic_steps/socratic_step22_grand_blackboard/ASSUMPTION_LEDGER.md`: 5–22 (A1–A18); `KILL_LEDGER.md` full.
- `research/06_socratic_steps/socratic_step22_grand_blackboard/round6/cross_theory/README.md`: 82–99 (A19–A36); 94 (A31); 97 (A34); 135 (θ-ceiling counterexample remark).
- `research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md`: 31–36 (Q-ψ numbers and caveats), 112 (d≥13).
- `research/05_exact_theta_stages/stage33_c7_exact_solution/00_ADVERSARIAL_DIRECTION_AUDIT.md`: 56 (NonPerron correction); `STAGE33_REPORT.md`: 129.
- `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase3_audit/STAGE34_ADVERSARIAL_REPAIR.md`: 41, 113 (fixed-level SOS seal open, heuristic).
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S41.md`: 50–58 (finite data cannot decide Conj L∞).
- `research/05_exact_theta_stages/stage39_residual_frontier/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S39.md`: 47 (Conj L∞).
- `research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md`: 9 (θ-ceiling d4 numeric), 11–18 (corrected status).
- `research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md`: 17 (H22-011 SDPI raised not executed); `ROUND3_SYNTHESIS.md`: 31; `ROUND4_SYNTHESIS.md`: 25; `round6/archive_synth/README.md`: 91–97.
- `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md`: 24–31 (spectral identity), 34–39 (no spectral gap; cⱼ orthogonality numeric), §5 (missing lemma).
- `research/07_mechanism_campaigns/operation_c7_crash/phase5/mechanism-hunter/README.md`: 24–41 (no-go digest), 44–60 (MH-1).
- `research/07_mechanism_campaigns/operation_c7_crash/phase5/m1-lc/README.md`: 1–28 (corrected δ≤2Var(h) sufficient condition).

## 9. Caveats

This draft is an audit of provenance; it did not run computations. Where a number is quoted from the record it is marked [N]. I have not called any conjectured closure false — only that its load-bearing premise is not proved. Two corrections already in the record were not reflected in the reassessment wording: NonPerron scope (W6/H6) and symmetry-lossless A12 (H5). I did not re-open any sealed statement without naming its premise.

## 10. Final lead note (after Sprint 4)

This is the cartographer's draft, accepted as the lab's final wall autopsy. The Sprint 4 tests changed no load-bearing item: T-01 proved MH-1 vacuous and removed that one candidate local-limit obstruction; T-02 refuted the pointwise CSB sufficient inequality; T-03 passed the first falsifier for FI-4; T-04 corrected and passed FP-2's threshold on tested points. No corridor movement. The hole list W1–W19 stands; W15 should be read as closed (MH-1 is vacuous), and W13 (SDPI) remains unexecuted.
