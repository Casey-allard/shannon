# C7 DISCOVERY LAB — FIELD SCOUT: ALGEBRAIC GEOMETRY / REPRESENTATION THEORY

**Seat:** field-algebraic-geometry · **Date:** 2026-12-17 · **Anchor:** current lab tree (dd2e436) · **Corridor unchanged:**
3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.

**Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS.md; WALL_AUTOPSY_DRAFT.md; IDEAS.md; seat memos fresh-eyes-a, fresh-eyes-b, cartographer, field-number-theory, field-probability; Step-23 algebraic_geometer and representation_theorist READMEs; Stage-26 theta_face README; Stage-27 spectrum_proposals §3; phase-2 rigidity-mechanism (E5); phase-5 mechanism-hunter (MH-1).

**Tags:** [Proved] [Numerical] [Idea] [Conjecture] [Refuted].

## 0. One screen

| item | tag | one line |
|---|---|---|
| **KILL-1 — MH-1 EXCH-θ is vacuous** | [Proved] | q_k = uniform^k is in P_k and consistent for every k; the consistency system is never infeasible. Retire MH-1, MH-2, CAR-4. §1. |
| **AG-1 — stable type-limit SDP (Schur–Weyl / partition algebra)** | [Idea] | Step-23 R2 restated in type-algebra language; the missing n=2 elementary calibration/test is the cheapest live Face-II test. §2. |
| **AG-2 — PSD sign-rank (Θ_Box) as a Veronese-secant sign slice** | [Idea] | the only non-conic AG-native all-n upper-bound object the record already has (Φ_Box(C₇²)≤11<θ²); give it a secant/flattening proof engine. §3. |
| **AG-3 — θ-face affine hull gives exchangeable θ-designs** | [Idea] | Stage-26 affine-hull perturbations are explicit non-uniform exchangeable θ-designs (at each fixed k); whether their radius is k-uniform is a new P_k question. §4. |

**Headline.** I deliver one proved kill (MH-1 vacuous; lead + field-probability independently confirmed) and three AG/representation-theory cards, none of which re-runs a closed family. No corridor move; no new bound claimed; C₅ / G₂₇ / W32.3 are not touched (no soundness claim is made).

---

## 1. KILL-1 — MH-1 `EXCH-θ` is VACUOUS [Proved]

### Statement

Let TH(G) be the theta body and θ = θ(C₇). By E5/r6-A1.3 (`phase2/rigidity-mechanism/README.md:26`)

> Λ_k(q) = H(q) + max_{x∈TH(C₇^⊠k)} Σ_i q_i log x_i,  max_q Λ_k(q) = k log θ,  attained exactly on P_k := the θ-optimal diagonals of C₇^⊠k.

MH-1 (`phase5/mechanism-hunter/README.md:59–71`) asks whether a **consistent** family q_k∈P_k exists (π_{k−1}q_k = q_{k−1}, permutation-invariant), claiming finite-k infeasibility would prove Θ<θ.

**Claim.** q_k := uniform on (Z₇)^k lies in P_k for every k and is consistent. Hence the consistency system is feasible at every k; the claimed implication can never fire.

**Proof (3 lines).**
1. *Gibbs.* For q∈Δ and x∈TH: H(q)+Σ_i q_i log x_i = Σ_i q_i log(x_i/q_i) ≤ log Σ_i x_i ≤ log θ^k. Equality iff x_i = θ^k q_i for all i. Since max_q Λ_k(q)=k log θ (E5), P_k = { x/θ^k : x∈TH(C₇^⊠k), Σ_i x_i = θ^k } exactly.
2. *(θ/7)^k·1 = (θ^k/7^k)·1 is a θ-optimal diagonal.* TH_k is convex and invariant under the automorphism group of C₇^⊠k (translations Z₇^k are transitive on the vertices). Average any x with x∈TH_k, Σx = θ^k (an optimum exists by SDP attainment) over the translations — or just over the cyclic shifts — to get a constant vector; invariance/convexity keep it in TH_k and the sum is unchanged. Therefore x = (θ^k/7^k)·1 ∈ TH_k and q = x/θ^k is uniform. Equivalently, for k=1 this is the explicit feasible matrix X = (θ/7) I₇: diag θ/7, zero on all 14 edges, X⪰0, trace θ (numpy check: θ=3.317667207394096, eigmin θ/7).
3. *Consistency.* π_{k−1}(uniform^k) = uniform^{k−1}, and it is S_k-permutation invariant. ∎

**Independent confirmation.** Lead: CLARABEL+SCS feasibility for uniform ∈ S(C₇²); field-probability seat §1 (same two-line proof). Both agree this deletes MH-1 / MH-2 / CAR-4.

**Extra observation (also kills any 'nonempty but rigid' reading).** Stage-26's θ-face affine-hull theorem (`stage26_theta_c7/dual/cycle4_theta_face/README.md:10–12`): every allowed Fourier mode (support on ≥2 coordinates with a frequency ±3 somewhere) can be perturbed into P_n in both directions for small amplitude; affine dim P_n = 7^n−5^n−2n. Hence at every k≥2, P_k is NOT isolated around uniform: the consistency polytope is large (and at k=1 affine dim is 0, so P_1={uniform}, consistent with the above). A future finite-k consistency programme must use constraints outside E5 (e.g. E6 three-point sparsity); no such distributional form is known (field-probability §1).

**Consequence.** MH-1 is not a decision test; MH-2's 'defect sweep' is also dead as a contradiction (dist(uniform,P_k)=0 exactly). Drop CAR-4 (cartographer) and the 'only fresh finite test' sentence from the Phase-5 record. The argument is graph-agnostic: for any graph G (not just vertex-transitive) pick any q₁∈P₁ and set q_k := q₁^{⊗k} ∈ P_k (product property, r6_branchA:256); consistency is then automatic. So C₅ and G₂₇ are not over-killed — both also admit a consistent θ-design (C₅'s θ is attained at n=2), and the kill is a statement about the implication, not a bound. No G0/A38-3 random-ghost null test is relevant (this is a proof, not an empirical witness); GHOST note: a flat ghost would fail the θ-optimality anyway.

**Needed for the record:** E5's Λ normalisation was missing in the summaries; the version quoted at `phase2/rigidity-mechanism/README.md:26` is the one used (and is consistent with 1^T x = θ at E9). No normalisation choice can rescue MH-1: if P_k is the argmax set it contains x/θ^k = uniform.

---

## 2. AG-1 — Stable type-limit SDP via the partition algebra (Schur–Weyl) [Idea]

**One-sentence claim.** After the pair-type LP (Delsarte/θ) the first n-uniform SDP (Face II) is the **level-3 type-limit SDP** of Step-23 R2 — type algebra T_n = C[Orb_{B_n}((Z₇^n)³)], B_n=Z₂≀S_n; rewritten by Schur–Weyl it is a one-parameter (n-independent) statement over the 172 local 3-point types, and its missing n=2 calibration test has still not been run.

**Field / analogy source.** Schur–Weyl duality / partition algebra (centraliser of S_n on (C⁷)^{⊗n}); representation stability; wreath-product Hecke algebra; flag-algebra SDPs.

**Exact claim and quantifiers.** For n≥1 the level-3 Lasserre/type moment has S_n-invariant variables indexed by the orbit classes of 3-tuples: 172 B_n-orbit classes on (Z₇^n)³, plus pair types (25) and single types; the n→∞ *type-limit* programme (R2) is:

> (T3)  β₃ := sup over consistent families of level-3 type-moments (mass on diagonals, PSD flag block on the triple-type moment matrix) ...; if β₃ < θ then Θ(C₇) ≤ β₃ < θ.

Quantifiers: ∀n≥1 the same finite list of types (n only enters through polynomial structure constants of the type algebra, which is what makes the object n-uniform). Known context [Proved]: Las_t is ⊠-supermultiplicative (W30.1(a)) so L_t:=lim_n Las_t(C₇ⁿ)^{1/n} exists and Θ≤L_t≤θ; L₁=θ; L₂≥3.27208497 (A41-1); fixed-level lim's are open (WALL_AUTOPSY H1/Conj L∞).

**Old no-go it escapes / hidden assumption broken.** The record's only *n-uniform* semidefinite objects are: (i) the Delsarte/type LP (= pair-type, level 1, θ-tight and strength-blind d≤12), (ii) tracial NC (anchored, an all-n family but finite n=4 computed), (iii) fixed-level Lasserre on the 7ⁿ-vertex set. Hidden assumption broken: **“a symmetric (type-algebra) SDP is just the type LP”**. It is only at level 1 that the S_n-invariant moment problem collapses to the 2-point Delsarte LP; the 3-point flag block is genuinely 3-point (not a pair-type constraint). Also breaks A4 ('fixed-level Lasserre dead ⇒ all growing-level Lasserre dead') by being unanchored.

**Closure shape.** S (all-n sequence bound, Face II).

**Nearest prior (archive + line).** Step-23 representation_theorist R2 at `research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:42–51` (same object; no computation done); tracial NC B_n-Wedderburn (Step-23 R1: same reduction machinery); Q-ψ (pair-type, `STEP21_SYNTHESIS:31,36`); WALL_AUTOPSY H1/H3. No later run of it: grep 'type-limit' has no compute hit in step23/c7_discovery_lab.

**Path to Θ(C₇).** β₃<θ ⇒ Θ<θ at once (S shape). β₃=θ is a no-go for the type-limit programme (and then any Θ<θ proof must be non-convex/non-conic).

**First decisive test (cheap, calibration, expected outcome).** n=2: (i) build the *pair-type-only* type LP → must return θ²=11.0069 (calibration to Delsarte, C₅ ↔5); (ii) add the **3-point flag-moment PSD block** (172 triple-type classes at n=2; sparse). Solve. Expected: no drop (everything conic is θ-tight). A drop below 11.0069 is the first new Face-II object. Then n=3 by type induction.
**Calibration.** C₅ n=2 must give 5; G₂₇ must not be over-killed (its level-2 Las is 6=α, τ≤2). The level-1 LP must reproduce θ^d exactly.
**Kill criterion.** n=2 and n=3 type-limit values =θ^n (no drop), or a proof that the level-3 type moment is implied by level-2 PSD + Delsarte. Tags [Idea].

*This card is a translation/execution card for R2, not a new object; it is included because R2 is the only live Face-II proposal from this field and the lab has not yet touched it. Honest novelty: low relative to R2; its value is the exact type counts and the cheap n=2 test.*

---

## 3. AG-2 — PSD sign-rank (Box-θ) as a sign slice of the Veronese secant [Idea]

**One-sentence claim.** The only AG-native, non-conic, all-n upper-bound candidate in the record is the PSD sign-rank parameter Φ_Box (Stage 18/27): its feasible set is a sign-pattern slice of the r-th secant variety of the Veronese, so its equations (catalecticant/flattening minors) and its boundary geometry — not a conic dual — are the untried proof engine.

**Field / analogy source.** Secant/rank varieties; PSD/minimum-semidefinite-rank; real projective geometry (Grams of points on a sphere); "twistor/projective incidence" of Stage 27 §3.

**Exact claim and quantifiers.** For a graph G let

> r₊(G) := min{ rank X : X∈S₊^{V}, X_uv < 0 for all non-edges uv },   Φ_Box(G):=1+r₊(G).

[Stage 18/27, Thm 3.1] α(G) ≤ Φ_Box(G) (a rank-at-least-α sign matrix is forced), Φ_Box is monotone for co-homomorphisms, and it is invariant under blow-ups. Known exact/numeric data: Φ_Box(C₇)=3 < θ; Φ_Box(C₇²)≤11 < θ²=11.006916; Φ_Box(C₇³)≤42 (≫θ³=36.517); Φ_Box(C₇^n)≥α_n always. Define Θ_Box := liminf_n Φ_Box(C₇^n)^{1/n} ∈ [Θ(C₇), θ]. **All-n claim**: if Φ_Box(C₇^n)≤(θ−ε)^n eventually, then Θ<θ. **Object of the card**: obtain such a bound from rank geometry.

**Old no-go it escapes; hidden assumption broken.** Breaks assumption **C** (convexity/conic completeness: 'every all-n upper bound is the value of a convex relaxation') and the assumption that the only rank-type obstructions are field ranks (Haemers/fractional Haemers 3.5, border/partition rank). Φ_Box is non-convex in the constraint X and strictly beats θ² at n=2 — the record's only θ-beating finite bound outside SDPs (Stage18UB.lean: `10=α(C₇²)≤Φ_Box≤11<11.0069`). The border-partition-rank collapse ≥3.5 does not apply (Stage-27 §3 explicitly distinguishes them).

**Closure shape.** W/S (all-n sequence bound; if it were multiplicative it would be a spectral witness — it is not: Φ_Box(C₇)²=9<10=α(C₇²), so no submultiplicativity; only Θ_Box=liminf is an all-n object).

**Nearest prior (archive).** `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md:266–330` (Theorem 3.1, exact PSD sign-rank characterization; line 271 gives the `11<θ²` bound), `stage18/.../Stage18UB.lean`; Stage-27 Thm 3.2 (circulant rank 24→14→10 requires breaking translation symmetry; factorized-bundle Haemers wall ≥3.5). Archive search 'minimum semidefinite rank' / 'PSD rank' top hits are these plus unrelated semantic hits — no later computation.

**Path to Θ(C₇).** Need a lower bound on r₊(C₇^n) for all n. Secant view: the set {X⪰0: rank X≤r} is the r-th secant of the Veronese v₂(S^{7^n−1}); its ideal is generated (set-theoretically) by the (r+1)-minors/catalecticant flattenings. **Proposed method**: use a flattening/catalecticant equation plus the linear sign inequalities (X_uv<0 on non-edges) to give a real-algebraic (Positivstellensatz) proof that r₊(C₇^n)>r_n; equivalently, a polynomial certificate (SOS/Nullstellensatz) that the sign-pattern variety contains no rank-≤r point. Then read off the asymptotic rank threshold.

**First decisive test (cheap).** Settle the n=2 ambiguity: is Φ_Box(C₇²)=10 (=α) or 11? (Stage 27 only has ≤11.) Small rank-constrained PSD feasibility (49×49): does a rank-10 PSD matrix with X_uv<0 off the 2×C₇ adjacency exist? Then test n=3 for rank 37 (θ³=36.517): does a rank-≤37 sign matrix exist? A yes on either is a new value/lead; a no needs a certificate (a minor/flattening identity), and that certificate is the wanted gear. **Expected**: n=2 value is 10 or 11; n=3 at 42 is far from θ³.
**Calibration.** C₅: α=2, Φ_Box(C₅)=? must equal 2 or ≥2 — a claimed general inequality Φ_Box≥θ would over-kill C₅ only if <√5; check the method on C₅; the n=2 C₇ value cannot be <α=10 (soundness).
**Kill criterion.** Φ_Box(C₇²)=10 and no Φ_Box<θ^n at n=3; or a proof Φ_Box(C₇^n)≥θ^n for all large n. Tags [Idea].

---

## 4. AG-3 — The θ-optimal face's affine hull gives non-uniform exchangeable θ-designs [Idea]

**One-sentence claim.** Stage-26's θ-face affine-hull theorem turns the (vacuous) MH-1 consistency condition into a genuine quantitative question: small allowed Fourier perturbations of uniform are *explicitly* in P_k, and it is unknown whether their amplitude is uniform in k — i.e. whether there is a **non-uniform, exchangeable consistent θ-design**.

**Field / analogy source.** Invariant theory / orbit closures: the θ-optimal face F_k = argmax_{x∈TH_k} Σx is an S_k⋊Aut(C₇)-invariant spectrahedron; its affine hull has the Schur–Weyl/Fourier decomposition 7^k−5^k−2k. Orbit closure of the local limit.

**Exact claim and quantifiers.** Let T_k := Σ_{1≤i<j≤k} cos(3(θ_i−θ_j)) (an S_k-invariant Fourier mode; support on 2 coords with a ±3 frequency, hence inside the Stage-26 admissible set). Stage 26 gives: for every allowed Fourier mode v, ∃ε(v)>0 with uniform ± εv ∈ P_k. Consequently ∃ε_k>0 with uniform + ε_k T_k ∈ P_k; and π_{k−1}(uniform + c T_k) = uniform + c T_{k−1}. **Claim/question**: is inf_k ε_k > 0? If yes, choose c<inf ε_k: q_k:=uniform+c T_k is a consistent exchangeable θ-design with q_k∈P_k and q_k non-uniform for k≥2 — i.e. the local limit is not forced to iid uniform. If instead ε_k→0 (e.g. exponentially), the θ-optimal face is asymptotically uniform in exchangeable directions (a rigidity).

**Old no-go it escapes; hidden assumption broken.** MH-1 assumed the only obstruction is consistency; the hidden assumption now isolated is **“the uniform θ-optimal point is an isolated exchangeable design”**. Breaks the implied 'local-limit rigidity' and gives a finite-k test that (unlike MH-1) is not automatically satisfied by the product uniform law.

**Closure shape.** R (an equality-case/Θ=θ-shape profile question; it cannot give a bound by itself).

**Nearest prior.** `stage26_theta_c7/dual/cycle4_theta_face/README.md:10–12` (converse perturbation into P_n; affine dim); E5/`phase2/rigidity-mechanism/README.md:26`; `phase5/mechanism-hunter/README.md:59–71` (MH-1, now dead by §1). Archive searches 'theta face affine hull', 'exchangeable design': no hit for this question.

**First decisive test (cheap).** k=2: maximise c s.t. uniform + c T₂ ∈ P₂ (one small SDP, 7²=49 variables; T₂=cos 3(θ₁−θ₂)). Since P₂ has affine dim 20 and T₂ is one of its allowed directions, c₂>0 is expected from Stage-26's local statement. Then k=3: the same with T₃ (343 variables) to see ε₃/ε₂. A flat ratio → non-uniform θ-designs (structure result); an exponential drop → uniformity/rigidity (then try to prove it). **Calibration**: run the same computation for C₅ (where Θ=θ is attained at n=2: then the θ-optimal face is a code diagonal, so the analogous c₂ must be 0 — the C₅ gate distinguishes a true rigidity from an artefact).
**Kill criterion.** ε₂=0 (no non-uniform exchangeable θ-design at k=2) or ε_k→0 → the question dies as a possible non-uniformity; alternatively an exchangeable θ-design is exhibited → a Branch-A local-limit profile exists.

---

## 5. Falsifier I would run first

The cheapest is already done: **the MH-1 vacuity kill** (uniform^k∈P_k) is a proof that the 'only fresh finite test' can never fire; drop MH-1/MH-2/CAR-4 now. The next cheap runs, in order: (1) the AG-1 n=2 3-point type-collapsed block SDP (one solve; must calibrate to θ²=11.0069 before it has content); (2) the AG-2 n=2 value Φ_Box(C₇²)∈{10,11}; (3) the AG-3 k=2 exchangeable radius c₂ (fine unless c₂=0). None of these is a corridor claim; the only one whose outcome would be a new bound is AG-1 (a drop below θ²).

## 6. Why this is not a re-run

- §1 is a proof (not a computation) that a proposed finite decision test has an always-feasible trivial solution; it removes a lead rather than repeating a killed computation. It is independent of the Λ normalisation and confirmed independently by the lead and field-probability.
- AG-1 is not the fixed-level Lasserre hierarchy (anchored, n-by-n), not the type-LP/Delsarte (pair-type, θ-tight), not tracial NC (anchored n≤4), not Q-ψ (pair-type, strength-blind). It is the n-uniform level-3 type moment problem that Step-23 R2 explicitly left untested and is the field-theoretic (Schur–Weyl) form of the only live Face-II object.
- AG-2 is not a conic relaxation and not a tensor rank: it is a PSD sign-rank semialgebraic invariant (Stage 27's object) that already has a finite beat 11<θ² and has no all-n mechanism yet. It does not re-run border/partition rank collapse (value 3.5) or θ/θ′/θ_α.
- AG-3 is a new question about the θ-optimal face coming from Stage-26's converse theorem; it uses no closed family and does not assert a bound.
- No arithmetic/entropy/fixed-level gate is re-run. C₅/G₂₇/W32.3 are not at risk because no sound all-n bound is claimed.

## 7. Fusion / adversarial notes (seat memos read: fresh-eyes-a, fresh-eyes-b, cartographer, field-number-theory, field-probability)

- **Adversarial → cartographer CAR-4 / mechanism-hunter MH-1:** dead by §1. CAR-4 must be removed from the tournament; MH-2's defect sweep also has dist(uniform,P_k)=0 identically, so its premise 'P_k is an isolated maximiser' is false (Stage-26 affine hull gives a large tangent space at uniform).
- **Fusion with fresh-eyes-a #4 (symmetry-reduced SOS) and #5 (stability of the θ-proof):** their reduced SOS is the same lane as AG-1 if the reduction is fixed-level; AG-1 is the n-uniform, type-limit version (not fixed level). Their stability route can use the Stage-26 face geometry: the θ-face is large around uniform (affine dim 7^k−5^k−2k), so 'distance to the θ-face' is not a scalar gap — a quantitative stability theorem must name a direction; AG-3's c_k is its exchangeable direction.
- **Fusion with fresh-eyes-b #19 (nonabelian S_n rep) and #5 (Lasserre):** AG-1 is the concrete representative of #19: the S_n centraliser is the partition algebra / type algebra T_n; the level-3 type moment is exactly the missing n-uniform block, so #19 should be recorded as pointing to AG-1 (not a new independent card).
- **Adversarial → fresh-eyes-a #10 / cartographer CAR-3 (collision probability):** as field-probability notes, Σμ²≥1/α_n≥θ^{−n} is a tautology (Cauchy–Schwarz + the known bound); a quantitative inequality is required (their FP-1 identity). AG-1/AG-2 do not use it.
- **Fusion with field-probability FP-1 (conditional variance budget) and FP-2:** these are inequalities for LC; my §1 uses the same E5 normalisation and confirms their §1 kill; AG-1's PSD block is an independent (types, not variance) level-3 object. My AG-3's T_k direction lies in the same θ-face whose affine hull Stage 26 describes. No overlap with CSB.
- **Fusion with field-number-theory NT-1 (Hasse-norm relaxation):** both are relaxations of the same Delsarte data; NT-1 is a thin-set (non-convex, arithmetic) condition on the pair Fourier values; AG-1 is a level-3 (non-pair) PSD condition. They are orthogonal: a Hasse-admissible profile can be imposed on top of the level-3 type SDP if it ever has a drop at n=2. NT-2's exponent no-go is consistent with AG-2 (rank not norm).
- **Adversarial to the two-face framing (minor):** the Box-θ parameter is not in the asymptotic spectrum (no multiplicativity; Φ_Box(C₇)²<α(C₇²)), yet it bounds Θ by its liminf. So 'every all-n proof must be a spectral point or an n-uniform level-≥2 SDP' (Zuiddam two-face reduction) needs careful reading: an object may exceed the conic/SDP ladder without being a spectral point. (No bound claimed; recorded so the framing is not over-sold.)

## 8. Archive-search log (local shim; same DB index)

Queries: 'invariant theory', 'null cone', 'Hilbert-Mumford', 'secant variety', 'border rank', 'orbit closure', 'partition algebra', 'representation stability', 'theta function', 'noncommutative geometry', 'operad', 'moment polytope', 'asymptotic spectrum', 'subrank', 'Strassen', 'quantum graph', 'operator system', 'Specht', 'Brauer algebra', 'Temperley-Lieb', 'plethysm', 'Bratteli', 'flag algebra', 'Fourier transform', 'stable polynomial', 'strongly Rayleigh', 'negative dependence', 'real-rooted', 'log-concave', 'interlacing', 'polymatroid', 'matroid', 'Gowers', 'higher-order Fourier', 'uncertainty principle', 'Parseval', 'additive energy', 'minimum semidefinite rank', 'PSD rank', 'semidefinite rank', 'inertia bound', 'minimum rank'.

**Top hits used.** R2 → representation_theorist/README.md:42–51; θ-rank → algebraic_geometer/README.md:23–41; affine hull → stage26 theta_face README:10–12; E5 → phase2/rigidity-mechanism/README.md:26; MH-1 → phase5/mechanism-hunter/README.md:59–71; Φ_Box → stage27 spectrum_proposals.md:266–330 (esp. 271), Thm 3.1; no archive hit for 'operad' (0), 'invariant theory' (only generic/social hits), 'representation stability' (only Step-23 pointers). No hit uses a type-limit level-3 SDP follow-up; no hit for a PSD sign-rank lower-bound method after Stage 27.

## 9. Status / honesty

- No claim of a new bound; no equation changed the corridor.
- §1 is a proof with a one-line numerical check (numpy: X=(θ/7)I₇ is feasible) plus the lead's independent SDP check.
- Card statuses: KILL-1 [Proved]; AG-1 [Idea] (R2 restatement + first-test spec — novelty low, execution cheap); AG-2 [Idea]; AG-3 [Idea].
- Archive search was run against the local patched copy of scripts/archive_search.py (same ARCHIVE_INDEX.sqlite; the repo hard-codes /home/callard/shannon, so the path was rewritten only in a /tmp copy). No repo input other than this memo was modified.
