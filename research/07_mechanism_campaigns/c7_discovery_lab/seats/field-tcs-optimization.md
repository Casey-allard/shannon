# C7 DISCOVERY LAB — FIELD SCOUT: THEORETICAL CS / OPTIMIZATION / PROOF COMPLEXITY

**Seat:** field-tcs-optimization · **Date:** 2026-12-17 · **Anchor:** dd2e436 (lab tree)
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954.

**Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md; IDEAS.md; WALL_AUTOPSY_DRAFT.md; seats: cartographer, fresh-eyes-a, fresh-eyes-b (full), field-algebraic-geometry, field-information, field-probability, field-analysis-dynamics, field-number-theory (cards); phase3 theta-rank README; Stage-41 audits.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen

| ID | shape | one-line claim | status |
|---|---|---|---|
| **FTC-1** | D/S | The θ-ceiling (∀T: L_T=θ) can be attacked with the *symmetric SOS* proof machinery (index-degree SOS + good stories): a rational-function story for a D₇≀Sₙ-invariant degree-T pseudoexpectation is an all-n certificate, not a finite-n SDP value. | [Idea] |
| **FTC-2** | S | The Chvátal–Gomory (cutting-planes) closure of the fractional stable-set polytope is a *non-conic* all-n hierarchy the record has never evaluated; its rank-1 closure at n=2 is a cheap LP test. Missing ingredient: a ⊠-composition law. | [Idea] |
| **FTC-3** | no-go | The communication-complexity / rectangle parameter family is exhausted: every multiplicative rectangle-type bound on C₇ⁿ is ≥ the fractional clique-cover point 3.5 > θ. The only non-collapsed CC object (the protocol-partition bound) is a communication lower bound, not a capacity upper bound. | [Proved] |

**Field verdict.** TCS contains no unclaimed upper-bound engine for C₇: rank/slice/partition tensor functionals collapse to H_f=3.5, communication parameters to 3.5, and hardness reductions have no purchase on a single graph sequence (the 'instance' is C₇ⁿ, not an encoded input). What is live is a *proof-complexity* programme (§1) and one untested non-conic hierarchy (§2). No corridor move; no new bound claimed.

---

## 1. FTC-1 — θ-ceiling via wreath-symmetric SOS good stories  [Idea]

**ID / one-sentence claim; field/analogy source.** FTC-1: for every fixed T, an explicit D₇≀Sₙ-symmetric degree-T Lasserre pseudoexpectation of value (θ−ε)ⁿ (for every ε>0, n large) would prove the θ-ceiling L_T=θ; the symmetric-SOS proof-complexity machine ('index-degree SOS', 'good stories') gives a finite template for writing such an object by hand instead of extrapolating finite-n SDP data. Source: sum-of-squares proof complexity; symmetry reduction on the wreath product (arXiv:1711.11469; Kurpisz–Leppänen–Mastrolilli, Math. Prog. 2020; Raymond–Saunderson–Singh–Thomas flag-algebra SOS).

**Exact claim and quantifiers.** Let Las_T(C₇ⁿ) be the level-T Lasserre value and L_T := lim_n Las_T(C₇ⁿ)^{1/n} = sup_n (…)^{1/n} (exists: ⊠-supermultiplicative + Fekete; theta-rank README:11–14,45). Open target:
  (L∞)  ∀T≥1:  L_T = θ.
Equivalently: ∀T ∀ε>0 ∃n₀ ∀n≥n₀ ∃ a degree-T pseudoexpectation E_n (E_n[1]=1, E_n[f²]≥0 for deg f≤T/2, E_n[x_ux_v]=0 on edges, E_n[x_v²]=E_n[x_v]) with E_n[Σ_v x_v] ≥ (θ−ε)ⁿ. By convexity one may average over Aut(C₇ⁿ)=D₇≀Sₙ; after averaging E_n is determined by the counts of local coordinate patterns (pair types: compositions of n into the 25 local classes; triple types: 172 classes — Step-23 R2), i.e. by the type algebra, with only polynomially many variables instead of 7ⁿ. FTC-1 proposes to use the *proof side* of this symmetry: the 1711.11469 'story' template (pseudoexpectation values as rational functions of the type counts, verified by polynomial interpolation) is exactly the TCS method that produced SOS lower bounds for knapsack, the MOD-2 principle and the triangle-density problem. It has never been attempted on C₇.

**Old no-go it escapes; hidden assumption broken.** WALL_AUTOPSY H1/W1 (Conj L∞ open) and W7 (τ(3) blocked); the record's only evidence for the ceiling is the finite-n ladder n²·(θ−root) ≈ .621 → .711 → .729 (theta-rank README §2) plus Lemma S41-1, which proves finite data cannot decide it (stage41 … AUDIT_S41.md:50–58). Hidden assumption broken: (i) 'the only way to talk about L_T is an n-dependent SDP value / extrapolation'; (ii) 'symmetry reduction is a computational acceleration only' — in the story method symmetry is the proof (the pseudoexpectation is a finite rational function); (iii) it is the all-T version of AG-1's level-3 type-limit computation (AG-1 is the n=3 SDP; FTC-1 is the proof-complexity direction and absorbs AG-1's block as T=3).

**Closure shape.** D (θ-rank dichotomy) → if the ceiling is proved it seals the fixed-level SOS ladder; a counterexample at some T is S (L_T<θ ⇒ Θ<θ with no τ hypothesis: theta-rank C2).

**Nearest prior.** `research/07_mechanism_campaigns/operation_c7_crash/phase3/theta-rank/README.md:11–15,38–65` (AG-1 lemma, L_T ladder, τ data); `research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:42–51` (R2 type-limit); `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md:50–77` (AG-1); Stage-34 pseudo-calibration target `research/05_exact_theta_stages/stage34_k2_hoc_spectral/STAGE34_REPORT.md:110` and `.../STAGE34_ADVERSARIAL_REPAIR.md:199` (same aim, no construction exists). Path to Θ(C₇): proving L_T=θ is a no-go for all fixed-level SDPs; failing at T gives Θ<θ by C2. (Not itself a bound.)

**First decisive test (cheap, calibration, expected outcome), kill criterion.** T=2, the cheapest story. By D₇≀Sₙ-invariance a degree-2 moment sequence is determined by the pair-type counts (the 25 Bₙ-orbit pair types at n≥2; the same alphabet as the type LP). First, the n=2 and n=3 type-symmetrized degree-2 SDP must reproduce the recorded values Las₂⁺(C₇²)∈[10.00102,10.01098] and Las₂⁺(C₇³)∈[33.96868,34.02903] — the calibration (a wrong type reduction shows here). Then attempt the rational story: the degree-1 θ-face diagonal x=(θ/7)·1 is natural boundary data; seek a rational family μ_n on pair-types with E[Σ_v x_v]=θⁿe^{−o(n)}. Expected: the n→∞ type equations stay PSD in the 'knapsack-like' limit (θ is the singular value). Falsify: a valid degree-2 (or degree-T) SOS refutation at some n with value <θⁿe^{−εn} (that is L_T<θ, hence Θ<θ); or a proof that the story ansatz cannot be PSD at T=2. Calibration guard: C₅ must be YES at T=2 (α(C₅²)=5=θ², so a consistent exchangeable degree-2 design exists) — a candidate must not over-kill C₅; G₂₇ is the opposite control.

**Tags.** [Idea] + [Conjecture] (L∞ is the numerically supported reading).

---

## 2. FTC-2 — Chvátal–Gomory (cutting-planes) closure: a non-Lasserre hierarchy  [Idea]

**ID / one-sentence claim; field/analogy source.** FTC-2: the Chvátal–Gomory closure of the fractional stable-set polytope of C₇ⁿ — never evaluated in the record — is a non-conic, all-n hierarchy that could in principle drop below θ; the missing item is a strong-product composition law. Source: combinatorial optimization / cutting-planes proof complexity (Chvátal–Gomory closure; CG rank).

**Exact claim and quantifiers.** Let F(G) = {x≥0 : x_u+x_v≤1 ∀uv∈E(G)} and CG^r(F) its r-th Chvátal–Gomory closure. Define cg_r(G) := max{1ᵀx : x∈CG^r(F(G))}. Known: cg₀(C₇)=7/2=3.5 (the Shannon bound), cg₁(C₇)=3=α(C₇) (the odd-cycle cut is a rank-1 CG cut), cg_r(C₇ⁿ)≥α(C₇ⁿ)=αₙ. The question: (CG-r) does there exist r with lim_n cg_r(C₇ⁿ)^{1/n}<θ? A positive answer needs a ⊠-law: if cg_r(G⊠H) ≤ cg_r(G)·cg_r(H) held for fixed r (or a tensor-lifted CG proof version), then cg_r(C₇^n)^{1/n}≤cg_r(C₇)<θ would prove Θ<θ. This law is NOT known and is stated as a question, not a fact. Quantifiers: ∃r fixed ∀n cg_r(C₇ⁿ) ≤ (θ−ε)ⁿ (S-shape), enough with Fekete for Θ<θ.

**Old no-go it escapes; hidden assumption broken.** Breaks WALL_AUTOPSY W5/C ('every sound all-n bound is the value of a listed conic relaxation'; no completeness theorem) and the W10 reading 'integrality is only a finite-n tooth' (D_int/D_pc are LPs over integer count vectors; CG is a proof-system closure, not an integrality constraint on the dual). Hidden assumption: 'an all-n upper bound must be a conic/SDP relaxation of the level hierarchy'. CG is an LP hierarchy incomparable with Lasserre and not an SDP.

**Closure shape.** S (all-n sequence bound); the no-go would be a proof of a composition-law failure or cg_r≥θ.

**Nearest prior.** None: archive search 'Chvátal rank', 'cutting planes rank', 'Gomory rank' returns only the query list `research/07_mechanism_campaigns/operation_c7_crash/phase0/math-historian/README.md:108–115` and loose mentions; the nearest actual object is the integer Delsarte LP `research/07_mechanism_campaigns/operation_c7_crash/phase2/proof-architect3/README.md:120–129` (D_int/D_pc: an LP over integer count vectors, not a closure) and the Nullstellensatz degree audit `research/02_discovery_stages/stage15/seminar/pos2_ub_class6.md:17–25` (NS degree, killed as a bound on C₅²). Path to Θ(C₇): only via (CG-r).

**First decisive test (cheap, calibration, expected outcome).** n=1 routes: 7/2 → 3 via the odd-cycle cut. Do n=2: start from F(C₇²) (49 variables, 98 edge rows), the rank-1 CG closure; compare cg₀=49/2=24.5, α=10, θ²=11.0069. A single LP with rank-1 CG cuts separated by a rounding/cutting-plane loop (start with small-support odd-cycle/mean-cycle templates). Expected (my bet): cg₁(C₇²)<θ² is plausible, but cg₁<α would be surprising; the competitive target is only liminf cg_r^{1/n}<θ. Calibrate: cg₁(C₅²) must be ≥5=α(C₅²) (and =5 if exact there); the LP cannot over-kill C₅. Kill: cg₁(C₇²)=θ²=11.0069 (no drop), or a proof that CG closures are not ⊠-submultiplicative (no all-n path through this object).

**Tags.** [Idea]; CG closure values uncomputed.

---

## 3. FTC-3 — Communication complexity: the rectangle family is exhausted (no-go)  [Proved]

**ID / one-sentence claim; field/analogy source.** FTC-3: all multiplicative rectangle-parameter bounds that communication complexity attaches to the confusability relation of C₇ⁿ are ≥ the fractional clique-cover point 3.5 > θ, so no CC parameter can be a new all-n upper bound; the only non-collapsed CC object (the protocol-partition bound) is a lower bound on communication, not an upper bound on capacity. Source: communication complexity (rectangle covering, fooling sets, partition bound, protocol partition number); zero-error channel capacity.

**Exact claim and quantifiers.** For the confusability relation R_n={(x,y)∈V²: x=y or x~y} (or the agreement matrix M_n=1−A(C₇ⁿ)−I), the standard CC bounds give: deterministic CC ≥ log χ(C₇ⁿ); nondeterministic CC ≥ log(rectangle cover number); the fractional version is log χ_f (fractional chromatic); the fooling-set bound is ≤ the rectangle cover. For C₇, χ_f=7/3 and the clique-cover number χ̄_f=7/2=3.5. The bound of Shannon from fractional clique covers is Θ≤χ̄_f(C₇)=3.5>θ; the multiplicative fractional chromatic number only gives the lower bound Θ≥7/χ_f=3. Every other CC parameter is ≤ a logarithm of these, or is a lower bound on communication. No CC-defined multiplicative parameter below θ exists in the archive or from the definitions.

**Old no-go / hidden assumption broken.** It confirms, rather than breaks: 'communication complexity supplies a new graph parameter'. The assumption tested: 'a two-party protocol/partition parameter could be a new point of the asymptotic spectrum' — rectangle geometry forces the value ≥ the fractional clique-cover point (3.5), already >θ. This closes the whole angle (sharp no-go, not a re-run).

**Closure shape.** (none — a no-go for the field angle).

**Nearest prior.** `research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md:53–72` (rectangle-protocol leaves have Aℓ∩Bℓ in K(G); deterministic and Las-Vegas bounding to χ̄_f=3.5); `research/07_mechanism_campaigns/operation_c7_crash/phase0/information-theory/README.md:25` (feedback capacity = log(7/2), the fractional packing point); `research/07_mechanism_campaigns/operation_c7_crash/phase0/math-historian/README.md:12–20` (Theorem 7: zero-error feedback capacity = log fractional packing). None of these is a new bound.

**First decisive test.** No computation: the claim is the identity/inequality above. The only CC-flavoured object not obviously in the class is the partition bound of Jain–Klauck (an LP lower-bounding randomized CC); for the C₇ⁿ relation it is bounded by the same LP as rectangle cover and remains a CC lower bound, hence no capacity upper bound. Kill: exhibit a CC-defined *multiplicative upper bound* below θ (this would be genuinely new; I found none in the literature or archive).

**Tags.** [Proved] (no-go); no new bound.

---

## 3b. Angles screened at the first gate (not cards)

- **Matrix multiplication / tensor asymptotic spectrum.** Strassen-type support functionals, slice rank, partition rank, border rank, slice-rank-of-clique-tensors, subrank and the all-s partition-rank family are sealed at ≥ H_f(C₇)=3.5 (WALL_AUTOPSY:70; REASSESSMENT:28; Stage-41 CS41-All-s-PR). No matrix-multiplication-style degeneration (laser/substitution) produces a spectral point below θ in the archive; 'asymptotic spectrum distance' (de Boer–Buys–Zuiddam) has been used only for sandwich bounds. Screened; no card.
- **LP/SDP hierarchies other than Lasserre.** Sherali–Adams and Lovász–Schrijver are dominated by Lasserre at comparable level (Lasserre is at least as strong), so any bound from them would also be a Lasserre bound: no independent route. (Type-LP/Q-ψ, θ-ceiling, DNN, Kikuchi, 1RSB, Lee–Yang, SDPI: closed per REASSESSMENT §2; the only unclosed hierarchy is the non-conic CG closure, FTC-2.)
- **CSP / refutation thresholds.** A refutation threshold for the code-existence CSP is literally the degree threshold τ(n) (θ-rank): the SOS degree that a certificate α(C₇ⁿ)≤k must reach; no separate threshold object exists beyond the L_T ladder (theta-rank README). The TCS import is the symmetric-story proof method (FTC-1), not a new parameter.
- **Hardness reductions.** There is no coded input: C₇ⁿ is an explicit graph sequence, so NP-hardness / PCP / UGC-type reductions cannot yield an asymptotic bound. The only hardness notion that touches the question is proof-complexity degree (FTC-1).
- **Advanced SDP duals.** A dual certificate of the level-T Lasserre SDP is exactly a degree-T pseudoexpectation (the object of FTC-1); the θ-face geometry (AG-3) and the sign-rank/Box object (AG-2) are the only extra dual-side objects named in the field memos and are handled there.

---

## 4. Falsifier I would run first

FTC-1's T=2 type-symmetric level-2 calibration + story check (cheap): build the D₇≀Sₙ-invariant degree-2 moment matrix in the pair-type basis at n=2,3 and compare with the recorded Las₂⁺ values (10.001–10.011; 33.969–34.029). If the type reduction reproduces them, attempt the rational story of the θ-face (uniform θ-design). One concrete number: is the degree-2 type-symmetric pseudoexpectation whose degree-1 marginal is x=θ/7·1 PSD-feasible? (If not, the θ-ceiling must use a non-uniform first moment — a fact worth recording.) A positive answer at T=2 opens the all-T proof programme; a negative answer falsifies the θ-face story.

Second: the n=2 CG-closure LP (FTC-2) gives a completely new number cg₁(C₇²), independent of the SDP ladder, and tests whether non-conic closures can bite.

---

## 5. Why this is not a re-run

- FTC-1 does not re-run a finite-n Lasserre computation. It imports a proof-complexity method (symmetric SOS stories / index-degree SOS) absent from the archive (queries 'proof complexity', 'symmetric SOS', 'index-degree SOS', 'good story', 'symmetry SOS lower bound': zero substantive hits). It targets exactly the open Conj L∞ (W1) and names the missing object (a rational-function all-n pseudoexpectation).
- FTC-2 is a non-conic cutting-planes hierarchy: no archive computation of any Chvátal–Gomory closure on any C₇ⁿ exists (queries above: only a search-list mention). It is not D_int (an LP over integer vectors) and not the level-Lasserre ladder.
- FTC-3 is a no-go (a valid output per the brief) obtained by checking definitions; it removes a field angle rather than adds a claim.
- No C₅/G₂₇/W32.3 gate is violated: no sound all-n bound is claimed; the calibration instructions (C₅ must not be over-killed) are written into each card.

---

## 6. Fusion / adversarial notes (memos read)

- **→ field-algebraic-geometry AG-1.** AG-1's level-3 type-limit SDP is the finite computational face of the same type algebra FTC-1 uses. Fusion: make AG-1's n=2 calibration the first block of FTC-1's T=3 story. Adversarial: AG-1 alone can only return a finite-n number; if it does not drop, the θ-ceiling is still open and FTC-1's story method is the all-n continuation named here. Also, because q_k=uniform^k∈P_k (AG-1 KILL-1), no exchangeable-local-limit consistency (MH-1/CAR-4) survives; I do not use it.
- **→ field-algebraic-geometry AG-2 (PSD sign-rank Box-θ).** Adversarial: AG-2's Φ_Box has the finite beat Φ_Box(C₇²)≤11<θ² but no composition law (AG notes it is not in the asymptotic spectrum). It is the same situation as FTC-2: an all-n equality needs a ⊠-submultiplicativity statement. Do not treat the n=2 beat as an asymptotic fact.
- **→ field-information FI-3 (weighted-type Marton gap).** Fusion: FI-3 is the weighted-type Vrana corner and FTC-1's type moments are its dual shadow; a failure of the story at T=2 would not touch FI-3. Adversarial: the iid θ-design (uniform^k) satisfies every block-local entropy inequality (FI-1), so any entropy route must be all-n coupling, as FI says.
- **→ field-analysis-dynamics FS-1 (non-monotone polynomial cohomomorphism).** FS-1 is a Face-I (spectral point) route; FTC-1 is Face-II (all-n inequality). They are the two complementary faces of the two-face reduction; neither implies the other.
- **→ cartographer CAR-1 (θ-rank).** FTC-1 is its all-T proof side; CAR-4 (EXCH-θ) is dead per AG-1 KILL-1.
- **→ fresh-eyes-a #4 (symmetry-reduced SOS) and #10 (collision inequality).** FTC-1 is the n-uniform/proof version of #4 (not another finite level); #10 is a tautology as stated (field-probability), and I do not use it.

---

## 7. Archive search log (diagnostic; local index, 2026-12-17)

Queries (with variants): proof complexity; CSP refutation threshold; sum-of-squares proof complexity; Lasserre degree lower bound; pseudoexpectation; asymptotic spectrum Strassen; communication complexity zero error; matrix multiplication tensor algorithm; quantum chromatic number operator system; low degree lower bound polynomial; Sherali Adams hierarchy; Nullstellensatz refutation; Groebner basis proof complexity; quantum nonlocal game Tsirelson bound; Lasserre rank exact minimiser; information complexity; direct sum theorem; amortized communication; query complexity adversary bound; fooling set; laser method; border rank asymptotic rank; substitution method tensor; support functional graph; asymptotic spectrum new point candidate; psd rank; nonnegative rank; sign rank; quantum rank matrix; approximate rank communication; boolean rank biclique cover; tropical rank; asymptotic rank graph; tensor rank capacity; slice rank capacity; Kikuchi hierarchy; Bethe permanent; local to global; refutation threshold; overlap gap; list decoding zero error; feedback zero error capacity; Witsenhausen rate; chromatic entropy; zero-error source coding; uncertainty principle Fourier support; Donoho Stark; box kernel Fourier sparse; Fourier support rank bound; Meshulam uncertainty; low degree likelihood ratio; pseudocalibration; pseudo-distribution; planted model; Karchmer Wigderson; pebbling; protocol partition; rectangle covering; discrepancy; corruption bound; Lovasz Schrijver hierarchy; Chvatal rank; cutting planes rank; split rank; Gomory rank; type Lasserre; exchangeable pseudoexpectation; symmetric moment matrix partition algebra; type class Lasserre; asymptotic spectrum distance; graph limit; graphon; flag algebra.

Key hits used: theta-rank README 10–15, 38–65 (AG-1, L_T, τ); `stage41 ... AUDIT_S41.md:50–58` (S41-1); `stage34 REPORT:110` and `STAGE34_ADVERSARIAL_REPAIR.md:199` (pseudo-calibration target); `stage15/seminar/pos1_ub_class6.md:53–72` (rectangle-protocol collapse); `phase0/math-historian/README.md:12–20,108–115` (feedback capacity; the only Chvátal–Gomory appearance is the search list); `phase0/information-theory/README.md:8–35`; `stage23/representation_theorist/README.md:42–51` (R2); `stage26 ... theta_face/README.md` (θ-face affine hull, 7ⁿ−5ⁿ−2n); `stage26_theta_c7` type-LP/Q-ψ.

Absent from archive (zero substantive hits): proof complexity in the SOS sense; index degree; good story (only generic); Chvátal–Gomory closure computations; cutting planes; protocol partition number; sum-of-squares lower bound symmetric.

---

## 8. Calibration / honesty

- No new numeric bound; corridor untouched (3.258840066218353 ≤ … ≤ θ).
- All cards satisfy the calibration compass silently: none is a claimed all-n bound, so no over-kill of C₅ (√5), G₂₇ (7<9) or W32.3 occurs. If a future card yields a bound the gates apply; the first tests above are stated with their C₅ and G₂₇ controls.
- Tags and statuses are on the card header. FTC-1 is [Idea]+[Conjecture]; FTC-2 [Idea] (uncomputed); FTC-3 [Proved] no-go.
- Errors/uncertainties: I did not run a computer test (the memo's first tests are proposed, not executed); the CG-closure computation of C₇² is untested. The story template is cited from external literature (not in the archive; arXiv:1711.11469; Kurpisz–Leppänen–Mastrolilli).
- Files: this memo only; no ledgers touched.
