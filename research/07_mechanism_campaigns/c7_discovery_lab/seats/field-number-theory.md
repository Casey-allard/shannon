# FIELD SCOUT — NUMBER THEORY / ARITHMETIC GEOMETRY

**Seat:** field-number-theory · 2026-12-17 · anchor `dd2e436` · corridor unchanged: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.
**Deliverable:** this memo (no ledger edits). **Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS; seat memos fresh-eyes-a, fresh-eyes-b, cartographer (+ WALL_AUTOPSY_DRAFT); round8_arith; Step-23 number_theorist; phase0 number-theory-deep; phase1 idel-higher; phase2 arithmetic-mechanism; Step-22 ledgers.
**Tags:** [Proved] [Numerical] [Idea] [Conjecture] [Refuted]. Every card below states the exact all-n claim, the dead assumption it breaks (with ledger line), the nearest archive hit, and a first test plus kill criterion.

## 0. One screen

I deliver **three cards** and a short screened list. Arithmetic has been killed as a *spectral-point* source (α-2) and as a *Smith-valuation* source (α-1); the only survivor the ledger allows is *integrality*, and after phase 5 the ledger calls that dead too (PHASE5_SYNTHESIS:33: "Dead: bias, arithmetic tooth, ..."). I do not resurrect any of those. One genuinely new relaxation is proposed (NT-1: a local–global / Hasse-norm condition on the Delsarte orbit values), one tempting R-column route is proved dead (NT-2: the height-gap exponent), and one exact arithmetic claim already in the ledger is promoted to a card with its own quantifier and test (NT-3: the count-vector cone is the only arithmetic relaxation left — its all-n limit L_pc is the object to attack or kill).

| card | shape | one-line claim | status | first test |
|---|---|---|---|---|
| **NT-1** HS7 (Hasse-norm relaxation) | S | impose `α_ξ ∈ N_{L/K}L×` (Hilbert-symbol conditions at all places, K=Q(ζ₇)⁺, L=Q(ζ₇)=K(√−7)) on the Delsarte orbit values. α ≤ D_pc ≤ D_HN ≤ θⁿ; L_HN<θ ⇒ Θ<θ. | [Idea] | n=2, M=11: does the 28-dim Delsarte face contain a Hasse-admissible point? C₅ control; finite-prime surrogate. |
| **NT-2** height-gap boundary | R → no-go | the norm of the R0 defect gives only |θⁿ−M| ≥ ≈ 38.46⁻ⁿ; Θ=θ needs only θⁿ−αₙ = o(θⁿ). No norm/height 'gap principle' can contradict Θ=θ. | [Proved] | two-line norm computation (done below). |
| **NT-3** L_pc as the only arithmetic amplifier | S / D | the count-vector relaxation is supermultiplicative but not submultiplicative; `L_pc:=lim D_pc(7,n)^{1/n}` exists and is the only all-n arithmetic object. Either prove L_pc<θ or prove L_pc=θ; no other arithmetic amplifier is in the ledger. | [Proved] + [Conjecture] | exact D_pc(7,3) (57-orbit CP-SAT, range {33..36}); a uniform count-vector hull inequality. |

**Falsifier I would run first (one line).** NT-1's n=2, M=11 Hasse test: sample/optimise over the Delsarte optimal face, compute α_ξ=Σ_d a_d ζ^{ξd}, and test local norm at inert primes. A single admissible point kills NT-1 (and confirms that even the fullest local–global arithmetic is θ-tight at the only known tooth).

---

## 1. The closed arithmetic map and the load-bearing assumption of each closure (for my cards)

| closure | what is proved | load-bearing assumption |
|---|---|---|
| α-1 p-adic Schatten / Smith–Haemers | every tensor-stable weight on Smith valuations is a positive combination of hinges ⇒ ≥ (m+½)ⁿ (round8_arith:73–129, esp. 89–91, 114–116, 127–129) | bound is a *sum over Smith exponents* / module lengths. A non-additive one-copy count has no tensor law (round8_arith:131–134). |
| α-2 finite-place spectral point | spectrum point = identity on ℕ ⇒ no non-archimedean point (round8_arith:136–174, 168–174) | "a spectral point can be read at a finite place". |
| α-3 mod-𝔭 first digit | Kₙ ≡ −(2X)⁻¹(X−1)²; first digit is the same J₂/polynomial-method object for C₅,C₇,C₉ (round8_arith:176–192) | first-adic-digit distinguishes the cycles. |
| α-4 Fourier valuations of codes | deleting one codeword resets every 𝔭-valuation to a unit (round8_arith:194–204) | an invariant of valuations is monotone under subcodes. |
| α-5 marginal cap | one-letter cap .4808 < .5260 is a marginal constraint (round8_arith:206–232) | fixed coordinate marginals multiply and dilute. |
| heights / Galois norms | fixed-field Liouville barrier: height e^{O(n)} ⇒ relative deficit e^{−O(n)} (r9_galois_height.md:24; number_theorist:31–41) | arithmetic input is only "height e^{O(n)} of one element". |
| char-7 M2 / equivariant ansatz | translation-covariant representations have optimum exactly 12.25 (number_theorist:94–116) | translation covariance. |
| integrality tooth | D_int(7,2)=10, D_pc(7,2)=10; D_int(7,3)∈{35,36}, D_pc(7,3)∈{33..36}; D_pc supermultiplicative only; all scalar relaxations θ-tight at n=3 (phase1 idel-higher:9–12, 80–101, 122–136; phase2 arithmetic-mechanism:9–13, 40–45, 54–58; PHASE5_SYNTHESIS:33) | a finite-n integer tooth amplifies to an all-n bound — it only becomes an amplifier through a Fekete limit (L_pc) or a uniform inequality. |

Two structural facts I re-verify because my cards use them:
- θ is the largest root of x³+7x²−49x+49 (roots ≈ 3.317667207, 1.274126679, −11.591793886; Norm = −49). θ is **not** Perron (|−11.59|>θ) — the NonPerron barrier (REASSESSMENT:18, cartographer H6).
- `θⁿ − M = (1/M) Σ_μ y_μ N̂(μ)` (Delsarte dual gap) and the R0 identity `θⁿ − M = θⁿ (7ⁿM)⁻¹ Σ_{k∉Zₙ} L(k)|Ŝ(k)|²`; both are the same nonnegative quantity (REASSESSMENT:35; proof-architect2:41).

---

## 2. Mechanism cards

### NT-1 — The Hasse-norm (local–global) relaxation of the count-vector cone  [Idea]

**One-sentence claim.** For every code and every ξ≠0, N̂(ξ)=|z(ξ)|²=N_{L/K}(z(ξ)) is a norm from L=Q(ζ₇) to K=Q(ζ₇)⁺=K(√−7); by the Hasse norm theorem (cyclic extension) this is exactly a *local* condition — the Hilbert symbols (α_ξ,−7)_v=+1 at all places v of K — and imposing it on the Delsarte orbit values gives a new relaxation D_HN with α ≤ D_pc ≤ D_HN ≤ θⁿ that no line of the ledger has tested.

**Exact claim and quantifiers.** K=Q(ζ₇)⁺, L=K(√−7)=Q(ζ₇). For n≥1, an *HN profile of size M* is a family (α_ξ)_{ξ∈Z₇ⁿ∖{0}}⊂K_{≥0} with:
- α_{−ξ}=α_ξ, α_{kξ}=σ_k(α_ξ) for k∈(Z/7)^× (σ_k: ζ↦ζ^k), and α_ξ totally positive whenever α_ξ>0 (α_ξ=0 allowed: 0 is a norm);
- (α_ξ,−7)_v=+1 at every place v of K for α_ξ>0 — equivalently α_ξ∈N_{L/K}(L^×) (Hasse);
- 0≤α_ξ≤M² and the Delsarte equations: a₀:= (7ⁿM)⁻¹ Σ_ξ α_ξ =1 and a_d:= (7ⁿM)⁻¹ Σ_ξ α_ξ ζ^{−ξ·d}=0 for d∈{−1,0,1}ⁿ∖{0}; a_d≥0, a_d≤1.
Define **D_HN(7,n) := max M** over HN profiles. Then [Proved] α(C₇ⁿ) ≤ D_pc(7,n) ≤ D_HN(7,n) ≤ θⁿ (a code's α_ξ=|Ŝ(ξ)|²=N(z(ξ)) is a norm, as count-vector profiles are a subset). The all-n claim to attack is: **D_HN(7,n) ≤ (θ−ε)ⁿ for all n** (S shape); if D_HN is also submultiplicative in some n-uniform way, Fekete finishes. (D_HN is certainly supermultiplicative: products of norms are norms.) A second, weaker target: **D_HN(7,2)≤10** (does the Hasse condition alone rule out the 11.fractional Delsarte point?).

**Old no-go it escapes / hidden assumption broken.** The ledger's arithmetic exception is the *count-vector* set T_M, enumerated at n=2 as a finite set (phase1:14–52) and dismissed at n=3 because *all scalar* relaxations are θ-tight (phase2 arithmetic-mechanism:40–45, 54–58). I add a condition that is: (i) *not* an inequality in e₁,e₂,e₃ (phase1 §2:54–78 only); (ii) *not* the trace-quantised LP (feasible at M=11, phase1:56–64); (iii) *not* the positivity floor μ(M) (phase1:65–69); (iv) not the enumerated set T_M. The broken assumption is: **"the only arithmetic content of N̂(ξ) that a relaxation can use is its Galois trace and positivity (plus the finite enumeration T_M)"**. The norm-form arithmetic is genuinely local–global: norm values are a *thin* set (Hasse condition includes even valuations at every inert prime), invisible to trace/norm inequalities.
**It was explicitly flagged as untested** in phase0 number-theory-deep W5 (line 25): "A Hasse–Minkowski / norm-square-class obstruction for near-perfect N is untested" (and proof-architect2 W4 lines 14–19: norm-square cuts, not executed beyond enumeration).

**Closure shape.** S (all-n sequence bound, via a relaxation) — conditional on finding a uniform inequality; no W (α-2 kills finite-place points), no A yet.

**Nearest prior (archive + line).** phase0 number-theory-deep W5 at line 25 (the only hit for `Hasse norm theorem Hilbert symbol norm square cyclotomic`); proof-architect2 W4 (README:14–19); round8 α-2 at 136–174 (product formula identity: (ϑ) = 𝔭^{d−1}, Norm ϑ = −49 — the same norm formalism); K8 "adelic joint count" is killed as a *per-matrix* idea (round8:247) — my condition is on a scalar Fourier value, not on a joint count at several places of one matrix.

**Path to Θ(C₇).** D_HN is an arithmetic relaxation sandwiched between α and θⁿ. If one shows D_HN(7,n) ≤ (θ−ε)ⁿ for all n (equivalently L_HN<θ), then Θ≤L_HN<θ. If instead L_HN=θ, the arithmetic line is exactly θ-tight and one has a clean no-go statement. In either case: an answer.

**First decisive test (cheap).** n=2, M=11. The Delsarte optimal face is 28-dimensional, dual support 12 characters (phase0 number-theory-deep:23; phase0 proof-architect2:41). Parametrise it: 8 projective character classes, α_ξ determined by a via α_ξ=Σ_d a_d ζ^{ξd}; sample/optimise over that face (e.g. maximise random linear objectives) and test, for each candidate, the local norm condition at a finite list of inert primes 𝔮 of K (|N𝔮|≤10⁴): a norm must have even v_𝔮; a candidate that passes is then checked fully by Hilbert symbols and by the Hasse norm theorem. Prediction: almost every random LP-face point fails many inert-prime parity checks; the question is whether *any* point passes. If yes → kill NT-1. If no → an exact (finite) n=2 demonstration that local–global arithmetic has a tooth, and the all-n question becomes L_HN<θ. **Calibration:** C₅ (must not over-kill): every count profile is a norm so D_HN(C₅²)≥5=Θ(C₅)² automatically; check that only n=2 M=11 is excluded, not M=10 (the 10-code is feasible by construction).
**Kill criterion.** A Hasse-admissible n=2, M=11 point; or D_HN= D_pc for all n≤3 with no uniform inequality; or a proof that the Hasse condition is implied by the trace/positivity LP (then no cut). Tags [Idea]; expectation [Idea] generous: the condition is *strictly* a relaxation of a count-vector condition which is already θ-tight at n=3, so the prior probability that it is not θ-tight at n=3 is low.

---

### NT-2 — The height/norm gap at the θ-face is exponentially weaker than anything that could contradict Θ=θ  [Proved no-go]

**One-sentence claim.** The R-column arithmetic reading "θⁿ−αₙ is a nonzero algebraic integer in K, so use its norm to get a quantitative gap" is dead: for every integer 1≤M<θⁿ,
  |θⁿ−M| ≥ (|σ₂θ|ⁿ+θⁿ)⁻¹ (|σ₃θ|ⁿ+θⁿ)⁻¹ =: L_n ~ (θ|σ₃θ|)⁻ⁿ = 38.457⁻ⁿ,
whereas Θ=θ needs only θⁿ−αₙ=o(θⁿ) (exponent 1.199n). The arithmetic lower bound is e^{−3.65n} against a needed o(e^{1.20n}): the exponents differ by a factor 3. **No norm/height gap principle on the R0 defect can ever contradict Θ=θ.**

**Exact claim and quantifiers.** Let σ₂θ=1.274126679..., σ₃θ=−11.591793886.... For all n≥1 and all integers M: if M<θⁿ then |θⁿ−M|·|σ₂θⁿ−M|·|σ₃θⁿ−M|=|N_{K/Q}(θⁿ−M)| ∈ ℤ∖{0}, hence |θⁿ−M| ≥ 1/[(|σ₂θ|ⁿ+θⁿ)(|σ₃θ|ⁿ+θⁿ)]. Numerically L₁=.01461, L₂=5.446e−4, L₃=1.626e−5, L₄=4.444e−7; the asymptote is θ|σ₃θ| = 49/|σ₂θ| = 38.457. Compare the actual gaps: θ¹−α₁=.3177, θ²−α₂=1.0069, θ³−α₃=3.5173, θ⁴−α₄≥121.152−112=9.152 (α₄≤112), θ⁵−α₅≥401.943−392=9.94. So the height lower bound has ~4–8 orders of magnitude of slack already at n≤5 and the exponent mismatch grows. (If Θ=θ, then θⁿ−αₙ=o(θⁿ); the height bound allows θⁿ−αₙ as small as 38.457⁻ⁿ.)

**Old no-go it escapes / assumption broken.** It is itself the sharp no-go for an R-column proposal: the *assumption* that *"algebraicity of the R0 defect supplies a quantitative gap"*. It does not — the fixed-field Liouville barrier (r9_galois_height.md:24; number_theorist:31–41) already says this; I give the exact exponent for the R0 defect. It also rules out using Norm(N̂(ξ))=∏ conjugates as a lower bound bigger than the positivity floor (already weak: phase2:102 "α₁≥4/T²").

**Nearest prior.** r9_galois_height.md:24 (fixed-field Liouville barrier, exact statement); number_theorist:33 (same); round8:300; phase2 arithmetic-mechanism:102 ("height/norm product ... too weak; no uniform height inequality found"). This card is the clean quantitative form of that line.

**Closure shape.** R (negative): it kills the R route "defect is algebraic ⇒ gap ⇒ contradiction". No positive shape.

**First decisive test.** Done: the two-line norm inequality and the exponent comparison above (compute with exact integer norm N(θⁿ−M) via the multiplication matrix; verify N(θ)=−49, N(θⁿ−M) integer). **Calibration:** C₅ is attained (α(C₅²)=5), so N(θ²−M)=0 at M=5 — no contradiction; any argument of this shape must be consistent with C₅. **Kill criterion:** already killed by the exponent comparison; a claimed proof of Θ<θ from "N(θⁿ−αₙ)≥1" would need a lower bound >θⁿ, not ours, and is inconsistent with the inequality.

---

### NT-3 — L_pc is the only arithmetic amplifier left: state its exact all-n claim, not a finite tooth  [Proved]+[Conjecture]

**One-sentence claim.** After Phase 5 the entire arithmetic direction consists of one supermultiplicative integer relaxation: D_pc (count-vector / cyclotomic-phase Delsarte), whose Fekete limit L_pc=lim_n D_pc(7,n)^{1/n}=sup_n D_pc(7,n)^{1/n} exists with Θ≤L_pc≤θ; the correct all-n claim is **either L_pc<θ (⇒ Θ<θ) or L_pc=θ**, and no finite-n value can substitute for it. I record it as a card because the ledger still speaks of an 'arithmetic tooth' (a finite number) where the only well-defined all-n object is L_pc.

**Exact claim and quantifiers.** For n≥1 a count profile of size M: for each projective character class [ξ] (there are (7ⁿ−1)/6; Galois orbit under ×2), a vector n(ξ)=(n_a)_{a∈Z₇}∈Z_{≥0}⁷ with Σ_a n_a=M; z(ξ)=Σ n_a ζ^a; α_ξ=|z(ξ)|²; a_d=(7ⁿM)⁻¹Σ_ξ α_ξ ζ^{−ξd}; require a₀=1, a_d=0 for d∈{−1,0,1}ⁿ∖0, 0≤a_d≤1. D_pc(7,n)=max M. [Proved] (phase2 arithmetic-mechanism:17–21): α≤D_pc≤θⁿ, D_pc is supermultiplicative (convolution of count vectors) — D_pc(1)²=9<10=D_pc(2) so NOT submultiplicative. So L_pc exists and Θ≤L_pc≤θ. **Conjecture (to test): L_pc=θ** (phase2 arithmetic-mechanism:94, "I bet L_pc=θ p≈.75"). The only all-n claim which would prove Θ<θ is **L_pc<θ ⟺ ∃ε>0∀n: D_pc(7,n)≤(θ−ε)ⁿ**. No multiplicative invariant exists for D_pc (supermultiplicative only).

**Old no-go escaped / hidden assumption broken (careful: this is the ledger's own object, not a new escape).** The broken assumption is **"a finite-n integer gap is an all-n tooth"**: phase1's D_pc(7,2)=10 is a finite-n fact; phase2 showed all scalar relaxations are θ-tight at n=3 and the count-vector hierarchy D_pc^{(k)} is a supermultiplicative family whose limit is the only amplifier (phase2 arithmetic-mechanism:63–67). I add: the *arithmetic θ-rank* τ_arith(n):=min{k: D_pc^{(k)}(7,n)=α_n}; τ_arith(2)=1 beats θ-rank τ(2)=3 (phase2:63–67) — a D-shape "if τ_arith(n)≤K on an infinite subsequence, then Θ=L_pc^{(K)}".

**Nearest prior.** phase2 arithmetic-mechanism:9–13,17–21,45–51,63–67; phase1 idel-higher:9–12,122–136; phase0 number-theory-deep:37–58. Archive search `D_pc count vector` top hits all these.

**Path to Θ.** Prove L_pc<θ (an all-n inequality on count-vector hulls: the 456-facet conv(T) LP at n=3 is already θ-tight, phase2:40–45,54–58) or prove L_pc=θ. The open exact finite test: D_pc(7,3)∈{33..36}: only the 57-orbit integer CP-SAT can cut (phase2:40). A negative (D_pc(7,3)=36) removes the last proved tooth.

**First decisive test (cheap).** Exact CP-SAT D_pc(7,3) (57 orbits) — currently open: 33≤D_pc(7,3)≤36. If 36, the arithmetic tooth is gone entirely; if ≤35, the 57-orbit certificate is the first non-LP integer gap at n=3 and L_pc<θ gets its first non-|n=2 evidence. **Calibration:** D_pc(7,2)=10=α (proved, phase1), D_pc(C₅²)=5=θ²; the count-profile relaxation never exceeds θⁿ.
**Kill criterion.** D_pc(7,3)=36 and no uniform count-vector inequality; or a count profile achieving θ-rate (L_pc=θ).

---

## 3. Screened and killed in the first check (not cards; do not promote)

- **TPAI (e₁,e₂,e₃-integrality; phase1 §2).** Not a new mechanism. At n=3, T₃₆ (count-vector triples) is a subset of the totally-positive-algebraic-integer set and conv(T₃₆) LP is feasible at 36 (phase2:10–12), so TPAI (a weaker relaxation) is θ-tight at n=3. phase1's dismissal ("e₁,e₂,e₃ integrality does NOT explain the n=2 gap", phase1:54–78) rests on a penalty search that found no zero (1.24) — that is [Numerical] only. Residual exact question (finite): is the e₁e₂e₃-integrality LP infeasible at n=2,M=11? Its answer is a finite fact, not a mechanism. Do not spend a card on it.
- **Number-field unit codes (fresh-eyes-a #17).** Stage 39 T3-2 already evaluated the canonical cyclotomic ring-of-integers cut-and-project (Meyer-set) embeddings: best unperturbed C₇ effective rate 2.711088 (2+1 split, nonconvex multi-island window), density 0.600000; C₅ reaches 2.1466 (96% of √5); the obstruction is exactly the rank-2 Dirichlet unit group forcing dense forbidden points in the internal space (T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md:83–101, esp. 95–100). Dirichlet also says a *fixed* field has rank O(1), so a unit construction needs degree→∞ and a new code map. Killed as stated.
- **Chebotarev/uncertainty (fresh-eyes-a #2).** The Chebotarev nonvanishing-minors theorem gives only the standard uncertainty bound |supp f||supp f̂|≥7ⁿ. With f supported in the box (|supp f|=3ⁿ) this gives |supp f̂|≥(7/3)ⁿ=2.333ⁿ < θⁿ. Too weak; not a card. It could only bite if paired with a genuine box-support-specific minor bound (no such theorem found).
- **Bruck–Ryser–Chowla / Hasse–Minkowski for a difference-set-like perfect N.** LP-perfect already impossible in one line: LP-perfection needs N(d)=Ma*(d)∈ℤ with a₂/a₃=u₁∉ℚ (phase0 number-theory-deep:23–25, W5; phase2:56). There is no equation to apply BRC to. My NT-1 is the part of this direction that remains meaningful (norms of the actual count-vector values, not of a hypothetical perfect design).
- **Mahler measure / Ledrappier entropy / arithmetic dynamics (brief keyword).** I found no dictionary: no algebraic Z^d-action is known whose entropy is log θ and whose periodic points dominate α(C₇ⁿ). θ is not a Perron number (REASSESSMENT:18) and its minimal polynomial Mahler measure is 38.457≠θ. Not turned into a card: a card needs an actual map, not a hope.
- **p-adic Newton polygon / higher π-digits.** Already closed: z(ξ)≡M mod (1−ζ), v_π(N̂) even; higher digits are shadow statistics (round8:194–204; phase0 number-theory-deep:27 W6). Do not re-run.

---

## 4. Why this is not a re-run

- NT-1 is a relaxation that is *not* in the ledger's closure map: it is not a trace/norm inequality (α-1/α-2), not the count-vector enumeration T_M (phase1), not the positivity floor (phase1), not the e₁e₂e₃-integrality penalty search. Its nearest hit is a line that says explicitly *untested* (phase0 W5). It adds the local–global (Hilbert-symbol) content of the norm form, which no scalar inequality can see.
- NT-2 proves, not assumes, that the R-column height reading is closed; its nearest prior is the qualitative Liouville barrier, and the card supplies the exact exponent 3.649 vs 1.199.
- NT-3 does not re-run a finite computation: it states the only all-n object (L_pc) with its exact quantifiers and the dichotomy; its first test is the already-flagged open D_pc(7,3) CP-SAT (phase2:40–51), not a new sweep.
- None of the three uses a number-theoretic invariant as a *spectral point*, so none re-runs α-1, α-2, α-4, Smith–Haemers, Galois norm, or height arguments.

---

## 5. Cross-pollination (fusion / adversarial notes; read fresh-eyes-a, fresh-eyes-b, cartographer)

- **Fusion with fresh-eyes-a #17 (number-field unit codes).** Their unit-residue construction is the same family Stage 39 T3-2 already killed in its canonical form (rate 2.711; Dirichlet-unit density obstruction, T3:83–101). Fuse what survives: my NT-1's norm condition is the number-theoretic content of any such attempt; a modified unit construction must say how it escapes the rank-2 unit lattice and the internal-space density.
- **Fusion with fresh-eyes-b #3 (cyclotomic quotient/norm condition).** Their proposal to look for a character condition exactly on {ζ^{−1},1,ζ}ⁿ has an honest arithmetic shadow: for a code, |Ŝ(ξ)|² is a norm from Q(ζ₇)/K. NT-1 makes that precise and testable. Adversarial: their suggested "quadratic-character test" cannot distinguish the box in F₇: the quadratic character is 0,±1 on {0,−1,1} = all of F₇ (χ(−1)=−1 for 7≡3 mod 4), so no subset test comes from it.
- **Adversarial (fresh-eyes-a #9, fresh-eyes-b #11–12, arithmetic side).** The Perron obstruction was read as forbidding finite-state constructions. cartographer H6 is right: it excludes only exact equality of one finite automaton; Fekete sequences approach θ. This is exactly the fate of the integrality tooth too: D_pc finite values are not an all-n tooth; only the Fekete limit L_pc is (NT-3).
- **Consistent with cartographer W10 and H5.** W10 lists arithmetic only as D_int/D_pc — NT-1 adds a row: "D_HN (Hasse-norm) — untested, S-conditional". H5 (symmetry losslessness false for nonconvex QPs) is respected: NT-1 is a Galois-covariant condition, not a D₇≀Sₙ averaging step; its sampling uses the LP face, not a symmetry ansatz.
- **Fusion with fresh-eyes-a #10 / cartographer CAR-3 (nonlinear inequality).** The Hasse condition is a discrete (norm-group) condition, not a convex entropy inequality; the two are complementary: CAR-3 is a real inequality on μ, NT-1 a thin-set condition on the Fourier values. They can be combined: restrict CAR-3's μ to codes whose Fourier values are all norms.

---

## 6. Archive search log (all via scripts/archive_search.py on wick)

Queries run: `valuation weighted Smith Haemers arithmetic integrality 7-adic`; `Gauss period cyclotomic integers`; `arithmetic dynamics`; `height Mahler measure adelic`; `local-global Hasse principle`; `special values L-function`; `D_int D_pc integrality tooth`; `D_pc count vector`; `Schur Siegel Smyth trace`; `totally positive algebraic integer trace bound`; `Hasse norm theorem Hilbert symbol norm square cyclotomic`; `number field unit code residue Dirichlet unit group`; `Bruck Ryser Chowla difference set finite abelian group`; `cyclotomic unit code construction ring of integers`.

Top hits that bound my cards: phase0 number-theory-deep:25 (W5 "Hasse–Minkowski … untested"); phase1 idel-higher:9–12; phase2 arithmetic-mechanism:9–13,45–51,56–58,63–67,94; round8_arith:73–129,136–174,176–192,194–232,247; number_theorist:31–41,94–116,118–134; r9_galois_height.md:24; stage39 T3-2 lines 83–101. No archive hit for a Hasse-norm relaxation of the Delsarte LP (only the untested line W5).

## 7. Exact numerical footnotes (recomputed here, Python, exact arithmetic where stated)

- x³+7x²−49x+49 roots (np.roots, enough for identification): 3.3176672073941003, 1.2741266790854484, −11.59179388647954; product −49.000000000000014.
- θ¹..θ⁵ = 3.317667, 11.006916, 36.517283, 121.152193, 401.942659; floor = 3,11,36,121,401.
- L₁=.0146068, L₂=.000544617, L₃=1.62576e−5, L₄=4.44443e−7, L₅=1.1766e−8 (formula in NT-2); asymptote (θ|σ₃θ|)⁻ⁿ = 38.457⁻ⁿ.
- θⁿ−αₙ (α₁=3, α₂=10, α₃=33): .317667, 1.006916, 3.517283; θ⁴−112=9.152, θ⁵−392=9.943 (upper brackets only).
- Note (not used): αₙ < θⁿ is strict for all finite n because θ is cubic (REASSESSMENT:17).
