# Stage 38 Phase 3 — Audit A: Line-by-Line Proof Audit, Counterexamples & Repairs (Doors D1–D8)

**Auditor:** `adversarial-repair` (Claude Opus 5.5 High) · **Assignment:** board #735 · **Companion:** Audit B (numerical replay, `cross-field-synth`) at `AUDIT_B_REPLAY_NEON.md`
**Corridor (unchanged):** 3.258840066218353 [Lean] < 3.2588407547461085 [C23] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. **No Door moved a certified bound, and this audit confirms that.**

**Method.** I read every theorem statement and proof in D1–D8, with D2, D4, D6 and D8 in full and D1 §2–§7 in full. Each proof was checked step by step. Where a claim could be falsified cheaply, I ran an independent probe: inline Python, CPU only, each run under 3 s, no files written. None of the Doors' scripts were reused.

**Probes run.** Each line gives what I checked and the result.
- **B_q closed form.** Reproduced.
- **r₁c\*² = √g₇ = 1.3568958679.** Reproduced.
- **GL₂(𝔽₇) hole census:** 2016 matrices, 904 edge-free, histogram {0:456, 2:192, 4:96, 6:64, 8:96}. Reproduced exactly.
- **RMS bases:** 0.811393 on C₅, 0.763431 on C₇. Reproduced.
- **CLEAN-LIN Hoffman rate:** 3.146048 (the dossier rounds it to 3.146080). Reproduced.
- **NL-1 tolerance:** 0.0828529. Reproduced.
- **α\* = 1.4196886.** Reproduced.
- **D6-3 Gate-G1 claim:** refuted. The witness is in §5.3.
- **D4 "chiral C₇ drifts to P_mm" claim:** explained by a null model. The probe is in §3.2.

---

## 0. Verdict Table

| Claim | Door | Verdict | One-line reason |
|---|---|---|---|
| D1-1 (Gibbs-flat fails at Las₂, B_q = (q−2)+2(1−g_q)⁴) | D1 | **VERIFIED WITH PRECISION NOTE** | The Parseval closed form is correct (B₇ = 6.001286, B₅ ratio 1.360680). The step-5 λ_max ~ (ϑ/B)^{n/3} scaling is heuristic and its text contains a mid-proof "wait". Line 29 swaps η₁(±3) for G₁(±3): it gives 0.356896 where η₁(±3) = 0.246980. |
| D1-2 (4-star resummation, gen20 reconciliation) | D1 | **NUMERIC / DIAGNOSTIC** | No bound claimed. |
| D1-3 (Las_k supermultiplicativity; Q1 ∈ [3.239567, ϑ]) | D1 | **VERIFIED**; Q1 **OPEN** | Supermultiplicativity holds via tensor products of moment matrices. |
| D1-4 (indefinite 4-body ⊆ Las₂) | D1 | **VERIFIED** | Entries of M(x)² have degree ≤ 2 modulo the independent-set ideal, and the trace identities are exact. |
| D2-1 (CR₀,₂ ≥ 3 on the diagonal slice, C₅) | D2 | **TRUE — PROOF HAS A SLICING ERROR; REPLACED BY A STRONGER 3-LINE PROOF (Lemma A38-1)** | The dossier analyses the mode-w slice space {Σ_w y_w K^{(w)}}, but CR is defined on the mode-u slice space {Σ_u x_u S_u}. Bounded rank in one slice direction does not imply it in the other. |
| Door 2a residue "full non-diagonal ℂ OPEN" | D2 | **CLOSED (A38-1)** | CR₀,₂(T) ≥ minrk_𝔽(C_n) for every Class #1 tensor, every n, and every infinite field. |
| Cert D2-1.F2 (SAT) | D2 | Accepted as certificate | Not replayed (Audit B scope). |
| D2-2 (‖T₁⊗T₂‖_ε multiplicative for nonnegative tensors; ‖W^{⊗n}‖_π = (3√3/2)ⁿ) | D2 | **VERIFIED** | All four lines are correct. Step 4 uses ⟨T,T⟩ ≤ ‖T‖_π‖T‖_ε together with ‖W‖_π = 3√3/2 (Derksen–Friedland–Lim–Wang). This resolves F7 positively, for the denominator only. |
| D2-2b (Krein k=2 vs k=3 bifurcation) | D2 | **ALGEBRA VERIFIED; "UNSOUND" IS SCOPE-LIMITED** | ũũ − ṽṽ = a⊗b + b⊗a is exact, and the k=3 leading term is Θ(eᵗ). No Krein-tensor *functional* is defined, so "unsound" only means a normalisation test failed. |
| D2-3(1) (block-triangular identity + log-majorisation soundness ∀p>0) | D2 | **VERIFIED** (with A37-1) | I re-derived the identity: Q_kSR_{k−1} = 0 and L_{k+1}SR_k = 0 both hold via annihilators of closed joins. |
| D2-3 "O_p^M ≤ O_p^fin for every M" | D2 | **PRECISION** | True only when M contains matrix algebras of all sizes (e.g. M has a II₁ summand). It fails for abelian or small finite-dimensional M. Θ ≤ O_p^M itself holds for every M, via witnesses in M^{⊗̄n}. |
| D2-3(2) (Hahn–Banach dual) | D2 | **VERIFIED** (bipolar theorem) | The ≤ χ_f bound is the generic one already implied by part 1. |
| D2-3(3) (Connes-embeddable lift) | D2 | **CONDITIONAL SKETCH** | Microstates control *-moments in 2-norm, not the L¹ leakage ‖Q SQ′‖₁ the argument needs. The uniform bound C(G) is also unproven. |
| D2-3(4), D2-4(1) (modularity ⇒ Submod-Wall) | D2 | **VERIFIED WITH HYPOTHESIS** | Needs (a) range projections p∨q and p∧q to exist (AW*/vN completion) and (b) a normality/lsc condition so that d_φ(xx\*) = φ(supp). D2-4 items 2–3 are uncited rhetoric and unnecessary. |
| RD-1 RMS identity | D4 | **VERIFIED** | RMS² = ((Ση²)ⁿ − 3ⁿ)/(qⁿ − 3ⁿ). |
| RD-1 "exponentially indistinguishable from uniform greedy" | D4 | **UNSUPPORTED** | The sequential weight multiplies \|S_t\| ≈ (7/3)ⁿ factors. The summed log-deviation has variance ≈ \|S_t\|ρ^{2n} = 1.3599ⁿ, which grows. Small RMS does not imply indistinguishability. |
| RD-1 C₅⁴ control (21 < 25) | D4 | **VALID & IMPORTANT** | Sequential rounding fails Gate G1, so its failure on C₇ carries no information. |
| "Chiral C₇ plunges to liquid P_mm" (KL/d = 0.0314) | D4 | **REFUTED AS STRUCTURAL EVIDENCE (A38-3)** | A uniformly random greedy maximal independent set in C₇^{⊠7} (size ≈ 2050) gets KL/d = **0.0163**, which is *closer* to P_mm, with 99.4 % support. The linear-vs-nonlinear gap is a count effect: \|C\|−1 versus ~\|C\|² distinct differences. |
| MAX-HOM (L ≥ ⌈q/2⌉) | D4 | **VERIFIED — TRIVIAL** | Each contact step moves a lifted coordinate by at most 2, so 2L ≥ q. No length-3 cycles on C₇ is automatic; nothing about codes is learned. |
| Gate-F N2/N3 LP absorption at d\*=3 | D4 | **CONSISTENT** | The ratio identity (1−η(2))/(1−η(3)) = k(2)/k(3) = 2.246980 was checked. The cut ≤1.40 is empirical, not valid. |
| D5-1 (cube-smear EPnI → q/2) | D5 | **VERIFIED — IDENTIFIED AS THE CUBE-CLIQUE COVER** | One-line upper bound: H(X) − βH(X\|Y) ≤ H(Y) − n ln 2 ≤ n ln(q/2). Matching lower bound: random sets with collision rate (1−2δ/7)ⁿ. |
| D5-2 (1-letter defect no-go) | D5 | **NUMERIC + SCOPED** | Not a bound. |
| D6-1 (cube-overlap 3-wave identities absorbed) | D6 | **VERIFIED — TRIVIAL** | Common-cube triples are cliques, so any y₃ that vanishes on edges satisfies the identities. |
| D6-2 (vertex-conditioning barrier, k = o((7/3)ⁿ)) | D6 | **VERIFIED** | The principal submatrix of the nonnegative Lovász primal gives the bound directly. |
| D6-3(1) (r₁c\*² = √g₇) | D6 | **VERIFIED** | Algebra re-derived. |
| D6-3(2) (SA kill of Gibbs-flat at m > 1.4197n) | D6 | **VERIFIED BUT REDUNDANT** | D1-1 already kills the same ansatz at fixed degree 4 (Las₂) on both C₅ and C₇. The framing "escape if k\* = ∞" mixes up feasibility of one ansatz with the rate of Las_k. |
| D6-3(3) ("ZERO violation on C₅", Gate G1) | D6 | **REFUTED (A38-2)** | On C₅ the set T′ = {2e₁ + ε : ε ∈ {±1}^{n−1}} is independent, with T′∪{0} independent and every c(t) = 1.381966. The SA ratio exceeds 1 once m > 2.4875n. The ansatz dies at linear degree on C₅ too, where ϑ = Θ. |
| CS38-Submod-Wall non-product induction | D6 | **VERIFIED** (fields, Artinian rings, finite vN algebras) | Steps 1–4 were re-derived. X/Y exclusions and the I_odd/I_even independence are correct for m ≥ 2. The abstract-lattice axiom (A1) is circular unless the class is closed under restriction. The random Z/4, Z/8 checks are vacuous: random fitting matrices are near full rank (46.5 of 49). |
| H6-BALANCE | D3 | **NUMERIC (8-digit match)** | Derivation not audited in full. |
| H6-PORT-SCALING | D3 | **VERIFIED — TRIVIAL** | ϑ_w ≤ total weight ≤ KM. |
| RIGID-343 | D3 | **VERIFIED** | Histogram sum 242 = 3⁵ − 1 = Σ_cosets \|coset ∩ T\| − \|C∩T\| was checked. The claim "α(C₇⁵[H]) = 343" is **evidence only**, and weaker than stated: warm-start local search from a 3-jammed code cannot move by construction. α ∈ [343, 378] stays **OPEN**. |
| CLEAN-LIN | D3 | **VERIFIED** | Hoffman rate reproduced at 3.146048. |
| "No fixed-k torus window achieves ϑ" | D3 | **PRECISION** | This excludes exact attainment by one finite transfer matrix (non-Perron). It does not exclude approaching ϑ as a supremum over windows. |
| D7-1..D7-4 | D7 | **DIAGNOSTIC** | They seal non-bounds; there are no bound claims to audit. |
| D8 equivalence, c-thresholds | D8 | **VERIFIED** | c_ϑ = 2.606194; c_{H₅} = 2.5. |
| D8-1 | D8 | **VERIFIED AS A METHOD NO-GO** | The Parseval/E_{2q} identities hold. "Zero gain below log₂7" applies to this method only, not to Θ_lin. |
| D8-2 | D8 | **VERIFIED WITH PRECISION** | Nash-Williams/Edmonds gives two disjoint independent sets of size r′ = (1−O(ε))r, not two bases. So [I\|M\|B₃] holds only up to O(εr) dimensions. The zero-support injection is correct. |
| D8-3(1) (2k-th moment hole bound) | D8 | **VERIFIED** | Markov on (N−μ)^{2k} plus Fourier expansion, re-derived. |
| D8-3(2) ("pierces ϑ at k=7") | D8 | **AVERAGED / HEURISTIC** | It is an E_M computation for random M. The cumulant scaling is asserted: my 3-cumulant estimate is (343/729)^r, smaller than the stated (7/9)^{2r}, so matchings still dominate. Poisson "zero holes at r ≥ 13" is heuristic. It applies to no specific code. |
| D8-3(3) (NL-1 lift, η < 0.08286) | D8 | **ARITHMETIC VERIFIED; CONDITIONAL** | The BSG + PFR compression of a capacity-achieving code into low-edge cosets is an unproven structural hypothesis. |
| GL₂ census / block-diagonal obstruction | D8 | **VERIFIED** | Census reproduced exactly. Σ(M⊕M′) = Σ(M)×Σ(M′) gives density 1 − (41/49)^t. |
| D8-4 ladder + GHW (d₁ ≥ 3, d₃ ≥ 8, d₅ ≥ 13 for [23,14]₇) | D8 | **VERIFIED** | ⌊r·c_ϑ⌋ is valid at every finite n because ϑ is multiplicative. |
| D8-5(1) (repeated-root kill "every cyclic/negacyclic code of length 7m") | D8 | **GAP AS STATED** | (x^m∓1)⁶ is a codeword only if g \| (x^m∓1)⁶. Generators containing a full 7th power f⁷ = f(x⁷) of an irreducible factor are not covered. At n = 28 the exhaustive run covers them; for general m it is open. |
| D8-5(2) (non-existence at [23,14], [26,16], [31,19]; [36,22] lemma) | D8 | **VERIFIED** | Cyclotomic factor degrees {1,22}, {1,1,12,12} and {1,15,15} were checked. The a−2b+4c ≡ 0 lemma was checked. |
| D8-5b | D8 | **VERIFIED** | |
| D8-6 identity / "Weil codes cannot cancel" | D8 | **IDENTITY VERIFIED; CLAIM HEURISTIC** | |

---

## 1. Door 1

This section confirms my preliminary assessment from before this audit.

- **D1-4 holds.** Every entry of M(x)² is a degree-≤2 polynomial modulo ⟨x_u² − x_u, x_ux_v (u∼v)⟩. Hence the SOS steps E[Tr M⁴] ≥ R⁻³(E Tr M)⁴ and E[M⁴] ⪰ (E[M²])² are valid in pure Las₂.
- **D1-1.**
  - The closed form follows from Parseval on η̂₁: the value is 1/r₁ on 0 and on live AC modes, and (1−g)/r₁ on the stop band.
  - The exponential instability claim is numerically solid (C₇^{10}: 0.8230 per dimension).
  - The asymptotic step 5 is a heuristic and should be labelled so.
  - D1-1 kills the **naive pairwise-product ansatz only**. It says nothing about Las₂(C₇ⁿ)^{1/n}, which remains Q1 and is open in [3.239567, 3.317667].
  - The dossier itself says the failure is not C₇-specific. That is exactly the lesson D6-3 missed (§5).
- **Typo (fix F1).** D1 line 29 should read η₁(±3) = +0.246980. The value 0.356896 is G₁(±3).

## 2. Door 2

### 2.1 D2-1: slicing error and the stronger replacement

**The error.** CR₀,₂ contracts modes (0,1) of T, so the relevant matrix space is 𝓛 = {M(x) = Σ_u x_u S_u}, where S_u(i₂,w) = T_{u,u,i₂,w}.

The proof instead classifies the space {Σ_w y_w K^{(w)}}, with K^{(w)}(u,i₂) = T_{u,u,i₂,w}. That is the mode-w slice space of the same 3-tensor. Bounded rank is not invariant under changing the slice direction. For example, Σ_u e_u⊗e_u⊗e₁ has mode-u slices of rank 1 and a mode-w slice of rank 5. The Atkinson–Lloyd case analysis is therefore applied to the wrong space.

> **Lemma A38-1 (Generic-diagonal lemma, PROVED, 3 lines).** Let T be *any* Class #1 4-tensor for a graph G over an infinite field 𝔽. The tensor may be non-diagonal and non-symmetric; the conditions are T_{uuuu} = 1, and T = 0 whenever two of its indices are distinct and non-adjacent. Then CR₀,₂(T) ≥ minrk_𝔽(G).
>
> *Proof.* For distinct non-adjacent i, j, every term of M(a,b)_{ij} = Σ a_{i₀}b_{i₁}T_{i₀i₁ij} vanishes. The diagonal entry M(a,b)_{ii} is a bilinear polynomial whose a_ib_i-coefficient is T_{iiii} = 1, so it is a nonzero polynomial. The product of these |V| nonzero polynomials is nonzero, so a point (a,b) ∈ 𝔽^{2|V|} exists at which every diagonal entry is nonzero. There M(a,b) fits G in Haemers' sense, so its rank is at least minrk_𝔽(G). ∎

**Consequences.**
- For every n: CR₀,₂ ≥ minrk(C₅) = 3 and CR₀,₂ ≥ minrk(C₇) = 4.
- The full non-diagonal ℂ residue of Door 2a is **closed**.
- The whole Class #1 contraction-rank route can never go below the Haemers minrank, which is > ϑ on C₇.
- Only finite fields need the SAT certificate, because there a simultaneous non-vanishing point may fail to exist.
- The LM numerics (§1.3), where every target behaves like an impossible control, are explained by A38-1.

### 2.2 D2-2 and D2-2b

- **D2-2 is correct as written.** Nonnegativity lets |x| replace x. The row decomposition of |x| gives nonnegative unit u_i, so the inner sum is at most ‖T₂‖_ε.
- **Scope of D2-2.** It settles that the *denominator* of a Krein-nuclear quotient does not collapse to the flattening value. It does not supply a graph functional.
- **D2-2b.** The table is consistent with the e^{±t} bookkeeping. The interpretive "proved unsound on K̄₂" should read: *"Euclidean normalisation fails the K̄₂ calibration necessary condition."*

### 2.3 D2-3 and D2-4

**D2-3, part 1: the identity is correct.**
- Q_kSQ_b = 0 for b < k gives Q_kS·ran(R_{k−1}) = 0. Here R_{k−1} is a closed join, so the annihilator passes to the join.
- Q_aSR_k = 0 for every a > k gives ran(SR_k) ⊆ ∩_a ran(Q_a)^⊥ = ran(L_{k+1})^⊥.
- The p < 1 inequality rests on weak log-majorisation of the diagonal blocks of a block-triangular operator by the full operator. This is A37-1, which I verified in Stage 37. In II₁ it carries over to Fack–Kosaki s-numbers.

**Required precisions (fix F3).**
- "O_p^M ≤ O_p^fin" needs M ⊇ M_d for all d.
- "Θ ≤ O_p^M" holds for every M, because the tensor witness lives in M^{⊗̄n}, which is still tracial.

**D2-4.**
- Item 1 is correct for AW*-algebras with a normal (lower-semicontinuous) quasitrace. The equality d_φ(xx\*) = d_φ(x\*x) holds in general, via φ(f(x\*x)) = φ(f(xx\*)).
- For a bare C\*-algebra without range projections, restate the wall using the Cuntz-semigroup dimension function. There, orthogonal additivity together with Cuntz equivalence xx\* ∼ x\*x gives the needed inequality only after p∨q is replaced by a positive element with that support.
- Items 2–3 should be deleted or cited.

## 3. Door 4

### 3.1 RD-1

**The identity is exact.** η^{⊗n} equals 1 on N[0], and Σ_u η^{⊗n}(u)² = (Ση²)ⁿ.

**The rounding consequence does not follow.** The sampler's weight for a candidate a is Π_{v∈S_t} G̃(a−v)^β. Its logarithm sums |S_t| deviations of RMS ρⁿ, and its variance is ≈ (7/3)ⁿ·0.5828ⁿ = 1.3599ⁿ → ∞.

The tables show modest β-dependence, which is consistent with no exponential indistinguishability. The salvageable content is the **C₅⁴ control**: sequential and slice rounding of (c) give 21 < 25 on a graph where ϑ is attained. Sequential rounding is therefore not a diagnostic of a C₇ gap. Relabel RD-1 as "[PROVED identity] + [NUMERIC rounding]" (fix F4).

### 3.2 The P_mm drift claim and its null model (Lemma A38-3, numeric)

**Probe.** I built two uniformly random greedy maximal independent sets in C₇^{⊠7}, of sizes 2052 and 2039 (rate ≈ 2.97). For each I computed the ordered pair-difference distribution and its KL divergence to P_mm ∝ G_7^flat restricted to non-edges.

| Set | Size | KL(P_C‖P_mm)/d | Non-edge support |
|---|---:|---:|---:|
| Random greedy MIS #1 | 2052 | **0.0163** | 99.38 % |
| Random greedy MIS #2 | 2039 | **0.0165** | 99.33 % |
| D4 "chiral 3,426" | 3426 | 0.0314 | 99.25 % |

**Diagnosis.**
- Unstructured independent sets are *closer* to P_mm than the champion chiral code.
- Small KL/d is simply what happens when ~|C|² differences fill a support of ~7ⁿ.
- The linear codes' large KL/d reflects that a subgroup has exactly |C|−1 distinct differences: KL ≈ log(7^d/|C|).
- **Conclusion:** the "liquid vs crystal dichotomy" is a linear-vs-nonlinear counting artefact.
- **Constructive repair:** report *excess* KL relative to a size-matched random-MIS null, and test whether *optimal* codes differ from it. The interesting signal, if any, lies in the champion's deviation from the null, which is 0.0314 − 0.016 > 0. That deviation points *away* from P_mm.

### 3.3 MAX-HOM

The bound is valid but trivial. It is a property of the torus metric, not of codes, and should be relabelled as a geometric remark.

## 4. Door 8

- **D8-1.** Correct. E_{2q} ≥ C(2q,q)ⁿ is the coordinatewise trivial-solution count. Relabel the §3 table entry "closed at ϑ (Thm D8-1)" as "*method* closed" (fix F5).
- **D8-2.** Fine up to the r′ = (1−O(ε))r truncation. Every later exponent must be shown robust to losing O(εr) columns. I believe they are, since all estimates are exponential in r with continuous bases. State this explicitly.
- **D8-3.**
  - Part 1 is a clean, true inequality for **every** M.
  - Part 2 is an *average over random M*. It should read: "if E₁₄(M) ≤ C·(7/9)^{7r}, then M cannot sit in a code of rate ≥ 7^{3/5}". That is a correct conditional statement.
  - The block-diagonal obstruction shows that no hole-count bound alone can work. The two-regime programme (moment bound plus clique number of Cay(𝔽₇^r, Z(M))) is the right repair and is an honest open problem.
  - **Concrete next step:** prove ω(Cay(𝔽₇^r, Z(M))) ≤ 2^{(c_{H₅}−2)r+o(r)} whenever E₂(M) ≥ 1. For instance, use the fact that E₂(M) ≥ 1 forces many characters ξ with φ(ξ)φ(Mᵀξ) = Ω(1), and hence an approximately invariant subspace.
- **D8-5(1).**
  - The gap is real but harmless at n = 28, where the run was exhaustive.
  - For general m, the generators with f⁷ | g need witnesses such as f(x⁷)·h(x).
  - A clean sufficient repair: if f has a ternary multiple of degree < m, multiply by x-shifts.

## 5. Door 6

### 5.1 D6-1 and D6-2

- **D6-1** is correct and trivial.
- **D6-2 is correct.** Its proof uses only entrywise nonnegativity and the constant row sums of the Lovász primal. It is a good, clean barrier: conditioning on o((7/3)ⁿ) vertices cannot move the rate.

### 5.2 CS38-Submod-Wall (closes my #725 §8.1 request)

**Re-derivation.**
- (A2) gives V(X) ≤ K(S_{2m}) and V(Y) ≤ K(S₀).
- Step 1 gives the slice quotients ≥ h\*.
- Modularity plus monotonicity give ℓVX + ℓVY ≥ ℓV(I_odd) + ℓV(I_even).
- In the Artinian case (A3) is exact, because the projection Φ_I is block-diagonal on V(I).
- The sum (m + (m−1) + 2)h\* = (2m+1)h\* is correct.

**Verdict.** **VERIFIED** for fields, Artinian rings and finite vN algebras (for vN, use τ(left support) = τ(right support) to identify V/(V∧K) with the closure of Φ(V)).

**Precision for abstract lattices.** (A1) must state that the class of fitting objects is closed under restriction to induced subgraphs. Otherwise H_f^𝓛(H) is not the right comparison constant.

**Precision on the verification table.** It is vacuous (fix F6). Random fitting matrices have length ≈ |V|. A meaningful test would start from the optimal 𝔽₇ product fitting matrix of C₇ (rank 4 per letter) and perturb it.

### 5.3 CS38-D6-3: Gate G1 refuted, and the reframing (Lemma A38-2)

> **Lemma A38-2 (PROVED + probe-checked).** On C_q^{⊠n}, the Gibbs-flat ansatz y(S) = (λr₁ⁿ)^{|S|}Π_{pairs}(1−η^{⊗n}(a−b)) violates the degree-(m+1) SA inequality x_T(1−x₀) ≥ 0 for some independent T with |T| = m whenever m > α_q n + O(1). The constants are:
> - **α₇ = ln(1/r₁)/ln c\* = 1.41969.** Take T = {2e₁ + ε : ε ∈ {±1}^{n−1}} or the dossier's {±2e_j}.
> - **α₅ = ln √5 / ln(1.381966) = 2.48748.** Take T′ = {2e₁ + ε : ε ∈ {±1}^{n−1}}. This family has 2^{n−1} members.
>
> *Proof (C₅).*
> - Independence: every t ∈ T′ has coordinate 2 ∉ {0,±1}, so T′∪{0} contains no edges with 0. Two distinct members differ by a nonzero vector in {0,±2}^{n−1} (L∞ distance 2), so they are non-adjacent.
> - Each t has η^{⊗n}(t) = η(2)·Πη(±1) = η(2) = −0.381966, so c(t) = 1.381966.
> - Internal pair factors are 1 − (−0.381966)^k > 0, so y(T′) > 0.
> - The internal pairs cancel in the ratio y(T∪{0})/y(T) = λr₁ⁿΠc(t) = λ(0.447214)ⁿ(1.381966)^m. This exceeds 1 for m > 2.4875n, and 2^{n−1} ≥ 2.49n holds for n ≥ 5. Probe at n = 6, 8, 10: violation at m = 16, 21, 26, matching ⌈2.4875n⌉+1. ∎

**Consequences (fix F7).**
1. The claim "ZERO violation on C₅" is **false**. The dossier's own proof of part 3 asserts that every t with c(t) > 1 equals ±2e_j. That is wrong, because η(±1) = 1 lets any {0,±1} padding keep c(t) = c\*.
2. The ansatz dies at **linear degree on C₅, where ϑ = Θ is attained**. Killing the Gibbs-flat ansatz is therefore **not evidence of a gap**, by itself. It shows only that this ansatz is not a moment sequence. D1-1 already showed the same at degree 4 for both graphs.
3. The only C₇/C₅ difference is the constant, 1.42 versus 2.49. A real Door-6b programme must bound the *SA_{Θ(n)} value*, which means producing a dual certificate. The repair suggested in §2.4 of the dossier (orbit-averaged x_{u+T}(1−x_u) plus the global Lovász form) must be stress-tested on C₅^{⊠2m}, where the uniform distribution on translates of I₅^m is a genuine feasible point at every level. Any proposed proportional-degree certificate that cuts below √5ⁿ there is unsound.

## 6. Door 3, Door 5, Door 7

These are covered in §0. The substantive notes:
- **RIGID-343.** Jamming makes warm-start ILS from B₃₄₃ uninformative by design. The honest status is α(C₇⁵[H_{(1,1,2,2,3)}]) ∈ [343, 378], OPEN.
- **The aperiodic-window "no-go"** excludes only exact attainment by a single window.
- **D5-1** is precisely the (q/2)ⁿ clique cover by the 2ⁿ-cliques x + {0,1}ⁿ. Any cube-smear entropic dual is at best this cover.
- **D7** contains no upper-bound claims.

## 7. Fix List

| # | File | Fix |
|---|---|---|
| F1 | D1 l.29 | η₁(±3) = +0.246980 (0.356896 is G₁(±3)). Label step 5 of D1-1 as heuristic scaling. |
| F2 | D2 §1.1 | Replace the Atkinson–Lloyd proof with Lemma A38-1. Mark Door 2a "full ℂ" as **CLOSED** (every infinite field, every n). |
| F3 | D2 §3.1 | O_p^M ≤ O_p^fin only for M ⊇ ∪M_d. Mark part 3 as conditional sketch. Add AW*/normality hypotheses to D2-4(1). Drop or cite items 2–3. |
| F4 | D4 §1.1 | RD-1: identity [PROVED]; rounding consequence [NUMERIC], with the variance-growth caveat 1.3599ⁿ. |
| F5 | D4 §3, D8 §3 | P_mm-drift: add the random-MIS null (KL/d ≈ 0.016) and reinterpret. D8-1: "method closed", not "Θ_lin closed". D8-3(2): label as averaged/heuristic. D8-3(3): conditional. D8-5(1): restrict to g \| (x^m∓1)⁶. |
| F6 | D6 §3.3 | Submod-Wall numerics: replace random matrices with perturbed optimal ones. Add the restriction-closure clause to (A1). |
| F7 | D6 §2.3–2.4 | D6-3(3) refuted (Lemma A38-2). Retitle "breakthrough escape" to "linear-degree SA certificate of non-feasibility of Gibbs-flat (redundant with D1-1)". The Gate-G1 claim must be withdrawn. |
| F8 | D3 §4.2 | α(C₇⁵[H]) = 343 is "conjectural; local search uninformative from a jammed start". The window no-go applies to exact attainment only. |

## 8. Post-Stage-38 Honest Map: What Is Still Unsealed

**Sealed this stage. Each item gives what is sealed and its value.**
- **Rank, length and trace walls** ≥ 3.5ⁿ: rank-type, Artinian, vN, quasitrace (Submod-Wall, D2-4).
- **Class #1 contraction rank** ≥ minrk, via A38-1.
- **Vertex conditioning:** the rate stays at ϑ (D6-2).
- **Cube-smear entropic duals:** they reduce to the cover at q/2 (D5-1).
- **The naive Gibbs-flat ansatz** is dead at Las₂ (D1-1). By A38-2 this is uninformative about the rate.
- **Statistical-physics one-sided bounds** (D7).
- **Fixed-port growing-block recursions:** the rate is ≤ M^{1/d₀} (H6-PORT-SCALING).
- **Single-subspace cleaning** of [23,14]₇: ≤ 3.146.

**Open. These are where the corridor can still move.**
1. **Q1:** lim Las₂(C₇ⁿ)^{1/n} ∈ [3.239567, ϑ]. Per gen20 S62/S65(a), it is pinned to the e^{−0.0102n} low-weight block. This is the most concrete *upper-bound* frontier. Any certificate must be tested on C₅^{⊠2m} (lesson of A38-2).
2. **Θ_lin(C₇) ∈ [7^{3/5}, ϑ].** D8-3 reduces the converse to a two-regime problem: moment bound plus the clique number of Cay(𝔽₇^r, Z(M)). The next lemma to prove is the ω-bound in the regime E₂(M) ≥ 1 (§4).
3. **Spectral points outside Schatten, rank and modular valuations.** Every candidate this stage was modular or PSD and hit the walls. Non-modular, non-PSD functionals remain unexplored.
4. **Primal:** a new irreducible block at d₀ ≥ 8 with α ≥ 3.258841^{d₀} (12,722 at d = 8), or a recursion with exponentially many letters (D3). The value α(C₇⁵[H_{(1,1,2,2,3)}]) ∈ [343, 378] is open but cannot by itself help.

**Methodological rule this stage teaches.** Killing a specific pseudo-moment ansatz, or matching one to a "liquid" target, is not evidence about Θ. It counts only together with the same computation on C₅^{⊠2m} (Gate G1) and a size-matched random null (A38-3).
