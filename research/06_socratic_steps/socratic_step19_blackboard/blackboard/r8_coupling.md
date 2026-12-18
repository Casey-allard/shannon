# r8 — The coupling: one object behind Seat Γ's ghost and Seat Δ's door (lead, 2026-12-15)

## 0. Repo check (done first)

Queries run through `scripts/archive_search.py`:
- triple correlation and idempotence
- Schrijver triple and Lasserre level 2
- B7 seal and shadow dimension
- 2-D shadows
- tensorising theta-body faces
- dual exposed faces
- non-multiplicative faces
- Galois-conjugate coupling
- parity balance
- 3-point Fourier support
- the Lasserre limit

Hits used:

| Source | What it says | How it is used here |
|---|---|---|
| `stage26_theta_c7/dual/cycle4_theta_face/README.md` | **Exact theorem.** The optimal diagonal laws of ϑ(C₇^{⊠n}) have affine dimension 7ⁿ − 5ⁿ − 2n. Allowed frequencies are t with ≥ 2 nonzero coordinates and some coordinate in S = {±3}. One letter is rigid. | The core input of §1–2. |
| `stage20/cycle1/wedge_a_c1.md` | Lemma A1: a code's spectrum cannot sit on Ω ∪ {0}, because ϑᵈ ∉ ℚ. "Cubic idempotency is an identity with O(1) leakage." | A1 is the primal (Fourier) form of our Galois obstruction R7. |
| `c7_frontier_v2/seminar1/algebra_complexity_pos1.md` | 3-wave syzygy: on C₅ the optimal support is additively closed; on C₇ the class {±3} is not (3 + 3 ≡ −1, 3 − 1 = 2). | Used in §3. |
| `stage41/STAGE41_REPORT.md` (`A41-4`), handoff seal table, family 1 | Fixed-level Las₂ is "retired" because L∞⁺ ≥ 3.2721 > C23. ℓ₃/ϑ³ ≤ 0.9319 and ℓ₄/ϑ⁴ ≥ 0.9462. | §4. |
| `stage32` (Thm 32-3B.x), `stage35` (Thm 35-T1.1) | Translation-invariant 3-point Las₁.₅ and THETA+SA₃+CLQ+MET collapse to ϑ. | §4: what is and is not sealed. |
| `round7_galois.md` (Γ-1 … Γ-4), `round7_derivation.md` (Δ1 … Δ6) | Seat Γ's and Seat Δ's results. | Joined in §1. |

## 1. The two seat results are one phenomenon [synthesis; each input proved where cited]

- **Γ side.** The Γ-2 ghost is an optimal point of the C₇⊠C₇ program that passes every one-orbit test.
- **Δ side.** By Δ2, the Galois entropy J can fail Leibniz on G⊠H **only** through σ(L_{G⊠H}). Here L_{G⊠H} is the direction space of the product's optimal face.
- **Stage 26.** The product face is strictly larger than the product of the factor faces. For C₇ the factor face is a point, while C₇^{⊠n}'s face has dimension 7ⁿ − 5ⁿ − 2n. Every extra direction is a ≥ 2-body correlation between letters.

So **the coupling is the excess optimal face of a product**: directions of aff F_{G⊠H} not spanned by F_G ⊗ F_H.
- Γ's blindness theorem is the statement that one-orbit tests cannot see the excess face.
- Δ's door is the statement that a certificate must use the σ-conjugate of an excess face on both sides.

For vertex-transitive (proportional) graphs the excess face is harmless, because the uniform law lies in every Galois conjugate of it (R11, Δ4). The door opens only when two non-proportional (γ > 0) pieces create excess directions *and* those directions are Galois-twisted.

## 2. New lemma: the rational part of the C₇^{⊠n} face [PROVED]

Let V_n be the direction space of aff P_n, the optimal diagonal laws of ϑ(C₇^{⊠n}). By Stage 26,
V_n = span of the characters χ_t, for t ∈ Z*_n = {t : |supp t| ≥ 2 and some t_i ∈ {±3}}.

**Lemma C1.** The largest ℚ-rational subspace of V_n is
V_n^Gal = span{χ_t : t has at least one coordinate in each of the three distance classes {±1}, {±2}, {±3}}.
Its real dimension is 7ⁿ − 3·5ⁿ + 3·3ⁿ − 1: 0 for n ≤ 2, 48 for n = 3, 768 for n = 4 (all checked by enumeration).
In particular, **for n ≤ 2 the only rational point of aff P_n is the uniform law**, even though P₂ has dimension 20.

*Proof.*
1. V_n is cut out by the equations p̂(t) = 0 for t ∉ Z*_n ∪ {0}. Each has coefficients in ℚ(ζ₇).
2. The automorphism σ_m (ζ ↦ ζ^m) sends the equation p̂(t) = 0 to p̂(mt) = 0. So σ_m V_n = span{χ_t : t ∈ mZ*_n}.
3. A subspace is defined over ℚ iff it is fixed by every σ_m. Hence the largest rational subspace is ∩_m σ_m V_n = span{χ_t : t ∈ ∩_m mZ*_n}.
4. Multiplication by m ∈ (ℤ/7)^× permutes the classes {±1}, {±2}, {±3} transitively; mS runs over all three. So t ∈ ∩_m mZ*_n iff t has a coordinate in every class.
5. The count is inclusion–exclusion over the classes t avoids: each avoided class leaves 5 values per coordinate, two leave 3, all three leave 1. ∎

**Meaning (corrected 2026-12-15, the same day).** Lemma C1 constrains only rational points *inside* aff P_n: such a point differs from uniform only along V^Gal. Codes are never inside aff P_n (Stage 20, Lemma A1), and their own Fourier data are unrestricted by C1. My first version said "the face is invisible to rational objects except along V^Gal". That overclaimed. What survives:
- for n ≤ 2 every excess face direction is irrational;
- the smallest rational excess direction is 3-body, with one letter from each distance class.

## 3. Where idempotence meets the rational part [HEURISTIC, pointing to a precise target]

- The {0,1} identity Ŝ∗Ŝ = 7ⁿŜ is the only known code constraint that moves Fourier mass *between* classes.
- Two {±3} modes add to {±1} (3 + 3 ≡ −1). A {±3} mode and a {±1} mode give a {±2} mode (3 − 1 = 2).
- So idempotence takes mass, which Delsarte forces onto the {±3} shell Ω, and pushes it toward the all-three-class frequencies. Those are exactly the rational directions V^Gal of the face.
- On C₅ the optimal support is additively closed and there is one class, so nothing is forced. That is consistent with Θ(C₅) = √5.

**Target T-r8 (precise):** an inequality for {0,1} sets that bounds the V^Gal-component of a code's normalised law in terms of its Ω-shell mass, *multiplicatively in n*. Lemma A1 is the qualitative (zero-versus-nonzero) shadow of such an inequality. A quantitative, tensor-stable version would separate C₇ from C₅ and C₉: on C₅ there is a single class, and C₉ is silent.

## 4. A mis-filed seal, for the goal of deciding Θ against ϑ [VERIFIED from repo text]

- Stage 41 "quantitatively retired" fixed-level Las₂ because L∞⁺ ≥ 3.2721 > C23. So it can never certify Θ < 3.2721.
- That retirement is relative to *bound-tightening*. For **deciding** Θ against ϑ, L∞ < ϑ would suffice, because Θ ≤ L∞ ≤ ϑ (Las₂ is supermultiplicative, so ℓ_n ≤ L∞ⁿ).
- Las₂ is the canonical relaxation containing exactly the 3-point coupling that Γ-4 and Lemma C1 require.
- **The repo proves collapse to ϑ only for weaker 3-point families**: translation-invariant Las₁.₅ and THETA+SA₃+CLQ+MET (Stages 32 and 35). For full Las₂ it has only the lower estimate 3.2721.
- Whether L∞(Las₂) < ϑ is therefore **open, and it is a genuine Branch-B question**. No computation of ℓ_n decides it: it is a limit. It needs a theorem of one of two kinds:
  - a Las₂ ghost built from excess-face directions with e^{o(n)} loss, which would prove L∞ = ϑ and seal the coupling at constant degree;
  - or a tensor-stable defect on V^Gal, which would prove L∞ < ϑ and hence Θ(C₇) < ϑ(C₇).

## 5. Next

- **Branch B.** Attack T-r8 on V^Gal at n = 3, where V^Gal has dimension 48 and its frequencies are the signed permutations of one letter from each class. Ask whether idempotence plus Delsarte forces a per-block defect that survives tensoring.
- **Ghost side.** Try to build the Las₂ ghost from V^Gal-free excess directions. Lemma C1 says for n ≤ 2 every excess direction is irrational, so such a ghost has no rational shadow.

## 6. Attack results (lead, 2026-12-15)

### 6.1 T-r8, in its Fourier-shell form [KILLED; precise failed assumption]

- **The exact Delsarte identity.** For a code I of C₇^{⊠n} with |I| = M,
  Σ_{t∈R} Λ_t |ĝ(t)|² / (7ⁿM) = 1 − M/ϑⁿ.
- **The consequence.** A code with M = ϑⁿe^{−o(n)} only needs the left side to be 1 − e^{−o(n)}. So at exponential scale, Delsarte saturation imposes **no** structure on how a code's Fourier mass splits between the shells (R, Ω, V^Gal).
- **The data agree.** In Stage 20, the KL distance of codes to the face *grows* from 0.25 to 0.72 for d = 1..5, while M/ϑᵈ stays bounded. Stage 20's Face-Mass Lemma A3 shows that face proximity certifies only largeness.
- **Failed assumption:** "a code's shell or face components scale multiplicatively with n". They do not. The relevant prior seals are Family 3 (dilution at brick volume) and Stage 20's retirement of S20-UB1.
- **What could survive** is only a functional that is itself multiplicative: a spectral-point-type object, such as Δ's Galois entropies J and J′. Idempotence enters through gadgets, not through Fourier shells.

### 6.2 The Lasserre-2 limit L∞ [OPEN; new structural observation; conjecture; concrete routes]

**Repo status.** This is Stage 38 Door 1, question Q1, open in [3.2721, ϑ]. The lower end comes from Stage 41's A41-4.

| n | Las₂(C₇^{⊠n}) | ℓ_n^{1/n}/ϑ |
|---|---|---|
| 2 | 10.0167 | 0.9539 |
| 3 | ≤ 34.375 | ≤ 0.980 |
| 4 | ∈ [114.63, 116.38] | ∈ [0.986, 0.990] |

The per-letter ratio is rising toward 1. Every explicit ghost so far fails:
- Gibbs-flat (Theorem D1-1): its V-diagram blows up at level 2 on every odd cycle;
- the 4-star repair: its rate peaks at 2.978 on C₇ and then falls.

On C₅ there is no question: Las₂(C₅²) = 5 = α, so L∞(C₅) = √5.

**New observation O-Las (Galois-blindness) [PROVED as stated].**
- Las₂ is a real SDP, and its optimal pseudo-moments may be irrational. For n ≤ 2 every excess face direction of C₇^{⊠n} is irrational (Lemma C1), and Las₂ is free to use them.
- No step of the Galois obstruction (R7, R8, R8′, C1) applies to Las₂. Each of those steps uses rationality or integrality of the certificate or the code, and Las₂ imposes neither.
- **So Las₂ cannot see the one mechanism this program has proved separates C₇ from the closable cases C₃, C₅ and C₉.**

**Conjecture Las-ϑ.** L∞(Las₂)(C₇) = ϑ(C₇).
- Evidence: Galois-blindness, the rising ratio in the table, and Stage 23's one-vertex collapse 1 + ϑ′(C₇ⁿ∖N[0]) ≥ (1 − O((3/7)ⁿ))ϑⁿ.
- If true, constant-degree moment methods cannot decide Θ(C₇). Any proof of Θ < ϑ must then use **integrality or rationality**: exactly the Galois route of R7–R12, Δ's J and J′, and Γ's parity balance.

**Route to prove Las-ϑ.** Build a level-2 pseudo-moment from **two-vertex conditioning**, extending Stage 23's one-vertex theorem.
- Set y({u,v,w,z}) through Lovász-optimal solutions of the graphs conditioned on u and v.
- The required estimate is that two-vertex conditioning loses only e^{−Ω(n)} relative mass, as one-vertex conditioning does (O((3/7)ⁿ)).
- Gibbs-flat failed because it is a *product* ansatz. Conditioning ghosts are not products.

**Route to refute Las-ϑ.** Use the symmetry-reduced Las₂.
- Under translations, sign flips and coordinate permutations it has poly(n) blocks of poly(n) size, with entries that are exponential sums over column types.
- L∞ is then a tropical PSD problem. This is the C₇ analogue of the asymptotics of Schrijver's SDP bound for binary codes, which to my knowledge is an open problem in coding theory.

### 6.3 What changed in the plan

1. T-r8 (Fourier shells) is dropped.
2. Las-ϑ is the decisive question for the *method*:
   - if it is proved, constant-degree relaxations are out for good, and Θ < ϑ must come from integrality (the Galois/gadget programme);
   - if it is refuted, Θ < ϑ follows at once.
3. Next step, by reasoning: the two-vertex conditioning ghost.

## 7. Building the Lasserre-2 ghost (lead, 2026-12-15)

### 7.1 Two structural lemmas [PROVED; probably standard]

- **Lemma G1 (cohomomorphism monotonicity).** If H ≤ G in the cohomomorphism preorder, then Las_k(H) ≤ Las_k(G).
  - *Proof.* Push a degree-2k pseudo-expectation forward by x^G_t = Σ_{s∈f⁻¹(t)} x^H_s.
    - Two distinct vertices in one fiber must be adjacent in H, so x^G_t² = x^G_t.
    - If t ~ t′ in G, every preimage pair is adjacent in H, so x^G_t x^G_{t′} = 0.
    - The substitution is linear, so degrees, squares and the value are preserved. ∎
- **Lemma G2 (the exact class).** The class 𝒞 = {H : Las₂(H) = ϑ(H)} is closed under ⊠ and ⊔.
  - *Proof.* Use supermultiplicativity (Step 8 / Stage 38, Thm D1-3), superadditivity, multiplicativity of ϑ, and Las₂ ≤ ϑ. ∎
  - C₅² ∈ 𝒞. C₇ ∉ 𝒞.

### 7.2 The substitution (blow-up) ghost collapses to the product [PROVED; kill with exact reason]

**Attempt.** Build y on the lexicographic product H[K] by
y(S) = y^H(fibres of S) · Π_fibres ψ(contents),
with ψ "inflated" by 1/(1−κ) on nonempty contents. Here H[K] ⊇ K⊠H as graphs, so Las₂(K⊠H) ≥ Las₂(H[K]).

**Analysis.**
- After a Schur complement at ∅, the single-fibre rows give
  Cov_y ⊗ bbᵀ + diag(y) ⊗ (Ψ − bbᵀ), where b is ψ's first-moment vector.
- With ψ = ψ′/(1−κ), this is PSD iff the **inflated** H-solution ỹ = y/(1−κ) is itself level-1 feasible: an exact identity. The multi-fibre rows likewise need ỹ to be Las₂-feasible.

**Conclusion.** Inflation buys nothing. The construction gives exactly Las₂(H)·Las₂(K).
- **Failed assumption:** that a weak ∅-coupling in a large H could relax the per-fibre Lasserre condition. It cannot: the variance floor it needs costs exactly the inflation factor.
- **Consequence:** any Lasserre-2 surplus over the product must use the strong product's **cross-adjacent non-edges** ((i,h),(j,h′) with h ~ h′ and i, j at distance ≥ 2). That is precisely Stage 26's excess optimal face.

### 7.3 Base case and Conjecture M [VERIFIED data; CONJECTURE]

**New check.** `verify/v_r8_las2_c7.py` gives **Las₂(C₇) = 3.000000**, signed and nonnegative, with both CLARABEL and SCS.

**Conjecture M (ghost induction).** Las₂(C₇^{⊠(n+1)}) ≥ ϑ(C₇)·Las₂(C₇^{⊠n}) for all n ≥ 1.

**Every available step satisfies it (signed Las₂).**

| Step | Ratio | Source |
|---|---|---|
| 1 → 2 | 10.0167 / 3 = 3.339 ≥ ϑ = 3.3177 | this check; Stage 38 |
| 2 → 3 | ≥ 34.10 / 10.0167 = 3.404 | Stage 23 |
| 3 → 4 | ≥ 114.955 / 34.375 = 3.344 | Stage 41. The n = 4 lower bound is conditional on A41-1 (off-block leakage) |

So ℓ_n/ϑⁿ = 0.904, 0.910, ≥ 0.934, ≥ 0.949 is **non-decreasing** on all data.

**M ⇒ Las-ϑ.** M gives ℓ_n ≥ 3ϑ^{n−1}, so L∞ = ϑ.

**What a proof of M must do (7.2).**
- Build y on C₇⊠H from y^H, with H = C₇^{⊠n}, putting the C₇ coordinate's *Lovász* (level-1) structure on cross-adjacent non-edges.
- The single-letter level-2 defect (Las₂(C₇) = 3 < ϑ) has to be absorbed by H.
- Las₂ is Galois-blind (§6.2), so nothing in R7–R12 blocks this.

**Plan consequence.**
- If M is proved, constant-degree relaxations are out for good, and Θ < ϑ (if true) needs integrality: the Galois/gadget programme.
- One cheap check would test M directly at the 4 → 5 step, but symmetry-reduced Las₂(C₇^{⊠5}) is a large computation. Per the compute rule, I will propose it only if the proof attempt stalls.

### 7.4 Scoping the 4 → 5 check of Conjecture M (lead, 2026-12-15) [SCOPED from Stage 41 records; NOT RUN]

**Repo check.** Stage 41 Move 1 has the only full Las₂(C₇^{⊠n}) engine: `stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_c7_fft_wedderburn_engine.py` (midpoint-FFT, B_n-orbit compression, Stab(±k) Wedderburn blocks, ADMM, certified primal and dual).

**How it grew (Stage 41 table, `M1_LAS2_G27_AND_C7_DECISION.md`):**

| n | Vertices | Orbit variables | Blocks (max dim) |
|---|---|---|---|
| 2 | 49 | 237 | 19 (21) |
| 3 | 343 | 22,671 | 60 (159) |
| 4 | 2,401 | 1,278,732 | 183 (661) |

- Variables grew ×96, then ×56. The n = 4 solve took **9,712 s (2.7 h)** (`m1_wp1_3_c7_pow4_results.json`, `elapsed_sec`).
- The engine is hard-wired to n ≤ 4: its symmetric-group irreps stop at S₄ (`SK_IRREPS`, k = 1..4). n = 5 needs S₅ irreps and a 5-D FFT tensor.

**Estimate for n = 5** (extrapolation, not measured): about 50–70 million orbit variables, about 500 blocks with max dimension about 2,500–3,000. Per-iteration cost is roughly 50–200× that of n = 4. That is **about 6–22 days** of ADMM, after the engine is extended.

**What it could decide.** ϑ⁵ = 401.95. The n = 4 value is itself only known to an interval: signed [114.955, 116.706].
- To *confirm* the step: a certified lower bound ℓ₅ ≥ ϑ·116.706 = 387.2 (ℓ₅/ϑ⁵ ≥ 0.963).
- To *refute* the step: a certified upper bound ℓ₅ < ϑ·114.955 = 381.4 (ℓ₅/ϑ⁵ < 0.949).
- Anything in between is **inconclusive**, unless the n = 4 interval is tightened first.
- Either clean outcome leaves L∞ open: M is sufficient for L∞ = ϑ, not necessary, and one more step is one more data point.

**Cheaper check that feeds the proof.** Solve Las₂(C₇²) and Las₂(C₇³) *restricted to lifts*: y built from the optimal y on the smaller power, with freedom only on the cross-adjacent non-edges (§7.2).
- If the restricted optimum still reaches ϑ·ℓ_n, the lift has the shape a proof of M needs, and the solution shows what that lift is.
- If it falls short, M cannot be proved by lifting, and the proof plan changes.
- Size: 49 and 343 vertices; the n = 3 case used 22,671 variables and solved in well under a minute in Stage 41.

### 7.5 Lift check on C₇² (lead, 2026-12-15) [NUMERICAL, SCS only; controls reproduce known values]

**Scripts.** `verify/v_r8_lift_c7sq.py` and `verify/v_r8_lift_c7sq_diag.py`. Translation-Fourier block form (25 blocks, 1,531 orbit variables).

**Solver caveat.** Clarabel could not be used (factorisation fill-in), so there is no second solver. SCS is accurate here to about 0.004: it returns 10.0128 for the unrestricted control, against Stage 38's 10.016679. The same script on C₅² returns 5, 4, 5 as expected.

| Variant | C₇² value | Meaning |
|---|---|---|
| A — unrestricted | 10.0128 | control (true 10.0167) |
| B — zero on adjacent-fibre pairs (lexicographic product) | 9.0000 | equals Las₂(C₇)² = 9; supports §7.2 as an equality |
| C — lift of the C₇ optimum | 9.0198 | far below ϑ·3 = 9.953 |

Variant C fixes y^H to the uniform mixture of the 7 maximum independent sets of C₇ and requires the fibre-count moments on independent fibre sets to be λ_{|T|}·y^H(T). It was not tested with other optimal y^H.

**Diagnostic: what the unrestricted optimum does instead.** With z_h the number of chosen points in fibre h:
- E[z] = 1.4304; within one fibre E[z(z−1)] = 0.8648.
- E[z₀z_d]/E[z]² = 0.908, 1.052, 0.979 for fibre distance d = 1, 2, 3.

So the fibres are **nearly uncorrelated**, and adjacent fibres are occupied together almost as often as independence would give. The optimum is nothing like "an independent set of fibres, each filled". In a lift from C₇ the distance-1 ratio would be 0.

**Conclusions.**
1. [KILLED] Proving Conjecture M by lifting the level-2 optimum of the smaller power in fibre form. Failed assumption: that the product optimum keeps the smaller optimum as its fibre marginal. It does not; its fibre marginal is close to flat.
2. Conjecture M itself is untouched: it is a statement about values, and all known values satisfy it.
3. The surplus over the product (9 → 10.01) is carried entirely by cross-adjacent non-edges (variant B), in agreement with §7.2 and Stage 26's excess face.
4. **New lead.** The near-flat fibre statistics say the right ansatz is a *flat* one corrected only locally. Stage 38's Gibbs-flat family is flat but fails at level 2 through its V-diagram (Thm D1-1); its 4-star repair works on C₅ and stalls on C₇. The measured ratios 0.908 / 1.052 / 0.979 are the target numbers such a corrected flat ansatz has to reproduce at n = 2.

### 7.6 Correction to §7.5 item 4, and where the ghost really starts (lead, 2026-12-15) [VERIFIED by exact enumeration]

**Check.** `verify/v_r8_c7sq_code_stats.py` enumerates all maximum independent sets of C₇⊠C₇: there are **980**, each of size 10. Their uniform mixture has

| Statistic | 980 real codes (exact) | Las₂ optimum (§7.5, SCS) |
|---|---|---|
| E[z] | 1.428571 | 1.4304 |
| E[z(z−1)] within a fibre | 0.857143 | 0.8648 |
| ratio at fibre distance 1 | 0.910 | 0.908 |
| ratio at fibre distance 2 | 1.050 | 1.052 |
| ratio at fibre distance 3 | 0.980 | 0.979 |

**Correction.** The n = 2 Las₂ optimum is, to within its 0.17% surplus, the uniform mixture of the real 10-point codes. The "near-flat fibre statistics" of §7.5 are just the statistics of real codes. §7.5 item 4 ("new lead: a corrected flat ansatz reproducing these ratios at n = 2") is **withdrawn**: there is essentially no ghost at n = 2 to model. §7.5 items 1–3 stand.

**Repo cross-check.** `c7_new_math/cycle26` records Las₃(C₇²) = 10.0 exactly and Las₂⁺(C₇²) = 10.0086, consistent with this.

**Where the pseudo part actually lives.**

| n | α(C₇ⁿ) | Las₂ | Surplus Las₂ − α |
|---|---|---|---|
| 1 | 3 | 3.0000 | 0 |
| 2 | 10 | 10.0167 | 0.017 |
| 3 | 33 | [34.10, 34.375] | 1.10 – 1.375 |
| 4 | [108, 112] | [114.63, 116.71] | ≥ 2.6 |

**Consequences for Conjecture M.**
- Step 1 → 2 holds because of *real codes alone*: α(C₇²) = 10 > 3ϑ = 9.953. It is no evidence about ghosts.
- Step 2 → 3 is the first that needs a pseudo part: ϑ·10.0167 = 33.23 > 33 = α(C₇³), and Las₂(C₇³) ≥ 34.10 supplies it.
- So the evidence for M that bears on the ghost is two steps (2 → 3, and 3 → 4 conditionally), not three.

**Restated target.** The object to understand is the **n = 3 optimum minus its real-code part**: how much of the Las₂(C₇³) solution is a mixture of 33-point codes, and what the remaining ≥ 1.10 looks like. Stage 23 holds certified n = 3 solutions (`WD-2_3_Las2_C73_C74_npz_certs`).

### 7.7 The n = 3 optimum against all 33-point codes (lead, 2026-12-15) [NUMERICAL; identity-checked]

**Logic first.** An optimum with value above 33 cannot contain a 33-code component in the convex sense: removing it would leave a feasible point above the optimum. So "splitting" means comparing statistics.

**Inputs (both from the repo).**
- Codes: `search/upper/c7_cube_33_orbits.txt`, the complete classification. 1,016 orbits, 16,672,544 codes; every one re-checked independent by the script.
- Las₂: Stage 41's engine at n = 3 (read-only import), 1,200 ADMM iterations, residuals about 1e-5. Values 34.0375 (nonnegative) and 34.1236 (signed).
- Scripts: `verify/v_r8_n3_pair_stats.py`, `verify/v_r8_n3_spectrum.py`.
- Sanity: the Delsarte identity Λ_R-energy/(343·N) = 1 − N/ϑ³ holds on both sides (0.09632 for codes; 0.06554 vs 0.06555 for Las₂).

**Finding 1 — the optimum behaves like a set of fixed size 34.12.** E[N(N−1)] = 1130.31 and E[N]·(E[N]−1) = 1130.30, so the pseudo-variance of the size is zero to four digits.

**Finding 2 — pair differences (a(D) = expected number of x with x and x+D both chosen; signed Las₂ ÷ codes).** A uniform rescaling would give 1.070 everywhere. Instead:

| Depleted | Ratio | Enhanced | Ratio |
|---|---|---|---|
| (0,0,3) | 0.50 | (2,2,2) | 1.25 |
| (0,2,2) | 0.74 | (0,1,2) | 1.17 |
| (0,0,2) | 0.83 | (0,2,3) | 1.14 |
| (1,2,2) | 0.86 | (1,1,2) | 1.13 |
| (3,3,3) | 0.92 | (0,3,3) | 1.12 |
| (1,3,3) | 0.96 | (2,3,3) | 1.12 |

The single-axis differences (0,0,2) and (0,0,3) are both depleted.

**Finding 3 — spectrum by frequency class (share of total Fourier mass).**

| Class | Codes | Las₂ signed |
|---|---|---|
| zero frequency | 9.62% | 9.95% |
| R: no ±3 coordinate (must vanish on the ϑ-face) | 6.12% | 4.88% |
| a single ±3, other coordinates 0 (must vanish on the face) | 0.73% | 0.40% |
| face, irrational directions | 70.43% | 69.50% |
| V^Gal: one coordinate in each class (Lemma C1) | 13.11% | 15.28% |

By frequency type, Las₂ ÷ codes:
- exactly one ±3 with the other two nonzero: (1,1,3) 1.14, (1,2,3) 1.21, (2,2,3) 1.27;
- two ±3: (0,3,3) 0.60, (1,3,3) 0.59, (2,3,3) 0.85;
- three ±3: 0.93;
- no ±3: all between 0.32 and 1.02.

**Cross-links (suggestive, not proved).**
- **Stage 38, Thm D1-1.** There the binding level-2 direction sits at frequency (0,…,0,3) on the weight-1 difference (0,…,0,2). Here the single-±3 frequency is cut to 0.56 and the weight-1 differences are the most depleted. Same place.
- **Γ-3 (parity balance).** Γ-3's signed sum distinguishes frequencies by the parity of the number of ±3 coordinates. Mass here moves *from* two-±3 frequencies *to* one-±3 frequencies.
- **Lemma C1.** V^Gal has the largest relative gain of any class (+16.5%). But the single biggest gainer, (2,2,3), is not in V^Gal, so C1 does not explain the shift on its own.
- **Stage 26.** Mass leaves exactly the two classes that must vanish on the ϑ-face (R and single-±3). That is the Delsarte identity restated, so it is not independent evidence.

**Status.** These are measurements of one optimum at n = 3. Nothing here proves or refutes Conjecture M or Las-ϑ.

### 7.8 Corrections from round 8's red team (Seat ω), checked by the lead (2026-12-15)

**1. Conjecture M is not a general law [VERIFIED against Stage 41's ledger].** On G₂₇, where Θ ≤ 7 < 9 = ϑ is known (Haemers), the analogous step ratio ℓ_{n+1}/(ϑ·ℓ_n) is below 1 at every measured step.

| Step | C₇: ℓ_{n+1}/(ϑ·ℓ_n) | G₂₇: ℓ_{n+1}/(9·ℓ_n) |
|---|---|---|
| 1 → 2 | 1.006 | 0.789 |
| 2 → 3 | ≥ 1.025 | 0.940 |
| 3 → 4 | ≥ 1.016 (conditional on A41-1) | ≤ 0.982 |

G₂₇ values (signed Las₂, `M1_LAS2_G27_AND_C7_DECISION.md`): 6; [42.607, 42.622]; [360.746, 360.995]; [2855.21, 3189.64].
- So ℓ_n/ϑⁿ **falls** on G₂₇ (0.667, 0.526, 0.495, ≤ 0.486) and **rises** on C₇ (0.904, 0.910, ≥ 0.933, ≥ 0.949).
- This is the first statistic in this programme on which C₇ and the known-strict control G₂₇ move in opposite directions. It is a measurement on four sizes, not a proof of anything.
- Caution: the G₂₇ ratios are themselves climbing toward 1 (0.789, 0.940, ≤ 0.982), so the contrast may not persist.

**2. The working thesis needs every fixed level.** "Las-ϑ ⇒ no constant-degree relaxation decides Θ(C₇)" is only justified if L∞(Las_k) = ϑ for *every* fixed k. Level 2 alone does not give it: Las₃(C₇²) = 10 exactly, below Las₂(C₇²) = 10.0167. §6.2 and §6.3 are corrected accordingly.

**3. Seat Δ's "Gmix is a door gadget" is withdrawn** (ω, re-derived from Seat β's Lemma β1). The coupling direction of Gmix² is not in the optimal face; round 7's span of 7.2e-3 was a solver artefact. A door gadget needs an invariant dual block of corank ≥ 2, and Gmix has corank 1. The lead has not re-derived this.

**4. Localisation (ω-1 with α-2).** Rank-type functionals are Galois-symmetric; positivity-type functionals sit at one real place; the prime above 7 cannot tell ϑ's three conjugates apart. What is left is a functional coupling the two positive real places asymmetrically: the F_c / J / J′ / parity-balance family.

### 7.9 Seat γ's clique sandwich, re-derived by the lead; correction to §7.8 item 1 (2026-12-15)

**Lemma γ-6 [PROVED; lead re-derivation].** Las_k(G)·Las_k(H) ≤ Las_k(G⊠H) ≤ χ̄_f(H)·Las_k(G).
- *Upper bound.* For a clique C of H, projection G⊠C → G is a cohomomorphism, so Las_k(G⊠C) ≤ Las_k(G) (Lemma G1). A feasible y on G⊠H restricts to a feasible point on each induced G⊠C. With a fractional clique cover Σ_C w_C·1_C ≥ 1 of H:
  Σ_v y_v ≤ Σ_C w_C Σ_{v∈G×C} y_v ≤ χ̄_f(H)·Las_k(G). ∎
- G₂₇ is vertex-transitive with clique number 3, so χ̄_f = 27/3 = 9 = ϑ(G₂₇). Hence ℓ_{n+1} ≤ ϑ·ℓ_n there **always**.
- C₇ has χ̄_f = 3.5 > ϑ, so a step ratio up to 3.5/ϑ = 1.055 is allowed.

**Correction to §7.8 item 1.** I called the opposite movement of C₇ and G₂₇ "the first statistic on which C₇ and the known-strict control move in opposite directions". It is forced by χ̄_f(G₂₇) = ϑ(G₂₇) and has nothing to do with Galois structure or with Θ < ϑ. It carries no evidence about C₇.

**Also from Seat γ (not re-derived by the lead).**
- Conjecture M's analogue is false on C₅ at step 2 → 3 (ratio 0.9425, Stage 39 T1-4). M for C₇ itself is untouched, but it now has no support from any other graph.
- γ-4 (rigidity): if Las₂(C₇ⁿ) = ϑⁿ for some n, the pair spectrum vanishes on R and on the pure-axis ±3 frequencies. γ-4′: no product-type or flat-type pair function can be the 2-point function of an exact ghost for n ≥ 2. This explains the failures of the flat ghost, X_Lov^{⊗n}, and the frozen-prefix attempts in gen20 and Stage 39.
- P1: the flat Lovász ghost is a mixture of parity involutions; this is Γ-3's parity on the primal side. It separates q ≤ 7 from q ≥ 9, not C₇ from the silent cycles.
- Question FE: if Las₂(C₇ⁿ) = ϑⁿ for a single n, then L∞ = ϑ (Lemma G2). Open.
- Conjecture B: sup_n ϑⁿ/Las₂(Gⁿ) < ∞ for vertex-transitive G. Open.

## 8. Round 8 synthesis (lead, 2026-12-15)

Reports: `round8_arith.md` (α), `round8_pairs.md` (β), `round8_parity.md` (γ), `round8_outside.md` (ω). Board: `round8_shared.md`.

**No mechanism was found.** The corridor is unchanged. What the round did is close three families, open one exact object, and correct four earlier statements.

### 8.1 Closed, each with its failed assumption
- **Arithmetic at the prime above 7** (α; ω checked the wall step). Valuations of code data are not monotone under deleting a codeword. The first 𝔭-adic digit is the same for C₅, C₇ and C₉. Non-integral p-adic rank bounds hit Stage 38's submodular wall.
- **Rank-type functionals** (ω-1). They are Galois-symmetric: at the prime above p every basic Lovász LP solution has the same size, so ϑ's conjugates cannot be told apart.
- **Eight outside mechanisms** (ω): magic functions, Haemers, slice rank, support functionals, quantum capacities, rounding constants, restriction, fusion categories.
- **Constant-order conditioning ghosts** (γ-2): all conditioning bounds collapse; two-vertex conditioning is level 3.
- **Product-type and flat-type exact ghosts** (γ-4′).

### 8.2 The one constructive result: the gadget G₉ (β)
- G₉ = C₇ with vertex 0 replaced by a path 0–u–v, both ends joined to 1 and 6 (9 vertices, 11 edges).
- **Lead check [VERIFIED, two solvers]:** ϑ(G₉) = 4.31766721 = 1 + ϑ(C₇), and α(G₉) = 4 (`verify/v_r8_g9_theta.py`).
- β reports (not re-derived by the lead): optimal data in ℚ(ϑ₇); admissible under ϑ₇ ↦ 1.2741; Galois gap γ = 0.0751; **J fails the product rule on G₉⊠G₉** (29.3232 from an explicit solver-free feasible pair, against the Leibniz value 29.3287).
- So Seat Δ's right-hand door is real: J is not a derivation on ℕ[C₇, G₉].
- β also reports J′ is exactly Leibniz on G₉² (Theorem β6, under hypothesis (H×)).

### 8.3 Where the Θ = ϑ side now stands
- **(H×):** the product of the factors' optimal Lovász duals is strictly complementary for the product graph.
- Under (H×), −J′/τ* is a monotone ϑ-derivation with value −ϑ on C₇, so **no first-order certificate of Θ = ϑ exists**, exact or as a limit (β6 with Δ1). Stage 26 proves (H×) on ℕ[C₇].
- **The residual door, exactly:** a left-hand monomial whose product has an optimal Lovász dual that is *not* a product of the factors' duals.
- **Conjecture β-H:** (H×) never fails when ϑ of the product is irrational. C₅² is the model failure: ϑ = 5 is rational, and its face is the affine hull of the 10 perfect codes.
- If β-H holds, no limit of ϑ-tight relations proves Θ(C₇) = ϑ(C₇). That would not decide Θ(C₇); it would say a proof of equality cannot be first-order.

### 8.4 Where the Θ < ϑ side now stands
- What is left is a functional coupling ϑ's two positive real places asymmetrically (α, ω): the F_c / J / J′ / parity-balance family.
- Parity is not the Galois obstruction: it separates cycle length ≤ 7 from ≥ 9 (γ, ω).
- L∞(Las₂) stays open. Conjecture M has no support outside C₇ (false on C₅, impossible on G₂₇ by the clique sandwich).

### 8.5 Corrections made this round
1. §7.8 item 1: the C₇/G₂₇ contrast is forced by χ̄_f(G₂₇) = ϑ (§7.9).
2. §6.2–6.3: "Las-ϑ ⇒ constant degree cannot decide" needs every fixed level.
3. Round 7: Seat Δ's "Gmix is a door gadget" is withdrawn (solver artefact).
4. Stage 38 D1 §2.1 erratum noted by γ: η₁(±3) = 0.24698, not 0.356896 (theorem unaffected). Stage 38 is read-only; the erratum is recorded here only.

### 8.6 Sharpest next question
(H×) is now the hinge of the Θ = ϑ side, and C₅² shows exactly how it fails: a rational ϑ and a face spanned by perfect codes. The question is whether (H×) can fail for a product of C₇-field gadgets, and whether the Galois obstruction R7–R8′ forbids it.
