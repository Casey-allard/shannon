# Round 6 — Seat A report: existence and limit objects (Branch A, Θ(C₇) = ϑ(C₇))

Seat A, 2026-12-15. Working directory: `research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/`.

Tags used:
- `[PROVED]` — complete proof given here.
- `[VERIFIED]` — numerical, checked by two independent methods.
- `[PRIOR ART]` — repo result that I re-derived or checked.
- `[KILLED]` — route closed, with the precise failed assumption stated.
- `[HEURISTIC]` — argument or evidence, not a proof.

No lower-bound engineering was done. Every computation is calibration or evidence.

---

## Plain-language summary

**1. Duality says little about what near-ϑ codes look like.**
Complementary slackness with the optimal Lovász certificate tells us essentially nothing about a code family whose rate tends to ϑ. The reason is that rate → ϑ only needs |C| = ϑⁿe^{−o(n)}, and at that scale the certificate is slack by a factor 1 − e^{−o(n)}.

What *can* be proved comes from the whole family of weighted-ϑ certificates (a "block-Marton" inequality). It gives two laws.
- **Uniform coordinates.** Almost every coordinate of a near-ϑ code must be nearly uniformly distributed over Z₇.
- **Pair-type window.** Take a typical pair of codewords. The fractions of coordinates where they differ by 0, ±1, ±2, ±3 must lie in an explicit window. In particular, at least 2.83% of coordinates must be *adjacent* (differ by ±1).
  - The product LP optimum puts zero mass on adjacent coordinates, so it is not a realisable code profile.

Beyond these, the ϑ-optimal face of C₇^{⊠2} is large (132-dimensional affine hull). So ϑ-duality forces **no** 2-wise uniformity.
- The face even contains points vanishing on 7 of the 49 vertices. Hence C₇^{⊠2} has a 42-vertex induced subgraph with the same ϑ.
- The Stage 27/29 Branch-A "laws" sort into three groups:
  - tautological: free-energy flatness; ϑ minimal on Δ(𝒢);
  - trivially true: aperiodicity;
  - true only for one specially thinned family whose existence Stage 26 proves: the 0.0548586 sign-information pin.

  None of them is a constraint on *every* near-ϑ family beyond the two laws above.

**2. The G₂₇ test.**
Every necessary law above holds in exactly the same form for G₂₇, where codes provably stop at 7 < 9 = ϑ. Moreover, the fractional ϑ-point itself satisfies all of these laws with zero slack. So no argument of the form "the statistics are consistent ⇒ codes exist" can be sound.

I tested candidate separators between C₇ and graphs with Θ < ϑ:
- symmetry — not a separator;
- umbrella/TH geometry — not a separator;
- ϑ = χ̄_f (true for G₂₇, false for C₇) — **not a separator**. J(9,3,1) has Θ ≤ 9 < ϑ = 147/13 < χ̄_f = 12;
- "ϑ captures most of the clique-cover gap" (Seat B's κ contrast) — **not a separator**. Higman–Sims has κ ≥ 0.766, above C₇'s 0.749.

The only proved separator is linear-algebraic: some field's (fractional) fitting rank is below ϑ. That is an *obstruction*. No known existence technique can take "no such obstruction exists" as input.

My honest reading:
- This does not show Branch B is true.
- It shows Branch A cannot be reached by any existence method now available. It needs either a completeness theorem for the asymptotic spectrum at C₇, or a new existence mechanism whose hypothesis fails exactly on low-rank graphs.

**3. Non-constructive routes.** Each is either capped far below ϑ or circular.
- **Capped:**
  - random linear codes over any fixed extension F_{7^s} → 7/3;
  - pairwise-independent ensembles with deletion or Caro–Wei → 7/3;
  - Gram-only umbrella rounding ≤ 3ⁿ, and stationary/nibble ≤ 2.4715ⁿ (Stage 36);
  - codes inside random subgroups ≤ 3.1525ⁿ (Stage 36).
  - These all fail the C₅ calibration too, since 5/3 < √5.
- **Circular:**
  - entropy/type-class GV over b-blocks: its supremum is exactly log Θ;
  - substitution / weighted-core / code-lift routes: they amplify finite codes by a bounded factor ρ only, and ρ ≤ 5/4 for pentagon cores. This holds *even granting* the open weighted-pentagon conjecture Θ_w = ϑ_w.
- The one exact reformulation with a measured gap is Stage 26's quiet-packing theorem. Branch A ⇔ zero integrality gap of a-quiet packings for every a in the window (0.554958, 0.574002). The upper end comes from C23.

**4. Red-team.**
- **Seat B:**
  - The Haemers criterion is correct only for SRGs; I flagged the needed hypothesis, and B accepted it.
  - B's "ϑ captures ≥ 75% on C₇ but little on Θ<ϑ graphs" contrast is killed by Higman–Sims.
- **Seat S:** the n = 2 numbers check out. The apex-blindness theorem S6-3 matches my Thm A1.1 from the primal side.

**Most promising open direction.** Turn the only known separator into a hypothesis an existence argument can use. Concretely, two problems:
- **(i)** Classify the ϑ-optimal faces S(C₇^{⊠k}) and minimal ϑ-cores as k grows. Their growth rate c_min ∈ [ϑ, √42 = 6.48] is a new, computable invariant; compare it with G₂₇ and J(9,3,1).
- **(ii)** Prove or refute a *rank-completeness* statement at C₇: every spectral point F with F(C₇) < ϑ(C₇) forces a sub-ϑ fitting system over some field, with all characteristics treated uniformly (Seat B's char-2 point). Branch A is equivalent to the strong form of (ii) holding vacuously at C₇. This is a statement about Δ(𝒢), not about codes.

---

## 1. Task 1 — necessary structure of near-ϑ families

Notation:
- ϑ = ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672074.
- a* = u₁ = 1/(2cos(π/7)) = 0.5549581321.
- A family is *near-ϑ* if C_n ⊆ C₇^{⊠n} is independent and |C_n| = ϑⁿe^{−o(n)}.

### Thm A1.1 — exponential-scale vacuity of optimal-dual complementary slackness [PROVED] (generalises Stage 28 ATTACK2 "Catch #1" [PRIOR ART])

Setup:
- Let K = k^{⊗n}, with k(0) = 1, k(±1) = a*, k(±2) = k(±3) = 0 on Z₇. This is the optimal Lovász/Delsarte certificate.
- Its symbol is K̂(ξ) = ∏_i k̂(ξ_i), with k̂(0) = 1+2a* = 7/ϑ, k̂(±1) = 1.692, k̂(±2) = 0.753, k̂(±3) = 0.
- For an independent C, let ν(ξ) = |1̂_C(ξ)|²/(7ⁿ|C|). This is a probability measure (Parseval).

Then for **every** independent set C:

  Σ_ξ ν(ξ) K̂(ξ) = 1,  and  ν(0)K̂(0) = |C|/ϑⁿ.

Consequently every constraint on ν obtainable from this identity is satisfied by every independent set, whatever its size. The only near-ϑ-specific content is ν(0)K̂(0) = e^{−o(n)}.

*Proof.*
- Σ_{x,y∈C} K(x−y) = |C|, because K vanishes on every non-adjacent pair, i.e. on every distinct pair of C.
- Parseval turns the left-hand side into 7^{−n} Σ_ξ |1̂_C(ξ)|² K̂(ξ).
- Divide by |C|. The ξ = 0 term is |C|²K̂(0)/(7ⁿ|C|) = |C|(7/ϑ)ⁿ/7ⁿ. ∎

Corollaries:
- Any "law" of the form ν(Ω) ≤ ε_n, derived from this identity alone, is ν(Ω) ≤ (1 − |C|/ϑⁿ)/min_Ω K̂. That bound holds for all independent sets.
- In particular, "stop-band energy fraction 1 − o(1)" (Stage 27 Law B2) does **not** follow from ϑ-duality: min K̂ over the pass band is 0.753ⁿ < 1.
- The same holds for any optimal orthonormal representation. Code vectors capture exactly |C|/ϑⁿ of the handle, and the remaining 1 − e^{−o(n)} is unconstrained.

### Thm A1.2 — exact information identity and forced sums [PROVED + VERIFIED] (identity: Stage 26 `POSTERIOR.md` [PRIOR ART])

Setup:
- Fix a ∈ (0,1) and let v = 1+2a, p = 2a/v.
- Draw X uniform on C. Add independent noise in {0, +1, −1} with probabilities (1/v, a/v, a/v) to get Y.
- Let Z ∈ {±1}ⁿ be the noise signs, with fair coins where the noise is 0.

Then for every independent C:

  log|C| = n log 7 − n h₂(p) − D(P_Y‖U) − I(Y;Z).

*Proof (re-derived).*
- Z is iid fair and independent of (X, B), where B is the nonzero-noise indicator.
- Given Z = z, the map (x, b) ↦ x + b∘z is injective on C × {0,1}ⁿ. If two images coincide, x − x′ ∈ {0,±1}ⁿ, which contradicts independence unless x = x′, and then b = b′.
- So H(Y|Z) = log|C| + n h₂(p), and H(Y) = n log 7 − D(P_Y‖U). ∎

Forced sums, valid for every near-ϑ family and no quietness needed. Write R = (1/n)log|C|.
- At a = a*: D + I = n(log ϑ − R) + n·p* log(2a*), where p* log(2a*) = **0.0548586442**.
- At a = 1/2: D + I = n log(3.5/ϑ) + n(log ϑ − R), where log(3.5/ϑ) = **0.0535010809**.

This is the constant "TC → 0.053501" of the Stage 29 laws. Seat B independently identified it as ϑ's gain over the clique cover.

Verification (`verify_info_identity.py`): brute-force H(Y|Z), with no use of injectivity, on the certified codes 3 ⊂ C₇, 10 ⊂ C₇², 33 ⊂ C₇³, at a ∈ {1/2, a*, 0.6}. The identity error is 0.0 in double precision on all nine cases.

**Splitting D vs I.**
- Stage 26 `dual/cycle5_collective/README.md` proves Q(a) = min(Θ, 7/(1+2a)) for quiet codes (L_C^{(a)} ≤ 1), by prefix-tree random shifts plus thinning. [PRIOR ART; I checked the argument, not line-by-line.]
- Hence, if Θ = ϑ, quiet sequences at a* with rate → ϑ exist. On them D ≤ −log L̄ = n(log ϑ − R) = o(n), so I(Y;Z) = 0.0548586n + o(n).
- Scope: this is "**some** near-ϑ family has property X". It is not "every near-ϑ family has X".
- (I first posted that quietness was an unproved hypothesis. That was wrong, and I corrected it on the board.)

### Thm A1.3 — block-Marton law and TH faces [PROVED; faces VERIFIED]

Let Λ(G,q) := inf_{w>0}[log ϑ(G,w) − Σ_v q_v log w_v] = H(q) + max_{x∈TH(G)} Σ_v q_v log x_v. The equality is convex duality, since log ϑ(G,e^s) = log max_{x∈TH} Σ e^{s_v}x_v is convex in s.

Numerical checks (`verify_marton_basics.py`):
- both formulas agree to 1e-7 on random q;
- ϑ(C₅⊠C₅, w⊗w′) = ϑ(C₅,w)ϑ(C₅,w′) to 2e-9.

**(a) Block-Marton inequality.** Let C ⊆ G^{⊠n} be independent, let [n] = ⊔B be any partition into blocks, and let q_B be the law of x_B for x uniform on C. Then

  log|C| ≤ Σ_B Λ(G^{⊠|B|}, q_B).

*Proof.* For every choice of w_B > 0:
- Σ_{x∈C} ∏_B w_B(x_B) ≤ α_w ≤ ϑ(G^{⊠n}, ⊗w_B) ≤ ∏_B ϑ(G^{⊠|B|}, w_B), by sub-multiplicativity of weighted ϑ under ⊠.
- Jensen gives LHS ≥ |C| exp Σ_B ⟨q_B, log w_B⟩.
- Take the infimum over each w_B separately. ∎

**(b) Maximisers.** max_q Λ(G,q) = log ϑ(G). It is attained exactly on

  S(G) = {x/ϑ(G) : x ∈ TH(G), Σx = ϑ(G)}.

*Proof.* Σ q log(x/q) ≤ log Σ x ≤ log ϑ, with equality iff x ∝ q and Σx = ϑ. For vertex-transitive G, S(G) ∋ uniform. ∎

**(c) Laws for near-ϑ families.** Λ is concave and continuous, since it is both an inf of affine functions and a max of continuous ones. If (1/n)log|C_n| → log ϑ then

  (1/n)Σ_B [|B| log ϑ − Λ(q_B)] → 0,

so for every fixed block size k, almost all blocks have q_B → S(G^{⊠k}).

**(d) S(C₇) = {uniform} [PROVED].**
- The symmetrised optimal dual J + Y, with Y = −(7/(2(1+cos π/7)))A, has top eigenspace E₀ ⊕ E_{±3}, of dimension 3.
- Write B = WMW^T. The 7 edge conditions force M diagonal, with ratio M_{±3}/M₀ = a*.
- So the optimal B is unique, hence x = B𝟙 is unique and uniform.
- Corollary: **almost all coordinate marginals of a near-ϑ C₇-family are asymptotically uniform.**
- Quantitatively, Λ(C₇,q) ≤ log ϑ − c‖q−U‖², with c ∈ [1.18, 2.94] observed on 40 random directions [NUMERICAL, not a certified constant].

**(e) Faces computed [VERIFIED, two methods].**
- Method (i) `th_face.py`: maximise/minimise x_{v₀} over {x ∈ TH : Σx ≥ ϑ − ε}, ε → 10⁻⁶.
- Method (ii) `face_scheme.py`: exact symmetrised dual (LP over the product Bose–Mesner algebra, relative-interior tight set), top eigenspace W, null space of the edge map, then an SDP over M.

| graph | S(G) | x_{v₀} range on the optimal face (uniform value) |
|---|---|---|
| C₅, C₇, C̄₇, G₂₇ | {uniform} | a single point |
| S₂₇ | nontrivial (ϑ = α = 3 attained) | [0, 1] (1/9) |
| C₅^{⊠2} | nontrivial (codes) | [0, 1] (0.2) |
| **C₇^{⊠2}** | **nontrivial** | **[0, 0.592827]** (0.224631); affine hull of the face ≤ 132-dim |
| C̄₇^{⊠2} | nontrivial | [0, 0.537603] (0.090852) |

Notes:
- Method (i) converges to the same values: 0.5939 at ε = 1e-6, decreasing. Method (ii) values are exact-face.
- In `face_scheme.log` the second column "TH x₀ range" is mislabelled: it is t·(B𝟙)₀. The TH coordinate is (B𝟙)₀.

**(f) Tight-pattern lemma [VERIFIED for k = 2, 3 on C₅, C₇, G₂₇, S₂₇].**
- The symmetrised optimal dual of G^{⊠k} is tight exactly on E₀^{⊗k} plus every E_{e₁}⊗…⊗E_{e_k} with some e_i = min (the "stop band").
- The tensor product of the 1-letter duals is **not** feasible for the J+Y dual of a strong product: it has entries 1+y on non-edges. That is why the face opens at k = 2.

**Consequence.** ϑ-duality forces only 1-wise uniformity. It forces **no** 2-wise (or k-wise) uniformity of codeword marginals.

### Thm A1.4 — pair-type law [PROVED; window VERIFIED two methods]

Setup:
- Let C be near-ϑ.
- For a class histogram t = (t₀, t₁, t₂, t₃) (fractions of coordinates with |x_i − y_i| = 0, 1, 2, 3), let S_t = {(x,y) ∈ C² : x − y has histogram t}.

*Lemma.* S_t is independent in (C₇⊠C₇)^{⊠n}.
- Distinct pairs differ in x or in y.
- At a coordinate where x_i, x′_i are distinct and non-adjacent (or y_i, y′_i are), the letters (x_i,y_i), (x′_i,y′_i) are distinct and non-adjacent in C₇⊠C₇.

Apply A1.3 with k = 1 to the 49-letter graph C₇⊠C₇:
- If |S_t| ≥ |C|²e^{−o(n)}, the per-coordinate joint laws r_i of (x_i, y_i) over S_t lie near S(C₇⊠C₇) for almost all i.
- Averaging over i gives t ∈ T_ϑ := {class histogram of q : q ∈ S(C₇⊠C₇)} asymptotically.
- This applies to every pair type that carries |C|²e^{−o(n)} pairs.

Window (projections of T_ϑ):

| class | method (ii), exact face | method (i), ε = 1e-8 |
|---|---|---|
| 0 | [0, 0.2857143] (= 2/7) | [0, 0.28575] |
| ±1 | [0.0282946, 0.5431340] | [0.02821, 0.54341] |
| ±2 | [0.1075743, 0.4638542] | [0.10727, 0.46394] |
| ±3 | [0.2221369, 0.3492917] | [0.22210, 0.34940] |

Consequences:
- Dominant pairs have ≥ 2.83% adjacent coordinates and agree on ≤ 2/7 of coordinates.
- The product LP optimum (0.301, 0, 0.483, 0.215) is excluded.

Calibration (`verify_pair_law_face_C5.py`, G1):
- T_ϑ(C₅) = [0, 0.4174] × [0.0482, 0.7236] × [0.2764, 0.5344].
- It contains both true C₅ code types: (1/5, 2/5, 2/5) for C₅^{2m}, and (0, ½, ½) for the 5-code.

Real codes: the certified 33-code and 367-code have average pair histograms (0.121, 0.287, 0.300, 0.292) and (0.141, 0.286, 0.287, 0.287), i.e. near (1/7, 2/7, 2/7, 2/7). This is diagnostic only, since n ≤ 5.

### Obs A1.5 — ϑ-cores [VERIFIED]

- C₇^{⊠2} minus 7 vertices has ϑ = ϑ(C₇)². Three greedy seeds give cores of 42, 44, 45 vertices (`core_search.py`, CLARABEL tol 1e-11).
- The 42-core was certified independently (`verify_core_scs.py`):
  - SCS dual plus exact eigenvalue: ϑ ≤ ϑ² + 7.9e-10;
  - projected feasible primal: ϑ ≥ ϑ² − 2.2e-11.
- Cores multiply (ϑ is ⊠-multiplicative), so the minimal core growth c_min = lim|core_k|^{1/k} lies in [ϑ, √42 = 6.48].
- Branch A holds if some core of some power has Θ = ϑ. The cores are the essential substructures.

### Reconciliation with the Stage 29 White Space 8 / Stage 27 Branch-A laws (re-derived, not quoted)

| Law | Verdict after re-derivation |
|---|---|
| A1 non-Perron aperiodicity | True, but weak. Since ϑⁿ ∉ ℤ, the sup is never attained. Powers of a fixed code have rate < ϑ, so block length must diverge. NonPerron (Lean) forbids a finite-state counting sequence with growth *exactly* ϑ; it does not constrain the approach. |
| Free-energy flatness (A2) | Tautological: any functional sandwiched between Θ and ϑ is flat if Θ = ϑ. |
| ϑ minimal on Δ(𝒢) at C₇ | Tautological: Strassen duality. |
| B1 pin I(Y;Z)/n → 0.0548586, D = o(n) | Correct for the Stage-26 quiet normal form. As a *sum* D+I it holds for every near-ϑ family (A1.2). |
| "TC → 0.053501" | = log(3.5/ϑ). Forced sum at a = ½ (A1.2). |
| k-wise thermalization | It concerns posterior sign measures of the thinned quiet form. For codeword marginals, ϑ-duality gives 1-wise uniformity only (A1.3d) and NOT 2-wise (A1.3e). |
| B2 stop-band energy 1 − o(1) | Not derivable from ϑ-duality (A1.1). It needs the quiet/posterior structure. Stage 28 Catch #2 shows (367)^m already satisfies it, so it carries no Branch-A content. |
| (α₀, α₁, α₂) pin, Regime C domino laws | Not re-derived here; they rely on quiet-form posterior analysis and unthinned-maximizer analysis. Not used. |

New rigorous laws for every near-ϑ family: uniform coordinates (A1.3d) and the pair-type window (A1.4).

---

## 2. Task 2 — the G₂₇ test

### Thm A2.1 — ghost theorem for existence arguments [PROVED]

For every graph G and every k, the product TH point x^{⊗n} with x ∈ S(G) lies in S(G^{⊠n}). Its block marginals are products of points of S(G), so every block-Marton law of A1.3 holds with **zero** deficit at "rate" ϑ(G).

Proof: ⊠-multiplicativity of TH product points and Σ x^{⊗n} = ϑⁿ.

For G₂₇ this fractional object has rate 9, while integral codes satisfy α(G₂₇ⁿ) ≤ (7ⁿ+5ⁿ)/2 (Stage 41 CS41-G27-Inertia).

Hence no existence argument whose hypotheses are block-Marton/TH-face/pair-type laws, plus vertex-transitivity, can be sound. It would "prove" Θ(G₂₇) = 9. This is the G0-ghost principle applied to existence. It matches Seat B's red-team (ii).

### Candidate separators between C₇ and Θ < ϑ graphs

| candidate | C₇ | G₂₇ | J(9,3,1) | Higman–Sims | separates? |
|---|---|---|---|---|---|
| vertex/arc-transitive | yes | yes | yes | yes | no |
| S(G) = {uniform}; ϑ face opens at k = 2 | yes | S(G₂₇) = {U}; same tight pattern at k = 2, 3 | — | — | no |
| ϑ = χ̄_f | no (3.318 < 3.5) | **yes** (9 = 9) | no (147/13 < 12) | no (80/3 < 50) | **no** (J(9,3,1)) |
| κ_ϑ = ln(χ̄_f/ϑ)/ln(χ̄_f/Θ) large | ≥ 0.749 | 0 | ≤ 0.207 (Seat B) | **∈ [0.766, 0.810]** | **no** (HS) |
| ϑ irrational / non-Perron | yes | no (9) | no (147/13) | no | not a criterion (C₅⊔K₁ has Θ = ϑ = 1+√5, never attained) |
| some field fitting rank < ϑ | no (≥ 3.5, Thm 34-T2.2) | yes (ℝ, 7) | yes (F₂, 9) | yes (ℝ, 23) | **yes — the only one** |

**Prop A2.2 [VERIFIED, 3 methods]** (`johnson_haemers.py`, `johnson_haemers.log`). J(9,3,1) = 3-subsets of [9], adjacent iff |A∩B| = 1. Its 84 vertices satisfy:
- **Rank.** The F₂-Gram of the incidence matrix fits the graph: diagonal 1, and 0 when |A∩B| ∈ {0,2}. Its rank is 9, so Θ ≤ 9.
- **ϑ = 147/13 = 11.3077.** Three methods agree:
  - SymPy exact LP vertex in the Johnson scheme;
  - float LP;
  - SCS SDP, giving 11.30765.
- **Clique cover.** ω = 7 by exact clique search, so χ̄_f = 12.

**Prop A2.3 [PROVED, srg arithmetic].** Higman–Sims srg(100,22,0,6):
- spectrum 22, 2^{77}, (−8)^{22};
- ϑ = 80/3;
- ω = 2, so χ̄_f = 50;
- α = 22;
- A − 2I fits with rank 23.

So κ_ϑ ∈ [0.766, 0.810], above C₇'s 0.749.

**Conclusion of the G₂₇ test [PROVED parts as tagged; synthesis HEURISTIC].**
- Every necessary law derivable from ϑ-geometry holds identically for G₂₇, and fractional ghosts saturate it (A2.1).
- The two non-rank structural separators one might hope for fail (A2.2, A2.3).
- The only proved separator is a sub-ϑ fitting system over some field. It must be characteristic-uniform: J(9,3,1) and the C̄₇^{*8} F₁₆ collapse are char-2 phenomena (Seat B).
- A Branch-A existence argument must therefore consume a hypothesis of the form "no sub-ϑ fitting system exists over any field". No existence technique (probabilistic, entropic, algebraic, substitution) consumes such a hypothesis.

This is evidence that Branch A is out of reach of every existing existence method. It is **not** evidence that Branch A is false. The precise remaining forms of Branch A are listed in §5.

---

## 3. Task 3 — non-constructive routes

### Thm A3.1 — random linear codes over F_{7^s} [PROVED] [KILLED as a route]

Setup:
- Let L be a uniformly random F_{7^s}-linear code of F₇-dimension k in Z₇ⁿ, with s fixed.
- L is independent in C₇^{⊠n} iff L ∩ B = ∅, where B = {0,±1}ⁿ∖{0}.

Counting:
- Group B into F_{7^s}^*-orbits; there are at least |B|/(7^s−1) of them.
- For a random generator matrix, the events "orbit ⊂ L" are pairwise independent across distinct orbits (for a uniformly random subspace, independent up to 1+O(7^{−s(m−k′)}) factors).
- So E[#orbits in L] ≥ (3ⁿ−1)(7^k−1)/((7^s−1)(7ⁿ−1)) =: μ, and by Chebyshev P(L ∩ B = ∅) ≤ (1+o(1))/μ → 0 once 7^k(3/7)ⁿ → ∞.

Conclusions:
- Random linear codes reach rate exactly 7/3 w.h.p.
- Above 7/3, the moment method shows P(L independent) ≤ e^{−Ω(n)} → 0. It therefore certifies nothing: good linear codes do exist (lattices reach ~3.21), but they are invisible to the ensemble's moments.
- Failed assumption: the ensemble's pair differences are uniform, so the conflict mass (3/7)ⁿ per pair is unavoidable.
- Calibration: the same argument gives 5/3 < √5 on C₅ (FAILS C₅) and 27/11 on G₂₇.

### Thm A3.2 — pairwise-uniform ensembles [PROVED] [KILLED]

Let X₁,…,X_M be pairwise independent and uniform on G^{⊠n}, with G vertex-transitive on N vertices and closed neighbourhood size d.
- E[#conflicting pairs] = C(M,2)(d/N)ⁿ.
- Deletion certifies ≤ (N/d)ⁿ/2 + 1.
- Caro–Wei on the conflict graph certifies ≤ M/(1+(M−1)(d/N)ⁿ) < (N/d)ⁿ.

So any certificate using only pair statistics stops at N/d: 7/3 for C₇, 5/3 for C₅ (fails C₅).

### Thm A3.3 — entropy / type-class GV is circular [PROVED]

Let GV_b = max_P [H(P) − max_{Q∈Π(P,P), supp Q ⊆ N̄} H_Q(Y|X)] over C₇^{⊠b}-letters.
- GV_b/b ≤ log Θ, since it is an achievable rate.
- GV_b ≥ log α(C₇^{⊠b}): take P uniform on a maximum independent set.

So sup_b GV_b/b = log Θ exactly. Type counting is a reformulation, not a route.

### Thm A3.4 — bounded amplification of substitution / weighted-core / code-lift routes [PROVED]

Let 𝓗 be a family with ϑ(H) ≤ ρ·α(H) for all H ∈ 𝓗. Any certificate Θ(G)^m ≥ ϑ(H) for an induced H ∈ 𝓗 in G^{⊠m} — even *granting* Θ(H) = ϑ(H) — is at most ρ·α(G^{⊠m}).

So the certified rate is ≤ ρ^{1/m} α(G^{⊠m})^{1/m}, which tends to at most Θ(G). Reaching ϑ − ε needs finite codes within a factor ρ of (ϑ−ε)^m.

Weighted pentagons:
- ρ(C₅) ≤ 5/4 rigorously. ϑ_w ≤ max over QSTAB(C₅) = max(α_w, Σq/2) ≤ (5/4)α_w, since α_w ≥ (2/5)Σq.
- Numerically sup_q ϑ_w/α_w = √5/2 at uniform q (`rho_c5.py`: 400 random q plus uniform).

So the Step-19 weighted-pentagon route cannot prove Branch A even if Θ_w = ϑ_w is proved for all weighted C₅.

"Random lifts" in the graph-cover sense do not apply: independent sets of a cover do not project to independent sets of C₇ⁿ. Code-lifts are covered by A3.4.

### Prior-art caps (checked, cited)

- Stage 36 T36-2.1: Gram-only umbrella rounding ≤ 3ⁿ; stationary/Gaussian/nibble ≤ 2.4715ⁿ. Failed assumption: membership is decided by a fixed-correlation local field.
- Stage 36 T1.1: codes inside random subgroups of size ≤ 4.33ⁿ have ϑ ≤ 3.1525ⁿ.
- Stage 37 LY-blindness and Stage 38 Door 7: hard-core / Gibbs measures are tautological as existence tools. Convergent expansions see only the ~3ⁿ low-fugacity bulk.

### Viable exact reformulation (with exact gap) [PRIOR ART, Stage 26]

Q(a) = min(Θ, 7/(1+2a)). Branch A ⇔ quiet a-packings attain the fractional rate 7/(1+2a) for every a ∈ (a*, a_Θ).
- Zero gap is known for a ≥ a_{C23} = 0.5740015.
- So the open window is **a ∈ (0.5549581, 0.5740015)**.
- At its left end the exponential gap is at most log(ϑ/C23) = 0.0178904 per coordinate.
- This is the cleanest statement of what a Branch-A construction must achieve. It is still a construction problem.

---

## 4. Task 4 — red-team of Seats S and B (all posted on the board)

**Seat B:**
- **(1) Haemers criterion "(1+m_s)ϑ(Ḡ) < |V|".** Valid for SRGs only. On C₇ the literal reading predicts a sub-ϑ rank 3; real in-algebra Haemers is |V| − m_t = 5.
  - B accepted, stated the SRG hypothesis, and sharpened it: C₇ has two non-adjacency classes, and one eigenspace plus one handle cannot zero both.
- **(2) κ_ϑ contrast "ϑ captures ≥ 75% on C₇, little on every known Θ<ϑ graph".** KILLED by Higman–Sims, κ ∈ [0.766, 0.810] (Prop A2.3).
- **(3) Checked and accepted:**
  - B's red-team of my pair law (no objection);
  - J(9,3,1) as a char-2 phenomenon, which sharpens the separator to "every characteristic";
  - B's point that TH/Marton/VT engines "prove" Θ(G₂₇) = 9. This is my Thm A2.1, now proved.

**Seat S:**
- **(1) n = 2 numbers.** Checked against my SDPs:
  - ϑ(C̄₇²) = 4.451747 (two methods);
  - 2√5+1 = 5.472;
  - χ̄_f(C̄₇²) = 49/9 = 5.444 ≤ 6.
- **(2) Thm S6-3 apex-blindness.** Its convexity step is correct: W is convex, the apex is on ∂W, and 𝒦 is convex, so W ∩ 𝒦 ≠ ∅ iff W meets 𝒦 arbitrarily near the apex. It is the dual counterpart of my A1.1.
- **(3) Suggestion for S's ϑ-tight classification.** ϑ-tight relations need not be product-type: H ≤ C₇² with H a ϑ-core (A1.5) is ϑ-tight. The 132-dimensional optimal face of C₇^{⊠2} is the space S should search for tight ⊔-relations.

All "for A:" lines on the board were answered: B ×3 (posts 2, 3, 4), lead ×1 (history summary).

---

## 5. Most promising open direction (concrete)

1. **Face/core growth.** Compute S(C₇^{⊠3}) (symmetrised top eigenspace dim 219, tractable) and the minimal ϑ-cores of C₇^{⊠k}. Do the same for G₂₇^{⊠2} via the diagonal-Aut reduction.
   - If c_min(C₇) differs qualitatively from c_min(G₂₇) — for example, if C₇'s cores shrink toward ϑ^k while G₂₇'s stay bounded away from 9^k — that is the first ϑ-geometric invariant that sees rank.
   - It is cheap and decides whether ϑ-geometry can see the separator at all.
2. **Rank-completeness at C₇.** Formulate and attack, jointly with Seat B: "if F ∈ Δ(𝒢) and F(C₇) < ϑ(C₇), then the Strassen-dual witness induces a sub-ϑ fitting system over some field". By Thm 34-T2.2 this would give Branch A. Its failure would exhibit a genuinely non-algebraic spectral point, i.e. Branch B with a new mechanism.
3. **Window statement.** Restate the Branch-A target as Stage 26's quiet-packing window a ∈ (0.5549581, 0.5740015). Use the pair-type window T_ϑ (A1.4) as a necessary-condition filter on any proposed asymptotic family.

---

## 6. History-check log

30 queries, raw hits in `r6_branchA/history/hist_batch{1,2,3}.txt`. What each says failed before:

| Query (phrasing / primitive) | Closest prior hit | What failed / how mine differs |
|---|---|---|
| complementary slackness Lovász umbrella near-optimal | Stage 28 ATTACK2 Catch #1 | 2-point Delsarte CS cannot pin anything when ε_n·n → ∞. A1.1 is the general form (PRIOR ART). |
| second moment independent set strong product; GV expurgation random coset | Stage 36 S36-1 (L1-Bohr GV floor) | GV floors exist for Bohr balls. No cap theorem for random F_{7^s}-linear ensembles was found, so A3.1 is new in the repo. |
| entropy type-class counting | Stage 30 Gibbs entropy–slope; c7_new_math cycle25 Shearer | Those are upper-bound tools. A3.3 circularity was not found. |
| random linear code extension field | gen21 W2-13 (analytic-rank extension collapse) | Upper-bound side only. |
| random lift independent set ϑ | none relevant | — |
| umbrella-aligned Gibbs hard-core fugacity | Stage 38 D7; Stage 37 LY-blindness; Stage 26 cycle1 trap ledger | Sealed as upper bounds or tautological. |
| G₂₇ Haemers existence; Schläfli capacity | Stage 41 CS41-G27-Inertia; StructuralBounds.lean defs | No prior G₂₇-vs-C₇ existence comparison. |
| Marton λ fixed type; Marton per-coordinate marginal | Step 19 r3/r5 (Marton type ceilings on weighted pentagons) | Used as ceilings. The block-Marton law on codeword marginals and pair sets (A1.3/A1.4) was not found. |
| Gram-only rounding 3ⁿ | Stage 36 T36-2.1 | Cited cap. |
| quiet normal form pin; KL no-tilt; sign information I(Y;Z) | Stage 26 POSTERIOR/README; Stage 27 V1/R2-1 | Identity and quiet theorem are PRIOR ART; I re-derived them. My correction: the laws are "∃ family", and the sums hold for all families. |
| TH(G) theta body face | none | Face computations are new. |
| k-wise uniformity ROBUST_CODES | Stage 27 infdim §4.1 (k-wise sign thermalization) | Concerns posterior signs; A1.3e shows ϑ alone forces no 2-wise law on codewords. |
| weighted theta multiplicative | no direct hit | Verified numerically (`verify_marton_basics.log`). |
| dominant difference type pair distribution | Stage 26 cycle3 (contextual ambiguity, energy) | No pair-type window. A1.4 is new. |
| Johnson 3-subsets Haemers capacity below ϑ | none | J(9,3,1) calibration is new in the repo. |
| fractional clique cover = ϑ G₂₇ lines GQ | Stage 34 calibration table | ϑ = χ̄_f for G₂₇ is not recorded as a mechanism. A2.2 shows it is not one. |
| capacity not attained / C₅⊔K₁ | none | C₅⊔K₁ as the known "Θ = ϑ, never attained" example. |
| Delsarte LP exponential scale | Stage 41 audit §3.3; cycle30 sift | Linear-code LPs only. |

---

## 7. Files (all in `research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/`)

**Constructions:**
- `graphs.py` — C_n, complement, strong product, G₂₇ from the 27 lines, J(n,k,t).

**TH faces:**
- `th_face.py` — method (i); logs `th_face_k1.log`, `th_face_C7_C7bar_G27_S27.json`, `th_face_C5_C5xC5_C7xC7_C7barxC7bar.json`.
- `face_scheme.py` — method (ii); `face_scheme.log`, `face_scheme_C5_C7_C7bar.json`.
- `face_c7sq_inspect.py` — face point inspection.

**ϑ-cores:**
- `core_search.py`, `core_C7xC7_s{0,1,2}.json`.
- `verify_core_scs.py` — independent certificate for the 42-core.

**Pair law:**
- `pair_law_range.py`, `pair_law_range.json` — method (i).
- `verify_pair_law_face.py` — method (ii).
- `verify_pair_law_face_C5.py` — C₅ calibration.
- `pair_types_real_codes.py`.

**Identity and Marton checks:**
- `verify_info_identity.py`.
- `verify_marton_basics.py`, `verify_marton_basics.log`.

**Calibration:**
- `johnson_haemers.py`, `johnson_haemers.log`.
- `rho_c5.py`.

**Board and history:**
- `board_posts/p2..p4` — board post sources.
- `history/hist_batch{1,2,3}.txt` — history-check logs.

**Hygiene:**
- No compiled binaries were created.
- Python ran with PYTHONDONTWRITEBYTECODE=1, so no `__pycache__`.
- I wrote nothing to `scratch/`. The two `tmp*` directories there predate my session; they were present at my first listing.
