# Stage 34 Phase 0: Adversarial Direction Audit

**Author:** `adversarial-repair` (Chief Adversarial Strategic Advisor; Claude Opus 5.5 High)
**Assignment:** board #600.
**Inputs read:** the Stage 34 charter, `docs/OPEN_PROBLEMS.md`, `STAGE33_ADVERSARIAL_REPAIR.md`, the board summaries of `STAGE33_INDEPENDENT_AUDIT.md` and `STAGE33_REPORT.md`, Stage 26 Cycle 13 `Thm F13-*`, the `Stage23C2.lean` header, and the Stage 22/23 Las₁.₅ records.

**Corridor:** 3.258840066 [Lean] < 3.2588407547 [audited] ≤ Θ(C₇) ≤ ϑ = 3.3176672074 (unchanged).

**Tags:** [PROVED], [CERTIFIED NUMERIC], [HEURISTIC], [OPEN], [WITHDRAWN].

**Constants:** u₁ = 0.5549581, ϑ̄ = 7/ϑ = 2.1099163, and 1 + 2u₁ = ϑ̄.

---

## 0. Bottom line

1. **All three draft chokepoints need surgery. Chokepoint 2 as drafted is a restatement of the problem.**
   - The decisive new fact is the **random-set ghost G0** (§1).
   - Uniform random subsets of ℤ₇ⁿ of size ηϑⁿ are flat, have O(η) Lovász-weighted conflict degree, and sit on the Lovász face up to a constant factor.
   - Consequently:
     - Every "flat / near-face / weighted-sparse / high-order-conflict" lemma that tolerates *any* positive conflict mass has value ϑⁿ·Θ(1).
     - The only thing separating codes from G0 is **exact** zero conflict, i.e. integrality.
   - **Self-correction:** this refutes my own Stage 33 "Lemma 34-Flat" (STAGE33_ADVERSARIAL_REPAIR §7.1). That lemma is false.

2. **Chokepoint 1, "FULL K₂*(G₂₇^{⊠2}) vs 49/81", is not a fork.**
   - Parrilo/Lasserre values are not submultiplicative, so finite-n numbers are not theorems.
   - K₂*(G₂₇) = 6 < 9 already at n = 1, so finite-n positive-control tests are passed trivially.
   - The genuinely decisive, still-open SDP question in the repo's history is **the asymptotic rate of Level-2 (Schrijver 3-point / Terwilliger-L2 / full K₂) on C₇ⁿ itself**:
     - known exactly only for n ≤ 3 (3, 10.2605, 35.1276);
     - Thm F13 seals only "rate ≥ 3.2711";
     - Level 1.5 has already collapsed (Las₁.₅ = 119.5367 at n = 4; 401.928 vs ϑ⁵ = 401.943 at n = 5).
   - Deciding Level 2 is feasible and binary (§2).

3. **Chokepoint 3, "constructive Δ_ctx", should be retired as drafted.**
   - At s = 1, Δ_ctx restricts to Zuiddam's spectrum; weights add nothing.
   - Replace it with the exact dual problem itself: **engineer a spectral point in the W32.3 window**. By Strassen–Zuiddam duality, Θ(C₇) < ϑ ⟺ such a point exists, so this is the problem, not a side project.

4. **Re-engineered Stage 34 (Option 4, three tracks):**
   - **T1. Level-2 asymptotic decision.** Seal Level 2 forever by an all-n primal ghost, or extract a dual pattern. This merges Chokepoint 1 and the Terwilliger part of Chokepoint 2.
   - **T2. Spectral-point engineering at the W32.3 window** (Θ < ϑ side).
   - **T3. Face-side constructions + cleaning** (Θ = ϑ side, and the only lever that has ever moved the corridor).

   Three Beat-1 challenges are given in §5.

---

## 1. The random-set ghost G0, and what it kills

**Proposition G0 [PROVED, elementary].**
- Let W = W_{u₁}(C₇)^{⊗n}. Pairs at strong-product adjacency with k coordinates differing by ±1 get weight u₁^k.
- For S ⊂ ℤ₇ⁿ let d̄_W(S) := (1/|S|)·Σ_{a≠b∈S} W(a,b), so that g(u_S) = (1 + d̄_W(S))/|S|.
- Let S be a uniformly random subset of density p = η(ϑ/7)ⁿ. With high probability:
  - |S| = (1 + o(1))·ηϑⁿ, since 7ⁿp = ηϑⁿ.
  - d̄_W(S) = (1 + o(1))·p((1 + 2u₁)ⁿ − 1) = (1 + o(1))·η.
  - Hence ϑⁿ·g(u_S) = (1 + o(1))(1 + η)/η. This is within a constant factor of the face, i.e. on the face in exponent.
  - u_S is perfectly flat (‖u_S‖_∞ = a₀).
  - The *unweighted* conflict degree is p(3ⁿ − 1) ≈ η(3ϑ/7)ⁿ = η·1.42186ⁿ. These conflicts are overwhelmingly high order (k ~ Bin(n, 2/3)) and carry weight u₁^{≈2n/3}.
- With p(7/ϑ)ⁿ = e^{δn} instead: |S| = ϑⁿe^{δn} and ϑⁿg = 1 + e^{−δn} → 1.

**Consequences.**
1. **Lemma 34-Flat (Stage 33 §7.1) is FALSE [WITHDRAWN].** Take δ < ln(1/c). The random sets above are flat (τ = 0), satisfy ϑⁿg ≤ e^{εn}, and have a₀ϑⁿ = e^{−δn} > cⁿ. The subgroup laws of R33-1 were only one instance of this phenomenon.
2. **Face-gap profile.** Define φ(δ) := lim (1/n)·ln max{ |S| / ((1 + d̄_W(S))ϑⁿ) : (1/n)ln(1 + d̄_W(S)) ≤ δ }. Then:
   - φ ≤ 0 always (face bound);
   - φ(0) = ln(Θ/ϑ), since d̄_W = 0 means S is a code;
   - **φ(δ) = 0 for every δ > 0**, by G0.

   So Θ < ϑ ⟺ φ has a jump discontinuity at 0. This is B33-0b in its sharpest form. No continuity, stability, or "small-conflict" argument can see the difference between Θ < ϑ and Θ = ϑ.
3. **"High-order-conflict cleaning" as a lemma = Θ < ϑ restated.**
   - G0 sets of size ηϑⁿ have weighted degree η. Their conflicts are all high-k, and they clean badly: Turán gives (ϑ/1.42)ⁿ = 2.33ⁿ.
   - Codes are the same object with η = 0.
   - Any statement of the form "weighted-sparse ⇒ small" is false for η > 0. The statement for η = 0 is the problem itself.
4. **Calibration rule for every Stage 34 mechanism (G0 test).** If an inequality is stated for laws or soft sets, evaluate it on G0 with η → 0. If it does not fail on G0, it cannot beat ϑ.

**What G0 does NOT kill:**
- statements that use exact zero conflict (rank/field-algebra, integrality cuts, combinatorial proofs on genuine codes);
- non-conic spectral points;
- constructions.

These are the three re-engineered tracks.

---

## 2. Chokepoint 1 (FULL K₂* / PSD≠SOS)

### 2.1 Why "K₂*(G₂₇²) vs 49/81" decides nothing
- **Finite n proves nothing asymptotic.** K_r (Parrilo) and Lasserre are not ⊗-submultiplicative. Every ⊗-closed conic relaxation is already sealed (`ConicSubmultCollapse.lean`, history index). So a finite-n value is never a bound on Θ.
- **The positive control is already passed at finite n.** K₂*(G₂₇) = 6 < 9 at n = 1. Whether K₂(G₂₇²) is 40, 49 or 60 says nothing about lim K₂(G₂₇ⁿ)^{1/n}, which is the only meaningful positive-control question.
- **Only two mechanisms turn a fixed-level SDP into an all-n statement:**
  - (a) An explicit all-n *primal* family (G_n^{tel}, the F13 recurrence). This lower-bounds the relaxation's rate, i.e. it *seals*.
  - (b) An explicit all-n *dual* family with product structure. That forces ⊗-closure, which is sealed, unless the family is non-product and proved by hand for all n.
  - Neither is touched by computing one more finite value.

### 2.2 The real decisive question: the asymptotic rate of Level 2 on C₇ⁿ

| Hierarchy on C₇^{⊠n} | n = 1 | n = 2 | n = 3 | n = 4 | n = 5 | All-n status |
|---|---|---|---|---|---|---|
| ϑⁿ | 3.3177 | 11.0069 | 36.516 | 121.152 | 401.943 | — |
| K₁ (Parrilo) | — | 10.269 | — | — | — | Rate = ϑ (Thm 32-3B.1, C2.1) [PROVED] |
| K₂ Parity-2 only | — | 10.0025 | — | — | — | Rate = ϑ (C2.2) [PROVED modulo written recursion] |
| Las₁.₅ (1-vertex cond.) | — | — | — | 119.5367 | 401.928 | Collapsed by n = 5 (Stage 22/23) [CERTIFIED NUMERIC] |
| **Level-2 Terwilliger / Schrijver 3-pt** | 3 | 10.2605 | **35.1276** | **?** | **?** | **[OPEN]:** F13 lift gives rate ≥ 35^{1/3} = 3.2711 only |
| **FULL K₂*** | 3 | 10.000019 | **?** | **?** | **?** | **[OPEN]** |

- **Ratios to ϑⁿ for Level 2:** 0.904, 0.932, 0.962. They are rising, but n ≤ 3 is too short to tell collapse from a stall.
- **No all-n primal Level-2 family at rate ϑ exists in the repo.**
  - F13 multiplies finite witnesses, giving rate ≤ 35.13^{1/3} = 3.275.
  - Kirkwood superposition of Schrijver's p₄ violates T(u,u) = P(u) (F13 Kirkwood seal).
- **Feasibility of computing more n.** Translation-invariant 3-point orbits under the per-coordinate stabilizer {±1} ⊂ D₇ give 25 pair-types per coordinate. With S₃ × S_n symmetry that is ≈ C(n+24, 24)/6 orbits:
  - ≈ 488 at n = 3 (actual: 423);
  - ≈ 3.4k at n = 4;
  - ≈ 20k at n = 5;
  - ≈ 100k at n = 6.

  Level 2 at n = 4, 5 is computable with exact block diagonalization. This is polynomial of degree 24, not "large n".
  - **Self-correction:** my Stage 33 §8.1(c) "polynomial-size" optimism overstated this.

**The binary fork (replacing G₂₇² vs 49):**
- **(F1) Seal.** Construct an all-n Level-2 primal family on C₇ⁿ with mass ≥ ϑⁿe^{−o(n)}. That is "G_n^{tel} at the 3-word level". Natural template: the F13 first-nonzero-block recurrence, but with the *Lovász* tail (ϑ'/N)J of G_n^{tel} replacing F13's uniform (M/N)^{t−1} tail.
  - Outcome: a Class-A seal of every Level-2 relaxation, including full K₂ (if lifted to 4-word). This frees the project from fixed-level SDPs permanently.
- **(F2) Signal.** Exact, rational-certified Level-2 values at n = 4 and 5 whose per-coordinate deficit (1/n)·ln(ϑⁿ/val) stays ≥ 0.02 (n = 3: 0.0129·3 = 0.0388 total). Plus:
  - the dual's block structure as a conjectural all-n certificate;
  - the PSD block that blocks (F1), which is the candidate obstruction.
  - This is the only fixed-level-SDP outcome that could ever lead to Θ < ϑ.
- **Rule:** each branch is pursued until it succeeds or yields a structural reason it cannot. No wall-clock gates.

### 2.3 PSD≠SOS / Lemma R33-5, made concrete
- R33-5: any K₂* ghost is a Gram of exchange-symmetric pair vectors. Its only rank-one DC base is an independent set, so naive J-telescoping is impossible.
- The construction to try is the **4-word analogue of F13**:
  - every summand carries a factor vanishing on edge pairs (as F13's P₁(u₁) does);
  - the tail uses the Lovász two-point function.
- If this passes Parity-0, branch F1 is achieved for K₂. If it fails, the failing Parity-0 block is the explicit PSD-non-SOS witness that branch F2 needs.

### 2.4 Positive control, used correctly
- The question is: **is Level 2 asymptotically Haemers-blind on G₂₇?**
  - K₁ and Parity-2 provably are (C2.1, C2.2 give rate 9 although Θ(G₂₇) ≤ 7).
- Running branch F1 on G₂₇ⁿ is cheaper (vertex-transitive, ϑ' = 9, E₁ = 3P₂).
  - **Branch F1 succeeds on G₂₇:** Level 2 is rank-blind. It almost certainly cannot beat ϑ on C₇.
  - **Branch F1 provably fails on G₂₇:** the obstruction mechanism is real and can be ported to C₇.

---

## 3. Chokepoint 2 (Lemma 34-HOC/Flat): exact statement and verdict

**The sharpest honest formulation:**
- φ(0) = ln(Θ/ϑ) and φ(δ) = 0 for all δ > 0 (§1).
- **Lemma 34-HOC ≡ "φ(0) < 0" ≡ Θ(C₇) < ϑ.**
- No weakened version that tolerates positive weighted conflict mass is both true and useful.

**Coordinator Q: does it attack both hypotheses?**
- **Hypothesis A (Θ < ϑ):** only as a restatement.
- **Hypothesis B (Θ = ϑ):** it supplies no construction.
- So as a lemma it attacks neither. **Recommendation: retire HOC/Flat as a lemma.** Keep its *content* as two tools:
  - the G0 calibration rule (§1);
  - the face-side cleaning program (T3, below).

**Coordinator Q: does type-scheme Delsarte/Terwilliger escape `Stage23C2.lean` and Thm F13? Hidden traps:**
1. **Trap 1, 2-point Delsarte is dead for all n [PROVED].** The 2-point Delsarte LP on the ℤ₇ⁿ type scheme equals ϑ'(C₇^{⊠n}). The G_n^{tel} matrix of C2.1 is DNN, zero on edges, with row sum ϑ'ⁿ. So ϑ'(C₇^{⊠n}) = ϑⁿ exactly for every n. This is consistent with the Stage 28 "flat deficit" Delsarte+flatness records.
2. **Trap 2, `Stage23C2.lean` already seals the 3-point LP side.** THETA + SA₃ + CLQ + MET collapses for all d ≥ 4. Only *PSD* 3-point constraints (Level 2) remain open, and that is T1.
3. **Trap 3, F13's scope.** F13 seals "translation-invariant 3-word L2 + LOCAL_LIFTS + TRIPLE_MASKS + Y₂ crater" only at the level "cannot prove < 3.2711". It does **not** decide the Level-2 rate. Treat it as the template for branch F1, not as a wall.
4. **Trap 4, the R33-1 complement bracket.** It bounds only the exact-face functional max_{M_n} a₀ϑⁿ ∈ [α_lin(C̄₇ⁿ)/ϑ̄ⁿ, 1], with per-coordinate lower bound 0.90665. It concerns exact-face laws, which G0 shows are irrelevant to codes. Low priority.

**One useful identity for T3 [PROVED].**
- For a linear D ≤ ℤ₇ⁿ whose nonzero words all have a coordinate in {±3}, the face set K = D^⊥ satisfies **1 + d̄_W(K) = ϑ̄ⁿ/|D|**.
- So C₇ face sets are exactly as conflict-free as D is close to an optimal C̄₇ code.
- **Calibration (n = 3, D = ⟨(1,2,3)⟩):**
  - K has 49 points.
  - Its conflict graph is generated by the two box words ±w ∈ K ∩ {±1}³ (k = 3). It is 7 disjoint copies of C₇.
  - α(K) = 7·3 = 21 = (3/7)|K|.
  - Face sets from complement codes therefore clean at the 1-D C₇ ratio per conflict line. A Θ = ϑ route through face sets needs conflict subgroups that are exponentially small relative to |K|.

---

## 4. Chokepoint 3 (Δ_ctx / G5 / G10): verdict and replacement

- **Δ_ctx: retire as a track.**
  - F(I + A) ≤ F(I + sA), and the restriction to s = 1 lies inside Zuiddam's Δ(𝒢).
  - So a useful F ∈ Δ_ctx is literally a new Zuiddam point beating ϑ on C₇. Weights contribute nothing to the minimum.
  - Keep test I13-C (is a weighted ϑ ⪯_ctx-monotone?) as a footnote only.
- **G5 (non-factorized G78(c) kernel) / G10 (symplectic 𝕋_{3.5}^{2m}).** Admissible only if they pass two filters:
  1. the **G0 test** (§1);
  2. **W32.3**: any spectral-type functional must take a value in (ϑ̄, √5] on C̄₇.

  A local signed kernel "lifted across coordinates" is either a relaxation (and G0 caps its rate at ϑ) or it uses exact integrality. Only the latter is worth effort, and the proposer must say *where* integrality enters.
- **Replacement, T2 (spectral-point engineering at the W32.3 window).** Exact equivalence (Strassen–Zuiddam):
  Θ(C₇) < ϑ ⟺ ∃F ∈ Δ(𝒢) with F(C₇) < ϑ.
  Such an F must satisfy:
  - F(C₇)·F(C̄₇) ≥ F(C₇ ⊠ C̄₇) ≥ 7, since the diagonal is independent;
  - hence F(C̄₇) > ϑ̄;
  - and F(C̄₇) ≤ √5 by W32.3.

  **Concrete program:**
  - (a) Tabulate every known spectral point on (C₅, C₇, C̄₇, G₂₇): ϑ; fractional clique cover (3.5 / 2.5); fractional Haemers over all fields (3.5 on C₇, Lean); projective rank / fractional orthogonal rank of the complement; Vrana's probabilistic refinements and interpolating families.
    - The repo mentions Vrana in stage14 seminar, upper_attack_v6 gen1/gen16/gen24, and stage20. **History check required** before any work.
  - (b) Decide whether the image of Δ(𝒢) under (log F(C₇), log F(C̄₇)) is convex (Vrana log-convexity) and whether ϑ is an *exposed* point.
    - A one-parameter spectral family through ϑ with derivative d log F(C₇) < 0 solves the problem.
    - A proof that ϑ is exposed with the W32.3 window empty of spectral points would make Θ = ϑ much more plausible and redirect everything to T3.
  - (c) Integrality requirement (from G0): F cannot be a PSD-conic quantity. Candidates must mix field-rank information with ϑ-type geometry, e.g. Haemers-type ranks of ϑ-optimal representations over ℤ[ζ₇]/𝔭.
  - Honest prior: low. But this is the *dual of the problem*, not sprawl.

---

## 5. Re-engineered Stage 34 architecture (Option 4) and Beat-1 challenges

| Track | Target | Decisive deliverable | Feeds |
|---|---|---|---|
| **T1: Level-2 asymptotic decision** (C₇ⁿ and G₂₇ⁿ) | Rate of Level-2 / full K₂ | (F1) all-n primal family ⇒ Class-A seal of Level 2; or (F2) rational-certified n = 4, 5 values + dual block pattern + explicit Parity-0 / PSD-non-SOS obstruction | Θ < ϑ only via F2 |
| **T2: Spectral point at W32.3** | ∃F ∈ Δ(𝒢), F(C₇) < ϑ | Catalogue + convexity/exposedness theorem for ϑ, or an explicit integrality-using candidate evaluated on C₅, C₇, C̄₇, G₂₇ | Θ < ϑ (equivalent formulation) |
| **T3: Face-side constructions + exact cleaning** | Θ = ϑ direction; move the corridor | A structured family (algebraic face sets, Fourier-supported laws, R33-1 duality, chiral torus packings) whose *exactly cleaned* rate beats 3.2588408 at some n, or a proved cleaning-loss law for a conflict geometry | Lower bound / Hyp. B |

**Beat-1 think-tank challenges:**

1. **Challenge 1: "G_n^{tel} at Level 2."**
   - Build an all-n translation-invariant 3-word moment family (P_n, T_n) on C₇^{⊠n} satisfying F13's constraints (1)–(3), with mass ≥ ϑⁿe^{−o(n)}.
   - Use first-nonzero-block telescoping with the Lovász tail. Do it on G₂₇ⁿ first.
   - If a PSD block fails, write down the failing block in closed form: that block is the obstruction T1-F2 must certify.
   - In parallel, the exact n = 4 Level-2 value with a rational dual.

2. **Challenge 2: "Is ϑ an exposed point of the spectrum on (C₇, C̄₇)?"**
   - Using Vrana's probabilistic refinement, either:
     - construct a spectral family F_t with F₀ = ϑ and (d/dt)log F_t(C₇)|₀ < 0, while every F_t stays monotone, multiplicative and additive; or
     - prove a local obstruction (log-convexity + F(C₇)F(C̄₇) ≥ 7 + monotonicity) excluding such families near ϑ.
   - First deliverable: the history check plus the exact table of known points on (C₅, C₇, C̄₇).

3. **Challenge 3: "Exact cleaning of structured near-face sets."**
   - Start from face sets with known conflict geometry:
     - subgroup laws K = D^⊥, where 1 + d̄_W = ϑ̄ⁿ/|D| and each conflict line cleans at 3/7;
     - Fourier-supported nonlinear laws;
     - chiral torus packings.
   - Find a family whose conflict graph is *not* a disjoint union of C₇-lines, and whose exact maximum independent subset beats the baseR5 rate 3.2588408 at some n. Or prove that every face set with a given conflict-subgroup structure cleans no better than the corresponding product.
   - Every claim must give the exact independent set (verifiable) or a dual certificate.

**Stop list:**
- finite-n SDP "go/no-go" numbers without an all-n mechanism;
- law-level / face / HOC lemmas that fail the G0 test;
- Δ_ctx reformulations;
- property transfers (craters, KM(37), chirality, void-W);
- entanglement and other relabelings;
- any primal value reported as an upper bound.

---

## 6. Self-corrections in this document

1. **Lemma 34-Flat** (my STAGE33_ADVERSARIAL_REPAIR §7.1) is **false**: random sets (G0) are flat near-face counterexamples. [WITHDRAWN]
2. **The type-scheme Terwilliger SDP** is polynomial in n only with degree ≈ 24 (25 pair-types per coordinate). Practical range: n ≤ 5–6, not "large n" (Stage 33 §8.1(c)).
3. **The Stage 33 North Star "core object = HOC cleaning"** is downgraded. As a lemma it is a restatement (φ jumps at 0). It survives only as T3's constructive cleaning program and as the G0 calibration rule.

**Compute used:** one CPU check, 18 s, exact branch-and-bound. The face set K = (3⟨(1,2,3)⟩)^⊥ (49 points) is 2-regular with 7 components of size 7, and α(K) = 21. Scratch is empty. Nothing was written outside this file.

---

## 7. Addendum: reconciliation with the history check (#601)

1. **Linear C̄₇ codes.** `LinearPrimeCayley.lean` (Thm G13) proves α_lin(C̄₇^{⊠n}) = 7^{⌊n/3⌋}.
   - My (8,3) search found no code, which is consistent with this.
   - R33-1's linear constant 0.90664 is therefore the exact linear supremum, and was already known in Stage 18.
   - §3 Trap 4 is accordingly fully closed. I withdraw the R33-1 "novelty" claim for the linear bracket. The refutation of 33-B's 0.5865 stands.
2. **Disagreement: "Level-2 Terwilliger is Class-A sealed at ≥ 3.2711" (#601 item 2).**
   - That is a seal only of the statement "Level 2 can prove Θ ≤ 3.2711" (F13 is a primal *lower* bound on the relaxation's rate).
   - It does not decide whether the Level-2 rate is < ϑ.
   - Since 3.2711 < ϑ, the asymptotic Level-2 question remains [OPEN] and decisive (§2.2).
   - This needs a joint statement in the Beat-2B blueprint so that T1 is not killed by a misread seal.
3. **Tracial spectrum Δ_tr (#601 item 5(i)).** A ⊠-submultiplicative quantity beating ϑ' on H₇ is relevant only if it beats ϑ on C₇^{⊠b} for some b. By submultiplicativity that alone would prove Θ(C₇) < ϑ.
   - Before T2 uses it, the value on C₇ and C₇^{⊠2} must be checked (expected: it equals ϑ, i.e. it is H₇-specific).
   - It must also be put through the G0 test.
4. **Existing B₃ pair-basis infrastructure** (`wd_c2_d2_las2_c73_stab_exact.py`) makes T1's n = 3 FULL K₂* and the n = 4 Level-2 computation cheaper. Adopt it.
