# Port capacity, round 1: the ϑ–Θ gap on "bipartite + few ports" graphs

**Lens.** Theorist on the "bipartite + ports" structure of the best 5D vertex sets (G₇₁₀ and the baseR5 quotient H₆).

**Scripts.** All in `blackboard/port_capacity/` (p1–p9). Each was run with `python -B -W error`, on CPU, and re-checks every reported independent set pairwise, using code that shares nothing with the solver call.

**Status tags.**
- [PROVED]: a complete proof is given here.
- [NUMERIC]: an exact solver optimum, or a verified feasible code.
- [CONJECTURE]: open.

---

## 0. Summary

1. **Pendant-peeling reduction.** On the baseR5 quotient H₆ = C₅(B,A,V,H,D) + pendant N, the Shannon capacity question collapses to a 5-vertex weighted pentagon Q = C₅(37, 19, 8, 8, 26), the "core".
   - **Upper side [PROVED, elementary, every finite m]:**
     α_w(H₆^m) ≤ Z_m := Σ_j C(m,j)·α_w(Q^j)·322^(m−j),
     and therefore Θ_w(H₆) ≤ 322 + Θ_w(Q).
   - **Lower side [NUMERIC, exact].** The bound is attained with equality at m = 1, 2, 3: 367, 134,753 and 49,496,015. These are exactly the known Stage-20/36 optima, which now appear as "disjoint-union numbers".
   - **The core already clears C23 [NUMERIC, exact, hand-checkable].** α_w(Q²) = 2089, so Θ_w(Q) ≥ √2089 = 45.70558 > 45.5494 = C23⁵ − 322.
   - **Therefore**, the conjecture **PP∞** (Θ_w(H₆) = 322 + Θ_w(Q)) implies
     **Θ(C₇) ≥ (322 + √2089)^{1/5} = 3.2591177 > 3.2588407547 (C23).**
   - The only thing separating baseR5 itself from beating C23 is the lower half of pendant peeling.
2. **Localization [PROVED via Zuiddam duality].** Θ(G) ≤ Θ(G[S]) + χ̄(G − S) for every vertex set S. Consequences:
   - Θ(G₇₁₀) = 32 + Θ(G₆₇₈) exactly.
   - Per-port excess is monotone in the local heavy weight.
3. **Haemers floor [PROVED].** This independently re-derives Track H's Thm H1: every integral rank bound on G₇₁₀ is ≥ 368.
   - New: the blow-up version gives only minrk(G[K̄_k]) ≥ kα + 1, so fractional Haemers is not blocked by the anchor argument.
4. **No first-order gain at fixed power [PROVED].** Ports with large local heavy weight K give only O_m(1/K) per-root gains at any fixed m. This explains why every m ≤ 4 computation sees "nothing".

---

## 1. Prior-art check (mandatory)

Searches run through `archive_search.py`:
- "port coupling trap"
- "quadratic port gain"
- S2a
- Letter.sep
- "weighted C5 blow-up"
- "H_6 port"
- Theta_w
- "C_5[M,1,1,1,M]"
- "pendant peeling"
- "pendant N attached to B capacity"
- "Zuiddam … disjoint union perfect"
- "minrank alpha+1 unique neighbour"
- "37, 19, 8, 8, 26"
- "2089"

### Known (credited)

- **H₆ = C₅ + pendant N.**
  - stage19 `wedge_a_c2.md` L76.
  - c7_frontier_v2 seminar3 **Thm LB-X1(3)**: "peeling the pendant N = 322 off B = 359 leaves C₅(37,26,8,8,19)" — **for ϑ only**. It is used there as a ceiling, 367.82^{1/5} = 3.25932.
- **ϑ balance.** stage38 **Thm H6-BALANCE**: ϑ_w(H₆) − M = ϑ_w(C₅;[a+d−h,a,h,h,d]) − (a+d).
- **S2a identity.** stage20 **Thm C2.1** (S2a, M² + b²) and the "port-coupling trap" at m = 2.
- **Weighted α of H₆ powers.**
  - stage36 T36-2.2/2.3/2.11 give exact α_w(H₆^m) for m ≤ 3 and a FEASIBLE value at m = 4.
  - They also give the merged-N weighted pentagon C₅[359,19,8,8,348] (ϑ 367.5886) and the fuel-burn / port-exhaustion ceilings for **substitution** schemes (S2a, S3b, hetGao ≤ 3.258714517).
- **Heavy-pentagon ϑ asymptotics.** stage36 §2.3: ϑ_w(C₅[M,1,1,1,M]) − (M+1) → 3 − 2√2.
- **Haemers anchor argument.** Track H Thm H1 (this step) proves minrk ≥ 336. My Lemma 4.1 below is an independent re-derivation of the same statement.

### New here (no archive hit)

- **Θ-side peeling.**
  - Finite-m upper bound α_w(H^m) ≤ Z_m.
  - Realization lemma: equality ⇔ a "B-forest" family of optimal core codes.
  - The exact finite-m identities.
  - **α_w(Q²) = 2089 read as Θ_w(Q) ≥ 45.7056 > C23⁵ − 322.**
  - The conditional break of C23 by baseR5 alone.
- **Localization theorem** applied to port graphs; Θ(G₇₁₀) = 32 + Θ(G₆₇₈) as an exact identity.
- **Heavy-edge pentagon capacity data** f(K), and the fixed-m no-first-order lemma.
- **Blow-up Haemers remark**: fractional Haemers is not blocked.

**Diagnosis of why this was missed.** Every prior Θ-side attempt on H₆ was a *product/substitution* scheme (S2a, S3b, hetGao, q = 2 homomorphisms).

- Peeling says the capacity lives in **pattern-mixing codes**: about 12.4% of coordinates are "core" coordinates, placed in a non-aligned way, and the rest are bulk.
- Substitution schemes cannot produce these codes.
- The hidden assumption that failed is "gain must come from a fixed block / letter substitution".

---

## 2. The model

**Weighted quotient (baseR5).** Write H = Q + N:
- Q = C₅(B, A, V, H, D), with B ~ A ~ V ~ H ~ D ~ B;
- N is adjacent only to B;
- weights are w_B = q_B + n, w_N = n, and q on A, V, H, D.

For baseR5: q = (q_B, q_A, q_V, q_H, q_D) = (37, 19, 8, 8, 26) and n = 322. Check: w_B = 359, α_w(H) = 367 = 322 + 45.

The O letter is dominated and is dropped (LB-X1(1)). Θ(C₇)⁵ ≥ Θ_w(H) by the Realisation/Letter.sep substitution framework (the same mechanism as S2a).

**Vertex level.** G₆₇₈ = I′ ∪ X′ ∪ P with |I′| = |X′| = 335 and a perfect matching (script p1).
- All 8 ports have exactly one I′-neighbour.
- Six ports are of type (1,1) and form 3 adjacent pairs: (258,276), (553,670), (575,661).
- Two ports, 636 and 690, have 1 I′-neighbour and 5 X′-neighbours.
- There are no triangles; the 32 isolated vertices are I ∩ X.

Track H's own (S₁, S₂) choice gives 8 pairwise non-adjacent ports. Both decompositions are valid.

**Local heavy weight (p3).**
- For the (1,1) ports, d = |N_X(anchor)| = 5 or 6.
- For the (1,5) ports, the roles swap: the gadget is the heavy pentagon with K = 5.
- Per-port ϑ excess f_ϑ(5..6) ≈ 0.179–0.181, and 8 ports give ≈ 1.45. This matches ϑ(G₇₁₀) − 367 ∈ [1.42, 1.70] [NUMERIC consistency].

---

## 3. Theorems

### Thm PC-2 (Localization) [PROVED]

**Statement.** For every graph G and every S ⊆ V(G):

Θ(G) ≤ Θ(G[S]) + χ̄(G − S).

**Proof.**
1. By Zuiddam (2019), Θ(G) = min over F ∈ Δ(𝒢) of F(G). Each F is ⊔-additive, monotone under cohomomorphism, and satisfies F(K̄_c) = c.
2. The identity map is a cohomomorphism G → G[S] ⊔ G[V∖S]: non-edges stay non-edges.
3. A clique cover with c cliques is a cohomomorphism G[V∖S] → K̄_c.
4. Hence F(G) ≤ F(G[S]) + χ̄(G − S) for every F. Minimising over F gives the claim. ∎

**Corollaries.**
- **(a) Isolated vertices are exactly additive.** Θ(G ⊔ P) = Θ(G) + α(P) for perfect P. In particular **Θ(G₇₁₀) = 32 + Θ(G₆₇₈)** exactly. So the "32 + α_w(H′^m)^{1/m}" bookkeeping in `asymptotic_constructor/` is lossless.
- **(b) Monotonicity.** f(K) := Θ(C₅[K̄_{(K,1,1,1,K)}]) − (K+1) is non-increasing in K, so τ := lim f(K) exists and lies in [0, 3 − 2√2].
- **(c) Port gadgets.** For G = B ∪ P with a perfect matching μ on the bipartite core B, and T a union of μ-edges:
  Θ(G) − α(G) ≤ Θ(G[P ∪ T]) − |T|/2.

### Thm PP-UB (Pendant-peeling upper bound) [PROVED, elementary, every m]

**Statement.**

α_w(H^m) ≤ Z_m := Σ_{S⊆[m]} α_w(Q^{|S|})·n^{m−|S|} = α_w((Q ⊔ K̄_n)^m).

Hence Θ_w(H) ≤ n + Θ_w(Q).

**Proof.**
1. Take an H-word x with light positions L (letters A, V, H, D), B-positions R and N-positions.
2. Its weight is Π_L q · (q_B+n)^{|R|} · n^{#N}. Expanding the product gives Σ_{U⊆R} w_Q(x|_{L∪U}) · n^{m−|L∪U|}.
3. Fix S. Every H-word with L ⊆ S ⊆ L∪R contributes the Q-word x|_S.
4. Two such words agree-or-conflict outside S, because their letters there lie in {B, N}, and B ~ N, B = B, N = N.
5. So H-separation must happen inside S. Their restrictions are therefore distinct and Q-separated, and form an independent set of Q^S.
6. Sum over S. ∎

### Lemma PP-R (Realization) [PROVED]

**Statement.** α_w(H^m) is the maximum of Σ_S w_Q(C_S)·n^{m−|S|} over families {C_S}, where:
- each C_S ⊆ Q^S is independent;
- the family is closed under B-deletion: (S, c) with c_k = B gives (S∖k, c|_{S∖k});
- each element has a unique maximal B-extension, i.e. the family is a disjoint union of B-cubes ("B-forest").

**Proof.** Each H-word is exactly one B-cube with N-padding.
- Conflicts between two cube-tops would force a double-covered element.
- They could also force two conflicting words inside one C_S.

Both are excluded. ∎

**Consequence.** PP holds with equality at m ⇔ there is a B-forest whose codes C_S are all optimal.

### Numeric facts [NUMERIC, CP-SAT OPTIMAL unless marked]

**(i) Core pentagon Q = (37, 19, 8, 8, 26).**
- ϑ_w(Q) = 45.817754. This equals 367.817755 − 322, as ϑ balance predicts.
- α_w(Q) = 45.
- **α_w(Q²) = 2089**, root 45.70558.
  - Witness: the Lovász code {BB, AV, VD, HA, DH}, with weight 1369 + 152 + 208 + 152 + 208.
  - Pairwise separation was checked by hand.
- α_w(Q³) = 94,453 (root 45.54128).
- α_w(Q⁴) ≥ 4,363,921 = 2089² (FEASIBLE; upper bound 4,814,691).

**(ii) Exact identity α_w(H₆^m) = Z_m for baseR5 (p6).**

| m | α_w(H₆^m) | Matches |
|---|---|---|
| 1 | 367 | — |
| 2 | 134,753 | R10A / S2a |
| 3 | 49,496,015 | Stage 36 |

The m = 3 optimal code has 21 words (dumped).
- Its 10 N-free words form an **optimal Q³ code**.
- Its B-deletions plus the N-padded words reproduce optimal C_S for every S ⊆ [3]. For example, C_{12} = {BB, VA, AH, DV, HD} has weight 2089.

**(iii) Other single-port families.** The identity was verified at:
- d = 1, M ∈ {3, 4, 6, 10}, m = 2, 3: α_w(H₆³) = M³ + 3M − 4 = α((C₅ ⊔ K̄_{M−2})³).
- d = 2, M ∈ {4, 5, 8, 12}, m = 3.

**(iv) Random weights (p8/p8b).**
- m = 2: 30/30 exact.
- m = 3: 39/40 exact. **There is one genuine failure:** q = [4,4,6,6,5], n = 20 gives 29,971 < Z₃ = 30,146.
- **B-dominant regime** (q_B ≥ the other q, n ≥ q_B), m = 3: **40/40 exact**. baseR5 is B-dominant.
- **baseR5 at m = 4 (p9, 600 s CP-SAT, hinted with the H₆²⊗H₆² product, independently re-verified) [NUMERIC]: α_w(H₆⁴) ≥ 18,185,407,553.**
  - This is a **new record**: +1,182,152 over the Stage-36 value 18,184,225,401.
  - It is 99.9995% of the PP prediction Z₄ ≥ 18,185,491,137. The proved ceiling is Z₄ ≤ 18,181,127,216 + α_w(Q⁴) with α_w(Q⁴) ≤ 4,814,691.
  - This is consistent with PP at m = 4; the solver did not close the gap.
- m = 4 at d = 1 (core = uniform C₅, *not* B-dominant): CP-SAT reaches 101 vs Z₄ = 104 and 302 vs 305, both FEASIBLE and unresolved. A hand argument suggests that exact m = 4 PP fails for the uniform core: cross pairs such as {2,3} cannot keep the Lovász optimum while respecting B-closure.

**(v) One-step lemma α_w(G⊠H) = α_w(G⊠Q) + n·α_w(G) is false in general** (p7). Counterexample: G = C₅ with weights [2,3,4,3,1], q = [2,3,4,4,3], n = 1 gives 48 < 49. So PP cannot be proved by naive induction over arbitrary G.

### Conjecture PP∞ (baseR5) [CONJECTURE]

**Statement.** Θ_w(H₆; baseR5) = 322 + Θ_w(Q).

**If true:** Θ(C₇) ≥ (322 + 45.70558)^{1/5} = **3.2591177 > C23 = 3.2588407547**.
- The ceiling of this line is (322 + ϑ_w(Q))^{1/5} = 3.2593165.

**PP-predicted rates, finite form.** Z_m^{1/m} (using only the product lower bounds 2089^{j/2} and 94,453 for α_w(Q^j)) is:

| m | Z_m^{1/m} | vs C23⁵ = 367.54938 |
|---|---|---|
| 4 | 367.224 | below |
| 8 | 367.398 | below |
| 15 | 367.5417 | below |
| 16 | 367.5536 | above |
| 32 | 367.640 | above |
| 64 | 367.675 | above |

So **any H₆^m code (baseR5 weights) with weight ≥ (C23⁵)^m certifies Θ(C₇) > C23 at d = 5m.**

PP-consistency needed for that, as a fraction of Z_m:

| m | Fraction of Z_m required |
|---|---|
| 16 | 99.98% |
| 32 | 99.21% |
| 64 | 97.84% |
| 96 | 96.52% |

The required fraction falls further at larger m. This is a finite, constructive target that substitution schemes provably cannot reach (fuel burn), because it needs *non-aligned pattern mixing*.

### Lemma 4.1 (Haemers floor) [PROVED; independent re-derivation of Track H Thm H1]

**Statement.** Suppose:
- J and J′ are maximum independent sets;
- v ∉ J ∪ J′ has N(v)∩J = {j} and N(v)∩J′ = {j′};
- j ≁ j′.

Then minrk_F(G) ≥ α(G) + 1 for every field F.

**Proof.**
1. With rank α, the J-rows form a basis with M_JJ = Id. This forces row_v ∝ row_j. Likewise row_v ∝ row_{j′}.
2. So row_j ∝ row_{j′}, which gives M_{j,j′} ≠ 0. This contradicts j ≁ j′. ∎

**For G₇₁₀.** Ports 258, 276, 553, 575, 661, 670 satisfy the hypotheses. So every integral rank-type bound on G₇₁₀ is ≥ 368 > C23⁵.

**Blow-up version (new).** The same argument on G[K̄_k] gives only minrk ≥ kα + 1 (R_i ∩ R_x = 0 argument). Fractional Haemers is therefore **not** excluded by anchors.

Combined with the far-port refinement minrk ≥ α + max(k₀, k₁), proved via the I- and X-Schur complements:
- G₆₇₈ has **no** pair of "far" port clusters (p3), so only +1 is certified.
- Whether Haemers can beat ϑ on G₇₁₀ stays open on the integral side.

### Lemma 4.2 (No first-order gain at fixed m) [PROVED]

**Statement.** For P_K = C₅ with weights (K,1,1,1,K), each fixed m and every K ≥ m:

α_w(P_K^m) ≤ (K+1)^m + 5^m·K^{m−2}.

**Proof.**
1. The all-heavy words are pairwise adjacent, so there is at most 1 of them.
2. If the all-heavy word h₀ is present, each position carries at most 1 single-light word compatible with h₀.
3. Without h₀, the total is < (K+1)^m for large K.

So the per-root excess is O(5^m/(mK)) → 0. ∎

**Exact pattern.**
- α_w(P_K²) = (K+1)² + 1.
- α_w(P_K³) = (K+1)³ + 2K (OPTIMAL for K = 1, 2, 3, 6).

**Heavy-pentagon data (p2).** The excess f(K) ≥ fixed-m root − (K+1), compared with f_ϑ(K):

| K | Lower bound on f(K) | f_ϑ(K) |
|---|---|---|
| 2 | ≥ 0.1623 | 0.1966 |
| 3 | ≥ 0.1408 | 0.1872 |
| 6 | ≥ 0.0807 | 0.1789 |
| ∞ | — | 0.1716 |

The m = 2, 3 blow-up and weighted values are equal (K = 2, 3). No independent-copy advantage was seen.

---

## 4. Design target for new 5D / 6D vertex sets

Under PP, a quotient of the form "core Q + pendant bulk n" has Θ_w = n + Θ_w(Q). Its excess over α is that of a *small* core: total core weight ≈ 98, not 367.

For a zero-double-hit H₆ core Q = (a+d−h, a, h, h, d):
- α_w(Q) = a + d;
- S2a gives α_w(Q²) = (a+d)² + h².

So the core-capacity excess is ≥ √((a+d)² + h²) − (a+d) ≈ h²/(2(a+d)). Compare the S2a/substitution view, where the gain is h²/(2M) with M = 367.

**Target.**

h²/(2(a+d)) ≳ C23⁵ − α_w(H) = 0.5494 (for α_w(H) = 367)

This requires:
- h = 8 ⇒ a + d ≤ 58 (baseR5 has a + d = 45 ✓, margin 0.156);
- h = 9 ⇒ a + d ≤ 73.

This assumes PP∞, or more generally capacity additivity across a heavy pendant.

**New sets should maximise port size h relative to the X-mass a + d hitting the swapped ports.** They should not maximise h relative to M. Several far ports then add their core excesses, if PP extends to multi-pendant quotients [CONJECTURE].

---

## 5. Experiments that would confirm or kill

1. **Confirm (constructive).** Build an explicit H₆^m code for baseR5 with weight ≥ 367.54938^m, using non-aligned pattern mixing:
   - patterns S of density ≈ 0.124;
   - near-optimal Q^S codes arranged as a B-forest (Lemma PP-R).

   Targets: m = 32 needs 99.2% of Z₃₂; m = 64 needs 97.8%.

   This could be a structured search over B-forests with Lovász/S2a pair codes on S-dependent pairings plus N-padding repair. Success gives a d = 160–320 certificate Θ(C₇) > C23 with verification identical to S2a (product sets of baseR5 letters).
2. **Test PP at m = 4 and 5 exactly (next).**
   - p9 (600 s CP-SAT on H₆⁴) found 18,185,407,553. That is a new record, 83,584 short of the PP prediction 18,185,491,137.
   - An exact symmetry-reduced ILP for α_w(H₆⁴) and α_w(H₆⁵) vs Z₄ and Z₅ would decide finite PP.
   - **Kill signal:** a deficit ratio α_w(H^m)/Z_m that decays geometrically. A geometric rate below (367.549/367.706) per coordinate kills the baseR5 route; slower decay is harmless.
3. **Map the PP-validity region.**
   - Random B-dominant weights at m = 4.
   - Explain the q = [4,4,6,6,5], n = 20 failure (V and H heavier than B).
4. **Dual side.** Under PP-UB, capping baseR5 below C23 would need Θ_w(Q) < 45.5494. This is impossible because α_w(Q²) = 2089. So **no upper-bound technique can close the baseR5 line below C23 without breaking pendant additivity.** Any such technique would have to show Θ_w(H₆) < 322 + Θ_w(Q): a strict failure of capacity additivity across a pendant, which is a new phenomenon.

Hygiene:
- This track wrote nothing to `scratch/`. The `q_core.py` and `seed_cube_snapshot.bin` currently there belong to other tracks and were not touched.
- No compiled binaries were produced.
- Writes are only under `blackboard/port_capacity*`.
- Inputs were read-only (Step 18 `g710_verts.txt`, `baseR5_data.json`).
