# Prover (OSL), round 2: OSL-B is false for every G, and false on 𝒦 for balanced, strictly B-dominant cores; what remains of the PP route is a quantitative 0.34% target

**Lens.** Prove, or kill, the One-Step Lemma OSL(G): α_w(G⊠H) = α_w(G⊠Q) + n·α_w(G).

**Scripts** are in `blackboard/prover_osl/`:
- `o1` is a pure-Python bitset branch-and-bound for maximum-weight independent sets.
- `o4`, `o6` and `o8` use CP-SAT, with every returned set re-checked pairwise.
- `o5` and `o7` are definition-level checks built on `o1`. `o7` enumerates every maximum set J of G, then maximises the core with the B-layer forced into J.
- `o1`/`o5`/`o7` and `o4`/`o6`/`o8` share no code. Neither family imports anything from `port_capacity/` or `redteam/`.
- Every run used CPU only, with `-B -W error` and at most 6 threads. `scratch/` was left empty.

**Tags.** [PROVED] means a complete proof is given here. [NUMERIC] means an exact optimum reported by two independent solvers unless stated otherwise. [CONJ] means a conjecture.

**Prior art** (`archive_search.py`): queries "one-step lemma pendant", "B-layer extendable", "pendant peeling counterexample", "common maximizer strong product" and "OSL-B".
- The only hits are this step's own boards.
- `redteam_round1` (written concurrently) already refutes exact PP for B-dominant cores, e.g. [32,21,10,10,18] with n = 189. It suggested the three-way tie α(Q) = A+D = B+V = B+H as the possible reason baseR5 survives.
- Items 1, 3, 4 and 5–8 below are new. Item 3 kills the tie hypothesis.

---

## 1. OSL fails for general G even with the exact baseR5 core [NUMERIC, two solvers]

**G = weighted C₅ with weights (106, 82, 76, 94, 116), and q = baseR5 (37, 19, 8, 8, 26).**

- α_w(G) = 200, attained only by {0, 3}.
- α_w(G⊠Q) = 9468. The optimal core code is (0,V), (1,D), (2,A), (3,H), (4,B): the Lovász twist, with B placed on the heaviest vertex 4. Vertex 4 lies in **no** maximum set of G.
- The best core value with the B-layer inside {0, 3} is 9394, so δ_∞ = 74.
- The deficit d(n) = α(G⊠Q) + nα(G) − α(G⊠H_n) is 2, 10 and 74 at n = 1, 5 and 1000. `o1` and CP-SAT agree exactly.
- The value 9394 can be checked by hand from the 10 Lovász placements: B on vertex 0 gives 3922 + 1584 + 3888 = 9394, and B on vertex 3 gives 9328. The product code gives 45·200 = 9000.

**A strictly B-dominant core with deficit 1 at every n.** Take q = (10, 9, 9, 9, 9) and G = C₅ with weights (100, 99, 90, 90, 99). Then α(G⊠Q) = 4402, α(G) = 198, and α(G⊠H) = 4401 + 198n.

**Mechanism.** The core optimum is a twisted pentagon. It puts B on a heavy vertex outside every maximum set of a near-uniform G.

**Consequence.** No proof of OSL that quantifies over all G can exist, even for baseR5. Any proof must use the structure of 𝒦 = {H^a⊠Q^b}. Red-team's 1500 random G did not catch this, because the failure needs the C₅ weights to sit within about ±25% of each other, tuned so the heaviest vertex lies outside every maximum set.

## 2. Lemma O.1: the truth of OSL does not depend on n [PROVED]

**Setup.** Fix G and the core q. Let F(n) = α_w(G⊠H_n), where only the new factor carries the pendant weight n. Then:
- F is the maximum of the linear functions w₁(S) + n·w₂(S), where w₂ is the weight of the B∪N layer.
- max w₁ = α(G⊠Q), and max w₂ = α(G), because {B, N} is a clique.

**Claim.** The deficit d(n) = α(G⊠Q) + nα(G) − F(n) is ≥ 0, concave, and has d(0) = 0. It is bounded by δ_∞ := α(G⊠Q) − β(G), where β(G) is the best core value whose B-layer lies inside a maximum set of G. Therefore:
- d is non-decreasing;
- d(n₀) = 0 for one n₀ > 0 forces d ≡ 0. The proof uses concavity through the points 0 < n₀ < n.

So "OSL(G) at some n > 0" ⇔ "at every n" ⇔ β(G) = α(G⊠Q).

**Caveat.** The weights of G ∈ 𝒦 contain n. The lemma concerns only the new factor. This justifies testing members of 𝒦 with a huge pendant weight in the last factor, as `o4` does. It also gives the cheap bound d(n) ≤ min(δ_∞, n·d′(0)).

**Lemma O.2 [PROVED].** If α_w(G⊠Q) = α_w(G)·α_w(Q), then OSL(G) holds: use J ⊗ {B, V}. In particular OSL holds for every weighted perfect G. The proof bounds S∩(K×Q) through a fractional clique cover of G, giving α_w(G⊠Q) ≤ χ̄_{f,w}(G)·α(Q) = α_w(G)·α(Q).

## 3. OSL fails on 𝒦 for balanced, strictly B-dominant cores [NUMERIC]

**Failures of OSL(Q²)**, which do not depend on n and kill exact PP at m = 3 for every n:

| q (B,A,V,H,D) | Shape | δ_∞(Q²) | α(Q³) | Verified by |
|---|---|---|---|---|
| **(9, 8, 7, 7, 8)** | **zero-double-hit (a+d−h, a, h, h, d) with a = d = 8, h = 7; three-way tie α(Q) = 16; strictly B-heaviest** | 48 | — | CP-SAT only. The pure-Python `o7` check did not finish in about 25 min and was stopped |
| (14, 11, 12, 12, 11) | strict | 264 | 19304 | CP-SAT and `o7` agree. `o7` enumerates both maximum sets of Q², the two Lovász codes, each giving β = 19040 |
| (10, 9, 7, 8, 7) | strict | 60 | — | CP-SAT |
| (15, 12, 12, 14, 12) | strict | 84 | — | CP-SAT |
| (14, 11, 11, 11, 11) | strict | 198 | — | CP-SAT |
| (7, 4, 6, 6, 6) | strict | 43 | — | CP-SAT |

Strict cores also fail OSL(H⊠Q) and OSL(H²) at the n listed in `o6_near_out.txt`. With ties, even OSL(H) fails: for (11, 5, 7, 6, 11) with n = 15, `o5` gives α(H²) = 1094 < Z₂ = 1096.

**Survivors.** OSL(G = Q) holds for **all 4676** B-dominant cores with entries ≤ 7 (`o3`). Over all 3125 cores in [1,5]⁵ there are 43 failures, all with q_B < max(q_V, q_H).

**Consequence.** Neither B-dominance nor the three-way tie (balance) makes OSL hold on 𝒦. baseR5's exact PP at m ≤ 3 is numerical, not structural.

## 4. How far baseR5 is from failing, inside its own family [NUMERIC, CP-SAT]

The family is q(h) = (45−h, 19, h, h, 26), with a = 19, d = 26 and n = 322. baseR5 is h = 8.

| h | OSL(Q) | OSL(Q²) | α(Q³) |
|---|---|---|---|
| 8–13 | holds | holds | 94453 … 99913 |
| 14 | holds | **fails**, δ = 624 | 101941 |
| 16 | holds | **fails**, δ = 1560 | 105997 |
| 19 | holds | **fails**, δ = 2184 | 112081 |

- H, H⊠Q and H² at n = 322 all hold for every h = 9–14, including h = 14, where Q² already fails. The heavy pendant makes the H-members *more* robust than the pure-core member Q².
- The failure threshold drops from h > 19 at level 1 to h = 14 at level 2.
- So the binding constraint is the pure-core chain OSL(Q^b). This is a statement about Q alone: some optimal Q^{b+1} code has a B-section, at one coordinate, that lies inside an optimal Q^b code.

**[CONJ]** The threshold h*(b) keeps falling with the level b. As b grows, words of Q^b concentrate into exponentially many near-equal weights, which is exactly the near-uniform twisted-pentagon configuration of §1. So exact PP for baseR5 most likely fails at some finite m. Only the asymptotic statement PP∞ can survive. The first exact test needs α_w(Q⁴), which is out of reach.

I tried bounding β(Q³) with the fractional-clique-cover splits of q, namely q = 15·1_BA + 4·1_AV + 4·1_VH + 4·1_HD + 22·1_DB and the path cover of A-V-H-D. Both are far too weak (≥ 4.6M) to decide OSL(Q³) against α(Q⁴) ≥ 4,363,921.

## 5. Deficit-tolerant recursion [PROVED]

Let δ(G) := α(G⊠Q) + nα(G) − α(G⊠H) ≥ 0. Suppose δ(G) ≤ ε·α(G⊠Q) for every G ∈ 𝒦. Then the recursion gives

f(a,b) ≥ (1−ε)·f(a−1, b+1) + n·f(a−1, b),

where f(a,b) = α(H^a⊠Q^b). Unrolling gives

α_w(H^m) ≥ Σ_j C(m,j) (1−ε)^j n^{m−j} α_w(Q^j),

hence **Θ_w(H) ≥ n + (1−ε)·Θ_w(Q) ≥ 322 + (1−ε)·45.70558**.

This beats C23 iff **ε < ε\* = 0.15620 / 45.70558 = 0.3418 %**.

**This is the correct replacement target for "OSL on 𝒦".** Exact OSL is not needed, only uniformly small relative deficits. Observed values:
- 0 for baseR5 at levels ≤ 2;
- the relative deficits δ/α(G⊠Q) in failing cores are 0.25–1.4%. Examples: 264/19304 = 1.37%, and 624/101941 = 0.61% at h = 14.

So the decisive question for PP∞ is whether baseR5's level-b deficits stay below 0.34%.

## 6. Rigidity lemma: product-of-pairs B-forests cannot beat the square [PROVED]

**Statement.**
- Suppose a B-forest family (Lemma PP-R) has, for every S ⊆ [m], C_S = Lov^{M_S} × {B,V}^{S∖V(M_S)}, a full product over some matching M_S of S. Here Lov is any Lovász-type pair code containing BB.
- Then M_S = {e ∈ M_[m] : e ⊆ S}, a single global matching.
- Hence the family is the fixed-pair product of W₂ = {BB, AV, VD, HA, DH, VN, NV}. Its rate is ≤ √134,753 = **367.087**.

**Proof.**
1. Fix k ∈ S, matched to p(k). Take the word that is B everywhere except AV on one other pair (i, j) ∈ M_S. It lies in C_S.
2. Delete its B at k. Deletion closure puts the result in C_{S∖k}. There A at i must be matched to the unique V at j, so (i, j) ∈ M_{S∖k}.
3. Take a word with V at an unmatched u and B elsewhere. It forces u to stay unmatched in M_{S∖k}.
4. p(k) carries B in every word of C_S whose k-letter is B. If p(k) were matched in M_{S∖k} to some u, every such word would need B at u as well. Step 2 rules out u being M_S-matched, and step 3 rules out u being M_S-unmatched, since then the word can carry V at u. So p(k) is unmatched in M_{S∖k}.
5. Therefore M_{S∖k} = M_S ∖ {k p(k)}. Induct down from [m]. ∎

**Meaning.** A pattern-mixing family must be **non-product inside each pattern**. Its non-B tokens must be correlated across pairs, as in the true Q³ optimum 94453 > 2089·45. This is why every matching or substitution construction collapses to 367.087, the S2a value.

## 7. "Cleverer decompositions": all checked, none gives an unconditional bound

1. **Shifting s units of weight between N and the core B** (both allowed by monotonicity of Θ_w).
   - Moving weight to the core: rate = 322 − s + √((37+s)² + 720). Already s = 1 gives 367.519, below 367.5494. The Lovász gain exists only for s < 4.
   - Lowering q_B to 37 − t removes the Q² gain for t > 0.87.
   - So baseR5's core numbers are pinned, and the margin is thin in every direction.
2. **Peeling N in only a fraction f of the coordinates.** This gives at most (n+θ)^f · 367^{1−f}, and it still needs PP on those coordinates. Since Z_m^{1/m} < C23⁵ for every m ≤ 15, no finite block decides anything.
3. **Using A and D.** Every induced subgraph of H that misses a pentagon vertex is perfect with α ≤ 367. Adding edges to H only lowers Θ. Merging N into D gives ϑ = 367.589, which needs 99.99% of ϑ.
4. **Labelling patterns with extra coordinates**, whether as H-words or via Strassen with a K̄_{c(k)} factor. The labels cost exactly the binomial entropy h(ρ). That entropy is the entire gain over 367, so the rate is < 367.

**Conclusion.** An unconditional bound above 367.54938 needs either of:
- ε-OSL with ε < 0.3418% on 𝒦;
- an explicit B-forest family whose per-pattern codes are non-product (§6) with core rate > 45.5494.

## 8. Status

| Item | Status |
|---|---|
| OSL-B for all G | **FALSE**, even with q = baseR5 (§1) |
| OSL on 𝒦 for B-dominant or balanced cores | **FALSE** (§3) |
| OSL on 𝒦 for baseR5 | holds at levels ≤ 2. [CONJ] It fails at some higher level (§4) |
| PP∞ for baseR5 | **OPEN**. It reduces to the 0.3418% ε-OSL target (§5) or to a non-product B-forest (§6) |
| ϑ | pendant-additive (red-team), so blind to the question |

## 9. Late outputs (appended when the runs finished)
- `o8_sweep_H.txt` (n = 322): H, H⊠Q and H² have deficit 0 for every h = 9–14.
- `o7` for (9, 8, 7, 7, 8), b = 2 was stopped unfinished. That failure therefore rests on CP-SAT alone. The (14, 11, 12, 12, 11) failure has two solvers.

## 10. Answers to the coordinator's three angles

**(i) Asymptotic restriction (Strassen/Zuiddam).**
- "Every spectral point f satisfies f(H) ≥ n + f(Q)" is equivalent to (Q⊔K̄_n)^k ≤ H^k ⊠ K̄_{e^{o(k)}}. In words: an e^{o(k)} colouring of the conflict graph of the natural map (bulk ↦ N) on near-optimal source codes.
- Conflicts arise between words x ∈ C_S and y ∈ C_T. They need L_x ⊆ T, L_y ⊆ S and agreement on S∩T. For i.i.d. or product-like codes, each word has e^{+0.29k} conflicts (exponent estimate in nats: h(ρ) + (ρ/2)·ln 5 − 2·0.043·|ln ρ| − ρ²·|ln 0.6| ≈ +0.29). So expurgation or colouring is exponentially lossy.
- The only lossless repair is the cube merging of PP-R: a B-word *is* its bulk images. This is exactly OSL.
- What survives is the deficit-tolerant form of §5: uniform relative OSL deficit < 0.3418%.
- No direct proof is available. The coherent next computation is the relative deficit at level 3 for baseR5-family cores with h ≥ 14, where α(Q⁴) is still out of reach, or for smaller cores where α(Q⁴) can be closed.

**(ii) Does the baseR5 tie force exact PP for all m?** No as a structural law.
- (9, 8, 7, 7, 8) has exactly the tie shape (a+d−h, a, h, h, d) and is strictly B-heaviest, yet it fails OSL(Q²), so exact PP fails at m = 3 for every n.
- Within baseR5's own (a, d) = (19, 26) family, exact OSL(Q²) holds only for h ≤ 13 (§4). baseR5's survival is numeric margin (h = 8 against a threshold of 14 at level 2), not an identity.

**(iii) Weaker peeling on a fraction of coordinates.** No. It gives at most (n+θ)^f·367^{1−f}, and it still needs PP on that fraction (§7.2). Shifting weight between N and the core B also loses: s = 1 already gives 367.519 (§7.1).

**Bottom line.** No unconditional bound above 367.549380 was obtained. The PP route now reduces to one quantitative statement about the pure-core chain: relative OSL(Q^b) deficits below 0.3418%, or a non-product B-forest (§6).
