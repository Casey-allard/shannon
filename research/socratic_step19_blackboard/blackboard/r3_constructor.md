# Round 3 — Constructor: short-cycle pairing systems, the order-isomorphic ceiling, and P*

**Scripts:** `r3_construct/` (`c01`–`c10` builders and searches, `v_r3.py` and `v_c5.py` verifiers).
- `v_r3.py` (H₆ words, trie search) and `v_c5.py` (weighted C₅ words, pairwise) share no code with any builder, nor with `verify/v_trackp.py`.
- Every H₆ code was also re-checked with the lead's `verify/v_trackp.py list`.
- CPU only, `-B -W error`, at most 8 threads per job. `scratch/` is empty and no binaries were built.

**Tags:** [PROVED] full proof here · [VERIFIED] two independent checks · [NUMERICAL] one solver or search · [CONJECTURE].

**Prior art** (`archive_search.py`): "mutual nearest neighbor pairing", "cyclic order top function successor", "order-isomorphic skeleton family", "zone determined matching preference", "short cycles top relation", "B-forest pattern code consistency", "Kraft prefix code insertion closed language", "cherry dyadic hierarchy mutual top", "certification singleton zone pendant", "circular order chirotope triple orientation".
- The only hits were this step's own boards: Track P §3, Prover §6 and the r3 dual/mechanism boards.
- Everything below is new, except where it is credited.

---

## 0. Bottom line

1. **No code reached 367.549380.**
   - Best explicit short-cycle code (dyadic mutual-top family): 367.1500 at m = 4 [VERIFIED]. It decreases to 366.1636 as m → ∞ [PROVED, exact recursion].
   - For P*, new exact optima: α_w(P*⁴) = **18,172,133,441** (367.15672) and α_w(P_R⁴) = **12,620,017,857** (335.16989, i.e. 367.16989 with +32) [VERIFIED: CP-SAT OPTIMAL plus `v_c5.py`].
   - New P* lower bound: α_w(P*⁵) ≥ **6,674,139,634,159** (367.18003, 44 words) [VERIFIED: CP-SAT FEASIBLE plus `v_c5.py`]. The CP-SAT bound is 7.035·10¹². This is above the products α₄·367 (367.1254) and α₃·α₂.
2. **Short cycles cannot carry the excess, under any of the structures the lead proposed.** The theorems, each detailed in a later section:
   - **(A) Cyclic rigidity [PROVED].** If every pattern's top function is defined and injective, the preference system is a cyclic order. Then every top function is the single |S|-cycle. Short cycles therefore force "tree" elements.
   - **(B) Order-isomorphic ceiling.** Track P's whole marked-skeleton class equals the class of gap-closed core languages K ⊆ Q*, and its asymptotic rate is 322 + growth(K).
     - **Segment Lemma [PROVED]:** every VH-free segment has at most one open gap.
     - **Theorem B′ [PROVED]:** words whose segments are all open weigh at most (s+1)·45^s.
     - **Conjecture B:** growth(K) ≤ 45, so the class converges to **367**. Supported by exhaustive-style searches (automata up to 16 states, free block languages up to block length 5): the maximum found is exactly 45, attained by many Kraft-critical languages.
     - This explains Track P's peak at m ≈ 13 and the subsequent decay as structural, not a truncation artefact.
   - **(C) Pair-based families.**
     - Zone-determined matchings are exactly mutual-top pairs of a preference system [PROVED].
     - Their expected coverage F is given by an exact formula [PROVED].
     - The best binary hierarchy gives F = 0.73222, and its rate is **≤ 367.51642 even if unmatched elements got 45 for free** [exact DP]. The realisable value is 366.1636.
     - The first-order requirement is F ≳ 0.77.
   - **(D) Certification lemma [PROVED].** A word must carry N at every position where a compatible one-AD extension of it exists. So "V-singleton" status is never free. This is the general form of Prover §6's rigidity.
   - **(E) Every 3-pattern is below threshold [VERIFIED]:** α_w(Q³)^{1/3} = 45.5413 < 45.5494. So 3-cycles cannot help, whatever the realisation.
3. **For P*, the redirected target:**
   - **WPSS is false.** α_w(P*³) = 49,475,407 > 134,753^{3/2} = 49,466,099, and α_w(P*⁴) > 134,753² [VERIFIED]. The same holds for P_R. So Θ_w(C₅[w]) > √α_w(C₅[w]²) for both route pentagons.
   - **ϑ type of P*:** p* ≈ (B .701, A .013, V .010, H .0085, D′ .267). At p*, C23 needs the fixed-type capacity to be within **1.1·10⁻⁴ nats** of log ϑ(C₅,p*) − Σp log w = 0.14175. Expurgated random coding at p* gives only ≈ 0.039.
   - **Transfer [PROVED]:** every P* code expands to an H₆ code (D′ → {D, N}), so the caps in A–D bound the corresponding P* structures.
   - **P*-specific certification:** in P*, a zone can block only A (through D′) and H (through B). One-letter D-extensions are impossible, because D′ = D.
   - **Self-similar induced unions** inside P*^b, b = 2, 3, give nothing beyond products (367.000 and 367.085) [NUMERICAL].

---

## 1. Theorem A: injective tops force a cyclic order [PROVED]

**Setting.** As in Track P Lemma T:
- a ⇒_j b iff some single-pair word with VH at j and AD at a has B at b;
- ⇒_j has no 2-cycles;
- f_S(j) is the unique ⇒_j-source of S∖{j}, when one exists.

**Theorem.** Suppose f_S(j) is defined for all S with |S| ≥ 3 and all j ∈ S, and f_T is injective for every 3-set T. Then there is a cyclic order on [m] such that f_S(j) is the cyclic successor of j in S, for every S and every j. In particular every top function is a single |S|-cycle.

**Proof.**
1. Take S = {j, a, b}. The source condition gives a ⇒_j b or b ⇒_j a, and no 2-cycles makes it exactly one. So ⇒_j is a tournament.
2. A 3-cycle a ⇒ b ⇒ c ⇒ a would leave S = {j, a, b, c} with no source. So ⇒_j is transitive, i.e. a linear order <_j, and f_S(j) = min_{<_j}(S∖{j}).
3. On a 3-set T, f_T is fixed-point-free and injective, hence a 3-cycle. Write [a, b, c] when f_T = (a→b→c→a). This relation is total, cyclic and asymmetric, and k <_j l ⇔ [j, k, l].
4. Transitivity of <_a gives [a,b,c] ∧ [a,c,d] ⇒ [a,b,d], which is the transitivity axiom of a circular order.
5. In a circular order, the <_j-minimum of S∖{j} is the first element of S after j. ∎

**Consequence.** Any pairing system with short cycles must have pattern-elements whose top is not reciprocated: tree vertices.
- Track P's families are the cyclic case.
- Every 1D, hierarchical or other "local" system has trees.

## 2. Certification lemma (D) [PROVED]

**Lemma.** Let x and y be code words with L(y) = L(x) ∪ {a}, y_a ∈ {A, D}, J(y) ⊆ L(x), and x, y compatible on L(x). Then x_a = N.

**Proof.** If x_a = B, then x and y are confusable at every coordinate:
- on L(x) by assumption;
- at a, because B ~ A and B ~ D;
- elsewhere, because fillers are pairwise confusable. ∎

**Consequence.**
- A config "context + V_u" must carry N on every a for which "context + Lovász pair (u, a)" is a code word.
- So an unmatched element u is V-capable only if its potential partners are absent from S, or are blocked by lights of the context (anchors).
- With Lovász-pair contexts, anchors are lit with weighted probability ≈ 720/2089 ≈ 0.345. Tree vertices then realise ≈ 37 + 8·0.345 ≈ 39.8, a loss of −0.13 nats against the needed +0.012.

## 3. Pair-based families: exact reduction and caps

**Zone matchings [PROVED].** Suppose C_S ⊆ Lov^{M_S} × {B,V}^{rest} with M_S certified by single-pair zones.
- Then admissible pairs are disjoint for all S iff, for each j, the "killing" relation is a tournament.
- M_S is then the set of mutual sources. With linear orders these are mutual top choices. Non-transitive tournaments only lose.

**Exact coverage [PROVED].** For S ~ Bernoulli(ρ), with x = 1 − ρ:

F = (2ρ/m) Σ_{a<j} x^{|P_j(a) ∪ P_a(j)|}

**Rate bound [PROVED].** W ≤ Σ_S 2089^{|M_S|} 45^{|S|−2|M_S|} 322^{m−|S|} = 367^m · E_{Bern(45/367)}[(2089/2025)^{|M_S|}].
- To first order this needs F ≥ 0.779.
- The fluctuation correction is O(10⁻⁵) per coordinate.

**F for specific systems** (ρ = 0.1226):

| System | F | Status |
|---|---|---|
| 1D nearest neighbour (formula 2ρx/(1−x³)) | 0.6629 | [PROVED] |
| 1D nearest neighbour after local search | 0.6776 | [NUMERICAL] |
| Random systems after local search | 0.555 | [NUMERICAL] |
| Dyadic hierarchy | 0.73222 | `c04`, `c05` |

- **Every binary hierarchy:** |Z| = n_v − 2 regardless of tie-breaks [PROVED]. An exact DP over all binary hierarchies returns the dyadic value 0.7322150 [PROVED by DP, `c05`].
- **Continuum, constant split ratio r:** F = 2r(1−r)/H(r) ≤ 1/(2 ln 2) = 0.7213 [PROVED].
- Local search from the dyadic system never improves it [NUMERICAL].

**Rates for the best binary hierarchy** (exact scalar DP over all split trees, `c06`):

| m | Idealised: every unmatched element = 45 | Realisable: V only with a lit-cherry anchor | Z_m^{1/m} (product LB) |
|---|---|---|---|
| 2 | 367.0872 | 367.0872 | 367.0872 |
| 4 | 367.2213 | **367.1500** | 367.2242 |
| 8 | 367.3795 | 367.0357 | 367.3981 |
| 16 | 367.4892 | 366.6182 | 367.5536 |
| 32 | 367.5157 | 366.2307 | 367.6402 |
| ∞ | **367.51642 < 367.54938** | 366.16364 | 367.7056 |

- On R (pendant 290, +32 isolated) the corresponding values are 367.5172 (idealised) and 366.1691 (realisable).
- **Trend of the realisable family:** W/Z_m per coordinate is 0.99980 (m = 4), 0.99901, 0.99745, 0.99617, 0.99589 (m = 64). This is far below the kill rate 0.999575.

**Explicit codes** (`c07_dyadic_build.py`, files `r3_construct/codes/dyadic_m{2,4,8}.txt`):

| m | Words | W | Rate |
|---|---|---|---|
| 2 | 7 | 134,753 | 367.0872 |
| 4 | 61 | 18,170,807,937 | 367.1500 |
| 8 | 3,769 | 329,356,487,951,626,676,993 | 367.0357 |

- Each has 0 conflicts under both `v_r3.py` and `v_trackp.py` [VERIFIED].
- A negative control (BB, AB, VN) correctly reports 2 conflicts.
- m = 16 gives 14.2M words and W^{1/16} = 366.61818, matching the recursion exactly. The file (620 MB) was not kept; validity is proved, since every C_S is a subset of a Lovász product.

## 4. Order-isomorphic (Track P) class: gap-closed languages

**Equivalence [PROVED].**
- A marked-skeleton family is the same thing as a gap-closed core language K: a light sequence with an open-gap set, where B-runs are allowed exactly in the open gaps, at any length.
- W(m) = Σ_s C(m,s) w(K_s) 322^{m−s}, so the rate tends to 322 + growth(K).
- In the bulk the top relation is the successor path. The cyclic wrap is only a boundary effect.

**Segment Lemma [PROVED].** Every maximal VH-free segment has at most one open gap.

*Proof.* Take two open gaps of the segment with AD letters X between them. Put N ≥ |X| extra B's in the left gap in one word and in the right gap in the other, keeping everything else equal. The two words have equal length, and every coordinate pair is B/AD or equal. So they conflict. ∎

**Normal form.** Each VH letter x_i owns a glued AD head H_i and a glued AD tail T_i. Between units there is one open B-run, or the segment is closed.

**Theorem B′ [PROVED].** If every segment of a word is open, the total weight of such words in K_s is at most (s+1)·45^s.

*Proof.*
1. Two different unit sequences with the same number k of units, comparable at every unit, conflict. Here comparable means heads suffix-comparable and tails prefix-comparable over {A, D}. To see this, align the VH letters and choose the free run lengths so that heads and tails are padded only by B.
2. So distinct sequences are incomparable at some unit, and V/H cannot separate. The cylinder events {ω₁ has prefix H_i^R, ω₂ has prefix T_i}, in a product space with P(A) = 19/45 and P(D) = 26/45, are therefore disjoint. This gives Σ Π wt(H_i)wt(T_i) ≤ 1 for each k.
3. The run-length factor is ν^k β^B C(B+k, k) ≤ 1, where ν = 8/45 and β = 37/45. ∎

**Equality is common.** Each of the following has growth exactly 45:
- {B,V}*;
- (B | VD | HA)*, whose matching polynomial satisfies λ² = 37λ + 360 = (λ − 45)(λ + 8) and is proved independent;
- free languages with tails {D, AA, AD};
- free languages with heads forming a prefix code.

**Conjecture B.** growth(K) ≤ 45 for every gap-closed K, i.e. including closed (rigid) segments.

Evidence [NUMERICAL]:
- simulated annealing over light-DFAs with open flags, n = 4–16 states (`c02`): maximum 45.0 every time;
- free block languages with all blocks of length ≤ 3, 4 and 5, including head blocks (`c03`): maximum 45.0.

Closed segments give finite excess only: K₂ = 2089 and K₃ ≤ 94,453, from rigid all-light words.

**Implication.**
- Track P's construction class is asymptotically **367**.
- Its finite-m peak (367.4156 at m ≈ 13) is the binomial mixture of finite-size excess.
- Raising T cannot fix this. The "short-cycle" escape therefore needs non-order-isomorphic (distance-dependent) zones, which is where §3 and Theorem A apply.

**Cyclic Q^s optima with the cyclic-successor top constraint** (`c01`):
- s = 3: 94,453 (OPTIMAL), using the all-light words AHD, VVV, VDA, HDD, DVD;
- s = 4: ≥ 4,321,937, bound 4.79M.

## 5. Short cycles generally

**Gains above threshold per element** (log, relative to 45.5494):

| Structure | Gain | Note |
|---|---|---|
| 2-cycle | +0.0034 | |
| 4-cycle | ≤ +0.0010 | from the per-S cap ≥ 4,321,937 |
| 5-cycle | ≤ +0.0004 | |
| 3-cycle | **−0.0002** | (E) |
| Long cycle | −0.012 | Conjecture B |
| Tree vertex | −0.012 | ideal |
| Tree vertex | ≈ −0.13 | realisable, by (D) |

By Theorem A, trees vanish only for the cyclic order. Any non-cyclic system therefore needs a tree fraction below about 1–3% together with F ≥ 0.78. No known system comes close.

**Hybrids** (cyclic inside blocks, hierarchical across blocks):
- These reduce to the two cases above.
- Moving a lone element into a sibling block's cycle destroys that block's internal order.
- A first-order estimate gives a net loss (−0.014 log per affected pattern at p_anchor ≈ 0.5).

## 6. P* and P_R (redirect)

**Exact optima** [VERIFIED: CP-SAT OPTIMAL + `v_c5.py`; codes in `codes/pstar_m{3,4}.txt`, `codes/pR_m{2,3,4}.txt`]:

| m | α_w(P*^m) | Rate | α_w(P_R^m) | Rate (+32) |
|---|---|---|---|---|
| 1 | 367 | 367.0000 | 335 | 367.0000 |
| 2 | 134,753 | 367.0872 | 112,289 | 367.0955 |
| 3 | 49,475,407 | 367.1102 | 37,635,823 | 367.1201 |
| 4 | **18,172,133,441** | **367.1567** | **12,620,017,857** | **367.1699** |
| 5 | ≥ **6,674,139,634,159** (`codes/pstar_m5.txt`) | **367.1800** | — | — |

- For comparison, α_w(H₆⁴) ≥ 18,185,404,993 (367.2237). P* lags H₆ already at m = 4.
- To beat C23 from P* needs 99.98934% of ϑ.

**WPSS refuted [VERIFIED].** α_w(P*³) = 49,475,407 > 134,753^{3/2}, and α_w(P*⁴) > 134,753². Likewise α_w(P_R³) > 112,289^{3/2} and α_w(P_R⁴) > 112,289². So the mechanism theorist's WPSS conjecture fails on both route pentagons, which were not among its six test weightings.

**Structure of the P*⁴ optimum** (21 words):
- BBBB carries 91.4% of the weight.
- Four single-light words with D′ fillers: HD′D′B, D′VBD′, D′D′VD′, D′D′D′H. In each, D′ plays the role of N.
- Ten words with A plus one VH.
- Four VH-rich words, and two words with two A's.
- Each VH position has exactly one single-light word. This is the P* analogue of a top function.

**Type-class view** (`c09`):
- P*: ϑ_w = 367.58856, p* = (.701, .013, .010, .0085, .267), log ϑ − Σp log w = 0.14175, against a requirement of 0.14164.
- P_R: ϑ = 335.59036, p* = (.699, .266, .009, .011, .014).
- Within T_{p*}, filler pairs (B, D′) are always confusable. Separations occur only at the 3% light positions, so the per-position confusability is 0.961 and expurgated random coding gives about 0.039 nats.
- Linear (Lovász-type, Z₅-subspace) codes have a uniform letter type in every non-constant coordinate. They cannot live in T_{p*}, so a type-class construction must be nonlinear and B/D′-skeleton-based. That is, it must be PP-like, with D′ = D + N acting as the bulk.

**Transfer [PROVED].** Expanding D′ → {D (26), N (322)} maps a P* code to an H₆ code of equal weight; this is the dual prover's sandwich. Hence:
- every structural cap on H₆ families (A, B′, §3) applies to P* families whose expansion has that structure;
- P* is strictly more constrained. Its zone letter is D′, so it blocks only A (and V), and B blocks only H (and V). A one-letter D-extension can never be certified.

**Self-similar induced unions** (`c10`): x^b ≥ w(I) + Σλ_j x, with I independent and induced, weight-dominated copies of P* inside P*^b.
- b = 2, exhaustive over 5,200 oriented induced 5-cycles: best 367.000.
- b = 3, best 300 of 2,088,250 cycles by λ: best 367.0853 < α_w(P*³)^{1/3}.
- Product copies dominate, and nothing beats the plain optimum [NUMERICAL].

## 7. Open / next

- **Conjecture B** for rigid super-units. The missing step is a Kraft inequality when tails may contain VH, with r = 0 run alignments. A proof would close the order-isomorphic line rigorously.
- **F_max** over all preference systems, not only hierarchies. Showing F_max < 0.77 would close the pair-based line at the idealised level.
- **P*:**
  - The P* rate trend is 367.000, 367.087, 367.110, 367.157 and ≥ 367.180 for m = 1..5. The increments shrink: +0.047, then +0.023.
  - Next is P*⁶ (15,625 vertices), seeded with α₅ × {B,V} and α₃².
- **The only constructive escape left by these results** is a non-order-isomorphic, non-hierarchical, context-dependent pairing. The partner of u would depend on which other pairs are lit; this is allowed because VH/B separations decouple contexts with different VH-sets. That is the next thing to try on P*, where the alphabet is smallest.
