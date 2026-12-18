# Round 4 — CORNER track: codes for the heavy pentagon P_K = C₅[K,1,1,1,K]

Lens: builder. Question: does Θ_w(P_K) − (K+1) approach f_ϑ(K) → 3 − 2√2 = 0.171573, or saturate below?

Scripts and data: `research/06_socratic_steps/socratic_step19_blackboard/r4_corner/`.
- Builders: `c1`–`c12`, `hts_check.py`.
- Verifiers, sharing no code with the builders: `v_patterns.py` (single-block pattern codes, explicit words over every interleaving) and `v_zones.py` (multi-zone codes, explicit words).
- Runs: CPU only, `python -B -W error`, at most 8 workers.

Tags: [PROVED] (proof written here), [VERIFIED] (independent script, exact integers), [NUMERICAL] (solver output, not certified), [CONJECTURE].

Prior-art queries (`archive_search.py`):
- "tournament domain wall light letters heavy pentagon"
- "corner derivative kappa Poisson light symbols"
- "zero-error capacity per unit cost"
- "order-invariant pattern code sparse light support"
- "weighted pentagon K 1 1 1 K excess"

Hits: only this step's r3 boards (N₁ = 2 tournament; κ = 0 "strong form"; port_capacity Lemma 4.2). Nothing on multi-level sparse codes, pattern codes, or the Hu–Tamo–Shayevitz bound on C₅[q].

---

## 0. Verdict

1. **The strong form κ = 0 is false** [PROVED].
   - α_w(P_K^m) ≥ (K+1)^m − K^m + m·K^{m−1} for all K, m.
   - Consequence: lim inf_K [Θ_w(P_K) − (K+1)] ≥ 0.0715.
   - Concatenated blocks carry exponentially many words per typical light support.
2. **Best single-block code Π₅** [VERIFIED]:
   - α_w(P_K^m) ≥ (K+1)^m − K^m + m·K^{m−1} + C(m,4)·K^{m−4} for every K and m.
   - Corner constant: **Θ_w(P_K) − K ≥ c = 1.103400 − o(1)**, i.e. an excess of **0.1034 = 60.3% of 3 − 2√2**.
   - It beats every previously known P_K code for K ≥ 3 (table in §2).
3. **Order-invariant ("1-zone") codes are capped** [VERIFIED exhaustively for levels ≤ 4; level 5 with ≤ 2 strong labels; CONJECTURE beyond]:
   - At most **2 patterns per level**.
   - The exact optimum over levels ≤ 5 is c_oi = 1.10340. Greedy extension to levels 5–6 adds nothing.
   - So any further progress toward ϑ must come from position-dependent ("multi-zone") structure.
4. **Renormalisation: a second gain mechanism** [PROVED reduction + VERIFIED code]:
   - Multi-zone codes are exactly the independent sets of strong powers of a weighted "pattern graph" G(T). The corner problem reproduces itself one scale up.
   - **2-zone codes beat every 1-zone code.** The record is a 2-zone code of zone length 0.689: **c ≥ 1.112804** (excess 0.1128 = **65.7% of 3 − 2√2**).
     - File: `code_2zone_T064.txt`.
     - Verification: `v_zones.py`, 5,877 explicit words at m₁ = m₂ = 6, 0 confusable pairs.
     - CP-SAT returned FEASIBLE, not OPTIMAL, so more is available.
   - Ladder of corner constants: 1 ({B,V}) → 1.0715 (Π₁) → 1.1034 (Π₅, best single block) → **1.1128** (2 zones) → ? ≤ 1.1716 (ϑ).
5. **Upper side: Hu–Tamo–Shayevitz (HTS) is blind on every C₅[q]** [PROVED + VERIFIED, two LP solvers]:
   - f*(C₅[q]) ≥ ϑ_w(q) for every f that is ≥ ϑ on induced subgraphs. This covers ϑ, minrk_F over every field, and all ϑ^a·minrk^{1−a}.
   - minrk_F*(C₅[q]) = χ̄_f = max(α_w, |q|/2) exactly.
   - No corner LP below ϑ was found. **CORNER stays open**: c* ∈ [1.1128, 1.1716].
6. **Transfer to P\*: new record rate 367.324453** [VERIFIED].
   - Single-block (1-zone) pattern codes do not transfer: at most +0.0596 on P*.
   - **2-zone pattern codes do transfer**:
     - **α_w(P\*¹⁶) ≥ 109,849,337,461,015,639,128,190,597,743,108,033,933,569**, rate **367.324453** (zones 8+8, up to level 3 per zone);
     - α_w(P*¹²) ≥ 6,029,844,532,016,759,633,006,235,733,249 (367.303875, levels ≤ 3);
     - α_w(P*¹⁴) ≥ 813,181,068,922,290,354,580,692,803,279,977,121 (367.293612, levels ≤ 2);
     - All checked by `v_zones.py` (87,440 / 5,532 / 16,433 explicit words, 0 confusable pairs, exact weights equal to the builder's).
   - This beats the previous P* record, 367.18003 (constructor, m = 5), by +0.144.
   - It is **55.1% of P\*'s ϑ-excess** (0.5886). The target 367.549380 is still **0.2249 away**; it needs 93.3%.
   - Every P* code is an H₆ code, so Θ_w(H₆) ≥ 367.3245. That is below Track P's direct H₆ rate 367.4156.

---

## 1. Model and the first construction

**Letters.** Cyclic order B, A, V, H, D, with weights K, 1, 1, 1, K.
- Coordinates are confusable iff they are equal or adjacent.
- Heavy B–D is an edge, so all-heavy words are mutually confusable.
- What separates two words, coordinate by coordinate:
  - A separates from D and H;
  - H separates from B and A;
  - V separates from B and D;
  - A separates from H.
- Read this as a sign game. B = weak +, D = weak −, A = strong +, H = strong −, V = strong 0.
  - Opposite signs with at least one strong letter separate.
  - V separates from weak letters only.

**Poisson scale.** Take m = T·K. A word with ℓ light letters weighs K^{m−ℓ}. Let F(T) = lim_K α_w/K^m along such codes. Then Θ_w(P_K) ≥ K + log F(T)/T + o(1).
- The {B,V} code gives F = e^T, i.e. c = 1 (the K+1 baseline).
- ϑ gives c_ϑ = 4 − 2√2 = 1.171573.

**Theorem C1** [PROVED; VERIFIED by `v_patterns.py` on `code_Pi1.txt`, m = 6, K = 2: 857 = formula].
The following code has weight (K+1)^m − K^m + m·K^{m−1}:
- the tournament words D^{k−1} A B^{m−k} and B^{k−1} H D^{m−k} (2 per position);
- every word with at least 2 V's, the rest B.

*Proof.*
- Tournament words at positions k < j:
  - two A-words separate at k: the A meets the other word's prefix D;
  - two H-words separate at k: the H meets the other word's prefix B;
  - A-word at k, H-word at j: they separate at j, where H meets the A-word's suffix B;
  - H-word at k, A-word at j: they separate at j, where A meets the H-word's suffix D;
  - two words at the same position separate there (A against H).
- A word with at least 2 V's has a V outside any single light position, and V separates from both heavies.
- V-words separate among themselves. ∎

**Gain.** The gain over (K+1)^m is K^{m−1}(m − K), which is positive for m > K. At m = 1.602·K the corner constant is c = 1.071465. So κ ≥ log 1.0715 > 0.

---

## 2. Pattern codes and Π₅

**Definition.** A pattern of level ℓ is a choice of light labels λ ∈ {a,v,h}^ℓ and gap letters g ∈ {B,D}^{ℓ+1}. It is realised on every ℓ-subset of positions.
- A pattern set is a code for every m iff no two realisations, over all interleavings with ties, are confusable.
- This is a finite check (`c1`). The verifier `v_patterns.py` repeats it with explicit words on n = ℓ₁ + ℓ₂ positions.
- Weight: Σ_P C(m,ℓ_P)·K^{m−ℓ_P}. In the Poisson limit this is Σ_ℓ n_ℓ T^ℓ/ℓ!.

**Exact optimum over levels ≤ 4** (CP-SAT OPTIMAL, `c2`; levels ≥ 5 are V-only, which is automatically compatible):

**Π₅** = {B|a|D, D|h|B, D|v|B|v|D, D|v|D|h|B|v|B, B|v|B|a|D|v|B|a|D, D|v|D|v|B|v|D|h|B} plus one V-only all-B pattern per level ≥ 5.

- n = (0, 2, 1, 1, 2, 1, 1, …).
- **α_w(P_K^m) ≥ (K+1)^m − K^m + m·K^{m−1} + C(m,4)·K^{m−4}** [VERIFIED: `v_patterns.py code_L4T2.txt`: 0 conflicts over all interleavings; explicit m = 8 code, 0 confusable pairs, weight 82,141 = formula at K = 3].
- Poisson limit: F(T) = e^T − 1 + T + T⁴/24, giving **c = 1.103400 at T = 1.784**.

**Rates** (`c8_table.py`; excess = rate − (K+1), maximised over m):

| K | f_ϑ(K) | old best excess (exact m ≤ 3, theorist) | Π₁ excess (m) | **Π₅ excess (m)** | Π₅ / f_ϑ |
|---|---|---|---|---|---|
| 2 | 0.196558 | **0.162278** (√10, m = 2) | 0.141381 (3) | 0.146346 (4) | 0.745 |
| 3 | 0.187159 | 0.121285 (70, m = 3) | 0.119238 (5) | **0.129653** (6) | 0.693 |
| 6 | 0.178908 | 0.080699 (355) | 0.094005 (10) | **0.116784** (11) | 0.653 |
| 10 | 0.175875 | 0.054823 (1351) | 0.084700 (16) | **0.111431** (18) | 0.634 |
| 20 | 0.173688 | ≈0.03 (m = 3) | 0.077976 (32) | **0.107450** (36) | 0.619 |
| 100 | 0.171991 | — | 0.072750 (160) | **0.104216** (179) | 0.606 |
| ∞ | 0.171573 | 0 | 0.071465 | **0.103400** | 0.603 |

- The finite-K CP-SAT over all pattern sets of levels ≤ 4 (`finite_L4.txt`) returns Π₅ for every m ≳ K.
- Optimal m grows like 1.8K, as the theorist predicted. The light density is ≈ 1.8 light letters per K positions.
- **Rate against m** (K = 20, Π₅ family; `finite_L4.txt`): excess 0.041 (m = 16), 0.070 (24), 0.105 (32), 0.106 (40), 0.096 (50), 0.084 (60). It peaks at m ≈ 36. Fixed blocks then decay back toward 0, so concatenation of the best block is what realises the constant.

---

## 3. Order-invariant codes are capped at about 1.10 [VERIFIED / CONJECTURE]

- **Self-feasible pattern counts**: 2, 10, 48, 224, 1024 at levels 0–4.
- **Lemma 3.1** [VERIFIED, exhaustive CP-SAT, `c6_levelmis.py`]: inside one level, at most **2** pairwise compatible patterns.
  - Checked for ℓ ≤ 4 over all patterns.
  - Checked for ℓ = 5 over all patterns with ≤ 2 strong labels.
  - [CONJECTURE] it holds for all ℓ.
- **Consequences**, conditional on Lemma 3.1 for all ℓ:
  - An order-invariant block has F(T) ≤ 2e^T.
  - Its corner value c_oi(T) ≤ 1 + (ln 2)/T and peaks at finite T.
  - Optimum over levels ≤ 5 (≤ 2 strong labels at level 5): c_oi = 1.10340. Same pattern set; level 5 adds only the V-only pattern.
  - Greedy maximum extension of Π₅ by levels 5 and 6 (`c4_extend.py`): 1 pattern each, the V-only one.
- **Answer to task 2.** Families with exponentially many words per light support do exist. Π₁/Π₅ concatenated over N blocks has ∏ n_{ℓ_b} words per support. That is ≥ 2^{#blocks with a doubled level}, exponential in |L|.
  - The exponential comes only from concatenation. Inside one order-invariant block the per-support count is ≤ 2 (Lemma 3.1).
  - So the corner constant is decided by how blocks interact. Any gain beyond c_oi needs **position-dependent** structure.

---

## 4. Renormalisation: multi-zone codes = strong powers of the pattern graph [PROVED reduction]

**The pattern graph G(T).**
- Vertices: self-feasible patterns, with weight T^ℓ/ℓ!.
- P ~ Q iff some interleaving of their realisations is confusable. This includes P = Q (identity).

**The reduction.**
- A k-zone code is a block cut into k zones. In each zone, every word is a pattern realised on every support of the zone.
- Two such words are confusable iff they are confusable in every zone.
- So **k-zone codes are exactly the weighted independent sets of G(T)^{⊠k}**, and c* ≥ (1/T)·log Θ_w(G(T)).
- As T → 0 a zone is a single position, and G(T) becomes P_K itself. The corner problem is self-similar.

**Results.** The V-only tail is isolated, so F₂ = α(G²) + 2·tail·α(G) + tail², and c₂ = log F₂ / (2T).

| Zone length T | Levels per zone | 1-zone c at T | 2-zone c (total length 2T) | Status |
|---|---|---|---|---|
| 0.5 | ≤ 2 (60 patterns) | 1.0000 | 1.0933; α(G²) = 2.90625 > α² = 2.6406 | OPTIMAL; `code_2zone_T05.txt` [VERIFIED] |
| 0.6 → re-optimised 0.638 | ≤ 3 (109 after domination) | 1.0326 | **1.109934** | FEASIBLE (bound 1.42); `code_2zone_T06.txt` [VERIFIED: `v_zones.py`, m₁ = m₂ = 6, 6,077 words, 0 confusable pairs] |
| 0.8 → re-optimised 0.662 | ≤ 3 | 1.0470 | 1.111309 | FEASIBLE (bound 1.38); `code_2zone_T08.txt` [VERIFIED: 5,977 words, 0 confusable pairs] |
| 0.64 (1,800 s, hinted) → re-optimised 0.689 | ≤ 3 | 1.0356 | **1.112804** | FEASIBLE (bound 1.34); `code_2zone_T064.txt` [VERIFIED: 5,877 words, 0 confusable pairs] |
| 1.0, 3.0 | ≤ 2 only | — | α(G²) > α² (7.5 > 6.25; 111 > 110.25) | OPTIMAL |

**Domination.** If N[v] ⊆ N[u] and w_v ≥ w_u, then (u, x) is dominated by (v, x) in G². So the dominated patterns can be deleted before squaring; 109 of 284 survive.

**A record-type code** is `code_2zone_T08.txt` (the current record `code_2zone_T064.txt` is of the same type): 22 core zone-pairs plus V-only tails. Examples:
- D ‖ D (the all-heavy word survives)
- B|a|D ‖ D|h|B
- D|v|B|v|D ‖ D|h|B|a|D
- B|v|B|v|B|v|B ‖ B|a|D|v|B|a|D

Zone patterns carry up to 2 strong labels and mix A and H. The gain comes from how patterns are paired across the two zones: the same zone pattern appears with several different partners. A concatenated (product) code cannot do that.

**What this shows.**
- 2-zone codes beat concatenation strictly. This is a second, genuinely position-dependent gain mechanism, beyond Π₅'s within-block level doubling.
- The corner constant is a renormalisation limit: c* = lim_{T→0} (1/T)·log Θ_w(G(T)) ≥ sup_{T,k} (1/(kT))·log α_w(G(T)^{⊠k}).
- Each rung so far has added less: +0.0715, +0.0319, +0.0094. That is suggestive of saturation, but it is **not evidence strong enough to decide CORNER**. The 2-zone optimum is not even certified.

**ϑ of the pattern graph** [NUMERICAL, heuristic only]: (1/T)·log(ϑ_w(G(0.5)) + tail) = 1.1527 (levels ≤ 2) and 1.1632 (levels ≤ 3), against c_ϑ = 1.1716.
- This bounds only zone-invariant codes at that scale, not Θ.
- It suggests that the last part of ϑ's corner excess needs structure finer than Poisson length 0.5, i.e. about K/2 positions.

**Finite K for the 2-zone codes.** Rates from `c16_rate.py` (exact integers). The explicit codes were checked independently by `v_zones.py`.

| K | f_ϑ(K) | best old (exact, m ≤ 3) | Π₅ | **2-zone code T064** | share of f_ϑ | explicit check |
|---|---|---|---|---|---|---|
| 2 | 0.196558 | **0.162278** (√10) | 0.146346 | 0.162278 (m = 2) | 0.826 | — |
| 3 | 0.187159 | 0.121285 | 0.129653 | **0.137299** (α_w(P₃⁴) ≥ 293) | 0.734 | 21 words, 0 conflicts (`code2z_K3_m4.txt`) |
| 6 | 0.178908 | 0.080699 | 0.116784 | **0.123508** (α_w(P₆⁸) ≥ 6,630,577) | 0.690 | 372 words, 0 conflicts |
| 10 | 0.175875 | 0.054823 | 0.111431 | **0.119299** (α_w(P₁₀¹⁴) ≥ 441,655,853,283,241) | 0.678 | 22,894 words, 0 conflicts |
| 20 | 0.173688 | 0.030 | 0.107450 | **0.116053** (m = 28) | 0.668 | formula |
| 50 | 0.172411 | — | 0.105027 | **0.114105** (m = 70) | 0.662 | formula |
| 100 | 0.171991 | — | 0.104216 | **0.113454** (m = 138) | 0.660 | formula |
| ∞ | 0.171573 | 0 | 0.103400 | **0.112804** | 0.657 | — |

- "formula" means the exact weight Σ_families ∏_z C(m_z, ℓ_z)·K^{m_z−ℓ_z}.
- The code itself is certified for all zone lengths: every interleaving was checked at m_z = 6 ≥ 2·3, and the V-only tail is compatible by the argument in §1.

---

## 5. Transfer to P\* = C₅[359,19,8,8,348] and P_R = C₅[327,316,8,8,19]

- P_R in reversed order is (327, 19, 8, 8, 316). That is the same shape as P*: heavy pair with deficit 11, lights 19/8/8.
- Pattern weights are exact integers: h_{m−ℓ}(gap weights)·∏ label weights (`c5_finite.py`).

**1-zone (order-invariant) pattern codes, levels ≤ 4** (`pstar_L4.txt`, `pR_L4.txt`):

| m | 4 | 10 | 15 | 20 | 25 | 40 | 60 |
|---|---|---|---|---|---|---|---|
| P* excess | 0.0036 | 0.0285 | 0.0492 | **0.0596** | 0.0558 | 0.0084 | 0 |
| P_R excess | — | 0.0325 | 0.0536 | **0.0606** | — | 0.0220 (m = 30) | — |

- Single blocks do not transfer.
- In Poisson units of the light weight 8, D costs a factor e^{−1.40} per unit length relative to B.
- Π₅'s doubled levels sit on D-gaps, so they lose more than they gain.

**2-zone pattern codes** (`c18_twozone_weighted.py`, with weighted domination; CP-SAT OPTIMAL unless stated):

| m (zones) | levels per zone | P* rate |
|---|---|---|
| 2 (1+1) | ≤ 2 | 367.087183 (= exact α_w(P*²) = 134,753) |
| 4 (2+2) | ≤ 2 | 367.156658 (exact α₄ is 367.15672) |
| 6 (3+3) | ≤ 2 | 367.209178 |
| 10 (5+5) | ≤ 2 | 367.272641 |
| 12 (6+6) | ≤ 2 | 367.287586 |
| 14 (7+7) | ≤ 2 | 367.293612 |
| 16 (8+8) | ≤ 2 | 367.292160 |
| 18 / 20 / 24 | ≤ 2 | 367.284479 / 367.271656 / 367.234202 (FEASIBLE) |
| 20 (10+10) | ≤ 3 | 367.238311 (FEASIBLE, 900 s; solver-limited) |
| 12 (6+6) | ≤ 3 (148 patterns after domination) | 367.303875 (FEASIBLE, 900 s) |
| **16 (8+8)** | **≤ 3** | **367.324453** (FEASIBLE, 900 s) |

- **Verified codes** (`v_zones.py`, explicit words, exact integer weights equal to the builder's):
  - `code2z_w359_19_8_8_348_m16_L3.txt`: 87,440 words, 0 confusable pairs.
  - `…_m12_L3.txt`: 5,532 words, 0 confusable pairs.
  - `…_m14_L2.txt`: 16,433 words, 0 confusable pairs.
  - `…_m16.txt`: 65,600 words, 0 confusable pairs.
  - `…_m10.txt`: 1,049 words, 0 confusable pairs.
- **Best verified P\* rate: 367.324453.** The previous record was 367.18003.
- **Against the target 367.549380:**
  - The gap is 0.2249.
  - This reaches 55.1% of the ϑ-excess; C23 needs 93.3%.
  - On P_K, the best construction reaches 65.7%.
- **[Assessment, not a theorem]** The P* route gains from multi-zone structure, as P_K does. Each rung adds less, so reaching 93% would need an unprecedented ladder. Nothing here excludes it, and nothing indicates it.

---

## 6. Upper side

### 6.1 Hu–Tamo–Shayevitz LP variation (coordinator request) [PROVED + VERIFIED]

**Definition** (HTS, arXiv:1804.05529, LP (5)):
f*(G) = max Σ_x w(x) subject to Σ_{x∈S} w(x) ≤ f(G_S) for every S ⊆ V, w ≥ 0.

**Proposition H.** Let f be such that f(H) ≥ ϑ(H) for every induced subgraph H of G. Then f*(G) ≥ ϑ(G).
- *Proof.* Take the optimal pair (d, u) in Lovász's max-formula ϑ(G) = max Σ (dᵀu_i)². Set w_i = (dᵀu_i)².
  - For every S, Σ_{i∈S} w_i ≤ ϑ(G_S) ≤ f(G_S), because restricting an orthonormal representation of Ḡ gives one of Ḡ_S.
  - So w is feasible, with value ϑ(G). This is HTS's own Prop 6 proof, with ϑ replaced by any f ≥ ϑ. ∎

**Application to G = C₅[q], any q.**
- Every induced subgraph is a C₅[q′] with all q′ ≥ 1, or a blown-up path, which is perfect.
- For C₅[q′]: minrk_F ≥ H_f^F = max(α_w, |q′|/2) = χ̄_f ≥ ϑ (Thm D1, two-line certificate). For perfect pieces, minrk = α = ϑ.
- Hence:
  - **ϑ\*, minrk_F\* (every field), (ϑ^a·minrk_F^{1−a})\* and any f\* built from known spectral points are all ≥ ϑ_w(q) on every weighted pentagon.**
  - Moreover minrk_F* = χ̄_f exactly. It is ≤ α_f by HTS Prop 4(1), and ≥ by the feasible point w = ½ on all copies plus the max-stable indicator.

**Check** (`hts_check.py`, symmetry-reduced to count vectors 0 ≤ s ≤ q, which is exact by blob symmetry; HiGHS and CLARABEL agree to 1e-9):

| q | ϑ_w | ϑ\* | H_f\* | (ϑ^.5 H_f^.5)\* | (ϑ^.9 H_f^.1)\* |
|---|---|---|---|---|---|
| (2,1,1,1,2) | 3.196558 | 3.196558 | 3.5 | 3.344840 | 3.225679 |
| (6,1,1,1,6) | 7.178908 | 7.178908 | 7.5 | 7.337698 | 7.210389 |
| (10,1,1,1,10) | 11.175875 | 11.175875 | 11.5 | 11.336779 | 11.207872 |
| (3,4,3,4,4), (2,2,2,2,3), (12,3,1,1,11) | all f\* ≥ ϑ_w | | | | |

**HTS cannot separate Θ from ϑ on any weighted pentagon.**

### 6.2 What a corner bound would have to do

- It must beat ϑ on P_K by ≥ 0.068 at K = ∞. From §2–4 the truth lies in [1.1034, 1.1716].
- It must also be non-multiplicative or type-adaptive (Vrana; literature board §5).
- Order-invariance is not WLOG: concatenation and 2-zone codes beat it. So an LP over pattern statistics bounds only zone-invariant codes. The ϑ of the pattern graph (§4) is such a bound, not a bound on Θ.
- **No proof of Θ_w(P_K) < ϑ_w(P_K) is claimed.**

---

## 7. Next steps (highest value first)

1. **Warm-started 2-zone runs, levels ≤ 3.**
   - For P*, run m = 14–20 hinted with the m = 16 record.
   - For P_K, push T = 0.64–0.7 with long runs.
   - Every completed rung so far raised the record. All 2-zone level-3 solutions are FEASIBLE, not optimal.
2. **3-zone codes.** Take H = the top ~150 pair-vertices of G² by weight, plus all vertices of the 2-zone optimum. Compute α_w of the product of H with G.
3. **Lemma 3.1 for all ℓ** (≤ 2 patterns per level). A proof would make the 1-zone ceiling c_oi rigorous.
4. **Upper side.** Any corner bound must be non-multiplicative and position-sensitive. The pattern-graph ϑ is the only computable object found that sits below c_ϑ, and it bounds only zone-invariant codes.

## 8. Files

All under `r4_corner/`.

**Pattern enumeration and conflicts**
- `c1_patterns.py`: writes `pat3.pkl` (kept). `pat4.pkl` and `pat5s2.pkl` were deleted to save space; they regenerate in under 3 minutes.

**1-zone optimisation**
- `c2_mip.py`, `c3_show.py`, `c4_extend.py`, `c6_levelmis.py`.
- `c5_finite.py`: finite K, P*, P_R. Outputs `finite_L4.txt`, `pstar_L4.txt`, `pR_L4.txt`.

**Pattern graph and 2-zone codes**
- `c7_patgraph_theta.py`, `c9`–`c12`.
- `c14_twozone_finite.py`, `c15_export.py`, `c16_rate.py`, `c17_poisson2z.py`.
- `c18_twozone_weighted.py`: P* and P_R.

**Closed-form table**
- `c8_table.py` → `c8_table_out.txt`.

**Codes**
- Single block: `code_Pi1.txt`, `code_L4T2.txt` (= Π₅).
- 2-zone, P_K: `code_2zone_T05/T06/T08/T064*.txt`, `code2z_K*_m*.txt`.
- 2-zone, P*: `code2z_w359_19_8_8_348_m*.txt`.
- 2-zone, P_R: `code2z_w327_19_8_8_316_m*.txt`.

**Verifiers and their outputs**
- `v_patterns.py`, `v_zones.py`.
- Outputs: `v_pstar_m*.txt`, `v_pR_m16.txt`.

**Upper side**
- `hts_check.py` → `hts_check_out.txt`.

## 9. Calibration and hygiene

- **G1:** no upper bound below ϑ is claimed anywhere. HTS gives f* ≥ ϑ, consistent with C₅ (√5).
- **W32.3 / G₂₇:** not applicable. No sub-ϑ functional is proposed.
- **G0 / A38-3:** every code is an explicit {0,1} set with 0 confusable pairs (`v_patterns.py`, `v_zones.py`). No pattern-versus-null claims.
- **No claim Θ(C₇) < ϑ(C₇)**, and no new C₇ lower bound.
- No commits. `scratch/` empty. No compiled binaries.
