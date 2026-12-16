# Step 19 / Stage 42: Blackboard Synthesis (rounds 1–6 plus Tracks H, M and P)

**Ground truth is unchanged:**
- Lean-certified: 3.258840066 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074.
- The audited C23 bound is 3.2588407547.
- Nothing in Step 19 moves either bound.

**Labels used below:**
- [PROVED]: a written proof that the red-team checked.
- [VERIFIED]: re-checked by a zero-shared-code lead script, in `verify/`.
- [NUMERICAL]: computed but not independently re-checked.
- [CONJ]: conjecture.

## 1. How the session ran

This was a blackboard of parallel roles, all reading and writing `blackboard/`:
- Roles: literature scout, dual-algebra theorist, port-capacity theorist, asymptotic constructor, red-team, OSL prover.
- Builders: Track H (Haemers / structure), Track M (frames and powers), Track P (large-m H₆ codes).
- Round 3 (constructor, dual prover, mechanism theorist) is in progress; see §6.

## 2. The G₇₁₀ object

### Facts
- **ϑ(G₇₁₀) ∈ [368.510472, 368.511006]** [VERIFIED, `verify/v_theta_cert.py`]. That is ϑ^{1/5} = 3.260543, above C23.
- α = 367 is CP-SAT OPTIMAL on G₇₁₀, G₇₁₂, g3frame, G_bridge900, the Step-18 unions and the K-frame unions [NUMERICAL, Track M].
- **Step-18 correction:** the "primal" values 368.5398 and 368.9432 were SCS overshoots. They exceed the certified upper bounds.
- G₇₁₀ = 32K₁ ⊔ G₆₇₈, where G₆₇₈ consists of:
  - two disjoint MIS of size 335 (bipartite, 1,970 edges, with a perfect matching);
  - 8 anchored ports: 6 of type (1,1) and 2 of type (1,5).
- G₆₇₈ is triangle-free, χ̄ = χ̄_f = 339, and has no dominated vertices.

### Theorems and observations
- **Theorem H1** [PROVED; red-team confirmed, with a simpler proof]: minrk_F(G₆₇₈) ≥ 336 over every field F. So no Haemers bound certifies Θ(G₇₁₀) = 367.
  Simpler proof: one anchored port forces a zero column, so U_{S₂} is singular.
- **Ports are frame flips** [NUMERICAL, Track M]:
  - Aut-images of the I/X frames that differ from the union in at most 4 points close at exactly G₇₁₂ = G₇₁₀ + two (2,1)-bridges.
  - G₇₁₂ has ϑ ∈ [368.88994, 368.89043].
  - The ϑ excess (+1.5 / +1.9) comes entirely from these ports.
  - Adding whole frames moves ϑ by only +0.06 to +0.9.
  - There is no frame map: X is not an AGL₅(F₇)-image of I, and the rotation T does not iterate.
- Port balls of radius 2 and 3 have ϑ = α [NUMERICAL, Track H]. The excess is global.

### Powers
| power | value | status |
|---|---|---|
| square | 134,753 = 367² + 8² | optimal on the 27-atom quotient of G₇₁₂ |
| cube | 49,496,015 | no improvement found |

- Upper bounds: square ≤ 135,703.7, cube ≤ 50,039,286.
- Rates per 5 dimensions: 367.087 (square) and 367.161 (cube).
- α(G₇₁₀²) = 22,464 + α(G₆₇₈²) exactly.

## 3. The letter framework and pendant peeling

### Setup
- **Letter inequality** [PROVED; red-team confirmed from raw C₇⁵ words]: Θ(C₇)⁵ ≥ Θ_w(H₆).
  - H₆ is the pentagon B-A-V-H-D plus a pendant N on B.
  - Weights: B=359, A=19, V=8, H=8, D=26, N=322.

### What is proved or verified
- **PP upper bound** [PROVED]: α_w(H₆^m) ≤ Z_m = Σ_j C(m,j)·α_w(Q^j)·322^{m−j}.
  - Q is the pentagon core with weights (37,19,8,8,26).
  - Z₁, Z₂, Z₃ = 367; 134,753; 49,496,015 are exact optima.
- **Exact numbers for Q** [VERIFIED]:
  - ϑ_w(Q) = 45.81775; ϑ_w(H₆) = 367.8177545 = 322 + ϑ_w(Q). ϑ is pendant-additive.
  - The Lovász code {BB, AV, VD, HA, DH} has weight 2089, so Θ_w(Q) ≥ 45.7056.
- **Fixed-m artifact** [PROVED]: every code with m ≤ 15 has rate ≤ Z_m^{1/m} < 367.5494. Stage 36's m=4 retirement of B1 was a fixed-m artifact, not an asymptotic statement.

### What is refuted
- **Exact PP and OSL-B are REFUTED** (red-team counterexamples).
  - Example: q = [20,17,14,18,17], n = 124: 26,288 < 26,291 at m=2.
  - OSL fails for general G even with the baseR5 core.
  - OSL(Q²) holds for h ≤ 13 in the baseR5 family (45−h, 19, h, h, 26); baseR5 is h=8.

### New theorems
- **Deficit-tolerant theorem** [PROVED]: if every relative deficit is ≤ ε, then Θ_w(H) ≥ n + (1−ε)·Θ_w(Q). This beats C23 iff ε < 0.3418%.
- **Matching no-go** [PROVED]: matching-based pattern families are capped at 367.087.

### Track P constructions [VERIFIED, `verify/v_trackp.py`]
- Marked-skeleton families: m=8 gives 367.3683; m=12 gives 367.41475.
- Products reach 367.4156, i.e. Θ(C₇) ≥ 3.2586036, below C23.
- The m=4 code reaches 18,185,404,993.
- **Top-relation obstruction** [NUMERICAL/SAT]:
  - Core efficiency is 0.990, 0.970, 0.959 for s = 3, 4, 5. That is below the 45.549 per core position needed.
  - No relation system pairs every 4-set as a perfect matching for m = 5–8.

### Other constructions
- Asymptotic constructor, R-quotient route: α_w(R^m) = 335, 112,289, 37,654,383 (optimal), ... giving Θ(C₇) ≥ 3.2583756 for that family [NUMERICAL].
  - No-go: (Q ⊔ K̄₂₉₀)^k does not embed into R^k, so codes must mix both fillers.

## 4. Dual side

- **DA-1** [PROVED; stated as a corollary]: Θ_cat(G;H) = min{φ(G) : φ(H) = Θ(H)}. The W32.3 window is non-empty iff Θ_cat(C₇;C₅) < ϑ(C₇).
- **Conjecture R** [CONJ]: ϑ is the only spectral point with φ(C₅) = √5.
- Avenue (A) is equivalent to signed cubature on μ₇ⁿ. At n=2 it needs a minimum of 7 nodes [NUMERICAL].
- **Literature:** the best public lower bound is Kawane (12 Dec 2026), 3.2588407477593, which is about 7e-9 below C23. No classical upper bound below ϑ is known.

## 5. The five-fold pattern, now six-fold in detail

In every case, ϑ above the threshold failed to become capacity:
- H₆
- G₁₁
- G₁₅
- G₄₄
- G₇₁₀
- G₇₁₂

Step 19 says where the excess lives:
- It sits in a bounded closure of frame-flip ports (G₇₁₀/G₇₁₂).
- In the letter picture it shows up as a combinatorial "top relation" that makes core efficiency decay with pattern size.

The open question is whether the decay is a construction artifact or a true asymptotic gap (Θ_w(H₆) < 322 + Θ_w(Q)). This is the question round 3 attacks from both sides.

## 6. Round 3 results so far

### Dual prover (`blackboard/r3_dual_prover.md`)

**Theorem D1** [PROVED + VERIFIED]: fractional Haemers equals the fractional clique cover over every field, on this whole route.

| object | H_f |
|---|---|
| C₅[q] (any weights) | max(α_w, \|q\|/2) |
| Q | 49 |
| H₆ | 371 |
| R | 339 |
| G₆₇₈ | 339 (so minrk_F(G₆₇₈) = 339 exactly; this closes Track H) |
| G₇₁₀ | 371 |
| G₇₁₂ | 371–372 |

H_f is pendant-additive, just like ϑ.

**Theorem D2 (pentagon sandwich)** [PROVED + VERIFIED]:
- Θ_w(P*) ≤ Θ_w(H₆) ≤ 322 + Θ_w(Q), where P* = C₅[359,19,8,8,348] is obtained by merging N into D.
- ϑ_w(P*) = 367.58856. The lead checked this with CLARABEL and SCS; the prover has an exact rational certificate. Its 5th root is 3.2589102, above C23.
- Lead's exact CP-SAT values:

| m | α_w(P*^m) | share of ϑ |
|---|---|---|
| 1 | 367 | 99.840% |
| 2 | 134,753 | 99.864% |
| 3 | 49,475,407 | 99.870% |

- Beating C23 needs 99.9893%.
- **Consequence:** the letter route and the P1 route over G₇₁₀/G₇₁₂ (via P_R = C₅[327,316,8,8,19]) are exactly as open as the capacity of one weighted pentagon.
  - Sealing them needs a proof that a weighted C₅ has Θ < ϑ, which is new mathematics.
  - Opening them needs a P* code at 99.9893% of ϑ.

**Other bounds:**
- α_w(Q⁴) ∈ [4,363,921, 4,406,924]; not closed.
- α_w(H₆⁴) ≤ Z₄ ≤ 18,185,534,140.

### Mechanism theorist (`blackboard/r3_mechanism_theorist.md`)

**Common cause of the five-fold pattern:** ϑ charges a fixed price per port at the heavy corner P_K = C₅[K,1,1,1,K].
- f_ϑ(K) = ϑ_w(P_K) − (K+1) → 3 − 2√2 [VERIFIED by lead: 0.1966, 0.1789, 0.1759, 0.17199, 0.17162 at K = 2, 6, 10, 100, 1000].
- Observed ϑ-excess per port: 0.1888 (G₇₁₀) and 0.1890 (G₇₁₂). This matches f_ϑ(45/16) = 0.18834 [NUMERICAL consistency].

**Why it never became capacity:**
- At fixed m, a port is worth O(1/K) [PROVED].
- By the method of types, Θ_w(P_K) − K → e^κ, where κ is the per-light-symbol fixed-composition capacity [PROVED reduction, one uniformity step assumed].
- Marton's ϑ gives κ_ϑ = ln(4 − 2√2).
- Gains appear only at m ≳ K. That explains every m ≤ 4 null result.

**Conjecture WPSS is withdrawn.** The cube beats the square in the heavy regime [VERIFIED by lead: C₅[6,1,1,1,6] has α_w = 50 and 355, so 7.0711 < 7.0807 < ϑ = 7.1789].

**CORNER** [CONJ]: κ < κ_ϑ. If true, the port/letter route is a ϑ-artifact. If false, it lives only at m ≳ K.

**Constraint on any new functional** [PROVED]: any spectral point is convex in the weights on C₅ blow-ups. So a separating functional must be weight-adaptive; no known point (ϑ′, ϑ⁺, Θ*, fractional Haemers) separates.

**Opposite direction:** uniform cores have zero PP deficit [VERIFIED for small cases], and uniform C₅ has Θ = ϑ. A frame/port configuration with a near-uniform core (k ≥ 3) would have PP∞ room ≥ 0.708. This is a new primal design target.

### Literature scout (`blackboard/r3_literature_weighted_pentagon.md`)

All items below are as reported by the scout. Two citations are second-hand, because Marton's paper itself was not accessible.

- **[OPEN]** The fixed-type zero-error capacity C(C₅,P), equivalently the complementary graph entropy, is unknown for every non-uniform full-support P.
  - Sources: Tuncel–Nayak–Koulgi–Rose (IEEE IT 2009); Charpenay–Le Treust–Roumy (arXiv:2305.01459, 2407.02281); Simonyi's survey.
  - So Θ_w(P*) = ϑ_w(P*) is a genuinely open problem.
  - No published bound below ϑ exists for any weighted odd cycle.
- **[KNOWN]** Type formula (Vrana, arXiv:1903.01857, Prop 3.10): log Θ(C₅[q]) = max_p [C(C₅;p) + Σ p log q].
  - Every known spectral point is multiplicative under lexicographic products, so the same formula holds for each of them.
- **[KNOWN]** Marton (1993) gives C(G,P) ≤ λ(G,P), with max_P λ = log ϑ, and an exact splitting λ(G,P) + λ(Ḡ,P) = H(P).
  - **[DERIVED]** Hence Θ_w = ϑ_w for every weighting of C₅ iff C(C₅,P) + C(C₅,σ*P) ≥ H(P) for all P, with σ: i ↦ 2i.
- **Public constructions:**
  - Itty et al. (arXiv:2607.21517) found 134,753 in C₇^⊠10. This is Lovász's diagonal code lifted to P*.
  - Buys–Polak–Zuiddam (arXiv:2607.29681) give a Lean-verified 3.2588053.
  - Both are below C23.
- **Untested cheap gap:** the Hu–Tamo–Shayevitz LP bound (arXiv:1804.05529) on C₅ blow-ups. Passed to the CORNER track.

### Constructor (`blackboard/r3_constructor.md`)

**New P* and P_R codes** [VERIFIED by lead with `verify/v_c5codes.py`]:

| code | words | rate | status |
|---|---|---|---|
| P*, m = 4 | 21 | 367.1567 | OPTIMAL (lead re-proved with an independent clique-constraint CP-SAT model) |
| P*, m = 5 | 44 | 367.1800 | lower bound (≥ 6,674,139,634,159) |
| P_R, m = 2 | 5 | 335.0955 | OPTIMAL |
| P_R, m = 3 | 10 | 335.1201 | OPTIMAL |
| P_R, m = 4 | 21 | 335.1699 | OPTIMAL |

- The P* rate sequence for m = 1..5 is 367.000, 367.087, 367.110, 367.157, 367.180. Its increments are shrinking.
- WPSS is false on both route pentagons.

**Structural limits found:**
- **Short-cycle lead closed** [PROVED]:
  - Injective tops force a cyclic order.
  - Pair-based / hierarchical families are bounded by ≤ 367.5164 even when unmatched elements are idealised (367.5172 on R). That is below C23.
  - Dyadic short-cycle families decay to 366.16.
  - α_w(Q³)^{1/3} = 45.5413 < 45.5494, so no 3-pattern can carry the excess.
- **Track P's class:**
  - Marked-skeleton families are exactly the gap-closed core languages, and their rate tends to 322 + growth(K) [PROVED].
  - Segment Lemma and Theorem B′ [PROVED].
  - **Conjecture B:** growth(K) ≤ 45. If true, the whole class tends to 367.
- **Type-class view:**
  - At P*'s ϑ-optimal type p* ≈ (.701, .013, .010, .0085, .267), beating C23 requires the fixed-type capacity to be within 1.1·10⁻⁴ nats of Marton's 0.14175.
  - Expurgated random coding gives about 0.039 nats.
  - Linear Z₅ codes cannot live in a skewed type class, so the code must be nonlinear and built on a B/D′ skeleton.

**The one constructive route left open:** context-dependent pairings, where an element's partner depends on which other pairs are lit. These are neither order-isomorphic nor hierarchical.

## 6b. Round 4: CORNER track (`blackboard/r4_corner.md`, `r4_corner/`)

Write Θ_w(P_K) = K + c + o(1) for P_K = C₅[K,1,1,1,K]. The {B,V} baseline gives c = 1; ϑ gives c = 4 − 2√2 = 1.171573.

**Constructions on P_K** (each strictly improves the last):

| construction | c | share of 3 − 2√2 | status |
|---|---|---|---|
| Π₁: tournament + V-words, α_w(P_K^m) ≥ (K+1)^m − K^m + mK^{m−1} | 1.0715 | 42% | [PROVED] |
| Π₅: best single block | 1.1034 | 60% | agent-verified; single-block cap ≈ 1.10 is exhaustive for levels ≤ 4, [CONJ] beyond |
| best 2-zone code (`code_2zone_T064.txt`) | 1.112804 | 65.7% | [NUMERICAL] asymptotic formula; finite instances [VERIFIED] below |

- **Strong form κ = 0 is refuted** [PROVED]: concatenated blocks carry exponentially many words per typical light support. Gains first appear at m ≈ 1.8K, as the theorist predicted.
- **Multi-zone reduction** [PROVED]: k-zone codes are exactly the independent sets of the k-th strong power of a weighted "pattern graph". So the corner problem repeats itself one scale up (a renormalisation structure). The 2-zone runs ended FEASIBLE, not OPTIMAL.
- Increments so far: +0.0715, +0.0319, +0.0094. That suggests saturation below ϑ but does not decide CORNER. c ∈ [1.1128, 1.1716].

**Finite records** [VERIFIED, `verify/v_families.py`, zero-shared-code bitset check on explicit words, exact integer weights]:

| graph | m (zones) | words | α_w ≥ | rate | previous best |
|---|---|---|---|---|---|
| P₃ | 4 (2+2) | 21 | 293 | 4.137299 | 4.1213 |
| P₆ | 8 (4+4) | 372 | 6,630,577 | 7.123508 | 7.0807 |
| P₁₀ | 14 (7+7) | 22,894 | 441,655,853,283,241 | 11.119299 | 11.0548 |
| **P\*** | 16 (8+8) | 87,440 | 1.0984934·10⁴¹ | **367.324453** | 367.18003 |
| P\* | 12 (6+6) | 5,532 | 6.0298445·10³⁰ | 367.303875 | |
| P\* | 14 (7+7) | 16,433 | 8.1318107·10³⁵ | 367.293612 | |
| P\* | 10 (5+5) | 1,049 | 4.4656613·10²⁵ | 367.272641 | |
| **P_R** | 16 (8+8) | 65,600 | 2.5512084·10⁴⁰ | **335.290787** (+32 → 367.2908) | 335.16989 |

- On P*, 367.3245 is 55.1% of the ϑ-excess; beating C23 needs 93.3%. It is also below Track P's H₆ record 367.4156.
- 2-zone codes are a concrete instance of the "context-dependent pairing" route left open by the constructor: the zone-2 pattern depends on the zone-1 pattern. They stay below the constructor's 367.5164 cap, so they do not contradict it.

**Upper side:**
- **Proposition H** [PROVED, lead-checked]: for any f with f(H) ≥ ϑ(H) on every induced subgraph H, the Hu–Tamo–Shayevitz LP variation f* is ≥ ϑ(G). This is HTS Prop 6: restrict Lovász's optimal (d, u) to S. With Thm D1 (χ̄_f ≥ ϑ on every C₅[q′]), **ϑ\*, minrk_F\* over every field, and their geometric means are all ≥ ϑ_w on every weighted pentagon**. HTS cannot separate Θ from ϑ here. HiGHS and CLARABEL agree on 7 test weightings (`r4_corner/hts_check_out.txt`).
- No corner bound below ϑ was found. ϑ of the pattern graph at Poisson scale 0.5 gives about 1.163 < 1.1716, but that bounds only zone-invariant codes, not Θ.
- **No claim of Θ_w(P_K) < ϑ_w(P_K) or any new C₇ bound.**

**Track M frames** (K = 5–8, all finished) [VERIFIED, `verify/v_theta_cert.py`]:
- K = 5: ϑ(U_lowe_K5) ∈ [368.3745, 368.4179] and ϑ(U_rand_K5) ∈ [367.2894, 367.3366], both below ϑ(G₇₁₀) = 368.511.
- K = 6–8 exceed that value:

  | K | lowe | rand |
  |---|---|---|
  | 6 | [370.2877, 370.3533] | [367.9936, 368.0769] |
  | 7 | [373.3513, 373.3849] | [371.9744, 371.9804] |
  | 8 | [376.1928, 377.9734] | [376.3439, 376.4975] |

- **Correction:** the round-4 line "larger frame unions still add nothing" is wrong for K ≥ 6.
- These numbers are fractional room only. α of the unions was not computed, and none of this bounds Θ.
- The K = 6–8 certificate files (`track_m/theta_m2/U_*_K{6,7,8}_cert.npz`, 29–56 MB each) are kept on the wick machine only, to keep the repository small.
  - The ϑ intervals and logs are committed.
  - The certificates can be regenerated with the Track M ADMM scripts and re-checked with `verify/v_theta_cert.py`.
  - The unreviewed round-5 ceiling certificates (`r5_ceiling/*.npz`) are likewise local only.

## 7. Open after round 4 (superseded by the round-6 direction reset, §10)
- **CORNER track** (done; see §6b).
- **Constructor** (done; see §6).
- **Next constructive steps:** 3-zone codes built from the best 2-zone pairs; longer warm-started 2-zone runs with up to 3 labels per zone (every completed run raised the record); a ϑ-type bound on the k-zone pattern graph that holds uniformly in k (that would bound Θ).
- **Next theory step:** prove the at-most-2-patterns-per-level lemma for all levels, which makes the single-block ceiling c ≤ 1.1034 rigorous. Then show whether the zone recursion has a fixed point strictly below 3 − 2√2.

## 8. Round 3 plan (as launched)

- **Constructor:** short-cycle pairing systems, to beat 45.549 per core position.
- **Dual prover:**
  - exact α_w(Q⁴), in the window [4,363,921, ≈4,406,900];
  - weighted fractional-Haemers / spectral points on the blow-ups H₆[w], Q[w], R[w] and the port closure;
  - an LP / flag bound turning the top relation into Θ_w(H₆) < 322 + Θ_w(Q).
- **Mechanism theorist:** a structural cause of the pattern, and a candidate new functional that is √5 on C₅ and below ϑ on C₇, calibrated against the quartet.

## 9. Round 5 (lower-bound engineering; stopped by the user)

- **Seat C: 2-zone marked-skeleton codes on H₆.**
  - New H₆ record: **367.453427 per letter**, from 8+8 zones (`r5_constructor/best_H6_2z_m8x8.txt`, 309,369 words). This gives Θ(C₇) ≥ 3.258670, which is below C23.
  - The full ladder of 10 codes, from 4+4 to 12+12, is [VERIFIED] by the lead's zero-shared-code verifier `verify/v_h6_zone_words.py`. The exact W is reproduced and a planted conflict is caught.
  - 3- and 4-zone codes gave no gain.
- **Seats U and T** were stopped mid-run. Their partial outputs are in `r5_ceiling/`, `r5_theory/` and `blackboard/r5_*.md`, unreviewed.
- **The user's correction:** this line of work inches the lower bound and decides nothing. Lower-bound engineering is closed as a direction; see `blackboard/r6_mechanism_framing.md`.

## 10. Round 6: the mechanism question (`blackboard/r6_*.md`, `r6_branchA/`, `r6_branchB/`, `r6_spectrum/`)

Framing:
- Θ(C₇) = ϑ(C₇) iff the Stage-34 wedge 𝒲 contains no spectral point.
- Θ = ϑ needs a limit object.
- Θ < ϑ needs a new complement-asymmetric invariant.

### Seat B: complement asymmetry (Branch B) — lead-checked
- **Thm B1** [PROVED; lead-VERIFIED, `verify/v_r6_B1_anatomy.py`]. Mechanism of the Haemers asymmetry on (G₂₇, S₂₇):
  - The eigenspace E_s is S₂₇'s Euclidean ϑ-certificate when given a real handle. With a timelike handle it is G₂₇'s rank-7 fitting matrix, E_s − J/18 = −(A−I)/6, the Picard form of signature (1,6).
  - Criterion on SRGs: rank beats ϑ iff (1+g)·ϑ(Ḡ) < v.
  - Reproduces Higman–Sims and McLaughlin.
- **Thm B1′** [PROVED]. What C₇ lacks:
  - C₇ has two non-adjacency classes (d = 2, 3), and no eigenspace is constant on both.
  - The handle flip zeroes only one class.
  - The minimum circulant fitting rank is 5. The symmetric-algebra fitting rank on C₇^⊠n is 5ⁿ for n ≤ 4.
- **Thm B2.1** [PROVED]: gain budget g_F(G) + g_F(Ḡ) ≤ ln(|V|/αω). For C₇ that is ln(7/6), and ϑ spends all of it, 34.7% of it on C₇.
- **Prop B2.2** [PROVED]: Branch-B points are incomparable with ϑ. Self-complementary vertex-transitive graphs, and graphs with Θ = χ̄_f, carry no Branch-B information.
- **Thm B2.5** [PROVED; lead proof-read]: the handle-sign dichotomy. Every "signature + handle-overlap" cost functional that is sound and tensor-submultiplicative is ≥ min(Euclidean part, real minrank), hence ≥ ϑ on C₇.
- **Lemma B2.6** [PROVED]: Θ(C₇) = 7/lim χ(C₇^⊠n)^{1/n}, and Θ(C₇) ≤ 7/limsup minrk_𝔽(C̄₇^{*n})^{1/n}.
  - A single n with minrk_𝔽(C̄₇^{*n}) < ϑ̄ⁿ kills field 𝔽 for this route.
  - Char 2 is already killed (365 < 392.76 at n = 8).
  - **Open finite tests over ℂ:** n = 3, is minrk ≤ 9? n = 4, is it ≤ 19?
- **Killed:**
  - Lorentzian ϑ hybrids;
  - the transplanted G₂₇ eigenspace trick;
  - clique-complex Betti numbers (unsound);
  - pointwise Vrana combinations;
  - plain ALS minrank search (fails calibration).

### Seat A: existence and limit objects (Branch A) — lead-checked
- **Thm A1.1** [PROVED]: complementary slackness with the Lovász certificate carries no exponential-scale information about near-ϑ codes.
- **Thm A1.3** [PROVED]: block Marton bound. ϑ-duality forces only 1-wise uniformity, not 2-wise.
- **Thm A1.4** [PROVED]: the pair-type window for typical codeword pairs. Each pair has at least 2.83% adjacent coordinates.
- **Thm A2.1** [PROVED]: the ghost theorem. The product theta-body point satisfies every Stage 27/29 "Branch-A law" with zero slack, and on G₂₇ it has rate 9, while real codes are capped by (7ⁿ+5ⁿ)/2. So "the statistics are consistent, therefore codes exist" is unsound.
- **G₂₇ test.** Five candidate separators of C₇ from Θ<ϑ graphs fail: symmetry; umbrella geometry; ϑ = χ̄_f; ϑ's capture of the gain; ϑ irrational or never attained.
  - J(9,3,1) is lead-VERIFIED (`verify/v_r6_A_core_johnson.py`): ϑ = 147/13, while 𝔽₂-rank 9 gives Θ ≤ 9.
  - C₅ ⊔ K₁ has Θ = ϑ = 1 + √5 and is never attained at a finite power.
  - The only separator left is "a sub-ϑ fitting system exists over some field", and that is an obstruction.
- **Routes capped:**
  - random 𝔽_{7^s}-linear codes (7/3);
  - pairwise-independent ensembles (|V|/|N[v]|);
  - entropy/type counting (circular);
  - substitution and code-lift routes (ρ(C₅) ≤ 5/4);
  - the Stage 36 caps.
- **Lead-VERIFIED:** a 42-vertex induced subgraph of C₇⊠C₇ has ϑ = ϑ(C₇)².
- **Verdict:** Branch A is out of reach of every existence technique available. That is not evidence that it is false.

### Seat S: spectrum geometry and relations — lead-checked
- Preorder: G ≤ H iff there is a homomorphism Ḡ → H̄ (`StructuralBounds.lean`).
- The Stage-34 squeeze A1/A2 had never been run.
- **Lemma S6-7** [PROVED; lead proof-read]: M₁(n, G⊠T) ≤ χ̄_f(G)·M₁(n, T).
- **Thm S6-8** [PROVED]: the largest S with C̄₇ⁿ[S] ≤ C₅ has exactly 7·3^{n−1} vertices.
  - Shown by a potential-function proof, two enumerations and CP-SAT.
  - The lead's own CP-SAT model reproduces 7 and 21 as OPTIMAL for n = 1, 2.
  - At n = 3 the lead's model finds a valid 63-vertex map but does not close its bound in 2400 s (it stalls at 94).
  - The n = 3 upper bound therefore rests on S's potential proof and S's box-cover CP-SAT run, both of which give 63.
- **Cor S6-9** [PROVED]: A1 (C̄₇³ ≤ 2C₅² ⊔ K₁) and A2 (C̄₇⁴ ≤ 2C₅³) are **false**.
- Six further small relations are false by LRAT proofs checked by S's own checker. Two more are false by CP-SAT only.
- **Thm S6-1** [PROVED]: no C₅-squeeze with a ≤ 8 can shrink the C₇-range of the wedge beyond what C23 already gives.
- **Thm S6-2** [PROVED]:
  - relations are outer constraints;
  - their unconditional cuts are codes;
  - the branch question lives at the apex θ (Vrana convexity).
- **Thm S6-3** [PROVED; lead proof-read]: every finite set of product-type relations, over any graphs, admits a curve through θ into the wedge. Such relations only ever certify F(C₇) ≥ q^{1/N} < ϑ₇. This generalises P17-1a.
- **Prop S6-4 / Lemma S6-5 / Prop S6-6** [PROVED]: relations using ⊔ escape the irrationality obstruction. Degree-≤1-left certificates are false. The only remaining finite loophole is ϑ-tight ⊔-relations whose parts are ϑ-cores of the complement.

### Round 6 verdict
- No mechanism decided the branch question. The corridor is unchanged.
- **What round 6 established:**
  - The only known source of complement asymmetry is an eigenspace-sign duality (B1). It needs a single non-adjacency class, and C₇ provably has two (B1′).
  - No existence technique can separate C₇ from G₂₇ (A2.1 and the G₂₇ test).
  - Finite product-type relation sets are blind at the apex where the answer lives (S6-3).
- **Correction (lead, later the same day; see `blackboard/r7_tight_fill.md`):** "rank-completeness" below is equivalent to Θ = ϑ given Thm 34-T2.2, so it restates the problem rather than reducing it. The productive successor is the tight-fill analysis of finite ⊔-certificates.
- **The three seats converge on one question:**
  > Must every spectral point below ϑ(C₇) come from a sub-ϑ fitting system over some field ("rank-completeness at C₇")?
  - Yes: Thm 34-T2.2 gives Θ(C₇) = ϑ(C₇).
  - No: a counterexample is a genuinely new Branch-B mechanism.
- **Concrete finite handles:**
  - minrk_ℂ(C̄₇^{*3}) ≤ 9 and minrk_ℂ(C̄₇^{*4}) ≤ 19 (B2.6);
  - ϑ-tight ⊔-relations built from ϑ-cores (S6-5 loophole; A's 42-vertex cores);
  - growth of the ϑ-optimal faces and cores of C₇^{⊠k} against G₂₇^{⊠k} (A).

## 11. Lead reasoning after round 6 (`blackboard/r7_tight_fill.md`)

- **Corrections:**
  - "Rank-completeness" restates Θ = ϑ; it is not a reduction.
  - Finite ⊔-certificates of Θ = ϑ are not excluded a priori (S6-4).
- **Tight-fill structure** (T1–T6) [PROVED].
- **Theorem R7** [PROVED; verified by 50-digit margins plus an independent LP; C₅ calibration feasible]:
  - every ϑ-tight true relation A⊠L ≤ A⊠R with L, R ∈ ℕ[C₇] and A vertex-transitive is trivial;
  - so no finite relation in ℕ[C₇] (with a vertex-transitive catalyst) certifies Θ(C₇) = ϑ(C₇).
- **Mechanism:** ϑ(C₇)'s second positive Galois conjugate (1.274) forces higher-power material into any tight fill, and the fractional clique cover cannot afford it (λ = 3.5/ϑ = ϑ̄/2 per dimension). C₅, whose conjugate is −√5, has no such obstruction, which is why K̄₅ ≤ C₅² closes it.
- **Next open case:** ℕ[C₇, C̄₇], where tight relations exist (the diagonal code of C₇⊠C̄₇).
- **Theorem R8 (Galois curve)** [PROVED]: for any finite family 𝒢₀ of vertex-transitive graphs with a positive field embedding σ sending ϑ(C₇) to r₂ = 1.274:
  - every ϑ-tight relation in ℕ[𝒢₀] is ≥ 0 along the curve G ↦ ϑ(G)e^{−τ d_G}, for τ ∈ [0, 0.957];
  - so no finite set of such relations certifies Θ(C₇) = ϑ(C₇).
  - Covers ℕ[C₇, C̄₇], C₅, G₂₇, S₂₇, Kneser, Paley and perfect graphs.
  - A finite proof of Θ = ϑ would need non-vertex-transitive gadgets (for example ϑ-cores), or a Galois-entangled vertex-transitive graph.
- **Gadgets** (`r7_tight_fill.md` §6):
  - **R8's single escape** is a non-VT gadget used as a left source whose tight split disperses Galois twists.
  - **The ϑ-cores of C₇⊠C₇ are not preorder-equivalent to C₇⊠C₇:** χ̄_f = 12 < 12.25.
  - **They cannot be filled tightly from C₇-powers** (G2).
  - **χ̄_f cannot police non-integer twists** (G3).
  - **Open:** a twist-controlling invariant, or a twist-dispersed tight split of a core.
- **Twist control** (`r7_tight_fill.md` §7):
  - **No-arbitrage first-order form** (N1).
  - **G4 [PROVED]:** gadgets used linearly and one-sidedly are eliminable by composing cohomomorphisms, and then R8 applies.
  - **Last finite door:** catalytic or nonlinear use of a non-VT gadget, i.e. the preorder's lack of cancellation.
  - **Simplest open test:** G⊠L ≤ G⊠R with G a ϑ-core of C₇⊠C₇.
- **Catalytic case** (`r7_tight_fill.md` §8):
  - **Cores are not ϑ-balanced** (ϑϑ̄ = 44.81 vs 42, 46.50 vs 45, 46.57 vs 44), so the balanced-catalyst extension of R8 does not apply.
  - **Reformulation:** all finite routes close at first order iff the Galois derivation extends to a monotone ϑ-derivation on all graphs, i.e. a monotone map into the lex dual numbers.
  - **Literature:** this is the boundary case of Fritz's Vergleichsstellensätze (arXiv:2112.05949, 2003.13835), equality at a non-degenerate point. Apparently open.
- **Extension theorem** (`r7_tight_fill.md` §9):
  - **Theorem E (reduction) [PROVED]:** the extension holds iff the catalytic (zero-derivative) cancellation lemma at ϑ holds. So the extension theorem *is* the catalytic case.
  - **Galois-entropy candidate J(G) = Σ x_v ln(x_v/σx_v):** exactly additive under tight splits; matches Galois on VT; needs a canonical σ-compatible optimal weighting.
  - **Unification:** a monotone ϑ-derivation with D(C₇) < 0 on all graphs is an infinitesimal Branch-B object. "No finite certificate" and "first-order Θ < ϑ" are the same question.
- **Theorem R9 (Galois entropy) [PROVED, under admissibility]:** J(G) = inf{D(x‖z) : x ∈ optimal ϑ-face, z ∈ its Galois-conjugate affine hull, z ≥ 0}.
  - **Properties:** monotone under all ϑ-tight maps; additive; equal to the Galois twist on VT graphs; exactly Leibniz for gadget × VT.
  - **Consequence:** it closes the catalytic door for admissible catalysts.
  - **The 42-core:** its optimal weighting is numerically unique, with 22 values not in ℚ(ϑ) at small height. Its admissibility needs exact algebra.
  - **Remaining finite routes:** inadmissible gadgets, gadget × gadget products, or fields with no compatible real embedding.
- **Theorem R10 (Galois affinity) [PROVED, under admissibility]:** Φ_s(G) = sup Σ x^{1−s}z^s over optimal ϑ-weightings x and nonnegative Galois-conjugate z.
  - **Properties:** monotone under all tight maps at every s; additive; exactly Galois on VT; exactly multiplicative for gadget × VT; contains R9.
  - **Consequence:** an exact curve, so second-order cuts are closed.
  - **Remaining finite routes:** gadgets with no nonnegative conjugate point, gadget × gadget on a right-hand side, or no compatible real embedding.
- **Theorem R11 [PROVED]:**
  - The row-sum lemma holds for every graph, because (1/ϑ(H))·1 ∈ TH(H̄) always. So Φ_s(G⊠H) = Φ_s(G)Φ_s(H) whenever one factor is Galois-proportional (its face contains a point in ℚ·ϑ). All VT graphs are Galois-proportional.
  - R10 now allows any number of proportional factors per right-hand component, and arbitrary left-hand components.
  - **Remaining:** right-hand products of two or more non-proportional gadgets (for example two 42-cores), inadmissible gadgets, and incompatible fields.
- **Theorem R12 (conditional multiplicativity) [PROVED]:** a minimax dual for Φ_s gives multiplicativity when the weighted-ϑ maxima stay on the optimal faces (★x) and the conjugate couplings do not beat products (★z). Both hold for VT and proportional factors.
  - **For genuine gadgets:** both are expected to fail (curvature of TH; correlated couplings), so the last finite door is probably real.
  - **Status:** this line has reached diminishing returns.
- **Branch B revisited** (`r7_tight_fill.md` §15):
  - **Theorem BD:** Θ < ϑ ⇒ a monotone ϑ-derivation with D(C₇) < 0 exists on all graphs (derivative of the Vrana path). Hence a *first-order* finite certificate built only from ϑ-tight relations would prove Θ = ϑ. R7–R12 show none exists in their classes; the gadget-pair door is where one could.
  - **Candidate:** Galois-twisted Lovász F_c = ϑ^{1−c}(σϑ)^c. σ permutes C₇'s three distance classes, and σϑ is the Hoffman ratio at the second eigenvalue. F_c is consistent with all repo relations for c ≤ 0.0187 (C23-binding). It is spectral for some c > 0 iff α(C₇^k) ≤ ϑᵏ(r₂/ϑ)^{ck}.
- **F_c attack + Galois silence** (`r7_tight_fill.md` §16):
  - **F_c has no shortcut:** not PSD (B2.5 + seals), not Galois transfer (codes are rational, near-optimality is not algebraic), and not refutable by any known capacity.
  - **Theorem R8′:** finite VT certificates of Θ(G) = ϑ(G) are impossible whenever ϑ(G) has a real conjugate in (0, ϑ(G)).
  - **Corollary:** among odd cycles, exactly C₃, C₅, C₉ are Galois-silent. C₉ is the only open odd cycle where a C₅-style finite certificate is not excluded.
  - **Speculative dichotomy conjecture:** Θ(C_n) = ϑ(C_n) iff n ∈ {3, 5, 9}.
- **C₉ test, arithmetic layer** (`r7_tight_fill.md` §17):
  - m₉ = y³ + 27y² − 81y − 243.
  - The share LP for C₉ is feasible, even with the χ̄_f budget; C₇'s is infeasible.
  - One-sided (C₅-style) fills are impossible because of the large negative conjugate. Any certificate needs 2-dimensional compressions.
  - Minimal identity: ϑ² = ϑ⁴/810 + (12/5)ϑ + 81/10. Its naive relation is false by integrality.
  - The smallest conceivable certificate compresses C₉^{⊠5} into C₉^{⊠3}. The combinatorial search was not run.

## 19. Round 7 (in progress): Seat Γ result (lead-verified core)

- **Γ-1:** Galois orbits of a code's Fourier data are lines, i.e. its 1-D shadows.
- **Γ-2 (ghost):** an exact Delsarte-feasible point on ℤ₇² with value ϑ², which passes every per-line test.
  - Lead-verified: f(0) = 1, f ≥ 0, f = 0 on all C₇⊠C₇ edges, P̂ ≥ 0, Σf = ϑ².
  - So no mechanism that looks at one Galois orbit at a time can prove the Galois-twisted code bound.
- **Γ-3:** for every code, |S| = F_cᵏ(1 + D_B(S)). The F_c bound is exactly a spectral parity-balance inequality.
- **Γ-4:** any proof must couple at least two Galois orbits. The natural tool is the {0,1} idempotence Ŝ∗Ŝ = 7ᵏŜ, which is Galois-equivariant.
- Report: `blackboard/round7_galois.md`.
