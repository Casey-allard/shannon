# Step 19 / Stage 42: Blackboard Synthesis (rounds 1–4 plus Tracks H, M and P)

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

**Track M frames** (finished K = 5 jobs) [VERIFIED, `verify/v_theta_cert.py`]: ϑ(U_lowe_K5) ∈ [368.3745, 368.4179] and ϑ(U_rand_K5) ∈ [367.2894, 367.3366]. Both are below ϑ(G₇₁₀) = 368.511, so larger frame unions still add nothing. K = 6–8 are still running.

## 7. Open after round 4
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
