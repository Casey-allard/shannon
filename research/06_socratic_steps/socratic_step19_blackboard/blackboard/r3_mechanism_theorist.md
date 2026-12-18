# Round 3 — Mechanism theorist: the five-fold pattern is one heavy weighted pentagon

Lens: find the common cause of the five-fold pattern, propose a new upper-bound functional, and give the opposite-direction construction principle.

This board also answers two coordinator messages: the Track M digest, and the lead's P* pentagon reduction.

Scripts: `research/06_socratic_steps/socratic_step19_blackboard/r3_mechanism/`.
- Computations: `m1`–`m10`.
- Verifiers, sharing no code with them: `v_r3_verify.py` (dual-SDP ϑ, HiGHS edge-MILP) and `v_r3_verify2.py` (HiGHS edge-MILP).
- Raw outputs: `RESULTS_LOG.txt`.
- Runs used CPU only, `python -B -W error`. `scratch/` was left empty.

Tags: [PROVED], [VERIFIED] (two independent codes or solvers), [NUMERIC] (one exact solver, codes re-checked), [CONJECTURE], [KNOWN, cite], [REFUTED].

---

## 0. Verdict

1. **Common cause.** All five graphs store their ϑ-excess in **light "port" letters attached to two adjacent heavy letters of a weighted pentagon**. This is the heavy-pentagon configuration P_K = C₅[K,1,1,1,K]. [Structure KNOWN, this step: port_capacity, asymptotic_constructor, Track M, the lead's P* reduction.]
   - ϑ assigns each such port a **K-bounded constant**, f_ϑ(K) ↓ 3 − 2√2 = 0.17157 [VERIFIED].
   - The observed excess is 0.1888 per port on G₇₁₀ and 0.1890 per port on G₇₁₂. At the core's effective ratio K = (a+d)/2h = 45/16 this matches **f_ϑ(2.8125) = 0.18834** to 0.3% [NUMERIC, new].
2. **Why it does not become capacity.**
   - At fixed m, a port gains only O(1/K) [PROVED, port_capacity Lemma 4.2].
   - The asymptotic gain is governed by a single **corner derivative**: Θ_w(P_K) − K → e^κ [PROVED reduction, method of types, new]. Here κ = ∂_ρ[C(C₅;p_ρ) − h(ρ)] at ρ = 0⁺ is the per-light-symbol fixed-composition capacity at the heavy corner. ϑ (Marton) gives κ_ϑ = ln(4 − 2√2) = 0.1584.
   - **The coordinator's question "C(C₅;p) < log ϑ(C₅,p)?" therefore has a first-order, corner version (Conjecture CORNER below).** That is the cleanest form of the mechanism.
3. **[REFUTED] My first conjecture WPSS, Θ_w(C₅) = √α_w(C₅²).** It holds exactly at m ≤ 3 in the moderate regime (6 weightings, two solvers). But it fails in the heavy regime: the cube beats the square for P* = (359,19,8,8,348), for (6,1,1,1,6) and for (10,1,1,1,10) [VERIFIED]. That is binomial mixing, exactly as the corner analysis predicts. I withdraw WPSS.
4. **(b)** No existing functional separates ϑ on weighted pentagons.
   - Rank-type functionals give χ̄_f (the lead's Thm D1).
   - ϑ′ = ϑ on these powers [NUMERIC].
   - Spectral points restricted to C₅ blow-ups are convex [PROVED]. The square profile is not [NUMERIC], so any separating functional must be weight-adaptive.
   - Proposal: a **corner (first-order) Marton functional**: an upper bound on κ, cheaper than a global spectral point. Plus a test bed: P₂ = C₅[2,1,1,1,2] (7 vertices) and P* itself.
5. **(c)** Balanced cores (Θ = ϑ = k√5 by Lovász) are **exactly PP-compatible** at m ≤ 3 [VERIFIED].
   - A balanced core with k ≥ 4 has more room under PP∞ (0.944) than baseR5's entire ϑ-room (0.818).
   - Target: a frame/port configuration with core skew → 0.
   - **No claim is made that Θ(C₇) < ϑ(C₇).**

---

## 1. Prior-art check

Queries run through `archive_search.py`:
- "weighted pentagon capacity square saturation"
- "C5 blow-up Shannon capacity non-uniform weights"
- "alpha_w(Q^4) 4363921"
- "type capacity pentagon non-uniform distribution Marton"
- "heavy pentagon theta asymptotics 3-2sqrt2"
- "Poisson limit sparse ports dilution"

Hits, and what they cover:
- **Weighted-pentagon values.**
  - stage20 C2.1 / `wedge_c_c1` give (4,4,4,4,3): 73 and 592, read only as a C̄₇ record.
  - stage36 T36-2.x gives H₆ powers.
  - This step's boards: α_w(Q^m), α_w(Q⁴) ≥ 2089², and the P* sandwich (`r3_dual_prover` D2).
  - Nobody posed the corner-derivative question, or compared moderate and heavy regimes.
- **Heavy pentagon.**
  - stage36 §2.3: the ϑ-limit 3 − 2√2.
  - port_capacity Lemma 4.2: the fixed-m O(1/K) gain.
  - Both are re-derived and used here. The type/Poisson reduction, κ, and its link to Marton's ϑ(G,p) are new.
- **Literature** (web, 2026-12-15).
  - A 2023 survey of Lovász's work ([arXiv 2303.03148](https://arxiv.org/pdf/2303.03148)) calls C₅ "the only known Shannon capacity of a non-perfect graph".
  - I found no result on Θ_w(C₅) for non-uniform w, or on the fixed-composition capacity of C₅.
  - Marton's ϑ(G,P) (1993) remains the best upper bound there. Open externally.
- **New here:**
  - the per-port law match (§2.5);
  - the corner reduction and Conjecture CORNER (§2.4);
  - the WPSS test and its refutation (§2.2);
  - the convexity obstruction (§3.2);
  - the P₂ test bed / C₅-catalytic dichotomy (§3.2);
  - uniform-core PP exactness and the balanced-core rule (§4).

---

## 2. (a) Diagnosis

### 2.1 Reduction to one heavy pentagon [KNOWN, this step]

- H₆ = C₅(359,19,8,8,26) + N(322) ∼ B. Its core is Q = (37,19,8,8,26).
- G₇₁₀ = 32K₁ ⊔ G₆₇₈. G₆₇₈'s atom quotient R is pentagon (327,26,8,8,19) + 290.
- The lead (P* digest) shows Θ_w(P*) ≤ Θ_w(H₆) ≤ 322 + Θ_w(Q), with P* = C₅[359,19,8,8,348].
  - ϑ_w(P*) = 367.58856 [re-checked here: 367.5885578 CLARABEL, 367.5886352 SCS].
  - P* beats C23 only at 99.9893% of ϑ.
- G₁₅ attains exactly the H₆ values. G₁₁ and G₄₄ are port variants of the same frames. Their quotients were not re-derived by me; this is flagged.

**Shape.** In P* the two adjacent heavy letters are B(359) and D(348). The light letters A(19), V(8) and H(8) form the path between them. **This is exactly the heavy pentagon P_K with unequal light weights.**

The ϑ-excess of each object over α:

| Object | ϑ-excess over α |
|---|---|
| P* | 0.5886 |
| Q | 0.8178 |
| G₇₁₀ | 1.5105 |
| G₇₁₂ | 1.890 |

### 2.2 First conjecture (WPSS) and its refutation

WPSS (now withdrawn): Θ_w(C₅) = max(α_w, √α_w(C₅²)).

**Facts.**
- [PROVED] The maximal independent sets of C₅² are 10 permutation codes of size 5 and 525 sets of size 4 (`m5`).
- [NUMERIC] Near uniform, (ϑ_w − √α_w(C₅²))/ε² ≥ 0.0126 in every sampled direction, at ε = 0.1, 0.03, 0.01.

**Exact α_w(C₅^m).**
- m ≤ 3: CP-SAT (clique model) and HiGHS (edge model) agree [VERIFIED].
- m = 4: CP-SAT for 30 min (not proven), plus hinted searches (`m8`).

| w | ϑ_w | √α₂ | α₃^{1/3} (α₃) | m = 4 | cube > square? |
|---|---|---|---|---|---|
| (1,1,1,1,1) | 2.2360680 | 2.236068 | 2.154435 (10) | 25 | no |
| P₂ = (2,1,1,1,2) | 3.1965576 | 3.162278 | 3.141381 (31) | ∈ [100,121]; best found 100; hinted search: 100 (bound 122) | no |
| (3,1,1,1,3) | 4.1871587 | 4.123106 | 4.121285 (70) | — | no |
| (6,5,5,5,5) | 11.6942785 | 11.661904 | 11.462385 (1506) | ∈ [18360, 23538]; hinted: 18496 = 136² (bound 23599) | no |
| (4,4,4,4,3) | 8.5695037 | 8.544004 | 8.396673 (592) | — | no |
| Q = (37,19,8,8,26) | 45.8177542 | 45.705580 | 45.541282 (94,453) | ≥ 2089² | no |
| **(6,1,1,1,6)** | 7.1789084 | 7.071068 | **7.080699** (355) | — | **yes** |
| **(10,1,1,1,10)** | 11.1758750 | 11.045361 | **11.054823** (1351) | — | **yes** |
| **P* = (359,19,8,8,348)** | 367.5885578 | 367.087183 | **367.110206** (49,475,407) | — | **yes** |

**[REFUTED] WPSS.**
- In the moderate regime (heavy/light ratio ≲ 4) the square is never beaten at m = 3. Search at m = 4, 5 found nothing above it (P₂ m = 5 hinted: 315 < 316.23 = 10^{2.5}).
- In the heavy regime the cube beats the square.
- The moderate-regime "saturation" is the fixed-m shadow of the O(1/K) law, not an identity.
- The honest open statement is the coordinator's weak form, **"is Θ_w(C₅) < ϑ_w(C₅) for non-uniform w?"** Section 2.4 sharpens it.

### 2.3 Heavy pentagon: the ϑ side [VERIFIED, `m3`]

f_ϑ(K) = ϑ_w(P_K) − (K+1):

| K | 1 | 2 | 2.5 | 2.8125 | 3 | 6 | 10 | 30 | 100 | 10³ | 10⁴ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| f_ϑ(K) | 0.2361 | 0.1966 | 0.1908 | 0.1883 | 0.1872 | 0.1789 | 0.1759 | 0.1730 | 0.1720 | 0.17162 | 0.17159 |

The limit is 3 − 2√2 = 0.171573. So **ϑ gives every port a bounded, essentially scale-free excess.**

**Fixed-m capacity excess** (rate − (K+1)) at m = 3 [VERIFIED for K = 2, 3; NUMERIC for K = 6, 10]:

| K | 2 | 3 | 6 | 10 |
|---|---|---|---|---|
| excess at m = 3 | 0.1414 | 0.1213 | 0.0807 | 0.0548 |
| share of f_ϑ | 72% | 65% | 45% | 31% |

This share decays like 1/K, as Lemma 4.2 predicts.

### 2.4 The corner reduction and Conjecture CORNER

**[PROVED, method of types; the uniformity of o(ρ) is assumed for the "→" statements]**

1. log Θ_w(G) = max_p [Σ_v p_v log w_v + C(G;p)].
   - C(G;p) is the fixed-composition capacity. It is concave in p, since concatenating type-p and type-p′ codes gives a code of the mixed type.
   - By Marton (1993), log ϑ_w(G) = max_p [Σ p log w + log ϑ(G,p)].
2. For P_K, the two heavy letters form a clique. Let ρ = p(light).
   - Then C(C₅;p_ρ) = h(ρ) + κρ + o(ρ), where κ = lim_{ρ→0} [C(C₅;p_ρ) − h(ρ)]/ρ, maximised over the light sub-type.
   - Likewise log ϑ(C₅,p_ρ) = h(ρ) + κ_ϑρ + o(ρ).
3. Optimising over ρ gives ρ* ≈ e^κ/K and **Θ_w(P_K) − K → e^κ**.
   - From §2.3, e^{κ_ϑ} = 1 + (3 − 2√2) = 4 − 2√2, i.e. **κ_ϑ = 0.15840**.
4. A gain of constant order needs about m/K light symbols per word, so it first appears at **m ≳ K**. This is why every m ≤ 4 search on ports sees "nothing" (Lemma 4.2 is the finite shadow).

**[CONJECTURE CORNER]** κ < κ_ϑ. Equivalently, lim_K [ϑ_w(P_K) − Θ_w(P_K)] > 0.
- This is the first-order, corner form of "C(C₅;p) < log ϑ(C₅,p) for non-uniform p".
- The strong form, **κ = 0 (heavy–light dilution)**, says sparse light symbols carry e^{o(|L|)} words per light support L.
- Evidence:
  - (i) The fixed-m shares decay like 1/K (§2.3).
  - (ii) By hand [PROVED], N₁ = 2 single-light words per position are achievable, using tournament backgrounds A_k = b…b 1 a…a and B_k = a…a 3 b…b. These are pairwise separated, and 2 is the P₃ maximum. Alternating domain-wall families are valid codes, but give N(L) ≤ 2, i.e. κ = 0.
  - (iii) No family with exponentially many words per support was found.
- Evidence against the strong form: the cube beats the square at K = 6, 10, so mixing gains do grow with m. Whether they converge to 0 or to κ_ϑ is exactly CORNER.

**Why CORNER is the right target.**
- It is one number per light sub-type.
- It is a property of codes at vanishing light density, so local or "first-order" arguments become available.
- It is independent of C₇. Yet it controls how much of every port-type ϑ-excess in the five graphs is real.

### 2.5 Track M check: port excess is the heavy-pentagon constant

**Data** (`track_m_digest.md`, lead-verified):
- ϑ(G₇₁₀) − 367 = 1.5105 over 8 ports, i.e. 0.1888 per port.
- ϑ(G₇₁₂) − 367 = 1.890 over 10 ports, i.e. 0.1890 per port.
- Whole frames add almost nothing.

**Match.** The core Q's effective ratio is K = (a+d)/(2h) = 45/16. There f_ϑ(2.8125) = 0.18834 [NUMERIC]. The match is to 0.3% and holds in two different graphs. This is consistency evidence, not a proof.

**Mechanism, in answer to the coordinator ("why port-generated ϑ excess does not become capacity"):**
- (1) ϑ prices each port at the scale-free constant f_ϑ.
- (2) At fixed m a port is worth O(1/K) [PROVED]. The exact m = 2 law is α_w(P_K²) = (K+1)² + 1, and S2a's 367² + b² = 367² + 64 is its 8-port image. Per root that is 0.087, against 1.51 of ϑ-excess.
- (3) Asymptotically a port is worth e^κ − 1. Under CORNER it is worth less than ϑ's 3 − 2√2. Under κ = 0 it is worth o(1), so a bounded port closure (8–10 ports, Track M) contributes nothing.

**Own vertex-level check** (`m2_port_excess.py`): a certified single-port ϑ(S₁ ∪ S₂ ∪ {p}). It did not finish (671×671 SCS at machine load ~60). No result is claimed; it is listed in §5.

### 2.6 One-shot C₅-catalysis is zero [VERIFIED: CP-SAT OPT and HiGHS]

α_w(C₅[w] ⊠ C₅²) = 5·α_w for each of:
- (60,50,50,50,50): 550;
- Q: 225;
- (4,4,4,4,3): 40;
- (20,10,10,10,20): 150.

This matches dual_algebra's α(C₇⊠C₅²) = 15.

**Diagnosis in one sentence.** The five-fold pattern is the heavy-pentagon effect.
- ϑ charges a scale-free 0.17–0.19 per light port.
- Codes collect only O(1/K) per port at any fixed power.
- Whether they ever collect ϑ's constant is the open corner question CORNER.
- Odd-cycle frustration per se is not the cause: a uniform pentagon realises ϑ.
- Non-commutativity is not the cause either: C₅'s ϑ is attained by a classical code.

---

## 3. (b) Upper-bound functionals

### 3.1 Candidates

| Candidate | Verdict | Why / citation |
|---|---|---|
| Schrijver ϑ′ | useless | Not an upper bound on Θ in general ([arXiv 2505.07778](https://arxiv.org/abs/2505.07778)). On these objects `m7` gives ϑ′_w(P₂³) = 32.6624 = ϑ_w³ [NUMERIC]. ϑ′/ϑ⁺ asymptotics are sealed (DEAD_ENDS §1). |
| Szegedy ϑ⁺ | useless | ϑ⁺ ≥ ϑ. |
| Entanglement-assisted Θ* | cannot separate | [KNOWN] Θ ≤ Θ* ≤ ϑ (Beigi 2010; Duan–Severini–Winter 2013). Θ* < ϑ is known only for McLaughlin and Q⁻(5,q) via O ([arXiv 2612.15316](https://arxiv.org/abs/2612.15316)). O and O_p are ≥ 3.5 on C₇ (stage37). **Θ*(C₇) = ϑ(C₇) is open.** No known bound on Θ* goes below ϑ there. |
| Fractional Haemers, any field or algebra | ≥ χ̄_f | Sealed on C₇ (≥ 3.5). On these pentagons it equals χ̄_f (lead Thm D1), e.g. 3.5 on P₂. |
| Strassen support / known spectral points | ≥ ϑ | The known points are ϑ, χ̄_f, H_f^F, the ξ_f-complement, Vrana interpolations and O_p. Interpolation cannot leave the hull on vertex-transitive graphs (literature r1, row 2). |
| ϑ with symmetry/rank-restricted representations | ≥ ϑ | Restricting the feasible set of a minimum raises it. On vertex-transitive graphs, submultiplicative refinements sandwiched between α and ϑ equal ϑ (DA-1 S1). |

### 3.2 Structural constraints [PROVED] and test beds

**Lemma 3.2a (blow-up profile).** For any spectral point φ, F(w) = φ(C₅[K̄_w]) is:
- monotone;
- 1-homogeneous, because C₅[K̄_{cw}] = C₅[K̄_w] ⊠ K̄_c;
- subadditive, because C₅[K̄_{w+w′}] ≤ C₅[K̄_w] ⊔ C₅[K̄_{w′}] by splitting blobs;
- hence **convex**.

**Fact [NUMERIC, `m5`].** f(w) = √α_w(C₅²) is not convex: the largest midpoint excess is 0.0118.

**Consequence.** Θ_w(C₅) need not be convex, so it is a pointwise minimum over spectral points. A functional that separates ϑ on one skewed weighting need not be the same one that separates on another. The coordinator's remark, that the functional need not be a spectral point of unweighted graphs, is the right relaxation. In the corner regime one functional per light sub-type suffices.

**Lemma 3.2b (C₅-catalytic dichotomy)** [PROVED from DA-1].
- For any skewed pentagon P with Θ_w(P) < ϑ_w(P), and with P₂ as the cheapest instance:
  - either C₅-catalysis lifts P to ϑ, i.e. Θ_cat(P;C₅) = ϑ, which is consistent with Conjecture R;
  - or there is a C₅-tight spectral point below ϑ on P, i.e. **R is false**. That would be the W32.3-type point, at 7 vertices.
- So P₂ = C₅[2,1,1,1,2] (ϑ = 3.19656; best known √10) and P* are the smallest places where a W32.3-type object could first be detected.

### 3.3 Proposed functional: a corner Marton bound (first order in ρ)

**Target.** An upper bound κ* on the per-light-symbol capacity κ of §2.4, with κ* < κ_ϑ = 0.1584.

**Definition (proposal).** Let L be the light letters and S_L a light support. A sparse code is a family {(support L, labelling, heavy background)}.
- Its conflict rule is the one in §2.4/(ii): a light symbol beats a heavy one iff they are non-adjacent; two light symbols beat each other iff non-adjacent and distinct.
- κ* := lim sup_{|L|→∞} (1/|L|) log max over valid *sparse* families of the number of labellings per typical support.
- This is a purely combinatorial "Poissonised" capacity. In the K → ∞ limit it is an exact upper bound on κ, because heavy–heavy pairs never separate.

**Why it might beat ϑ.**
- ϑ's corner derivative comes from a smooth, fractional representation that spreads each light symbol over both heavy domains.
- κ* sees the integer constraint that each light event separates from only one heavy letter (1 from b, 3 from a) or from both (2), and that the light letters form P₃ (α = 2).
- The proven facts N₁ ≤ 2, and N(L) ≤ 2 for alternating domain walls, are the first two levels.

**Calibration.**
- G1: at the uniform point there is no corner, so the functional is not defined there and cannot over-kill C₅^{2m}.
- W32.3 / G₂₇: not applicable, since it is a pentagon-corner object. Honest limitation.
- **It does not bound Θ(C₇) directly.** It bounds the port mechanism of the frame graphs, and hence the letter route (P*, H₆, G₇₁₀).

---

## 4. (c) Opposite direction: what would beat the pattern

**Principle: balanced cores.**
- A uniform core C₅(k,k,k,k,k) has Θ = ϑ = k√5 exactly (Lovász). It has no corner loss, because it has no heavy–light asymmetry.

**[VERIFIED: CP-SAT in `m9` and HiGHS in `v_r3_verify2`, codes re-checked] Uniform cores are PP-exact.**
- Setting: H = C₅(k+n, k, k, k, k) + N(n) ∼ B.
- Result: α_w(H^m) = Z_m, with deficit 0, for k ∈ {1,2,3}, n ∈ {3,10,40}, m ∈ {2,3}.
- Contrast: with the pendant on a *light* B (weight k), α_w(H^m) = (n+2k)^m. Zero gain, and ϑ_w = α_w there as well (ϑ(C₅+pendant) = 3).
- So **pendant compatibility needs B ≥ n, not core skew.**

**Design target (under PP∞).** Θ(C₇)⁵ ≥ 367 + (√5 − 2)k with n + 2k = 367.
- k = 3 gives 0.708, already equal to baseR5's 0.7056.
- **k = 4 gives 0.944, more than baseR5's entire ϑ-room (0.818).**

Required configuration in C₇⁵ (or C₇⁶):
- 367-codes I ⊇ B and X = N ∪ A ∪ D;
- port sets V, H with B ∪ V and B ∪ H independent;
- A = N_X(V) and D = N_X(H);
- **|A| = |D| = |V| = |H| = |B| − |N| = k**.

baseR5 is (37,19,8,8,26), skewed. The objective is to minimise the skew (a + d + b) − 3h at fixed h, not to maximise h²/(a+d). Search space: frame-flip closures (Track M §0), maximising k_eff = min(|V|, |H|, |A|, |D|, |B| − |N|) at α = 367. Success means k_eff ≥ 3.

---

## 5. Decisive next computations

1. **The corner, directly.** Compute α_w(P_K^m) for K ∈ {6, 10, 20} and m up to about 2K, using hinted CP-SAT (product of square codes) and the sparse-family model of §3.3.
   - Track rate − (K+1). If it saturates well below f_ϑ(K) as m grows, that is evidence for CORNER.
   - If it climbs to f_ϑ, CORNER is false and the port route is alive, but only at m ≳ K.
2. **Exact α_w(P₂⁴)** (ϑ⁴ = 104.41; best found 100), and **α_w(P*⁴)** (needs 99.9893% of ϑ for C23).
   - Plain CP-SAT stalls (bound 121), because the LP relaxation is χ̄_f-type.
   - Use symmetry reduction plus the fibre decomposition T₀…T₄ ⊆ C₅³ with T_c ∪ T_{c+1} independent.
3. **Certified single-port ϑ on G₆₇₈** (`m2`), to confirm the 0.188-per-port law at vertex level.
4. **Balanced-core frame search** (§4).

## 6. Calibration quartet

- **W32.3.** No C₅-tight sub-ϑ claim is made. §3.2b shows that P₂/P* is where a W32.3-type point would first appear.
- **G1.** No functional is claimed below √5 on uniform C₅^{2m}. `m6` confirms that nonlinear 25-codes in C₅⁴ reach the product profile (Σ C(z,2) = 14; the CP-SAT bound ≤ 21 is not closed).
- **G0 / A38-3.** Every α is an exact {0,1} code, re-checked by independent code. No pattern-vs-null claim is made.
- **G₂₇.** No claim; the corner functional is pentagon-specific.
- **No claim Θ(C₇) < ϑ(C₇).**
- **Correction made this round:** WPSS was stated, then refuted by the heavy-regime cube data (P*, (6,1,1,1,6), (10,1,1,1,10)). It has been withdrawn.
