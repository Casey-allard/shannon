# Red-team, round 1: attacks on port_capacity (rounds 1–2), dual_algebra and Track H

**Scope.**
- Every check below uses red-team code only, in `blackboard/redteam/rt*.py`. No author script is imported.
- Exact weighted α comes from two independent paths: a HiGHS MILP (scipy, `mip_rel_gap = 0`) and OR-Tools CP-SAT. Each path uses its own model, and every returned set is re-checked pairwise.
- Weighted ϑ is computed with both CLARABEL and SCS.
- Runs are CPU only, with ≤ 8 threads, and `scratch/` is left empty.

## Verdict table

| # | Claim | Verdict | Evidence |
|---|---|---|---|
| 1a | PP-UB: α_w(H^m) ≤ Z_m and Θ_w(H) ≤ n + Θ_w(Q) | **CONFIRMED** | Short independent proof: H_w ≤ Q_w ⊔ K̄_n as a cohomomorphism. Map N_i and the i-th "bulk" copy of B both to k_i (the pair N_i, B_j is always an edge). (Q ⊔ K̄_n)^⊠m splits into ⊔_S Q^S ⊠ K̄_{n^{m−\|S\|}}. Shannon/Zuiddam additivity with K̄_n finishes the proof. |
| 1b | Localization Θ(G) ≤ Θ(G[S]) + χ̄(G−S), and corollaries (a)–(c) | **CONFIRMED** | Elementary, Zuiddam not needed: Σ_j C(m,j)·α(G[S]^j)·c^{m−j} ≤ (Θ(G[S]) + c)^m. Corollary (b): delete one copy of each heavy vertex; that pair is adjacent, so it is one clique. |
| 1c | Lemma PP-R (B-forest realization) | **CONFIRMED** | The converse direction was re-proved. If two cube tops x, y conflict, then wherever x is light, y is light or B (N against a light letter separates). So S = L(x) ∪ L(y) lies in both cubes, and x\|_S, y\|_S either coincide (two cubes cover the same element) or conflict inside C_S. |
| 1d | Exact identities at baseR5 | **CONFIRMED** | Both solvers give α_w(Q^j) = 45, 2089, 94,453 and α_w(H^m) = 367, 134,753, 49,496,015 = Z_m for m ≤ 3. ϑ_w(Q) = 45.8177542 and ϑ_w(H) = 367.8177545. The letter graph was rebuilt from the raw C₇⁵ words (`rt1`). |
| 1e | "PP holds in the B-dominant regime" (40/40 at m = 3) | **REFUTED** | See §1. |
| 1f | OSL-B, from round 2 | **REFUTED** on members of the class 𝒦 | See §1. |
| 1g | Theorem 1.2 (round 2): OSL on 𝒦 ⇒ PP for all m ⇒ PP∞ | **CONFIRMED as an implication** | Unrolling the recursion is correct. The limit step is correct because Z_m ≥ C(m,j)·α_w(Q^j)·n^{m−j} with j ≈ pm. The theorem is only as good as OSL on 𝒦, and that is now false outside baseR5. |
| 1h | PP∞ for baseR5 (⇒ Θ(C₇) ≥ 3.2591177) | **UNVERIFIED, still open** | See §2. No archive theorem contradicts it, but there is no evidence for it beyond m = 3. |
| 1i | Θ(C₇)⁵ ≥ Θ_w(H₆) | **CONFIRMED** | Rebuilt from `baseR5_data.json`: all 7 letters are independent in C₇⁵, and all non-adjacent letter pairs are fully separated (0 confusable cross pairs). |
| 1j | m = 4 "new record" 18,185,407,553 | **UNVERIFIED** | p9 does not dump the code. |
| 2 | DA-1 and DA-2 | **CONFIRMED** (proofs) / **CONFIRMED WITH REPAIR** (wording) | See §3. |
| 3a | Track H Theorem H1: minrk_F(G₆₇₈) ≥ 336 over every field | **CONFIRMED WITH REPAIR** (simpler proof; one data misstatement) | See §4. |
| 3b | H-fact 6: radius-2/3 port balls have ϑ = α | **CONFIRMED numerically**; the interpretation is **UNSUPPORTED** | See §4. |

## §1. Pendant peeling is not a regime law: exact counterexamples (rt2, rt4–rt9)

**Exact PP failures** (values α_w(H^m) vs Z_m; HiGHS and CP-SAT both report OPTIMAL):

| Instance (q = B,A,V,H,D) | n | Result | Note |
|---|---|---|---|
| Authors' failure q = [4,4,6,6,5] | 20 | m = 2: 964 < Z₂ = 966 | Fails already at m = 2. Authors reported only m = 3: 29,971 < 30,146, which is confirmed. |
| [20,17,14,18,17] | 124 | m = 2: 26,288 < 26,291 | Strictly B-heaviest, n ≥ q_B |
| [34,29,9,11,17] | 196 | m = 2: 58,564 < 58,569 | Strictly B-heaviest, n ≥ q_B |
| [32,24,15,15,24] | 220 | m = 2: deficit 160 | Strictly B-heaviest |
| **[32,21,10,10,18]** | **189** | **m = 3: 12,349,131 < Z₃ = 12,350,751** | **baseR5-shaped** (see below) |
| [23,13,7,6,16] | 25 | m = 3: 166,923 < Z₃ = 167,005 | |

What makes [32,21,10,10,18], n = 189 baseR5-shaped:
- V = H, D is the second-heaviest letter, and q_B / max(other q) = 1.52 (baseR5: 1.42);
- B lies in the maximum set of Q;
- some optimal Q² code contains BB;
- PP is exact at m = 2.

**Failure rates at m = 2** (rt6, 3000 random instances), by q_B / max(other q):

| q_B / max(other q) | Failures |
|---|---|
| tie | 22/573 |
| 1–1.25 | 41/1322 |
| 1.25–1.5 | 2/575 |
| ≥ 1.5 | 0/530 |

**Empirical m = 2 criterion** (rt7, 1500 instances). PP at m = 2 held in all 1324 instances satisfying both:
- P1: B lies in a maximum-weight set of Q;
- P2: some optimal Q² code contains BB.

It fails in 32/176 of the others. baseR5 satisfies P1 and P2. This is suggestive, not proved.

**The m = 2 criterion does not propagate to m = 3** (rt8): among instances satisfying P1, P2 and exact m = 2, there are 1/60 failures, and 3/100 when q_B ≥ 1.15·max.

**OSL-B is false on the class 𝒦** (rt5, rt9):
- OSL(H) fails for [20,17,14,18,17], n = 124, which satisfies both OSL-B hypotheses.
- OSL(H⊠Q) fails with deficit 1360, and OSL(H²) with deficit 260, for [32,21,10,10,18], n = 189. This q satisfies q_B ≥ max(q_A, q_D) and q_B ≥ max(q_V, q_H).
- So "a single B-dominant failure on H^a⊠Q^b kills exact PP" has happened: exact PP is not a consequence of B-dominance.

**baseR5 itself survives every test available:**
- OSL(G) holds for G ∈ {Q, H, Q², H⊠Q, H²}.
- It holds on 1500 random weighted G with ≤ 10 vertices.
- 800 further random B-dominant (q, n, G) triples gave 0 OSL failures, so OSL failures on random small G are rare. The failures appear on the class members themselves.

The next class level needs α_w(Q⁴), which is not known exactly. PP at baseR5 therefore rests on instance-specific luck: possibly the three-way tie α_w(Q) = A+D = B+V = B+H = 45, which the failing instance lacks (42 vs 39). It does not rest on a structural law.

**Deficit trajectory** (rt10, q = [23,13,7,6,16], n = 25):
- The ratio α_w(H^m)/Z_m is 1, 1 and 0.999509 for m = 1, 2, 3.
- At m = 4 the result is inconclusive: α_w(Q⁴) ∈ [820,836, 926,236] and α_w(H⁴) ∈ [9,186,961, 10,404,519] after 600 s of CP-SAT.
- So whether the deficit decays subexponentially (harmless) or geometrically (kill) is **undecided** even on a failing instance.

## §2. PP∞ versus the archive

No proven theorem contradicts PP∞:
- **T36-2.2(5):** a fixed-block ceiling at Θ_w(G₀)^{1/d₀}; it is tautological for G₀ = H₆.
- **T36-2.2(2–4):** ceilings for S2a, S3b and hetGao only.
- **T36-2.3:** a lower bound through C₅[359,19,8,8,348], with ϑ = 367.5886.
- **T36-2.11 and the #658/#659 audits:** cover only q = 2 fuel-preserving homomorphisms. The "stop on H₆" was a budget decision, not a theorem.
- **B1 retirement** (beat2): a heuristic ("very likely futile") about the merged-N C₅ embedding.
- **Stage 25 seals:**
  - the baseR5 odd-cycle LP ≤ 134,825 is m = 2 only;
  - the "manifold seal" was narrowed by the Stage-26 forensic correction to fixed abstract Letter.sep port-monoids.
- **C2.1:** a finite-m port-coupling observation.
- **NonPerronBarrier:** concerns ϑ, not 367.7.
- The "stage11 N+ϑ(C₅,w)" cap searched for turned out to be the ϑ ceiling 367.82, i.e. LB-X1.

The only upper bound on Θ_w(H₆) in the archive is ϑ_w = 367.8178.

**Why no standard tool can decide this.** ϑ is pendant-additive in every instance tested (rt3: 300 random weightings, gap < 1e-6), including the failing ones. So ϑ cannot separate Θ_w(H) from n + Θ_w(Q) in either direction.

## §3. Dual algebra

**DA-1 (i)–(iii): proof checked.**
- T_q is the minimum of non-decreasing functions.
- The H-tight minimizer exists because Zuiddam's minimum is attained.
- φ_q(H) → t_H because (φ_q(H)/t_H)^q ≤ T_q ≤ |V(G)|.
- Δ is closed in the product topology.

**Corollaries (a)–(d):** correct.

**Prior art.** stage19 Thm B5's "Θ_cat" is a *different* object: sup r(a,b) with Lovász-umbrella PSD side coordinates. There is no collision.

**Novelty.** DA-1 is a routine consequence of Zuiddam duality plus compactness, so it should be labelled "corollary", not "theorem".

**DA-2:** one line, correct.

**Repairs to wording:**
- "The only known graph with Θ < ϑ is G₂₇" is false. Haemers' 1979 construction is a family, and other minrank-below-ϑ examples are known. Replace with "the calibration positive control".
- The H_f^D(C_{2k+1}) = k + ½ claim relies on the archive's StructuralBounds; it was not re-checked here.

## §4. Track H (rt11, own adjacency built from `g710_verts.txt`)

**Recomputed independently:** |V| = 710, 32 isolated vertices, 2014 edges, 0 triangles, α(G₇₁₀) = 367, α(G₆₇₈) = 335.

**Track H's partition (h1_partition.json; indices refer to positions in the core list):**
- S₁ and S₂ are independent of size 335.
- The ports are pairwise non-adjacent.
- Every port has a unique anchor a, with N(p) ∩ N(a) = ∅.

**Data misstatement.** Ports 553 and 575 meet the other side in **2** vertices, not "5–6".

**H1 repair (simpler, field-free).**
- Put U_{S₁} = Id. A port p anchored at a ∈ S₁ forces v_p ∝ e_a.
- The zero constraints on S₂ \ N(p) and the bipartite pattern then force column a of U_{S₂} to be supported on N(p) ∩ N(a) = ∅. So that column is zero.
- But U_{S₂} must be invertible. Hence minrk ≥ 336 over every field.
- One port suffices. The perfect-matching statement for B′ is not needed.

**H-fact 6.** CLARABEL and SCS both give ϑ = α on every radius-2 ball (excess ≤ 5e-8) and on the radius-3 balls; see §5 for the full list. "The excess is global" is a fair description. "Real capacity must come from long odd cycles" does not follow: S2a's +64 at the square already uses ports and the core jointly.

## Most dangerous weakness in the PP route

Exact pendant peeling fails at m = 2 and m = 3 for B-dominant, baseR5-shaped weightings, e.g. q = [32,21,10,10,18], n = 189. OSL-B is false on H⊠Q and H². The baseR5 evidence (m ≤ 3) is therefore an instance-specific coincidence, not a regime law.

PP∞ for baseR5 now rests on two unsupported points:
- an unproved m ≥ 4 identity whose first test needs the unknown α_w(Q⁴);
- even if finite PP fails there, the claim that deficits stay subexponential.

No upper-bound tool, ϑ included, can see the difference.

## §5. Raw outputs

rt2 (baseR5):
- ϑ_w(Q) = 45.8177542 (CLARABEL) / 45.8177543 (SCS); ϑ_w(H) = 367.8177545 / 367.8177264.
- α_w(Q^j) = 45, 2089, 94,453 (HiGHS = CP-SAT, OPT).
- α_w(H^m) = 367, 134,753, 49,496,015, equal to Z_m.

rt2 (authors' failure instance q = [4,4,6,6,5], n = 20):
- α_w(Q^j) = 11, 126, 1386.
- α_w(H²) = 964 vs Z₂ = 966; α_w(H³) = 29,971 vs Z₃ = 30,146.

rt9 (the failing OSL members; the rest are ok):

| q | n | Member | lhs | rhs |
|---|---|---|---|---|
| [32,21,10,10,18] | 189 | OSL(H⊠Q) | 2,256,602 | 2,257,962 |
| [32,21,10,10,18] | 189 | OSL(H²) | 12,349,131 | 12,349,391 |
| [23,13,7,6,16] | 25 | OSL(H⊠Q) | 91,148 | 91,230 |

rt9 (baseR5): OSL holds for Q, H, Q², H⊠Q and H², with values 16,579 / 134,753 / 767,111 / 6,105,549 / 49,496,015.

rt11: radius-3 balls have sizes 70–132 and α = 47–96; ϑ − α ≤ 4.8e-7 on CLARABEL and agrees with SCS to 2e-4.

rt10: as quoted in §1.

Hygiene:
- All scripts are in `blackboard/redteam/`.
- `scratch/` is empty, and no binaries were built.
