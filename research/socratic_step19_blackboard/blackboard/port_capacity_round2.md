# Port capacity, round 2: toward a proof of PP∞, plus the coordinator's reconciliations

**Scripts.** All in `blackboard/port_capacity/`: p7 (repackaged as importable), p10, p11, p12. Each was run with `python -B -W error` on CPU. The counterexample was re-checked by a solver-free brute force.

**Notation (from round 1).**
- H = Q + N. The core is Q = C₅(B,A,V,H,D) with weights q. The pendant N is adjacent only to B.
- Weights: w_B = q_B + n, w_N = n. For baseR5, q = (37, 19, 8, 8, 26) and n = 322.
- Z_m := Σ_j C(m,j)·α_w(Q^j)·n^(m−j).
- PP-UB [PROVED, round 1]: α_w(H^m) ≤ Z_m.

**Correction from round 1.** My statement "each G₇₁₀ port acts like a heavy pentagon, and the excesses sum to ≈1.45" was an over-claim at the vertex level. §3 reconciles it with Track H.

---

## 1. Reduction of PP to a one-step lemma

### Definition (OSL(G))

For a weighted graph G:

α_w(G ⊠ H) = α_w(G ⊠ Q) + n·α_w(G).

The "≤" direction always holds; the proof is the same expansion as PP-UB.

### Lemma 1.1 (three equivalent forms of OSL(G)) [PROVED]

The following are equivalent:

- **(a)** OSL(G) holds.
- **(b) B-layer extendability.** Write a core independent set of G⊠Q as layers (L_B, L_A, L_V, L_H, L_D) ⊆ V(G).
  - Each layer is independent.
  - Layers of C₅-adjacent letters are jointly independent and disjoint.
  - Its value is Σ q_ℓ·w(L_ℓ).

  Then α_w(G⊠H) = max over tuples of [Σ q_ℓ w(L_ℓ) + n·ext_G(L_B)], where ext_G(R) is the maximum weight of an independent set containing R. So (a) holds exactly when **some optimal core tuple has its B-layer inside a maximum-weight independent set of G**.
- **(c) Common maximizer.** On G⊠H, the weight functions w₁ = w_G⊗(q on Q, 0 on N) and w₂ = w_G⊗(1_B + 1_N) have a common maximum-weight independent set. For w₂ the {B,N} layers form G⊠K₂, so its maximum is α_w(G).

**Proof.** The N-layer T only meets the B-layer, through N ~ B. So T ∪ L_B must be independent in G, and T can be any extension of L_B.

### Theorem 1.2 (OSL on the closed class ⇒ exact PP for every m ⇒ PP∞) [PROVED]

**Statement.** Let 𝒦 = {H^a ⊠ Q^b : a, b ≥ 0}. If OSL(G) holds for every G ∈ 𝒦, then:
- α_w(H^a ⊠ Q^b) = Σ_j C(a,j)·n^(a−j)·α_w(Q^(b+j)) for all a, b;
- in particular α_w(H^m) = Z_m for all m;
- Θ_w(H) = n + Θ_w(Q).

**Proof.** Apply OSL with G = H^(a−1) ⊠ Q^b. This gives the recursion

α_w(H^a⊠Q^b) = α_w(H^(a−1)⊠Q^(b+1)) + n·α_w(H^(a−1)⊠Q^b).

Unroll the recursion. The final step uses lim Z_m^{1/m} = n + Θ_w(Q). ∎

**Consequence for baseR5.**
- OSL on 𝒦 ⇒ **Θ(C₇) ≥ (322 + √2089)^{1/5} = 3.2591177 > C23**.
- The ceiling of this route is (322 + 45.81775)^{1/5} = 3.2593165.
- This is consistent with the coordinator's check: ϑ_w(H₆) = 322 + ϑ_w(Q) = 367.8177545.

### Evidence for OSL [NUMERIC]

All counts below are exact CP-SAT optima, with weights random in [1, 9].

| Hypothesis on the weights | G tested | Mismatches |
|---|---|---|
| q_B ≥ every other q and n ≥ q_B (B-dominant) | 2–7 vertices | 0 / 220 |
| q_B ≥ max(q_A, q_D) only | 3–6 vertices | 0 / 70 |
| q_B ≥ max(q_V, q_H) only | 3–6 vertices | 0 / 70 |
| B-dominant with n < q_B | 3–6 vertices | 0 / 70 |
| B-dominant | **6–10 vertices** | 0 / 120 |
| q_B ≥ max(q_A, q_D) only | 6–10 vertices | 0 / 120 |
| Fully free weights | 6–10 vertices | 0 / 150 |

About 30% of the G's in every regime are weighted C₅'s.

- The class members tested exactly are those up to m = 3. All of them satisfy OSL, because exact PP at m ≤ 3 holds for baseR5 (round 1).
- **The only counterexample found** (p7, confirmed by a solver-free brute force) is:
  - G = C₅ with weights [2,3,4,3,1];
  - q = [2,3,4,4,3] and n = 1;
  - 48 < 49.

  Here q_B is below both max(q_A, q_D) and max(q_V, q_H).
- The round-1 m = 3 PP failure (q = [4,4,6,6,5]) is of the same type, with q_B < q_V, q_H, q_D.

**Conjecture OSL-B.** If q_B ≥ max(q_A, q_D), or q_B ≥ max(q_V, q_H), then OSL(G) holds for every weighted G. baseR5 satisfies both conditions.

### Partial progress on proving OSL-B [PROVED]

**Strict-Hall exchange lemma.**
- Choose a maximum-weight independent set J that maximises w(J ∩ L_B).
- Then every nonempty X′ ⊆ X := L_B ∖ J satisfies w(N(X′) ∩ J) > w(X′), strictly.

**Proof.** If equality held, (J ∖ N_J(X′)) ∪ X′ would be another maximum set with larger overlap with L_B. ∎

So OSL reduces to the following: for an optimal core tuple, one can swap X′ ↔ Y′ ⊆ N_J(X′) inside the B-layer. The A/D-layer vertices in N[Y′] are then either rerouted or paid for by the surplus q_B·(w(Y′) − w(X′)), using q_B ≥ q_A, q_D.

This is an alternating-chain argument on the pentagon of layers. I could not close it this round; it is the precise missing step.

### Consistency with the no-go results

Both no-go results below are consistent with this approach:

- **Mine:** every H-letter has a Q-neighbour, so no vertex of (Q⊔K̄_n)^k that carries a bulk coordinate has a separated image. Hence there is no cohomomorphism (Q⊔K̄_n)^k → H^k for any k.
- **Asymptotic-constructor's:** there is no separation-preserving embedding.

OSL is an α-level identity that holds **for all G at once**. It is not an embedding. The induction produces codes adaptively, coordinate by coordinate: at each step the B-layer is chosen inside a maximum set of the previous power. These are exactly the "mixed-filler, sparse" codes the asymptotic-constructor predicts.

---

## 2. Stage 36's B1 retirement is a fixed-m artifact (coordinator item 3) [PROVED + NUMERIC]

Stage 36 reported per-block rates 367.000, 367.087, 367.110 and ≥ 367.157 for m = 1..4, with gap ≤ 367.278. These were for the **merged** pentagon C₅[359,19,8,8,348]. Stage 36 then retired B1.

1. **Wrong object.** Merging N into D adds the edges H–N.
   - This lowers the ceiling to ϑ = 367.589 (vs 367.818).
   - It also destroys the pendant structure that PP uses.
   - On the merged graph, beating C23 needs 99.99% of ϑ. On H₆ under PP it needs Θ_w(Q) ≥ 45.5494, i.e. 99.96% of 322 + Θ_w(Q) — and α_w(Q²) = 2089 already gives Θ_w(Q) ≥ 45.7056.
2. **Fixed m cannot decide, by theorem.** PP-UB gives α_w(H₆⁴)^{1/4} ≤ Z₄^{1/4} ≤ (18,181,127,216 + 4,814,691)^{1/4} = **367.2264 < 367.5494**, using α_w(Q⁴) ≤ 4,814,691.
   - Likewise Z_m^{1/m} < 367.5494 for every m ≤ 15, even if PP is exact.
   - So **no computation at m ≤ 15 can exceed C23 on H₆, whatever the truth of PP**. Stage 36's m ≤ 4 data are uninformative about Θ_w.
3. **The deceleration is binomial convergence, not a low ceiling.**
   - The exact-PP values Z_m^{1/m} are 367.000, 367.087, 367.161 and 367.224 (m = 1–4). They match Stage 36's H₆ optima at m ≤ 3, and our m = 4 record is 367.2237.
   - Using product lower bounds for α_w(Q^j), the same sequence continues to 367.398 (m = 8), 367.5536 (m = 16, first crossing), 367.640 (m = 32) and 367.675 (m = 64), and converges to 367.7056.
   - The increments shrink like the binomial mixing term, with core density ρ = 45.7/367.7 ≈ 0.124: realisation needs about ρm ≥ 2 core coordinates of every pattern.

---

## 3. Track H's "ϑ = α on every radius-2 and radius-3 port ball" (coordinator item 2)

There is no contradiction. The pentagon is a **letter-level** (quotient) object.
- Its heavy letters B = I∖H and D = N_X(H) are global sets.
- The heavy edge B–D of the weighted C₅ becomes K_{|B|,|D|} in the blow-up. In G₆₇₈ that complete bipartite join is realised only by long alternating paths through the sparse core.
- So the odd cycles carrying the excess are long at the vertex level, as Track H says, yet they are a single pentagon in the quotient.

**Correction.** My round-1 per-port figures, f_ϑ(5..6) ≈ 0.18 summing to ≈1.45, were computed in the H₆-type quotient. They are not a vertex-local decomposition. I retract any reading of them as "local pentagons".

**Why a radius-r ball has ϑ = α while the whole graph does not.** The ball's boundary is un-jammed: boundary vertices lose their outside neighbours, so α(ball) absorbs the gain. In Localization Thm PC-2, the remainder G − ball then has χ̄ strictly above its α-share. The certified excess lives in that cut imbalance, which the quotient tracks exactly through ϑ-peeling.

---

## 4. Catalytic and spectral reformulation (coordinator item 4)

By Zuiddam duality on blow-ups, PP∞ holds iff the minimiser F* of F(H_bl) satisfies F*(H_bl) = F*(Q_bl) + n.

- We already have F(H_bl) ≤ F(Q_bl) + n for every spectral point F (Localization).
- A sufficient condition is that **every** spectral point is pendant-additive, i.e. F(H_bl) ≥ F(Q_bl) + n.
- ϑ is pendant-additive (coordinator check). Fractional Haemers is untested.
- There is no cohomomorphism certificate (§1), so pendant-additivity of F would have to come from properties of F itself.

OSL on 𝒦 is the combinatorial substitute for this. It is also what a Track-P builder can exploit constructively:
- Build H^m codes by recursion on m.
- At each step, solve the core MWIS on H^(m−1)⊠Q with the B-layer restricted to a fixed maximum code J of H^(m−1).
- Pad with N on J ∖ N[L_B].

The B-layer restriction only shrinks the search space. If OSL holds, the recursion loses nothing.

---

## 5. Next steps (confirm or kill)

1. **Prove OSL-B** by finishing the alternating-chain exchange in §1.
2. **Adversarial search for OSL failures** in the B-dominant regime: simulated annealing over (G, weights) with |V(G)| ≤ 12, maximising the deficit. A single failure on a G inside 𝒦 would kill exact PP. Even then, PP∞ could survive if deficits are subexponential.
3. **Exact α_w(Q⁴)** (current bounds 4,363,921 ≤ α_w(Q⁴) ≤ 4,814,691). This checks OSL(Q³) and gives exact PP at m = 4.
4. **Track P:** use the recursion of §4. The targets are α_w(H₆^m) ≥ 367.54938^m, reachable at m ≥ 16 if PP is exact.

Hygiene: this track wrote nothing to `scratch/`; writes only under `blackboard/port_capacity*`.
