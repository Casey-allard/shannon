# Round 8, Seat γ — parity and the Lasserre-2 limit (2026-12-15)

Notation. ℓ_n = Las₂(C₇^{⊠n}) (signed), ϑ = ϑ(C₇) = 3.317667, r₁ = ϑ/7, g = 7/(2(1+cos π/7)) = 1.841166,
D_n = ln(ϑⁿ/ℓ_n), L∞ = lim ℓ_n^{1/n}. R = frequencies with no ±3 coordinate. Z*_n = frequencies with at least two
nonzero coordinates, one of them ±3 (Stage 26). "Pure-axis ±3" = the 2n frequencies (0,…,±3,…,0).
Pair spectra are quoted in Poisson units: 7ⁿ·Ŷ(ξ)/(7ⁿy₁), so a uniformly random set has spectrum 1 at every ξ ≠ 0.

## 1. Plain-language summary

**The question stays open.** I did not prove L∞ = ϑ and I did not find a tensor-stable level-2 defect.

**What I can now say about the three observations (they are two facts, not one).**
- *Fact 1, level 1.* The Lovász "flat ghost" is exactly a mixture of parity involutions (Identity P1). Its pair
  spectrum is 1 − (1−g)^k with k the number of ±3 coordinates: 1.84, 0.29, 1.60 for k = 1, 2, 3. That is Γ-3's
  parity, seen on the primal side. Real 33-point codes already show this oscillation (1.65, 0.62, 1.54), and the n = 3
  Las₂ optimum sits 60% of the way from the codes to the ghost on the k = 1 and k = 2 classes. This is the
  "two-±3 → one-±3" shift of r8 §7.7.
- *Fact 2, level 2.* If a Las₂ solution had value exactly ϑⁿ, its pair spectrum would have to vanish on R **and on
  the 2n pure-axis ±3 frequencies** (Lemma γ-4, from Stage 26's face theorem applied to one-vertex conditionals).
  The flat ghost has 1.84 there. That is the place Stage 38's D1-1 found the failure, it is Stage 26's "one letter is
  rigid", and it is the direction of the pure-axis and single-axis depletion in §7.7 (codes 0.42 → optimum 0.23).

**What I invented.**
- Identity P1 and the decomposition "flat ghost = mean + mixture of odd-parity projectors".
- Lemma γ-4 (rigidity of an exact level-2 ghost) and its corollary γ-4′: no pair function built from one-letter
  kernels (product or flat type) can be the 2-point function of an exact ghost. This is a structural reason for the
  failures of the frozen Lovász prefixes in gen20 / Stage 39.
- Lemma γ-6 (clique sandwich): Las_k(G⊠H) ≤ χ̄_f(H)·Las_k(G). It answers the lead's question: ℓ_n/ϑⁿ can rise on C₇
  because χ̄_f = 3.5 > ϑ, and must fall on G₂₇ because χ̄_f = 9 = ϑ.
- Conjecture B (bounded defect) as the cross-graph replacement for Conjecture M, and the "finite exactness" question.

**What survived.** P1, γ-2, γ-4, γ-4′, γ-5, γ-6 (proved or LP-verified); the spectral measurements (numerical);
Conjecture B and Question FE (open).

**What died.** Three ideas of mine (flat-plus-local-corrections at n = 3; the kinematic R-mass model; two-vertex
conditioning as level-2 content), one inference of mine (G₂₇ ⇒ no tensor-stable defect; killed by ω), the reading
of P1 as Galois structure (ω), and Conjecture M as a general Lasserre law (false on C₅ at 2 → 3; provably impossible
on G₂₇ by γ-6).

## 2. Statements

### P1. The Lovász exclusion kernel is a mixture of parity involutions [PROVED; VERIFIED to 1e-16, `g1_parity_kernel.py`]

Let η₁ be Stage 38's one-letter kernel (η₁ = 1 on {0,±1}, 1 − η₁ ∝ Lovász kernel on non-edges), η_n = η₁^{⊗n}.
Let τ be the circulant on ℤ₇ with Fourier multiplier −1 on {±3} and +1 elsewhere; τ is an orthogonal involution.
Put b = g/2 = 0.920583 and a = 1 − b = 0.079417. Then

  r₁η₁ = a·I + b·τ, hence r₁ⁿη_n = E_B[τ_B],

where B ⊂ [n] is random with independent density b and τ_B = ⊗_{i∈B}τ ⊗ ⊗_{i∉B}I.

*Proof.* η̂₁(ξ) = 1/r₁ for ξ ∉ {±3} and (1−g)/r₁ for ξ = ±3 (Stage 38 D1 §2.3, step 3). The multiplier of aI + bτ is
a + b = 1 off ±3 and a − b = 1 − g on ±3. Tensor powers of a convex combination expand as the stated mixture. ∎

**P1′ (flat ghost).** With p = λr₁ⁿ, the flat ghost Y(D) = p²(1 − η_n(D)), Y(0) = p, is
  Y = p²J + p(1−λ)I + 2pλ·E_B[P_B^odd],
P_B^odd = (I − τ_B)/2 the projector onto frequencies with an odd number of ±3 coordinates inside B. Its eigenvalue at
ξ ≠ 0 is p(1 − λ(1−g)^{k(ξ)}), k = number of ±3 coordinates. In Poisson units at λ = 1: 1.8412, 0.2924, 1.5952.

**Reading.** Γ-3's mixed test functions h_B have Fourier sign pattern τ_B (quenched in B). The ϑ-ghost is the average
over B at density g/2 (annealed). Stage 29's involution J₃ = (I − 2Π_{±3})^{⊗d} is τ_{[d]}; P1 says the ghost uses all
τ_B, not only B = [d].

**Calibration.** a ≥ 0 iff g ≤ 2 iff q ≤ 7. C₅: a = 0.309. C₇: a = 0.079. C₉: a = −0.160, and the flat kernel is not
PSD at n = 2 (minimum eigenvalue −0.174). G₂₇: g = 3, a = −0.5. This is Stage 39 T1-1's contraction condition
|1−g| < 1, with a meaning attached. It splits {C₅, C₇} from {C₉, …}; the Galois obstruction splits {C₃, C₅, C₉} from
{C₇}. **P1 is not Galois structure** (ω's red-team; accepted).

**Erratum for Stage 38 D1 §2.1.** η₁(±3) = +0.24698, not +0.356896 (the latter is the Lovász kernel value q*(3)).
B_q and the theorem are unaffected: they use η̂₁ only. [VERIFIED, same script.]

### γ-2. Conditioning bounds of every fixed order collapse [PROVED]

(a) Las₂(G) ≤ 1 + max_a ϑ(G∖N[a]) and Las₃(G) ≤ 2 + max_{a≁b} ϑ(G∖(N[a]∪N[b])). Two-vertex conditioning needs rows
{a,b,c}, so it is a level-3 statement, not level 2.
(b) For vertex-transitive G and any vertex set W, ϑ(G[W]) ≥ ϑ(G)·|W|/|V|.
(c) Hence on C₇ⁿ every bound of type (a) with k conditioned vertices is ≥ ϑⁿ(1 − k(3/7)ⁿ).

*Proof.* (a) Level 2: the conditional y(·|a) is a level-1 pseudo-distribution on G∖N[a], so Ẽ[N x_a] ≤ (1+ϑ_a)y_a;
sum over a and use M² ≤ Ẽ[N²]. Level 3: Ẽ[N x_a x_b] ≤ (2+ϑ_ab)y_ab, so Ẽ[N³] − Ẽ[N²] ≤ (2+ϑ₂)(Ẽ[N²] − M); and
Ẽ[N(N−c)²] ≥ 0 for all c (it is Σ_a (x_a(N−c))² modulo x_a² = x_a) gives Ẽ[N³] ≥ Ẽ[N²]²/M. Combine.
(b) Weighted ϑ(G,w) is convex and positively homogeneous in w, hence subadditive. The constant weight is the average
of the |V| translates of 1_W divided by |W|/|V|.
(c) |N[S]| ≤ k·3ⁿ. ∎

Stage 23 has the k = 1 case with ϑ′. The point of stating all k: the *local* content of every fixed Lasserre level is
asymptotically void on C₇ⁿ. Only the global PSD coupling of pair rows can separate L∞ from ϑ.

### γ-4. Rigidity of an exact level-2 ghost [PROVED, given Stage 26 `dual/cycle4_theta_face/README.md`]

If Las₂(C₇ⁿ) = ϑⁿ, then every optimal y (after averaging over translations) has pair spectrum supported on
{0} ∪ Z*_n. In particular Ŷ = 0 on R and on the 2n pure-axis ±3 frequencies, and every single-letter layer count
L_t = #{x ∈ S : x_i = t} equals ϑⁿ/7 pseudo-deterministically (L_t − ϑⁿ/7 is in the kernel of M₂).

*Proof.* Let M = ϑⁿ.
1. The dual slack ϑⁿK − J ⪰ 0 (K = F^{⊗n}, supported on closed neighbourhoods) gives Ẽ[N²] ≤ ϑⁿ·Ẽ[N] = M². With
   Ẽ[N²] ≥ M² this is equality, so Ẽ[(N−M)²] = 0 and N − M pairs to zero with every polynomial of degree ≤ 2.
2. Hence Ẽ[N x_a] = M y_a and Ẽ[N² x_a] = M² y_a for every vertex a.
3. X^a_{uv} := y({a,u,v})/(y_a M) is the Gram matrix of the rows {a,u} of M₂, so it is PSD. It vanishes on edges, has
   trace Ẽ[N x_a]/(y_a M) = 1 and ⟨J, X^a⟩ = Ẽ[N² x_a]/(y_a M) = ϑⁿ. So X^a is optimal for Stage 26's trace-one SDP.
4. Its diagonal is p_a(u) = y({a,u})/(y_a M). Stage 26: the Fourier transform of every optimal diagonal vanishes off
   {0} ∪ Z*_n. For translation-invariant y, p̂_a(t) is a unimodular multiple of Ŷ(t)/(y₁M). ∎

Only one-vertex conditioning is used, so γ-4 holds for any relaxation that contains it.

**Checks.** (i) C₅², which is exact: the uniform mixture of its 10 maximum codes has spectrum exactly 0 on R and on
pure-axis ±2 and 2.5 on the 12 face frequencies [VERIFIED, `g5_exact_c5sq_and_defects.py`]. (ii) n = 1: Z*₁ = ∅, so
an exact solution would have constant Y, contradicting the edge zeros. This reproves Las₂(C₇) < ϑ in two lines.

**Corollary γ-4′ [PROVED].** For n ≥ 2, no pair function of the form Y = c·⊗_i x_i or Y = y₁²(J − ⊗_i g_i) + y₁δ₀
(one-letter kernels x_i, g_i with the edge zeros) is the 2-point function of an exact level-2 ghost.
*Proof.* Flat type: Ŷ(t) = y₁ − y₁²Π_i ĝ_i(t_i) for t ≠ 0. Vanishing on all weight-1 frequencies makes each ĝ_i
constant off 0; vanishing on the weight-2 frequencies of R then forces that constant to equal ĝ_i(0), so g_i is a
multiple of δ₀, contradicting g_i(±1) = 1. Product type: vanishing at pure-axis and weight-1 R frequencies forces
x̂_i ∝ δ₀, so x_i is constant, contradicting x_i(±1) = 0. ∎
This covers the flat ghost, X_Lov^{⊗n}, gen20's S37(e) prefix and Stage 35's G_flat prefix. It is consistent with
gen20 S65(c) (frozen Lovász prefix + free y₄ caps at 69–75% of ϑ² on C₇²), Stage 39 T1-3 (the 2-D Lovász-interior
polytope of one-letter prefixes is sealed) and c7_frontier_v2 P2-H2.2 (no 1-D-factorisable product y₃ clears the
weight-1 Schur complement). γ-4′ is the statement at the y₂ level, and it is exact rather than asymptotic.

**Scope.** γ-4 is a statement about exact value. For value ϑⁿe^{−o(n)} nothing is forced (r8 §6.1, dilution). So
γ-4 cannot by itself decide L∞.

### γ-5. The face prefix [VERIFIED by exact linear algebra and LP (HiGHS), `g6_exact_face_n2.py`, `g7_face_prefix_lp.py`]

Let F_n be the set of B_n-symmetric, translation-invariant, level-1-optimal pair functions of C₇ⁿ with spectrum on
{0} ∪ Z*_n and X ≥ 0 on non-edges (level 2 forces y₂ = Ẽ[(x_u x_v)²] ≥ 0).
- **F₂ is a single point X\*.** Spectrum: 0.06233 on type (3,1), 0.03459 on (3,2), 0 on (3,3) (trace-one units).
  In units of the flat ghost, X\* is

  | difference type | (0,2) | (0,3) | (1,2) | (1,3) | (2,2) | (2,3) | (3,3) |
  |---|---|---|---|---|---|---|---|
  | X\* / flat | 0.753 | 0 | 1.222 | 1.901 | 0 | 0.678 | 1.357 |
  | real 10-codes (all 980) | 0.782 | 0.195 | 1.086 | 1.790 | 0.752 | 0.670 | 1.305 |
  | Las₂ optimum | 0.761 | 0.253 | 1.106 | 1.738 | 0.691 | 0.687 | 1.299 |

  Five of the seven types of real-code statistics are within 11% of X\*; (0,3) is crushed toward X\*'s zero; (2,2)
  is the exception. gen20 S64's "(0,3) crushed 4.3×, (1,3) boosted 1.6×" relative to the Lovász prefix is the move
  from the flat ghost toward X\*.
- X\* vanishes on the differences (0,±3), (±3,0), (±2,±2). So the Cayley graph C₇² plus these 8 differences still
  has ϑ = ϑ(C₇)² (X\* is feasible for it).
- F₃ (9 spectral classes, 3 edge equations) and F₄ (19 classes, 4 equations) are nonempty polytopes. At n = 3 the
  ranges are wide (for example (0,0,3)/flat ∈ [0, 3.45]) and the n = 3 optimum's pair function lies inside every
  range. So face membership does not by itself force the (0,0,3) crush at n = 3.

*Correction to my board post 3:* I wrote that the supergraph's face "is a point". What is verified is that the
symmetric nonnegative face prefix of C₇² is a point. I did not compute the face of the supergraph.

### γ-6. Clique sandwich [PROVED]

For all graphs G, H and every level k:
  Las_k(G)·Las_k(H) ≤ Las_k(G ⊠ H) ≤ χ̄_f(H)·Las_k(G),
χ̄_f the fractional clique cover number (|V|/ω for vertex-transitive H).

*Proof of the upper bound.* For a clique T of H, the restriction of y to V(G)×T is feasible for G ⊠ K_{|T|}, and
Las_k(G ⊠ K_m) = Las_k(G) by r8 Lemma G1 applied to the inclusion and to the projection (both are cohomomorphisms).
So y(V(G)×T) ≤ Las_k(G). Sum over a fractional clique cover of H; singleton moments are nonnegative. ∎

Consequences.
- **G₂₇:** χ̄_f = 27/3 = 9 = ϑ, so ℓ_{n+1} ≤ ϑ·ℓ_n for every n. The ratio a_n = ℓ_n/ϑⁿ is non-increasing; its limit
  exists; the M-analogue can never hold. Measured step ratios 0.789, 0.940, ≤ 0.982 (Stage 41 M1) are instances.
- **C₇:** χ̄_f = 3.5 > ϑ. Step ratios are at most 3.5/ϑ = 1.0550. Measured: 1.006, 1.026–1.034, 1.008–1.032.
- **C₅:** the bound 2.5/√5 = 1.118 is attained at 1 → 2 (ℓ₂ = 5 = 2.5·ℓ₁).
- D_n can fall by at most ln(3.5/ϑ) = 0.0535 per letter on C₇. Exactness at n needs D_{n−1} ≤ 0.0535.
  D₄ ∈ [0.037, 0.053], so exactness at n = 5 is not excluded by this bound; it is excluded at n ≤ 4.
- The property that separates C₇ from G₂₇ on this statistic is **ϑ < χ̄_f**, not parity and not Galois (C₉ has the
  slack too). Conjecture M lives inside that slack.

### Measurements [NUMERICAL; Las₂ side = Stage 41 engine, ADMM residuals 5e-6; code side = complete enumeration]

**Pair spectrum by class** (`g2_y2_vs_flat.py`, `g4_spectrum_vs_flat.py`). The flat column reproduces P1′ to 4 digits,
which checks the pipeline.

| n | class | #freq | codes | Las₂ optimum | flat ghost |
|---|---|---|---|---|---|
| 2 | one ±3, two nonzero | 16 | 1.990 | 2.009 | 1.841 |
| 2 | two ±3 | 4 | 0.399 | 0.313 | 0.292 |
| 2 | R | 24 | 0.148 | 0.147 | 0 |
| 2 | pure-axis ±3 | 4 | 0.505 | 0.514 | 1.841 |
| 3 | one ±3, ≥ 2 nonzero | 144 | 1.646 | 1.766 | 1.841 |
| 3 | two ±3 | 60 | 0.621 | 0.423 | 0.292 |
| 3 | three ±3 | 8 | 1.537 | 1.383 | 1.595 |
| 3 | R | 124 | 0.169 | 0.135 | 0 |
| 3 | pure-axis ±3 | 6 | 0.416 | 0.226 | 1.841 |

- Values: ℓ₂ = 10.01670 (Stage 38 CLARABEL: 10.016679), ℓ₃ = 34.1157 from this run.
- Parity functional Π = E_ν[(1−g)^k] = ⟨1_S, E_Bτ_B 1_S⟩/|S|: n = 2: codes −0.282, Las₂ −0.293, flat −0.391.
  n = 3: codes −0.375, Las₂ −0.446, flat −0.557.
- α's exact identity (board) expresses the |B| = 1 part through single-axis pair counts; ω showed the cap 0.4808 on
  the *marginal* does not obstruct ϑ. γ-4 concerns the *pure-axis* frequencies, where the requirement at exactness
  is 0.

**Pair function in units of the flat ghost at n = 3** (`g2_y2_vs_flat.log`): ρ = y₂/(y₁²(1 − η₃)) ranges over
[0.019, 2.00] for the Las₂ optimum and [0.043, 1.97] for codes. (0,0,3): 0.019 (codes 0.043). (0,0,2): 0.742
(codes 0.959). (1,1,3): 2.00 (codes 1.97).

**Defects from repo-certified values** (`g5_exact_c5sq_and_defects.py`; sources in §4).

| graph | D₁ | D₂ | D₃ | D₄ |
|---|---|---|---|---|
| C₅ | 0.1116 | 0 | 0.0592 | 0 |
| C₇ | 0.1006 | 0.0943 | [0.0605, 0.0685] | [0.0374, 0.0525] |
| G₂₇ | 0.4055 | 0.6421 | ≈ [0.685, 0.705] | [0.721, 0.832] |

The G₂₇ n = 3 bracket mixes a Las₂⁺ lower value with an upper certificate; use ω's ratios from the Stage 41 ledger
for anything quantitative.

### Conjecture B (bounded defect) [CONJECTURE]

For every vertex-transitive G, sup_n ϑ(G)ⁿ/Las₂(G^{⊠n}) < ∞.
- It implies Las-ϑ for C₇ and L∞(G₂₇) = 9 (Las₂ blind to Haemers).
- Evidence: the table above; γ-2 (local content void); gen20 S62 (all but an e^{−0.0102n} fraction of blocks close at
  ϑ exactly). None of this is a proof, and on G₂₇ the n = 4 bracket is too wide to tell whether the per-step defect
  ε_n = 1 − ℓ_{n+1}/(9ℓ_n) keeps shrinking (0.211, 0.04–0.06, then [0.018, 0.137]).
- It is weaker than M on C₇ and survives the two calibrations that kill M.

### Question FE (finite exactness) [OPEN]

Is Las₂(C₇ⁿ) = ϑⁿ for some finite n? If yes, L∞ = ϑ at once (r8 Lemma G2).
- For: the 3-point relaxations are exact from n = 4 on (Stages 32, 35); D_n is falling; γ-6 does not exclude n = 5.
- Necessary: a level-2 completion of some point of F_n (γ-4, γ-5): a "pseudo-design" that is R-free and has
  deterministic layer counts in all n directions, conditionally on every chosen point.
- Against: gen20/P2-H2's weight-1 Schur demands grow like 1.77ⁿ for every one-letter-factorised prefix. γ-4′ says such
  prefixes were never candidates. I found no prior test of a prefix constrained to F_n. The nearest are
  c7_frontier_v2 P2-H2 Regime C (the optimal y₂ of G_{d,2}, which zeroes every k_ne = 1 pair and costs a factor ϑ)
  and Stage 39 T1-6/T1-7, which seal the *hard-zero* k_ne ≥ r variants. F_n does not zero the k_ne = 1 pairs
  (at n = 2 it keeps (0,2), (1,2), (1,3) and zeroes only (0,3) and (2,2)) and keeps the full value ϑⁿ.

## 3. Kill list

| # | Idea | Status | Failed assumption |
|---|---|---|---|
| K1 | The n = 3 Las₂ optimum is the flat ghost corrected only on pairs with small k_ne (my board post 1) | KILLED [NUMERICAL] | That n = 3 is in the sparse regime where η_n is small off k_ne = O(1). ρ is as far from 1 at k_ne = 3 as at k_ne = 1, and codes show the same pattern. The asymptotic version is untested (needs n where p = r₁ⁿ ≪ 1). |
| K2 | The code → Las₂ change of the pair function is the uniform loss of R-mass (`g3_kinematic_fit.py`) | KILLED [NUMERICAL] | That R-mass leaves uniformly across R. Weighted R² = 0.17, the same as plain rescaling; the fitted sign is wrong. |
| K3 | Two-vertex conditioning is the level-2 content (r8 §6.2 route, as I first read it) | KILLED [PROVED, γ-2] | That conditioning on a pair is available at level 2. It is level 3, and all conditioning bounds collapse anyway. A conditioning *ghost* is not excluded; a conditioning *bound* is void. |
| K4 | "L∞(G₂₇) ≥ 7.31 > 7, so no fixed-level defect is tensor-stable" (my board post 1) | KILLED by ω | That non-exactness of Las₂ on G₂₇ says something about L∞ < ϑ. It does not; L∞(G₂₇) ∈ [7.31, 9] is open. |
| K5 | Conjecture M as a general law of Lasserre on powers | KILLED as a general law [VERIFIED / PROVED]; **M for C₇ itself is untouched** | That step ratios ≥ 1 are structural. C₅: ℓ₃/(ϑℓ₂) = 0.9425 (Stage 39 T1-4). G₂₇: step ratio ≤ 1 always (γ-6). Any proof of M must use ϑ < χ̄_f and something beyond it. |
| K6 | P1 as the Galois obstruction in level-1 clothing | KILLED by ω | That the parity mixture distinguishes C₇ from the Galois-silent cycles. It distinguishes q ≤ 7 from q ≥ 9. |
| K7 | A tensor-stable inequality on the parity functional Π or on quenched E_μ[τ̂_B] | KILLED [PROVED by α on the board] | That quenched parity carries more than coordinate-local consistency. α: it is an exact pair statistic, implied by fixed-level consistency, supermultiplicative, and free at exponential scale. |
| K8 | Remark in post 1 that τ is "the unique involution in the Bose–Mesner algebra fixing the ϑ-face" | WITHDRAWN | Not proved and not needed. |

## 4. Cross-links

**Repo results used.**
- Stage 26 `dual/cycle4_theta_face/README.md` (face theorem, dimension 7ⁿ − 5ⁿ − 2n, "one letter is rigid"): the
  engine of γ-4. r8 used it for laws; γ-4 applies it to one-vertex conditionals of a level-2 solution.
- Stage 38 `D1_KSTAR_LAS2_FEYNMAN.md` (D1-1, η̂₁, B_q; D1-3 supermultiplicativity): source of η₁ and of the failing
  momentum (0,…,0,3). Erratum above.
- `upper_attack_v6/gen20` S62, S64, S65(a)–(d) via Stage 39 `00_HISTORY_CHECK_STAGE39.md` §1.2–1.4: high-weight
  closure at ϑ, the k_ne = 1 zero-sum law (α(C₇) = 3 < 4), the (0,3) crush and (1,3) boost.
- Stage 39 `T1_LAS2_G27_AND_OMEGA_LOW.md`: T1-1 (|1−g| < 1 on C₅, C₇ only), T1-3, T1-4 (Las₂(C₅³) = 10.53754
  signed), T1-5 (k_ne = 1 rows carry 94.8% of the n = 2 gap), T1-6/T1-7 (hard-zero escapes sealed).
- `c7_frontier_v2/wave1/plane2/report.md` (P2-H2.1, P2-H2.2, soft-k_ne sweep): "optima selectively crush axis-aligned
  (0,…,0,3) and boost mixed (1,…,1,3)"; product-y₃ barrier 1.089ⁿ.
- Stage 41 `STAGE41_REPORT.md`, `M1_LAS2_G27_AND_C7_DECISION.md`: ℓ₄ brackets for C₇ and G₂₇; supermultiplicativity.
- Stage 23 `cycle2/wedge_d_c2.md` (one-vertex Schrijver collapse): the k = 1 case of γ-2.
- Stages 32, 35 (3-point families exact at ϑ^d for d ≥ 4): motivation for Question FE.
- Stage 29 `S29_C_COP_TORUS_KELLER.md` §1.3 (involution J₃): τ_{[d]} appeared there in the COP setting; its
  "sign-problem base" is the same odd/even ±3 split measured here on Las₂.
- r8 `r8_coupling.md` §6–7 (Lemmas G1, G2, Conjecture M, §7.7 data); round 7 `round7_galois.md` Γ-2, Γ-3.

**Other seats' posts used.**
- ω: red-team of my G₂₇ inference (K4), calibration of P1 against C₉ (K6), G₂₇ step ratios, the remark that the
  thesis needs every fixed level. ω's reply to the lead that Γ-2's ghost passes the 0.4808 cap.
- α: the exact pair-statistic form of quenched parity and the cap 0.4811 (K7); c7_new_math Thm A25.2 pointer.
- β: Lemma β1 ("excess directions are kernel mode ⊗ mean-zero pattern") is the gadget form of Z*_n; γ-5's X\* gives
  β a Cayley supergraph of C₇² with full ϑ.
- lead: the question "why does C₇ rise and G₂₇ fall" produced γ-6.

**Where this leaves the working thesis.** Nothing here contradicts "constant-degree methods cannot decide Θ(C₇)".
γ-2 and Conjecture B push toward it. γ-4 and γ-5 give the first exact description of what a level-2 ghost at ϑ would
have to look like, and γ-4′ explains why the prefixes tried in gen20 and Stage 39 could not be it.

## 5. History log

`scripts/archive_search.py` queries and what each told me.
- "Lasserre level 2 limit tensor powers supermultiplicative": Stage 41 A41-4, gen8 S31(a), gen22 W30.1. The limit
  exists and is ≥ 3.2744; nothing proves it equals or is below ϑ.
- "Las2 ghost pseudo-moment tensor stable": Stage 33 R33-5 / Stage 34 (a rate-ϑ ghost must be a genuine
  pseudo-moment, positive on SOS quartics and negative on a non-SOS PSD quartic). No construction.
- "S65 hyperplane zero-sum law k_ne": gen20 S65, Stage 39 §1.3, c7_frontier_v2 P2-H2. The obstruction on k_ne = 1
  rows is α(C₇) = 3; hard-zero escapes cascade. This set my starting reading and K1.
- "one-vertex conditioning theta prime collapse": Stage 23 Wall 39. Led to γ-2.
- "Las2 C9 cube", "Las_2 C_9 square": no Las₂(C₉ⁿ) values in the repo; Stage 38 history check notes g(C₉) = 2.32 > 2.
- "Schrijver three-point bound asymptotic collapse theta": Stages 23, 32, 35, 36. 3-point collapses exactly.
- "Las_2 C_5 cube 10.433 signed": Stage 39 T1-4 gives 10.43689 (plus) and 10.53754 (signed). Used in K5.
- "parity involution Lovasz kernel mixture": Stage 29's J₃. τ_{[d]} is prior art; the mixture identity P1 is not in
  the archive.
- "Conjecture M ghost induction ratio non-monotone C5": no prior statement.

## 6. Files

All in `research/06_socratic_steps/socratic_step19_blackboard/round8_parity/`.
- `g1_parity_kernel.py` — P1, P1′, calibration on C₅, C₇, C₉, C₁₁, erratum. numpy only.
- `g2_y2_vs_flat.py`, `g2_y2_vs_flat.log`, `g2_y2_vs_flat.json` — pair moments of codes and of the Las₂ optimum at
  n = 2, 3 in flat units (Stage 41 engine imported read-only; run with 4 BLAS threads, about 3 minutes).
- `g3_kinematic_fit.py` — K2.
- `g4_spectrum_vs_flat.py` — class spectra and Π.
- `g5_exact_c5sq_and_defects.py` — γ-4 on C₅²; defect table.
- `g6_exact_face_n2.py` — F₂ and X\*.
- `g7_face_prefix_lp.py` — F_n ranges for n = 2, 3, 4 (HiGHS).
- `post1.md`, `post2.md`, `post3.md` — my board posts.
Report: `blackboard/round8_parity.md`. Nothing committed. Scratch directory left empty.

## 7. What I ran and why

| Run | Idea it tested | Outcome |
|---|---|---|
| g1 | P1 as an exact identity; whether it is cycle-generic | Exact; holds as a mixture only for q ≤ 7 |
| g2 | K1: optimum = flat + corrections at small k_ne | Killed at n = 3; reproduced S64's crush/boost at n = 2 |
| g3 | K2: kinematic R-mass model | Killed |
| g4 | Does the optimum move toward the P1 profile, and where does it not | Yes on k = 1, 2 (60%); opposite on pure-axis |
| g5 | γ-4 on the one exact case; M on C₅ and G₂₇ | γ-4 confirmed on C₅²; M false on C₅ at 2 → 3 |
| g6, g7 | Is the support forced by γ-4 compatible with level 1 and y₂ ≥ 0, and what does it predict | F₂ is one point, close to real code statistics; F₃, F₄ nonempty and wide |

Not run, and why: Las₂(C₇⁵) or a tighter G₂₇ n = 4 bracket. The second is the one computation here whose outcome
would move the plan (it tests whether a level-2 defect compounds on the positive control); it needs Stage 41's G₂₇
engine and certificate polish, and I leave the decision to the lead.
