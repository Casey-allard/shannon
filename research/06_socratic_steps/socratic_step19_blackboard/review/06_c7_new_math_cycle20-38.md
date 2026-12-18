# Digest 06 — research/01_spectral_and_upper_atlas/c7_new_math/ cycle20 … cycle38

Reader partition: `research/01_spectral_and_upper_atlas/c7_new_math/cycle20` through `cycle38` (all subdirectories). `CHARTER.md` read for orientation only.
This file is appended to as reading proceeds; section 2 (chronological account) is written cycle by cycle first,
and sections 1, 3–8 are consolidated at the end.

## 0. Orientation (from CHARTER.md)

The "New-Mathematics Invention Lab" has a single objective: invent a mechanism proving Θ(C₇) < ϑ(C₇). Each cycle runs
four "tracks" (algebra, banach, packing, sift), a "coder" probe pair, and a "critic" that scores every candidate against
four gates: G1 (must not beat Θ(C₅)=√5), G2 (complement lock: any ⊠-submultiplicative f ≥ Θ has f(C₇)f(C̄₇) ≥ 7, so
beating ϑ on C₇ forces f(C̄₇) > 2.109916; must hold for nonlinear independent sets), G3 (submultiplicative or a true
n→∞ bound), G4 (strictly < 3.3176672074). An "anti-treadmill rule" gives zero credit for no-go results on textbook
relaxations (Lasserre, Schrijver ϑ′, NPA, Haemers 1-copy, copositive, etc.).

## 2. Chronological account

### Cycle 20 (22 files: 9 md, 6 py, 7 json) — "Kneser/Paley catalysts, twin-blowups, non-circulant 3-tensors"

Bracket quoted in the plan: 3.258839180620259 ≤ Θ(C₇) ≤ 3.317667207395.
Closed-branch list inherited from cycles 1–19 (per `cycle20/CYCLE20_PLAN.md` §1): all single-copy closed-clique k-tensors
on C₇ (srank ≥ 4, Thm P19.1/B19.1); all shift-invariant ℤ₇ⁿ-DFT k=3 trig bounds (Thm S19.2); P₃-relaxation; local-ring
Haemers (ℤ/4, F₂[ε], Grassmann; Thm A19.1); division-ring Haemers at R ≤ 11 on C₇² and R ≤ 34 on C₇³ (Thm A18.1);
C₇²⊠C₅ at R ≤ 24 all fields (Thm A19.3/P19.2); C₇²[K̄₂] F₂ R ≤ 21; C₇² F₂ R ≤ 12.

**Questions.** (A) Can the lexicographic twin-blowup C₇²[K̄₂] (98 vtx) have Haemers rank 22 (→ 11.000 < ϑ² = 11.0069)?
(B/D) Can a non-circulant closed-clique 3-tensor on C₇² (Sawin–Tao support functional ρ_supp or slice rank) go below
11.0069? (C) "Catalytic Haemers": find H with exactly known Θ(H) and an integer R with
minrk_F(C₇^k⊠H)=R and R/Θ(H) < ϑ^k — e.g. C₇⊠Kneser(7,3) (245 vtx, Θ(K(7,3))=15, target R=49 → 3.2667).

**What came out.**
- *Algebra, Thm A20.1/A20.2* (`cycle20/algebra/cycle20_algebra.md`): per-fiber GL₂ RREF gauge fixing (lossless symmetry
  reduction for twin blowups). Exact SAT: minrk_{F₂}(C₅²[K̄₂]) = 13 = χ̄ (6.5/copy); minrk_{F₂}(C₇²[K̄₂]) ≥ 23
  (R=20,21,22 UNSAT); F₃: R=20,21 INFEASIBLE. K(7,3): α=ϑ=15 < χ̄=18. C₇⊠K(7,3): α ∈ [45,51], ϑ = 49.765;
  `divring_zp` (all fields + division rings) R=45,46 infeasible; F₂ GL_d column-echelon SAT R=45..49 all UNSAT ⇒
  minrk_{F₂} ≥ 50 ⇒ 50/15 = 3.333 > ϑ. Closed over F₂ only.
- *Banach, Thm B20.1/B20.2*: numerical M₂(ℝ)/M₂(ℂ) "VarNuc-Schur" homotopy on the blowups; residual Frobenius defects are
  quantised (√integer) and positive at R=12 (C₅²[K̄₂]) and R=22..24 (C₇²[K̄₂]); 66–68% of edge 2×2 blocks are rank-1
  zero divisors. ℤ₅²-DFT circulant 3-tensor gives ρ_supp = 20.000 vs clique-cover core 8.000 on C₅²; clique-cover 14.000
  on C₇². Lovász product basis infeasible for closed-clique 3-tensors. "Matching coordinate-sum" obstruction for
  simplicial supports. All numerical.
- *Packing, Thm P20.1/P20.2*: minrk_F(K(7,3)) ≥ 17 all fields; integer-window catalog of 22 "live" catalytic targets
  (N ≤ 1400) with R ∈ (3.258839^kΘ(H), 3.317667^kΘ(H)): C₇⊠K(7,3) R=49; C₇⊠Paley(37) R=20; C₇⊠Paley(41) R=21;
  C₇⊠Paley(53) R=24; C₇⊠K(8,3) R=69; C₇²⊠Pet₁₀ R=43,44; C₇²⊠Paley(13) R=39; C₇²⊠Paley(17) R=44,45. Low d closed.
  Slice-rank floor srank_F(T) ≥ 6 > 5 = Θ(C₅²) for closed-clique 3-tensors on C₅² (|F| ≥ 4) — i.e. slice rank is already
  not tight on the C₅ control.
- *Sift, Thm S20.1–S20.3*: **srank_F(T) ≥ 12 > ϑ(C₇)² = 11.0069 for every closed-clique 3-tensor on C₇² over every field**
  (subset-partition lemma over the algebraic closure + exact CP-SAT CEGAR + divring_zp on C₇²∖K₄; (3,9) feasible at sum
  12, so 12 is the edge of the method, not necessarily the true value). χ̄(C₅²)=8, χ̄(C₇²)=14 exact. Torus Hilbert
  functions H_{C₇²}(0..4) = [1,5,13,25,37]; breaking shift-invariance in F_m polynomial separation gives zero degree gain.
- *Critic*: 4/4 approved, G4 false everywhere (best 3.317667). Live frontier: remaining catalysts over F₂ and odd p;
  C₇²[K̄₂] R=22 in odd/zero characteristic; asymmetric Sawin–Tao "ρ_supp < srank" gap or k=4 tensors.

### Cycle 21 (22 files) — "fractional Haemers rank, polymatroid/Ingleton LP, fiber monotonicity"

**Questions.** Is the *fractional* Haemers rank H_f^F(G) := lim_k minrk_F(G[K̄_k])/k (all fields, all blowups) of C₇² provably
> 11.0069, or is there a Haemers-27-style window? Can equivariance or odd characteristic rescue the catalysts? Can asymmetric
3-tensor supports give ρ_supp < srank?

**What came out.**
- **Thm A21.1 (proved on paper, 4-line subspace-dimension argument; checked on 36 explicit matrices + SAT)**
  (`cycle21/algebra/cycle21_algebra.md`): for every m ≥ 2, k ≥ 1, every field F,
  minrk_F(C_{2m+1}[K̄_k]) = χ̄ = ⌈(2m+1)k/2⌉. Hence H_f^F(C₅)=2.5, **H_f^F(C₇)=3.5** in every field: fractional Haemers
  on C₇ itself equals the fractional clique cover and can never beat ϑ at one copy.
- **Thm A21.2 (paper proof)**: for any G, F, k: minrk_F(G[K̄_k]) ≥ ⌈(1 + max_{u≠v} (α(N̄(u)∩N̄(v)) + α(N̄(u)∪N̄(v)))/2)·k⌉.
  Values: C₅ 2.5, C₇ 3.5, C₉ 4.5, C̄₇ 2.0, Haemers27 6.0 (≤ 7 true), K(7,3) 15, C₅² 5.0, **C₇² ≥ 10.5**.
- **Thm S21.1 (LP, sound for all F and k; plus 4-line "K₄-telescoping" paper proof)** (`cycle21/sift/cycle21_sift.md`):
  pair-polymatroid + subspace-intersection + Ingleton LP gives H_f^F(C₅²) ≥ 21/4 = 5.25 (> Θ(C₅²)=5) and
  **H_f^F(C₇²) ≥ 43/4 = 10.75**; C̄₇: 7/3; Haemers27: 6.0 ≤ 7 (the explicit F₂ rank-7 realization satisfies every LP row).
  Remaining window for any-field/any-blowup Haemers on C₇²: (10.75, 11.0069).
- **Thm P21.1 (paper proof, block-diagonal restriction)** (`cycle21/packing/cycle21_packing.md`):
  minrk_F(G⊠H) ≥ α(H)·minrk_F(G) and H_f^F(G⊠H) ≥ α(H)·H_f^F(G), all fields, division rings, blowups. Kills every
  catalyst with Θ(H)=α(H) (all Kneser, Petersen, Schläfli): C₇⊠K(7,3) ≥ 60 > 49; C₇²⊠Pet ≥ 48 > 44; C₇⊠Paley(41) R ≤ 19.
  Only catalysts with α(H) ≪ Θ(H) (Paley) remain.  Johnson-scheme J(7,3) equivariant ranks: C₇×S₇-equivariant min rank
  105 (ℂ, F₇), 120 (F₃), 126 (F₂, F₅); general S₇ ≥ 78; S₆ ≥ 60.
- **Thm P21.2 (paper lemma + exact search)**: pair-contraction monotonicity — closed-clique slice rank is non-decreasing in
  tensor order k; hence srank ≥ 12 on C₇² for all k ≥ 3, all fields (and ≥ 6 on C₅², |F| ≥ 4).
- *Algebra SAT*: C₇⊠Paley(41) R=20 UNSAT over F₂ (I₅-block lock; 3.4 s, conflict-capped but returned UNSAT); R=21
  UNKNOWN(budget). C₇⊠Paley(37) R=17..20 UNKNOWN(budget); F₃ blowups R=12 / R=22 UNKNOWN (3 s caps). α(C₇⊠Paley(37))=14,
  α(C₇⊠Paley(41))=17 certified.
- *Banach*: Prop B21.1 (asymmetric "wing" supports force srank ≤ min(s_i+s_j)); every wing avoiding srank ≤ 11 on C₇² has
  ρ_supp ≥ 13.747; Clarabel-guided projections return to 8.000 / 14.000. VarNuc-Schur defects on catalysts stay at max_err 1.0.
- *Sift Thm S21.2*: simplicial (a+b+c ≤ D) supports containing I₁₀ need D ≥ 14 ⇒ ρ_supp ≥ 11.653 > 11.0069 (numerical LP).
- *Critic*: 4/4 approved; G4 false. Frontier: the (10.75, 11.0069) window; Paley catalysts; non-wing cores.

Note on budgets: from this cycle on the plan imposes "strict conf_budget / max_time ≤ 3–5 s on every SAT branch" and < 60 s
per script, so many items below end as UNKNOWN(budget) — *not* decided.

### Cycle 22 (22 files) — "recursive telescoping closes two-copy fractional Haemers; Paley / self-complementary circulant catalysts"

**Questions.** Close the (10.75, 11.0069) window for H_f^F(C₇²); survey catalysts with α(H) ≪ Θ(H); non-wing 3-tensor cores.

**What came out.**
- **Thm A22.1 (paper proof + exact rational arithmetic; realizations satisfy every inequality with violation 0.0)**
  (`cycle22/algebra/cycle22_algebra.md`): for any G, any t-tuple T of vertices, with B(S) = common non-neighbourhood,
  t·H_f^F(G) ≥ t + (1/t!) Σ_π [ H_f^F(G[B(T)]) + Σ_{j=1}^{t-1} H_f^F(G[B(π₀) ∪ B(π₁..π_j)]) ] (permutation-averaged
  telescoping, no automorphism needed; applied recursively on induced subgraphs). Gives H_f^F(C₇²) ≥ 797/72 = 11.0694.
- **Thm S22.1 (4-line paper proof; LP confirms 11.125 exactly; realization violation 0.0)** (`cycle22/sift/cycle22_sift.md`):
  on K₄ = {0,1,7,8}: 4r ≥ 4 + 10.5 + 10.5 + 10.5 + 9 = 44.5 ⇒ **H_f^F(C₇²) ≥ 89/8 = 11.125 > ϑ(C₇)² = 11.0069 for every
  field and every blowup k**. Consequences stated: minrk_F(C₇²[K̄₂]) ≥ 23 all fields (settles the R=22 question);
  H_f^F(C₇³) ≥ 267/8 = 33.375 via P21.1 (and ≥ 35 = 10·3.5 by fiber lift, P22.2). C₅² recursive LP: 93/16 = 5.8125 (≤ 6.25).
  Thm S22.3: H_f^F(C₇⊠Paley(37)) ≥ 59/4 = 14.75; C₇⊠Paley(41) ≥ 17.5.
- *Algebra SAT*: C₇⊠Paley(37) R=17, "CaseB" (some fiber block of rank ≥ 5) UNSAT over F₂ in all 4 sub-cases; "CaseA"
  UNKNOWN(budget). Paley(41) R=21, Paley(53) R=24, all F₃ runs: UNKNOWN(budget). α(C₇⊠Paley(53)) = 17 exact.
- *Banach Thm B22.1 (numerical)*: for Paley(q), q ∈ {13,17,37,41,53}, non-symmetric real/complex fits reach exactly
  ⌈q/α⌉ = {5,6,10,9,11} (PSD eigenspace rank (q+1)/2 collapses > 2×), fail at one less; products C₇⊠Paley(q) fit at
  4⌈q/α⌉ = {20,40,36,44} and stall with Frobenius defect ≈ 10–12 at the G4-critical R. *Prop B22.2a (paper)*: any
  closed-clique 3-tensor has every Tucker mode rank ≥ minrk_ℝ(G) (diagonal collapse T_{x,y,y}); numerically minrk_ℝ(C₅²)=8,
  minrk_ℝ(C₇²)=14 (R=13 fails with defect √3; **numerical, not exact**). Prop B22.2b: bipartite cores either have
  ρ_supp = r or become infeasible.
- *Packing Thm P22.1*: square-order Paley(p^{2m}) has α = p^m = Θ ⇒ closed by P21.1. Exact α(Paley(q)) for
  q=13,17,29,37,41,53,73: 3,3,4,4,5,5,5; α(Paley(125)) = 7. Exhaustive multiplier-self-complementary circulants of order
  29, 37, 41 (128/512/1024 orientations): **unique α=4 class on 41 vertices, H₄₁\***, connection set
  S=[4,6,7,9,10,11,14,15,18,20,21,23,26,27,30,31,32,34,35,37], Θ = √41, Θ/α = 1.6008; H₃₇\* (α=4) also listed.
  C₇³ K₈-telescoping gives 32.75, dominated by fiber lift 35.0; window left [35, 36.517).
- *Critic*: 4/4 approved. Declared permanently closed: all two-copy fractional Haemers blowups C₇²[K̄_k]; one-copy C₇²
  3-tensor cores; square-order Paley. Live: C₇⊠H₄₁\* R=21; Paley(37,53,73,125); C₇³ fractional Haemers vs 36.5175.

### Cycle 23 (22 files) — "Haemers family retired; three 'non-Haemers continents' opened and closed"

**Questions.** (A) Is fractional Haemers exactly multiplicative against odd cycles? (B) Does the 3-point Terwilliger SDP or
Vrana's interpolated spectral functionals give anything? (C) Projective rank, operator norms, packing-defect volumes?
(D) Boolean Fourier identities (1_I² = 1_I) against the Lovász dual shells?

**What came out.**
- **Thm A23.1 (5-line paper proof; F₂ SAT spot checks)** (`cycle23/algebra/cycle23_algebra.md`): for all m ≥ 2, all graphs G,
  all fields F, all k: minrk_F((C_{2m+1}⊠G)[K̄_k]) ≥ ⌈(2m+1)/2 · minrk_F(G[K̄_k])⌉, and
  **H_f^F(C_{2m+1}⊠G) = (2m+1)/2 · H_f^F(G)**. Fails at m=1 (K₃⊠G). Corollary: H_f^F(C₇ⁿ) = 3.5ⁿ and
  minrk_F((C₇ⁿ⊠H)[K̄_k]) ≥ 3.5ⁿ·k·Θ(H) for every catalyst H — **no Haemers or catalytic-Haemers bound in any field can go
  below 3.5 per copy of C₇**. This supersedes all the Paley/Kneser/H₄₁\* SAT work of cycles 20–22.
- **Thm A23.2 (7-line D₇-orbit dual certificate)**: H_f^F(C̄₇⊠G) = (7/3)·H_f^F(G). C₇⊠C̄₇: R=10 infeasible all fields,
  R=11 feasible over F₂; H_f = 49/6 = χ̄_f.
- *Non-subspace algebraic invariants*: Φ_d^alg (min trace of A^{2d} with A=1 on non-edges) fails G3 (not closed on
  edge×non-edge pairs); positive inertia π₊(I+cA) fails G1 and G3; a quadratic "umbrella" system solved without SDP equals ϑ
  on all 7 test graphs (it is ϑ).
- **Thm B23.1 (numerical SDP with dual gap ≤ 3.8e-7; product witness explicit)**: single-root 3-point (Terwilliger /
  "Lasserre 1.5") SDP values ϑ₃: C₅ 2.0, C₅² 5.0, C₇ 3.0, C̄₇ 2.0, **C₇² 10.259286** (with K₄-clique block 10.009868),
  Haemers27 8.7016, K(7,3) 15.0. ϑ₃ is *super*multiplicative (tensor witness given), so it bounds α at fixed n only and
  drifts up toward Θ (3.0 → 3.2030 per copy).
- **Prop B23.2a/b (paper + numerics)**: Vrana-type quantum Rényi functional E_α^QR(G) ≥ ϑ(G) for all α ∈ (0,1]; on a
  **vertex-transitive graph every log-convex interpolation between two spectral points collapses to the geometric mean
  f₁^{1-α} f₂^α** (uniform distribution optimal), so TH↔Haemers and TH↔QSTAB interpolants stay ≥ ϑ on C₇; TH↔VP drops
  below (3.1548) but fails G1 and G3.
- **Thm P23.1 (paper)**: complex projective rank ξ_f(Ḡ) ≥ H_f^ℂ(G) ≥ ϑ⁺(G) ≥ ϑ(G), so ξ_f(C̄₇ⁿ)=3.5ⁿ; ξ_f(C₇)=7/3.
  Numerical radius ≥ ϑ; ℓ^p→ℓ^p norms ≥ ϑ (Riesz–Thorin + symmetry); non-PSD two-sided norm blows up on products
  (C₅² 7.7254, C₇² 19.6475); mixed ℓ^p→ℓ^q breaks G1 and G3. ϑ⁺ = ϑ = ϑ′ on all 7 benchmarks.
- **Thm P23.2**: any fixed packing body has volume ≤ 2ⁿ ⇒ 3.5ⁿ; fixed-window wraparound tilings give 3·3.5^{n-1}, already
  36.75 > ϑ³ at n=3. Data: radius-1 cover multiplicity statistics of the best codes (C₅ linear codes have no
  multiplicity-1 non-code points; all C₇ codes do, but the fraction → 0).
- **Thm S23.1 (exact identities; checked on 11 codes to 4e-16)**: for any independent I ⊂ ℤ_mⁿ with density α,
  Σ_{ξ∈P_n} Λ(ξ)|1̂_I(ξ)|² = α(1 − |I|/ϑⁿ), Λ = product of normalised Lovász-dual eigenvalues (on C₇: 1.692021 on {1,6},
  0.753020 on {2,5}, 0 on {3,4}); mass on {0,1,6}ⁿ∖0 is ≤ 1.692021^{-n}(1−|I|/ϑⁿ)·α. Boolean cubic-convolution identity
  decomposed into T_NNN, T_NNP, T_NPP, T_PPP.
- **Thm S23.2**: nonlinear optimal C₅ codes (C₅⁴ nonlinear 25, C₅⁶ nonlinear 125) have additive energy E/|I|³ = 0.52, 0.169
  and Wiener norm 3.87 while meeting ϑ exactly — additive-energy / U³ / Wiener-norm heuristics do not separate C₇ from C₅.
  Under Cartesian powers all fixed-shell quantities decay exponentially. "Surviving channels" named: the multiplicative
  norm Π(I) and the sub-unit {2,5}ⁿ shell (0.75302ⁿ).
- *Critic*: 4/4 approved. Retired: all Haemers/catalytic Haemers, ξ_f, numerical radius, ℓ^p→ℓ^q, single-root 3-point SDP,
  scalar Vrana functionals, fixed-body packings, fixed-shell Fourier heuristics. Surviving frontier named: higher-degree
  Positivstellensatz certificates; multi-root or {2,5}ⁿ-weighted Fourier barriers coupled to cover-variance.

### Cycle 24 (22 files) — "post-Haemers: tree tensors, quartic SOS, copositive cones, reverse hypercontractivity, {2,5}ⁿ shell"

**What came out.**
- **Thm A24.1 (paper)** (`cycle24/algebra/cycle24_algebra.md`): for a fixed *labeled* connected graph H₀ on [k] (P₃, P₄, K₁,₃),
  let T_{H₀}(G) be k-tensors with T(x,…,x)=1 and T(x₁..x_k)=0 whenever some H₀-edge (a,b) has x_a, x_b distinct and
  non-adjacent. Then T_{H₀}(G)⊗T_{H₀}(H) ⊆ T_{H₀}(G⊠H), restrictions to independent sets are unit tensors, so for every
  Strassen tensor spectral point Φ, f_Φ(G) := inf_{T∈T_{H₀}(G)} Φ(T) is a sound submultiplicative upper bound on Θ(G).
  But every mode flattening has rank ≥ minrk_ℂ(G), so border/tensor rank ≥ 3.5 per copy; one-copy tests: clique-cover
  tensors give 3.0 (C₅), 4.0 (C₇), 3.0 (C̄₇); srank ≥ 3 (C₅), ≥ 4 (C₇) (numerical obstruction errors ≈ 1.0); every
  W-type core with F_θ < 3 fails to embed in T_{P₃}(C₅). **Only one-copy tensors and only upper-bound witnesses were
  tested; the infimum of the support/quantum functionals F_θ over T_{H₀}(C₇ⁿ) was not determined.**
- **Thm A24.2 (numerical SDP, agreement ≤ 6e-7)**: Kronecker-valid degree-4 SOS certificates (PSD M₄ on Sym²/N², zero on
  non-edges of G⊠G) collapse to ϑ(G) on C₅, C₇, C̄₇, Haemers27, C₅², C₇², and three asymmetric test graphs; the four
  non-Kronecker relaxations either fall to α (fail G1/G3) or are infeasible.
- **Thm B24.1 (numerical)**: Motzkin–Straus homotopy B(τ) = (1−τ)B_lov + τ(I+A), γ_n(B)^{-1} = (min over simplex of
  xᵀB^{⊗n}x)^{-1}, runs from ϑ at τ=0 to α-type values at τ=1. Right derivative at τ=0⁺: 0 on C₅², K(7,3) and 2-copy C₅;
  strictly negative on C₅ one-copy (−0.292), **C₇ (−0.622 one-copy, −0.515 two-copy)**, C̄₇ (−0.122), C₇² (−4.005),
  Haemers27 (−15.97). *Prop B24.1 (paper)*: any PSD+nonnegative (K⁽⁰⁾) certificate is ≥ ϑ′(G). Parrilo K⁽¹⁾ goes below ϑ
  (C₇² 10.87→10.27) but is supermultiplicative.
- **Thm B24.2 (explicit counterexamples)**: no copositive cone beyond PSD, N, DNN is Kronecker-closed: Horn⊗Horn is
  −3/5 on the 5-word code of C₅²; PSD+N and P₁⊗N are not closed; tB(c_lov+ε)−J loses copositivity at the second power.
- **Thm P24.1 (exact Parseval identities; data on 13 codes)**: cover multiplicity c_I = 1_{{-1,0,1}ⁿ} * 1_I; box weights on
  C₇: 9, 5.048917 ({1,6}), 0.307979 ({2,5}), 0.643104 ({3,4}). The nonlinear C₅⁶ 125-code has cover variance 3.3244 >
  the C₇⁵ 367-code's 2.6242 — cover-variance/KL heuristics fail the C₅ control. Binary variance lower bound decays as
  0.958179ⁿ. For the C₇⁶ 1109-code 36.4% of variance sits in the {0,3,4} mixed sector.
- **Thm P24.2 (paper)**: reverse hypercontractivity for P_c = (I+cA)/(1+cd) with 0<q≤p≤1 only gives |I| ≤ |V|ⁿ; q<0
  constants are 0 because P_c has zeros; Shearer coordinate projections trivial; Rényi cover divergences additive.
- **Thm S24.1 (exact for n=1,2; analytic n=3)**: minimum Lovász positive-shell residual of a Boolean f of weight k:
  n=1,k=4: 0.071813; n=2,k=11: 0.056624 (vs fractional gap 0.000628 — integrality forces an edge); n=3,k=37: ≥ 0.023736.
  But a single forced edge costs 2c_lovⁿ/|I| → 0 exponentially.
- **Thm S24.2 (exact LP)**: any product ("4-type", one weight per frequency class {0},{1,6},{2,5},{3,4}) Fourier potential
  that is valid on C₇ and C₇² is uniquely the Lovász dual Z₁ = (7, 5.6135641506, 2.4982710752, 0) with value 3.3176672074.
  4-type Fourier histograms of all best codes tabulated (the C₇ codes carry ≈ 25–29% of non-DC mass on {2,5}; C₅ has no
  analogue).
- *Critic*: 4/4 approved. Surviving frontier named: multi-edge forced Boolean realizability on {2,5}ⁿ; degree-6 SOS on
  3-wise non-edges of G³; cyclotomic ℤ[ζ₇] polynomial method on {0,2,5}ⁿ.

### Cycle 25 (22 files) — "weak-clique tensors, 𝔭-adic Fourier, quantum independent sets / NPA, degree-6 SOS, supersaturation"

From this cycle the plan and critic cite a user mandate "Option 1 — exact solution only" and an "archive unlock"
(`c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md`, outside my partition): no more finite-power lower-bound tweaks; use the older
campaigns (gen24, sprint5, upper_attack_v6).

**What came out.**
- **Thm A25.1a (paper, case analysis)**: weak-clique 3-tensors (zero only on independent triples) have slice rank exactly 3
  on C₅ over every field; the class is not ⊠-closed (explicit witness {(0,0),(2,1),(1,3)} in C₅⊠C₇). Warning recorded:
  unbounded real optimisation produces fake slice-rank-2 fits (parameters ~4455) — border-rank artefacts.
- **Thm A25.1b (paper, Alon–Füredi + exact F₇ linear algebra)**: any polynomial over F₇ that is nonzero on the diagonal and
  vanishes on pairwise non-adjacent k-tuples of C₇ⁿ has degree ≥ 4n (the closed non-neighbourhood {0,2,3,4,5} has 5
  points). Croot–Lev–Pach/Tao rate at the floor: 4.800575 (k=3), 3.965093 (k=4); exact n=1 minima D=6 (k=3), D=8 (k=4),
  rate 6.156206; n=2,k=3: D ≤ 7 infeasible. Polynomial method over F₇ is blocked above ϑ.
- **Thm A25.2 (paper; exact data)** (`cycle25/algebra/cycle25_algebra.md` §2): in ℤ[ζ₇] with 𝔭 = (1−ζ₇):
  1̂_I(ξ) ≡ |I| (mod 𝔭) for every ξ; hence 7 ∤ |I| ⇒ no Fourier coefficient vanishes and v_𝔭 = 0 everywhere; the reduced
  F₇-polynomial of 1_I has top coefficient (−1)ⁿ|I| mod 7, so degree 6n iff 7 ∤ |I|. Data: the 108-code in C₇⁴ has
  valuation 0 on all 2400 nonzero characters and degree 24; the shift-invariant 105-code has 2058 vanishing characters and
  valuation 6 on the other 342, degree 18; a 7-point non-shift independent set in C₇² shows valuation 1 on 42 characters.
  Stated consequence: single-character mod-𝔭 arguments cannot distinguish 108 from 109+. (This is an earlier, independent
  instance of the "arithmetic at the prime above 7" line that Step 19 closed.)
- **Thm B25.1(a) (paper)**: 2-dimensional quantum independent sets are classical: α_q^{(2)}(G) = α(G) for every G.
  d=3,4 numerical searches for an 11-point quantum independent set of C₇² (and 7/8/9 in Haemers27): none found.
- **Thm B25.2 (numerical SDP, symmetry-reduced; cross-checked against unreduced on tiny cases to 2.4e-8)**: synchronous
  NPA level "1+AB": C₇² k=10 feasible, **k=11 infeasible with margin t_min = +4.80e-5** (dual PSD to 1e-17) ⇒ source claims
  α_q(C₇²) = 10 < 11.0069; Haemers27: k=7 feasible, k=8, 9 infeasible ⇒ α_q ≤ 7; C₅²: 5; C₇: 3. NPA level 1 = ϑ′ exactly.
  The source itself notes this is a finite-n, non-multiplicative statement and does not bound Θ. Note the tiny C₇² margin:
  it is a floating-point certificate, not an exact one.
- **Thm P25.1 (paper construction + numerical SDP)**: degree-2k Kronecker-valid SOS with M_{2k} ⪰ 0 always admits
  M_lov^{⊗k}, so its value is ϑ for every k (degree 6 verified to 9.7e-5 on C₅, C₇, C̄₇, two chorded cycles); dropping
  M ⪰ 0 gives α (fails the C₅ gate).
- **Thm P25.2a (paper, Poisson summation; LP-verified)**: any continuous-torus Cohn–Elkies witness on (ℝ/mℤ)ⁿ restricts
  to a discrete Delsarte witness, so continuous Fourier cube-packing bounds are ≥ ϑ′(C_mⁿ) = ϑ(C_m)ⁿ.
- **Thm P25.2b**: Körner/Kahn–Lovász clique entropy gives α\*=(m/2)ⁿ=3.5ⁿ; Brégman–Minc counts sets not α. Exact
  identity log|I| = H(Z) + H(X|Z) − n log 3 for Z = X + uniform cube noise. Linear-functional entropy data: the C₇⁶
  1109-code has 0 of 19608 projective directions with zero entropy (min 1.947 bits vs log 7 = 2.807); C₅⁶ linear 125-code
  has 31, nonlinear 125-code has 1.
- **Thm S25.1 (exact CP-SAT)**: supersaturation e_min(C₇ⁿ,k): n=1: 2k−7; n=2, k=11..16: 1,2,4,5,6,8; n=3: k=34,35,36 →
  1,2,3 (optimal), k=37..40 in [4,5],[5,7],[6,9],[7,11]. Caro–Wei shows exponential edge-density supersaturation at
  k=⌊ϑⁿ⌋ is *equivalent* to Θ<ϑ; random sets have degree (3ϑ/7)ⁿ = 1.4219ⁿ < c_lov^{-n} = 1.8019ⁿ, so Lovász-weighted
  edge penalties decay like 0.789ⁿ.
- **Thm S25.2 (exact LP)**: cover multiplicities satisfy c_I ≤ 2ⁿ; the quadratic-integrality Fourier LP cuts only at n=1
  (C₅ → 2.0, C₇ → 3.129966) and collapses to ϑⁿ for all n ≥ 2 through the null frequency (0,…,0,3).
- *Critic*: 4/4 approved.

### Cycle 26 (22 files) — "Option-1 sprint 1 of 3: mine gen24 and an 'OpenAI 2026 math corpus' (F-numbered preprints)"

Depends on material outside my partition: `research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/*` (Thms G77, G78, W2-22, W30.1, W32.x, S79),
`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/` (items F157…F325), `sprint5_socratic_frontier/SOCRATIC_ANATOMY.md`.
I report the cycle-26 files' own claims only.

**What came out.**
- **Thm A26.1 (exact computation)**: a "blind block detector" (low-weight dual codewords + `ternary_mod256_engine`) recovers
  the three 7-coordinate blocks of the scrambled gen24 code U_AF,glue^(3) (n=21), re-deriving the *linear-code-restricted*
  bound ϑ(C₇²¹[U])^{1/21} ≤ ϑ(C₇⁷[U₁])^{1/7} = 3.253636 (this is ϑ of the subgraph induced on a linear subspace — a bound on
  codes inside that subspace only, not on Θ). Taxonomy of gluings H₈,₂\*×H₈,₂\* at one coordinate: a linear code attains
  the full isotropic dual value ϑⁿ iff it is "{0,±1,±2}-free" (every nonzero codeword has a ±3); four gluings are free
  (zero-coset counts 3,175,362 / 3,052,242 / 2,793,726 / 2,764,338 out of 7¹¹), one (`priv_p1_p1`) is not and contracts
  by κ = 0.976389. **Open at end of cycle**: whether the 1,380-variable non-radial dual cone on `priv_u1_u1` contracts
  ("w₀⁽⁴⁾ = 15", saturation rate R\*=1/4); an offline L-BFGS run stalled (44,712 negative cosets).
- **Thm A26.2a–c (paper + exact LP)**: for I ⊂ F₇ⁿ, S(ξ) = |1̂_I(ξ)|² ∈ ℤ[2cos(2π/7)]:
  Tr(S(ξ)) = S(ξ)+S(2ξ)+S(4ξ) = (7N₀(ξ) − |I|²)/2 ≡ 3|I|² (mod 7), N₀ = hyperplane collision number; Norm ≡ |I|⁶ (mod 7).
  For 7 ∤ |I|: Norm ≥ 1, Tr ≥ 3, 5 or 6. LPs adding these cuts give exactly zero gain over Lovász at n=2 (k=11) and n=3
  (k=34,35,36); analytic reason: the constraint costs O(1/|I|) relative mass. Group ring F₇[F₇ⁿ]: A_I⁷ = |I|·1, so a set
  with 7 ∤ |I| is a unit. **This is an earlier treatment of the Galois-orbit {ξ,2ξ,4ξ} trace/norm structure of the cubic
  field of ϑ(C₇) — directly adjacent to the Step-19 "arithmetic at the prime above 7" closure, reaching the same verdict
  by a different route.**
- **Thm B26.1 (paper + numerics)**: numerical radius ≥ ϑ; spectral radius is multiplicative but not an upper bound on α
  (nilpotent witness on P₃ with ρ = 1 < 2); matrix Lieb–Thirring is additive on Kronecker sums; finite-dimensional
  quasitraces are traces (Haagerup) so nothing new in finite dimension.
- **Thm B26.2 (numerical SDP)**: NPA-(1+AB) is supermultiplicative: value 7 on C₅⊠C₇ and on C₇⊠C̄₇ (> 2·3); on blowups:
  C₇[K̄₂] 6; C₅²[K̄₂] 10; C₇²[K̄₂] ≤ 21 (k=22 infeasible by 1.6e-5 against tolerance 1e-5 — thin).
- **Thm P26.1**: ξ_ℝ(C̄₇) = 4 (paper argument), Colin de Verdière / SAP numbers, Talagrand/Kahn–Kalai thresholds — none
  give bounds below 3.5; random-host first-moment thresholds fall below proven lower bounds by n=16 (unsound).
- **Thm P26.2a (exact symmetry-reduced SDPs)**: Lasserre-type values: "las2" C₇² = 10.008577; "las3_s73" C₇² = 10.000000;
  C₅⊠C₇ = 7.0; C₇⊠C̄₇ = 7.0; C₅ 2, C₇ 3, C̄₇ 2, C₅² 5. Raw Las₃⁺ fails all gates; the 2-copy regularisation
  φ₂(G) = Las₃⁺(G²)^{1/2} gives √10 on C₇ but fails G2 (√10·2 = 6.32 < 7) and G3 (33 > 31.62).
  *Thm P26.2b*: gen24 "axis + mixed" level-2 blockers on G₃^{⊠m} (G₃ = C₇², up to 13.84 billion vertices via orbit LP):
  retention of the weight-≤0 family is exactly 0 at m=5, weight-≤1 exactly 0 at m=6, weight ≤ 2 decays 66% → 28% → 14% —
  fixed-weight level-2 blockers die asymptotically.
  **Relevance to frontier**: these are level-2/3 Lasserre numbers on C₇² (10.0086 / 10.0), i.e. 3.1636 / 3.1623 per copy
  at n=2; they say nothing about the n→∞ level-2 limit in [3.2721, ϑ], but the "fixed-weight blockers die" result is a
  data point on how the level-2 gain erodes with n.
- **Thm S26.1**: Kelley–Meka/Bohr-set statistics: the C₇⁶ 1109-code is *more* quasirandom than the nonlinear C₅⁶
  125-code (L² energy 0.00038 vs 0.00135); density-increment needs codimension ≥ 0.3837n. The gen24 3-point kernel G78(c)
  (η_eq = −0.0944127 on C₇, +0.309017 on C₅) evaluated on real codes grows 0.30 → 38.7 (n=1..5): no lift from linear to
  nonlinear codes without PSD 3-point control.
- **Thm S26.2 (numerical statistical-physics heuristics)**: Bethe replica-symmetric / 1-RSB cavity on the clique factor
  graph predicts per-copy rate → 7/4 (pairwise: → 7/3), far below the proven lower bound, i.e. tree cavities are wrong
  for this problem (they miss the torus plaquette overlaps); Haar-orthogonal Hoffman → 7. No heuristic prediction of
  Θ vs ϑ obtained.
- *Critic*: 4/4 approved.

### Cycle 27 (22 files) — "sprint 2 of 3"

**What came out.**
- **Thm A27.1 (numerical Farkas certificate, relative residual 8.7e-9; "exact" in the source's wording but computed in
  floating point via NNLS)**: on the gen24 glued linear code `priv_u1_u1` (length 15, dim-4 dual, 2,793,726 zero cosets,
  1,380-variable symmetric cone) no perturbation of the Lovász–Poisson dual improves the bound: "Farkas-saturated",
  w₀⁽⁴⁾ = 15, R_sat\* = 1/4. `priv_u1_u2` (2,692 vars) only reduced to relative residual 0.05 — **not closed**.
  (Meaning: this particular glued linear family cannot certify contraction below ϑ¹⁵ via Delsarte-type duals. It is a
  statement inside the gen24 linear-code programme.)
- **Thm A27.2 (paper + SAT spot checks)**: Haemers-type fitting in the semisimple Verlinde fusion categories Ver₅, Ver₇
  (Frobenius–Perron dimensions φ, 2cos(π/7), …) decouples by Schur's lemma into ordinary field fittings; weighted odd-cycle
  bound 2·rk ≥ Σ m_u holds, so the categorical rank is again (2k+1)/2: 2.5, 3.5, 7/3. Non-integer quantum dimensions cancel.
  Variants using nilpotent socles or Plancherel weights drop below √5 on C₅ (fail G1). **Flag**: this is a prior test of
  "use 2cos(π/7)-valued dimensions to escape 3.5" and it failed for a structural reason (Schur decoupling).
  Left open by the source: non-semisimple Ver_{p²}.
- **Thm B27.1**: convex-geometry functionals of TH(G), STAB(G) (volumes, Mahler products, Petty projection, isotropic
  constant, mean width) — none is an upper bound on α that passes the gates. Exact STAB volumes: C₅ 0.1; C₇ 71/1680;
  C̄₇ 1/168.
- **Thm B27.2 (numerical SDP, feasibility margins as small as 1e-7)**: blowup limit of the NPA-(1+AB) relaxation on
  C₇²[K̄_k]: thresholds 10, 20, 30 for k=1,2,3; **41 at k=4**, 103 at k=10, [1030,1035) at k=100; limit per blowup
  ≈ 10.302 (bracket (10.300, 10.312)) < 11.0069. Not multiplicative across products (fails G3), so no bound on Θ.
  (Compare: the S₃-plaquette PSD value on C₇² below is 10.303; the single-root 3-point SDP of cycle 23 gave 10.259.)
- **Thm P27.1 (exact computation)**: independence polynomials. I(C₇²,z) coefficients
  [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980] (1,796,859 independent sets; 980 maximum ones).
  All 10 non-Kneser test graphs incl. C₇², C₅⊠C₇, C₇⊠C̄₇ have only negative real roots despite containing claws;
  K(7,3) has complex roots. Real-rootedness only yields *lower* bounds on α. Edge-Bethe entropy is not an upper bound.
- **Thm P27.2 (exact + variational)**: strip transfer matrices T_G(λ): Tr(T_{C₇}⁷) = I_{C₇²}(λ) exactly;
  |I(C₅³)| = 442,888,551. As λ→∞ the top eigenvalue pair ±√N_α λ^{α/2} makes the gap vanish, and on odd tori the leading
  terms cancel ((+1)⁷+(−1)⁷=0) — the odd-cycle obstruction seen in transfer-matrix language. Strip exponents converge to
  α(G), not Θ. The 2D→3D plaquette operator has exact rank 7 (C₅) and **16 (C₇)**: C₇²⊠P_∞ is a ring MPO of bond
  dimension 16. Boundary-MPS Rayleigh lower bounds computed.
- **Thm S27.1**: motif densities (Sidorenko-type) and polynomial-difference energies do not separate C₇ codes from
  nonlinear C₅ codes; t³ mod 7 ∈ {0,±1} reproduces Lovász.
- **Thm S27.2 (numerical SDP)**: S₃-symmetric 3-point Fourier "plaquette" PSD cone: values C₅ 2.0022 (2.0000), C₇ 3.0021
  (3.0000), C̄₇ 2.0285 (2.0000), C₅² 5.0000, **C₇² 10.3030 (10.2611 with extra nonnegativity)**, C₅⊠C₇ 7.0014,
  C₇⊠C̄₇ 7.0000 — again an α-type finite-n bound that is supermultiplicative. A 2-orbit cyclotomic f²=f cut gives
  C₇ → 3.2979 and C₅ → 2.1897 at n=1 but vanishes for n ≥ 2 because (0,3)+(3,0)=(3,3) lies in the Lovász null shell.
- *Critic*: 4/4 approved; notes both coder probes exceeded the 45 s cap (152.7 s, 49.4 s).

### Cycle 28 (22 files) — "sprint 3 of 3 + 'definitive synthesis verdict'"

**What came out.**
- **Thm A28.1 (paper + SAT)**: noncommutative rank / d×d matrix substitutions into fitting pencils reduce to d-fold blowup
  Haemers (≥ H_f); dual-number rings F_p[ε]/(ε²) with unit diagonal give module rank ≥ 2·minrk; a nilpotent diagonal gives
  C̄₇ = 2 < ϑ(C̄₇) (breaks the complement lock) and dies at n=2 (ε²=0). Ising/Ver₄ collapses like Ver₅, Ver₇.
- **Thm A28.2**: `priv_u1_u2` weight-shell cone (71 vars) exactly saturated; full 2,692-variable cone reduced only to
  relative residual 0.0597 within the time budget — **still not certified** (critic notes this honestly; the first
  submission failed its own assertion and was repaired, critic ticket #769/#770).
- **Thm B28.1a (paper + SDP)**: for any G with ϑ′=ϑ, W\* = M\*_Schrijver ⊗ |u⟩⟨u| (u Perron vector) is separable, doubly
  nonnegative and PPT, so PPT/DNN/Rains refinements of the Duan–Severini–Winter bound on a classical graph equal ϑ(G).
- **Thm B28.2 (paper)**: (i) continuous NPA-(1+AB) thresholds still violate submultiplicativity; (ii) for any sound f,
  the product-symmetrised f̂(G) = sup_H f(G⊠H)/f(H) has f̂(C₇) ≥ α(C₇⊠C̄₇)/f(C̄₇) = 7/f(C̄₇) — ≥ 3.5 if f(C̄₇)=2 and ≥ ϑ(C₇)
  if f(C̄₇)=ϑ(C̄₇): the complement lock again; (iii) single-projector NPA at every level is ≥ ϑ (Cabello–Severini–Winter
  realisation by Lovász projectors).
- **Thm P28.1 (exact + SDP)**: the closed odd-torus plaquette operator W₀(λ) has rank 7 (C₅; 4 positive/3 negative
  eigenvalues), **16 (C₇; 8+/8−)**, 9 (C̄₇; 4+/5−). Dropping negative eigenvalues (to get a PSD/positive object) inflates the
  exponent (C₇: 12.006 → 12.620 at λ=1000; asymptotically 10.5 instead of 10); entrywise-PSD domination doubles λ₁;
  DNN boundary states see only λ₁ (Perron–Frobenius). Conclusion stated: any positive/PSD closure of the transfer
  operator loses the odd-length sign cancellation — "a bound below ϑ must be a non-PSD, oscillatory odd-cycle invariant".
- **Thm P28.2**: STAB slack matrices: linear rank N+1 (6, 8, 8, 26, 50 for C₅, C₇, C̄₇, C₅², C₇²). For odd cycles the Lovász
  primal Gram has rank 3 with λ₁ = ϑ/m and λ₂,₃ = (1 − ϑ/m)/2 = |z_min| of the independence polynomial (checked to 5.6e-17
  on C₅, C₇). **Minimal polynomials: ϑ(C₇): x³+7x²−49x+49 (roots 3.3176672074, 1.2741266791, −11.5917938865);
  ϑ(C̄₇): y³−7y²+7y+7 (roots 2.1099162642, 5.4939592074, −0.6038754716).** Source remark: "C₇ has two real positive
  spherical umbrellas vs one for C₅".
- **Thm S28.1 (numerical SDP + paper)**: 3-point SDP dichotomy: without 3-wise edge zeroing the rank-1 extension
  P_ab = X_a X_b is feasible and the value is ϑ (C₅, C₇, C̄₇, C₅², C₇², C₅⊠C₇); with it, C₅ → 2.0 (unsound for C₅²).
  A 3-tensor T is "strong-product admissible" iff T(x,x,x)=1 and supp(T) ⊆ cliques-with-repetition; its slice rank is ≥ 3
  (C₅), 4 (C₇), 11 (C₇²), 35 (C₇³) [these are the integer α+1-type floors]; the V×V² flattening nuclear norm is exactly
  |V|. All optimal C₅ codes have zero Fourier mass on the "active" shell; the C₇ codes have 0.0096–0.0186.
- **Thm S28.2 (paper; integer traces machine-checked n ≤ 12)** (`cycle28/sift/cycle28_sift.md` §2):
  U₇(u) = u³−7u²+7u+7 is Eisenstein at 7 ⇒ [ℚ(ϑ):ℚ] = 3; disc(P₇) = 153664 = 392² ⇒ Galois group C₃; conjugates
  t₁=3.317667207394096, t₂=1.274126679085450, t₃=−11.591793886479543; since |t₃|>t₁>t₂>1 the powers t_iⁿ are pairwise
  distinct so ϑⁿ ∉ ℤ and **α(C₇ⁿ) ≤ ⌊ϑⁿ⌋ < ϑⁿ strictly for every finite n**; norm bound gives
  ϑⁿ − α(C₇ⁿ) ≳ (t₁|t₃|)^{-n} = 38.457713^{-n}. Power sums S₁..S₆ = −7, 147, −1519, 18179, −208887, 2427411;
  S₁₂ = 5885832996995. Also: one-round Gaussian (KMS) rounding of the tensorised Lovász embedding decays to the random
  rate (7/3)ⁿ; Körner single-letter gives 3.0; residual gap 0.058828 (0.025811 bits/symbol).
  **This is the earliest appearance in my partition of the cubic x³+7x²−49x+49, its second positive root 1.2741, and a
  Galois-conjugate argument. It is used only for "strictly less at every finite n" — the stronger Step-19 statement (no
  finite vertex-transitive certificate of Θ=ϑ) is not drawn here.**
- *Critic "Definitive 3-cycle Option-1 synthesis verdict"* (`cycle28/critic/cycle28_scoreboard.md` §2): nothing below ϑ and
  no proof of equality; "obstruction map": a proof of Θ<ϑ must be outside polynomial-size SDP lifts, outside
  nonnegative/PSD/DNN transfer closures, and outside one-copy matrix/tensor fitting and single-flattening norms — "genuinely
  multi-copy oscillatory / asymptotic algebraic-analytic invariants (F_θ beyond single flattenings)"; a lower-bound closure
  must beat one-round rounding with structured multi-letter codes.

### Cycle 29 (22 files) — "deep-theory sprint 1 of 2: sign-sensitive invariants and asymptotic code architectures"

Plan narrows to two fronts: (upper) multi-copy *oscillatory* invariants outside PSD closures; (lower/equality) multi-letter
lattice / cubic-field / correlated-rounding codes.

**What came out.**
- **Thm A29.1 (numerical, Kempf–Ness scaling)**: complex-phase-weighted clique-support 3-tensors T_{G,ω} have CVZ quantum
  functional F_{1/3} = N exactly after GL-scaling (5, 7, 7 for C₅, C₇, C̄₇) whatever the phase ω (diagonal 1 puts them in
  the polystable locus with uniform marginals); compressed d-dimensional tensors give d = ξ(G) (3 for C₅, 4 for C₇).
  Unstable tensors (W-state: 1.8899) go below but have subrank 1. So **one-copy** F_θ on these explicit tensors gives
  nothing below 3.5/4. (Still one-copy; the infimum over the tensor class on powers is not computed.)
- **Thm A29.2**: exterior powers ∧^k are not multiplicative (Schur–Weyl cross terms) and fail the C₅ gate; complex
  Hermitian ("skew-Clifford") Lovász equals ϑ on all 7 benchmarks (real symmetrisation); Majorana anticommutator
  representations give ξ; Pauli anticommuting involutions give D(C₅)=2 < √5 and D(C₇²) ≥ 64.
- **Thm B29.1 (paper + SDP)**: any non-Hermitian X supported on edges has ‖J+X‖_op ≥ ϑ (pairing with the primal optimum);
  the resulting "diag-cb" value equals ϑ on C₅, C₇, C̄₇ but is 7.7254 on C₅² (fails G3). cb/Haagerup-norm DSW variants
  equal ϑ. Two-copy symmetric-subspace Lovász gives √: C₅ 2.0582, **C₇ 3.2346**, C̄₇ 2.0273 but is unsound
  (ϑ_sym(C₅²) = 2+√5 = 4.236 < 5 = α(C₅²)) because optimal codes are not swap-symmetric; forcing antisymmetric weight is
  unsound on K̄₂²; PPT across the 1|2 cut gives ϑ².
- **Thm B29.2 (paper + explicit matrices)**: indefinite (Krein) orthogonal representations: positive inertia
  π₊(G) = α(G) exactly on C₅ (signature (2,3)), C₇ ((3,4)), C̄₇ ((2,5)); not multiplicative (signs multiply:
  (2,3)⊗(2,3) = (13,12)); bounding the negative trace by τ inflates the bound above ϑ.
- **Thm P29.1 (exact)**: high-fugacity (Pirogov–Sinai) zero-free radius collapses from n=1 (C₇ 0.7530, C₅ 1.3820) to n=2
  (C₅² 0.0177, C₇² 0.0128, C₇⊠C̄₇ 0.0012) — no uniform cluster expansion. Tr(W₀(λ)^L) = I_{G²}(2λ) for complex λ; the
  argument principle recovers α(C₅²)=5, α(C₇²)=10 exactly — contours see α, never ϑ. At negative real fugacity the C₇
  bond spectrum has |μ₁|=|μ₂| (gap exactly 0).
- **Thm P29.2 (exact)**: ∧² traces turn odd L into even 2L and lose the odd-torus cancellation; Tr(W₀)=1, Tr(W₀²)=I_G(4λ).
- **Thm S29.1 (paper + exact search)** (`cycle29/sift/cycle29_sift.md`):
  (i) ℤ[2cos(2π/7)]: x³+x²−2x−1 ≡ (x−2)³ mod 7, so 7 is totally ramified, O_K/7O_K ≅ F₇[t]/(t³); Minkowski ideal lattices
  give cube-packing bases ≤ 2.9162; F₇[t]/(t³)-submodule codes ≤ 7^{5/9} (source text says 2.9478; critic notes the exact
  value is 2.9485). (ii) **F₇-linear codes**: systematic-projection bound k/n ≤ ln ϑ/ln(2ϑ) = 0.633722 (vs
  log₇ϑ = 0.616299); a linear code meets ϑⁿ only if its dual is a linear independent set of C̄₇ⁿ approaching ϑ(C̄₇)ⁿ;
  exact small cases: (5,3)₇ exists (343 words, 3.214096), (7,4)₇ exists (2401, 3.040277), (8,5)₇ impossible; random
  linear GV rate 7/3. (iii) **Continuous torus**: an explicit triangle ("Fejér–Lovász") dual kernel on ℝ/7ℤ supported in
  (−2,2) proves ϑ_cont(ℝ/7ℤ) = ϑ(C₇); circulant refinements C_{7q} with confusion distance < 2q have ϑ = 3.31766721 for
  q = 1,2,3,5,10,20 (LP), and the half-integer 2-D torus still has α = 10. Stated conclusion: the 3.5 − 3.3177 = 0.1823
  defect is an odd-periodicity obstruction already present on the continuous torus, not a grid-quantisation effect.
- **Thm S29.2 (numerical)**: t-round correlated Gaussian rounding of the tensorised Lovász embedding (t ≤ 16) stays at
  3.000–3.006 per copy; edge correlations decay like 2.1099^{-n}; exact codegree of a weight-w edge is 2^w3^{n−w} − 2;
  nibble/LLL-type local methods are trapped at 7/3.
- *Critic*: 4/4 approved; recommends for cycle 30: non-polystable degenerations that keep diagonal subrank, k-partite cb
  norms, finite-L odd-torus "cohomological" residues, structured nonlinear asymptotic code families.

### Cycle 30 (22 files) — "deep-theory sprint 2 of 2 + '30-cycle master synthesis'"

**What came out.**
- **Thm A30.1 (paper)**: if any tensor T₀ ∈ ℂ^{d₁×d₂×d₃} border-degenerates (any pole order) to a clique-support tensor of G,
  then contracting one leg yields a Haemers fitting matrix in the limit, so d_i ≥ minrk_ℂ(G) and
  border rank(T_clique(C₇ⁿ)) ≥ 3.5ⁿ. Non-polystable (W-type) limits go lower but lose the diagonal:
  ζ^{1/3}(W₂^{⊗2}) = 3.5717 < 5 = α(C₅²). k=4 phase tensors also scale to F = N. [Rank-type functionals: closed. The
  entropy-type F_θ/ζ^θ values were computed only on specific explicit tensors.]
- **Thm A30.2a (paper)**: co-homomorphism monotonicity: C₇^k ≤ H in the cohomomorphism preorder ⇒ H_f^F(H)^{1/k} ≥ 3.5.
  Table of spectral points on test graphs: ϑ′=ϑ=ϑ⁺ on C₅, C₇, C̄₇, C₅², C₇², K(7,3), J(7,2) (ϑ(J(7,2)) = 3.5);
  Haemers27: H_f ≤ 7 < 9 = ϑ. Stated summary: on C₇, min(ϑ, H_f) = ϑ and "no known functional in Δ(G) or Δ(T)
  separates below ϑ(C₇)".
- **Thm B30.1 (paper + SDP)**: 3-copy operator-space norms (min=max by nuclearity; Haagerup; Pisier OH) all give ϑ³;
  D_m³⋊S₃-invariant matrices are automatically tri-PPT; symmetric-subspace (Sym³) restriction is unsound:
  C₅³ → 8.944 < 10, **C₇³ → 31.8196 < 33**.
- **Prop B30.2a (exact)** (`cycle30/banach/cycle30_banach.md` §2): the D₇-invariant PSD feasible set for C₇ (two
  parameters (b₂,b₃) on the two non-edge classes) is a polytope with exactly **4 vertices, with Lovász objective values
  0, 0, 3.317667 and 1.274127** (vertices (0.123490, −0.623490), (−0.722521, 0.222521), (0.801938, 0.356896),
  (−0.554958, 0.692021)). C̄₇ one-parameter PSD interval c₁ ∈ [−0.801938, 0.554958], objective range
  [−0.603875, 2.109916]. C₅: b ∈ [−1.618034, 0.618034]. **The value 1.274127 is the second positive Galois conjugate of
  ϑ(C₇); −0.603875 is a conjugate of ϑ(C̄₇). The source lists them as polytope vertices without remarking on the Galois
  meaning.** Also the "axiomatic wedge": any (f(C₅), f(C₇), f(C̄₇)) from a sound submultiplicative functional satisfying
  G1,G2 lies in {(√5, x, y): x ≥ 3.258839, y ≥ 2, xy ≥ 7}.
- **Thm B30.2b (paper; "singleton theorem")**: an O(N)-invariant convex cone of certificates that is sound on the empty
  graph K̄_N must lie inside the PSD cone; hence every unitarily-invariant (Schatten/Ky Fan/spectral) tensorizable
  certificate family gives exactly (√5, 3.317667, 2.109916) on (C₅, C₇, C̄₇). Copositive D_m-circulants give (2,3,2).
- **Thm P30.1 (exact)**: independence-complex Betti numbers / I_G(−1): C₅ 1, C₇ 1, C̄₇ 1, C₅² 141, C₇² 267, Haemers27 −26,
  K(7,3) −22; Ihara zeta Mahler measure = (d−1)^N for d-regular graphs; C₇² is non-Ramanujan (ρ₂(B)=3.98384 > √7).
  None is a sound multiplicative bound.
- **Thm P30.2 (exact)**: Chertkov–Chernyak loop series reproduces I_G(λ) exactly (C₅, C₇: 2 loops; C̄₇: 3,084
  generalized loops); truncations go negative; Bethe free energy exponent → N/2 (3.5 for C₇); for cycles
  I_{C_m}(λ) = Z_Bethe·ζ_{C_m}(−ρ)^{-1/2} exactly, but the Ihara resummation is neither sound nor multiplicative in general.
- **Thm S30.1 (exact)**: outer codes over an inner independent block I_m have rate ≤ |I_m|^{1/m} (≤ 3.257866 for the
  m ≤ 6 witnesses; the 367-code gives 3.257866); every best-known code for m=1..6 (3, 10, 33, 108, 367, 1109) is a
  *dominating* set (closed neighbourhood = whole torus), so no translate of a block is disjoint from its neighbourhood —
  whole-block shift-gluing is impossible; gluing must use non-maximal sub-blocks.
- **Thm S30.2 (exact LP, n ≤ 15)**: ℤ/3-symmetrised 4-type MacWilliams LP for F₇-linear codes avoiding {0,±1}ⁿ: values
  1, 7, 24.5, 92.56, **343.0000 (n=5, tight)**, 1221.56, 4202.51, 14222.66, 47808.0, 159880.2, 532855.7, 1772186.8,
  5887605.3, 19548843.7, 64886946.0 (n=15; base 3.317497); strictly below ϑⁿ at each n but converging up to ϑ (the
  excluded rays carry mass 0.784851ⁿ). Largest linear codes consistent: n=13 allows 7⁸ (3.311771 per copy — LP bound
  only; existence not shown).
- *Critic "30-cycle master synthesis"* (`cycle30/critic/cycle30_scoreboard.md` §3): gap unchanged. Stated "exact remaining
  obstruction boundary": a proof of Θ<ϑ needs an invariant that is non-O(N)-invariant, not a polynomial-size SDP lift,
  oscillatory/signed without breaking C₅²=5, and outside matrix/tensor fitting and border-rank pullbacks; a proof of Θ=ϑ
  needs asymptotic cross-block non-maximal nonlinear codes.

### Format change at cycle 31

Cycles 31–38 abandon the four-track/critic format. Each cycle is a handful of `option1_*.py` (upper-bound side, "Θ<ϑ")
and `option2_*.py` (lower-bound / equality side, "Θ=ϑ") scripts with result JSONs and (for 31, 33–37) one report.
There is **no critic, no gate harness, and no independent verification** from here on. Cycles 32 and 38 have **no
report at all**; what follows for those two is reconstructed from script docstrings and result JSONs. File timestamps for
cycles 32 and 38 are Dec 3.

### Cycle 31 (8 files: 1 md, 3 py, 4 json)

- *Option 1* (`option1_global_obstruction.py`): LP with "K₂^r-slab" caps ((a+{0,1}^r)×ℤ₇^{k−r} ≤ α_{k−r}) + cliques +
  triangle inequalities + PSD. C₅: exactly √5^k (k=2..5). C₇: 10.5, 35.0, 115.5, 378.0, 1284.5 for k=2..6
  (= 3.5·α_{k−1}; ratios to ϑ^k 0.954, 0.958, 0.953, 0.940, 0.963) but **collapses back to exactly ϑ^k at k=7 and 8**
  (4424.149, 14677.854). For C̄₇ the analogous K₃-slab LP collapses to ϑ(C̄₇)^k at k=4 and 6.
  **"Galois-conjugacy obstruction on Z₄\*"**: 9 of the 11 active Fourier shells of the k=4 optimal dual have ẑ(2ω)=0 or
  ẑ(3ω)=0 while ẑ(ω)>0 — i.e. the optimal Lovász dual is not stable under the Galois action ω→2ω,3ω that every
  {0,1}-valued function's spectrum must respect. Stated next step: "enforce global {0,1}/ℤ[ζ₇] Galois or Ω(k)-point
  constraints directly". (Numerical observation, not developed further in this cycle.)
  Also a 128-state "zero-deficit" bookkeeping on the best codes and an exact unit-convolution packing identity on I₂.
- *Option 2, lattices* (`option2_directed_expanders.py`): integer lattices A_k = 3I + M with a ±1 pattern: the
  "A₅" lattice has det 382 (rate 382^{1/5} = 3.28407) but minimum ℓ∞ separation 1.979 < 2 (a near miss); A₄: det 105,
  separation exactly 2 (the known 105). Random d-regular ensembles and random lifts decay to rate 3.0 (Jensen: if the
  symbol 3+p(z) has no zeros in the disc the Mahler measure is 3); the A₅ symbol 3+z−z²−z³ tends to 3.000 as k→∞.
- *Option 2, "domain-wall crystals"* (`option2_domain_wall_crystals.py`): the 367-code in C₇⁵ vs a 4-domain coset pattern
  "P382" (382 points, 37 internal edges, MIS 356): overlap 228/367; the other 139 code points are at ℓ¹ distance 1 or 2
  from the pattern. Same recipe at k=6: 915 (3.1158), k=7: 2816 (3.1103).

### Cycle 32 (6 tracked files + 1 untracked ELF `libsearch_mis.so`; **no report**)

- `option1_homomorphism_and_mrrw2.py` → `option1_results.json`: (i) "MRRW2 / Elias–Bassalygo no-go": because the Lovász
  primal optimum of C₇ (and C̄₇) is entrywise nonnegative and PSD, restricting it to any vertex subset B gives a bound
  ≥ ϑ^k; checked on 85 subsets of C₇^{1..3} and 45 of C̄₇^{1,2} (min ratio 1.000000). (ii) **Homomorphism reformulation**:
  an independent set of C₇^{m+n} with injective projection to the first m coordinates is a graph homomorphism
  C₇^m[U] → complement(C₇^n); Θ=ϑ would need |U| = 7^m e^{−o(m)} at the "critical slope" m/n = log ϑ(C₇)/log ϑ(C̄₇)
  = 1.606194. Projections of the known codes: the 367-code projects 3→2 with 297 single-valued points of 343.
- `option2_selfcomp_amplification.py` → `option2_selfcomp_results.json`: **"self-complementary amplification"**: for a
  self-complementary vertex-transitive H_p (anti-automorphism σ) and any independent I ⊂ H_p ⊠ C₇^k, the set
  J = ∪_u P_u × P_{τσ(u)} ⊂ C₇^{2k} is independent with |J| ≥ ⌈|I|²/p⌉. Results (independent sets found by local search,
  so lower bounds only): C₅⊠C₇: 7 → 10 in C₇²; C₅⊠C₇²: 23 → 106 in C₇⁴ (< 108); Paley13⊠C₇²: 34 → 92;
  C₅⊠C₇³: 74 → 1096 in C₇⁶ (rate 3.2110; the docstring's target was ≥ 78 → 1217, not reached; ϑ(C₅⊠C₇³) = 81.655).
- `option2_elastic_displacement.py`: optimal-transport matching between the 367-code and P382 (no results JSON on disk).
- `search_mis.c`: bitset iterated-local-search MIS solver (N ≤ 2048).

### Cycle 33 (10 files; report `cycle33/cycle33_report.md`)

- *2A continuous-torus lattices on (ℝ/3.5ℤ)^k* (`option2_torus_lattices.py`; exact HNF enumeration + tail-bounded
  branch-and-bound): maximum determinant of a zero-collision periodic lattice: **10 at k=2, 31 at k=3** — so no lattice
  attains α(C₇³)=33; at k=4 the cyclic lattice gen (1,3,10,31) mod 105 works (3.201086) and no Korobov lattice with
  104..112 points does. Infinite families: 1-D Laurent symbols — none with Mahler measure > 3.005 survives; block-Toeplitz
  — 12 certified, best Mahler = √10; cubic number-field norm lattices (ℚ(2cos 2π/7), ℚ(ϑ₇)) — best det 27 (rate 3.0).
  **Continuous Lovász Poisson-summation identity** for a zero-collision lattice Λ = M^{-1}ℤ^k:
  ϑ(C₇)^k = |det M| Σ_{ξ∈MᵀZ^k} Π_j f̂(ξ_j), f̂ ≥ 0 — evaluates to 10.6529 vs 11.0069 on the 10-lattice and 112.6475 vs
  121.1522 on the 105-lattice (the "slack" a lattice leaves in the Lovász bound, in closed form).
  Conclusion stated: all homogeneous/Toeplitz lattice families are ≤ 3.201; non-lattice structure is necessary to reach
  3.2588.
- *2B shears / Meyer sets*: the symbol p(z)=3+z−z^{-1} (Mahler (3+√13)/2 = 3.3027756 — a hair below ϑ) has 64,628
  distinct finite collision patterns (stored in a 29 MB JSON); smooth shift-invariant shears have zero mean displacement
  along every colliding vector, so they cannot heal all collisions; irrational rescalings create wrap-around collisions.
- *1A*: exact identity E_{μ_I}[Π_j λ_{ω_j}(p)] = (1−2p)^k for the lazy-walk eigenvalues on any independent set; an LP
  over frequency "type classes" using all these moment identities plus cardinality bounds returns exactly ϑ for C₅
  (k ≤ 14) and C₇ (k ≤ 16). Diagnostic: Fourier mass of the best codes on Z = {frequencies with some coordinate ±3}
  rises 0.706, 0.844, 0.886, 0.920 (k=2..5).
- *1B*: verification of gen24 linear-code objects (U₁: dim 5, n 7, 42 edges, 3.253636); "Hadamard-product overlapping
  subcode dual"; `I5` projection is a strict homomorphism on 297/343 points; quasitraces reduce to ξ_f.

### Cycle 34 (10 files; report `cycle34/cycle34_report.md`)

- *1A, new functional*: **Schatten-p quasinorm capacity** Σ_p(G) = inf over fitting matrices of Σσ_j^p, 0<p<1, and its
  blowup-regularised Σ_p^{(f)}: sound and submultiplicative by singular-value interlacing and σ(A⊗B)=σ(A)⊗σ(B) (paper,
  3 lines). Numerically it collapses onto clique partitions: C₅ ≥ 3.2307, C₇ ≥ 4.3360, C̄₇ ≥ 3.3855 (p=0.1); blowups
  r=2: (7/2)·2^p. Never below 3.5.
- *2A*: weighted-letter blowups of small torus blocks: ϑ_w^{1/d} = 3.317667 (d=1, identically), √10 (d=2), 3.141381 /
  3.207534 (d=3). Conclusion: beating 3.2588 by this route needs large asymmetric blocks (d ≥ 15 as in the Lean bound).
- *2B*: every one of the 49 two-coordinate fibers of the 367-code has 6–9 points (3 of size 6, 20 of 7, 25 of 8, 1 of 9).
- *1B "deconflicted subcode dual"* (linear codes): for a code covered by overlapping dual subcodes, a product of
  conditional block duals is a valid Lovász-type dual computable blockwise; on test codes H_ov6: 3.127 (vs single-block
  3.246, exact 3.010); H_ov12: 3.2407 (vs 3.2802).
  **Z_Gal diagnostic**: Fourier mass of the best codes on the Galois-closed set Z_Gal = {every one of the classes ±1, ±2,
  ±3 occurs among the coordinates} is 0.000, 0.144, 0.415, 0.598, 0.766 for the 10-, 33-, 108-, 367-, 3686-codes
  (k = 2,3,4,5,7), while mass on Z^c∖{0} falls 0.090 → 0.020. Exact MILP at k=3: a Boolean function with spectrum in
  {0}∪Z_Gal can have weight 294, but **no independent set of C₇³ has its spectrum inside {0}∪Z_Gal**.

### Cycle 35 (10 tracked files + 2 untracked .pyc; report `cycle35/cycle35_report.md`)

- *1A linear capacity*: "factor-graph deconflicted dual" certifies rate < ϑ for 11 of 19 test "active-free" linear codes
  (e.g. the glued gen24 code U_AF,glue^(3), n=21: ≤ 3.253285 < 3.253636). 8 random high-rate codes (dual distance 6–8)
  not covered. Stated reduction: "Θ_lin(C₇) < ϑ(C₇) globally reduces to one gap — high-rate active-free codes with d\* ≥ 6".
  (**Θ_lin < ϑ is not proved**; and it concerns F₇-linear codes only.)
- *1B*: an **explicit linear homomorphism C₇³ → complement(C₇²)** on all 343 points:
  φ(x) = (x₁+x₂+3x₃, 2x₁+4x₂+x₃) mod 7, i.e. the (5,3)₇ linear code of size 343 again; (m,n)=(2,1): at most 32 of 49
  points found (MILP incumbent; dual bound 40 at the 30 s limit — not exact). Exact identity for any independent I:
  Σ_{ω∈Z^c∖0} g̃(ω)|1̂_I(ω)|² = |I|ϑ^k − |I|² (g̃ = normalised Lovász multipliers 1, 0.801938, 0.356896, 0). The
  Lovász-weighted "spill" of f_Z*f_Z into Z^c decays 0.0166 → 0.00084 (k=2..7) because the mass moves to frequencies
  with many ±2 coordinates, weighted by 0.3569^{n₂}.
- *2A* (`option2_asymmetric_weighted_capacity.py`): **the weighted Lovász number of the 7-letter separation system behind
  the Lean lower bound ("Wave25", realization R165) is ϑ(H₇,w)^{1/165} = 3.25884365, only 4.47e-6 above the certified
  3.25883918** — no strong power or twist of that system can exceed 3.258844 (numerical SDP). Fiber graphs of the 367-
  and 3686-codes are capped at ≤ 3.258864.
- *2B*: quadratic maps F₇^m→F₇^n and "ternary mod-256" nonlinear maps as code constructions: all ≤ 3.035 at (5,3)
  except the linear one (3.2141 at (3,2)).

### Cycle 36 (10 tracked + 2 untracked .pyc; report `cycle36/cycle36_report.md`)

- 1A: 9 of 14 remaining linear test codes closed by reordering blocks; 5 open (n=12, d\*=7,8; n=14, d\*=6); anisotropic
  product duals never help (0/14). Runtime 2437 s.
- 1B: CVZ F_θ on generic fitted 3-tensors: 5.000 (C₅), 6.999994 (C₇), 6.999998 (C̄₇) — i.e. N; an earlier artefact on C̄₇
  (bad cutoff, unbounded optimiser) is noted as fixed.
- 2A: ϑ(H₇) = ϑ(H₆) for all five realizations of the Wave25 system; R165 again 3.25884365; "self-substitution" locks
  onto parts [5,5,2,2,0,2,2].
- 2B: quotient-coset codes peak at 343 (k=5); multi-coset torus packings 28 (k=3), 90 (k=4) — below single-lattice 31, 105.

### Cycle 37 (10 tracked + 3 untracked .pyc; report `cycle37/cycle37_report.md`) — "ℝ⁸ / E₈ / octonions"

- 3-point (Bachoc–Vallentin / Lasserre-type) SDP on C₇²: **10.259448** (rate 3.203037; solver status
  `optimal_inaccurate`), exact on C₅ (2.0) and C₇ (3.0). Schrijver ϑ′(C₇²) = 11.006916 = ϑ² (no 2-point gain). Any
  pairwise-coupled perturbation of the product dual has to vanish (d₁(2)=0 forces ε=0) and its dual gain decays O(1/k²).
  Continuous B_k-symmetric Cohn–Elkies on the torus: 3.317667, 3.317863, 3.320027 for k=1,2,3 (discretisation floor).
- Tucker/CP fits of clique-support 3-tensors: C̄₇ at multilinear rank (3,3,3) with F_θ = 3.000; C₇ (4,4,4) "stalled".
- **Near-miss lattice**: left multiplication by an integral octonion of norm 11 gives an 8-dimensional lattice of
  determinant 11⁴ = 14641, rate √11 = 3.316625 (vs ϑ = 3.317667), but its ℓ∞ separation is 3/11 < 2/7. Parity argument
  given that no norm-11 orthogonal similarity of ℤ⁸ can reach 2/7 (3/11 < 2/7 < 4/11). 0 of 1200 sheared variants pass.
- Mod-256 ternary encoders: ≤ 2.64.

### Cycle 38 (7 files: 4 py, 3 json; **no report**; last cycle on disk)

- `option1_seeded_cvz3_and_mult_3pt_results.json`: (i) machine-precision low-rank fits: clique-support 3-tensors exist at
  multilinear rank (3,3,3) for C₅ and C̄₇ and (4,4,4) for C₇ (error ~1e-16); rank (3,4,4) for C₇ impossible (error 1.0);
  F_θ equals the rank (3, 4, 3) for θ = (1/3,1/3,1/3), (.5,.25,.25), (.8,.1,.1). (ii) **ablation of the 3-point SDP on
  C₇²**: PSD only 10.747682 (rate 3.2784); + nonnegativity 10.633271 (3.2609); without shift symmetry 10.633271; without
  nonnegativity 10.283851; without upper cap 10.260454; full 10.259448 (3.2030). Every variant gives 2.0 on C₅ (fails
  the √5 gate) — all are finite-n α-bounds.
- `option1_euclidean_spectral_flat_bound_results.json`: "wire-network" tensor decompositions of small total rank do not
  fit C₅/C₇/C̄₇; "cut-averaging floor": every nontrivial bipartition of the legs of an r-site fitting tensor induces a
  fitting matrix, so every cut rank ≥ minrk (3 for C₅, 4 for C₇; r = 3, 4).
- `option2_sheared_e8_and_multicoset_octavian_results.json`: exhaustive cyclotomic torus-lattice search k=6,7,8 over the
  determinant ranges that would beat 3.2588 (1666 / 702 / 31547 candidates): **0 found**; 4000 sheared 8-D lattices: 0.
- `option2_mod256_cyclotomic_and_linear_oracle.py`: docstring claims an "exact FFT cutting-plane certification closing
  cycle 36's remaining 5 codes" — **there is no results JSON for this script**; the claim is unverified on disk.

