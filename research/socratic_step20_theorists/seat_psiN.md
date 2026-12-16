# Seat Ψ-N — necessary conditions for Branch A (Θ(C₇) = ϑ)

Step 20, session 2. Reasoning only: no scripts, searches or solvers were run. A few lines of hand arithmetic are marked [hand]. Reads: `03_BRANCH_A_BRIEF.md`, `00_BRIEF.md` §1–2, R1/R2 syntheses, `LEAD_READ_NOTES.md`, discovery_v5 `stage1_spectral_report.md`, Step 16 Track 1 (Thm 16-B1), Stage 29 R29-1 (phase-3 repair §2.1), r12 §10 (Lemma P), r8 (Lemma C1, §6).

## 0. Verdict

- **No contradiction.** [Proved, modulo the scope of S37 / Las₁.₅ noted in §4] The listed conditions cannot conflict. Each one is a valid constraint for a relaxation whose n-th-root value is ϑ:
  - conservation, ±3 concentration, Thm 16-B1 and the dual face are Delsarte (2-point);
  - Galois balance is an automorphism of the type-Delsarte LP, plus norm integrality, which S42 already proved cheap;
  - R29-1 follows from anchored 3-point positivity;
  - Lemma P and jamming do not constrain S_d at all.
- **The non-convex condition.** I isolate one family that is *not* of that kind: marginal realizability (MR, §2 N6). Every coordinate projection of a set is a genuine probability profile with clique-bounded fibres, and its power spectrum is pinned by ν_S.
  - MR kills both "natural" Branch-A ideals: the pure-±3 product spectrum ν* (already in one coordinate) and the tensor-powered R29-1 mixed adversary (in a 2-block).
  - MR kills every bounded-block product 2-point profile (the product-fake lemma).
  - MR is satisfied by near-uniform low-order marginals, with exponential slack (3.5/ϑ)^k = 1.055^k on a k-coordinate block.
- **Overall: undecided, with a consistent ansatz** [Conjecture]: Galois-safe (V^Gal), mixed stop-band, high-strength, non-product spectra (§5).
  - A contradiction, if one exists, must come from MR at block size growing with d. That is a growing-level object, i.e. Face II of the R2 synthesis again.

## 1. Notation and the exact identities

S ⊂ ℤ₇^d independent in C₇^{⊠d}; ρ = |S|/ϑ^d; 1̂_S(ω) = Σ_{x∈S} ζ^{ω·x}.
- Spectral law ν_S(ω) = |1̂_S(ω)|²/(7^d|S|), a probability measure (Parseval), with ν_S(0) = |S|/7^d = ρ(ϑ/7)^d.
- Pair law a_S(x) = |S ∩ (S+x)|/|S|: a_S(0) = 1, a_S = 0 on E = {0,±1}^d∖0, Σa_S = |S|.
- Lovász weights: w(ω) = u₁^{n₁}u₂^{n₂}·[n₃ = 0], with u₁ = 0.80194, u₂ = 0.35690; nᵢ = #coordinates in class {±i}. "Active" means n₃ = 0, ω ≠ 0. "Kernel" K means n₃ ≥ 1.

**(I1) Conservation, all-t form.** [Proved; = discovery_v5 §4.1, Stage 30 Track 2A, Thm 16-B1, r8 §6.1]
For every t, E_{ν_S}[Π_j(1 + 2t cos(2πω_j/7))] = 1. At t = t₁ this reads

  Σ_active w(ω)|1̂_S(ω)|² = (1/ρ − 1)|S|²,  equivalently  Σ_active w ν_S = (1−ρ)(ϑ/7)^d.

**Branch A ⟺ the weighted active energy is at most e^{o(d)} times the DC energy |S|².**

**(I2) Galois.** [Proved; = Gen 5 G16′] σ_k(1̂_S(ω)) = 1̂_S(kω). Under ×2 the classes cycle ±1 → ±2 → ±3 → ±1, because 4 ≡ −3 and 6 ≡ −1. So the types (n₁,n₂,n₃) of a Galois orbit are the three cyclic shifts.

## 2. Necessary conditions for a family with ρ_d = e^{−o(d)}

**N1 — weighted budget, not "99% on ±3".** [Proved; refines discovery_v5 §4.1; same conclusion as r8 §6.1]
- By (I1), Branch A forbids only active mass in the **expensive zone**
  0.2207·p₁ + 1.0303·p₂ < 0.7467  (pᵢ = nᵢ/d; the constants are −ln u₁, −ln u₂, −ln(ϑ/7)).
  Mass there is ≤ e^{−cd} for a type-dependent c > 0.
- Consequences:
  - Pure-{0,±1} (edge-neighbourhood) modes carry ν-mass ≤ (ϑ/(7u₁))^d = 0.591^d [hand]. Data: 0.002% at d = 10, under the 0.5% this allows.
  - Active types with p₂ ≥ 0.725 are **free**.
- So "≥ 99% of Parseval mass on the kernel" is neither necessary (cheap ±2-heavy active mass is allowed) nor sufficient (S₁₀ has 99.33% and still decays).
- The brief's phrase "Branch A ⟺ almost all mass on ±3" should read "⟺ weighted active energy is e^{o(d)}·|S|²".

**N2 — spreading.** [Proved, elementary] |1̂_S(ω)| ≤ |S|, so ν_S(ω) ≤ ν_S(0). Hence ν_S lives on ≥ ϑ̄^d/ρ modes: min-entropy ≥ d·ln ϑ̄ + ln(1/ρ). This is easy: the kernel has 7^d − 5^d modes.

**N3 — Galois closure.** [Proved; G16′, W29.1, Stage 20 Lemma A1, r8 Lemma C1]
- supp 1̂_S is a union of punctured lines {kω : k ≠ 0}. A nonzero orbit has norm Π_k|1̂_S(kω)|² ∈ ℤ_{≥1}.
- **A line lies inside K iff ω has all three classes.** That is r8's V^Gal; its size 7^d − 3·5^d + 3·3^d − 1 is 0, 0, 48, 768 for d = 1..4.
- Every other kernel line passes through an active mode. Example: pure-{0,±3} lines pass through pure-{0,±1}, the most expensive modes.
- The cost of such leakage is ≥ 2(u₁u₂)^{m/2}/|1̂_S(ω)| per line [hand, AM-GM on the norm]. That is negligible against the budget (1/ρ−1)|S|². This is S42's theorem.

**N3′ — why Galois can never bite at exponential scale.** [Proved; the structural reason behind S42]
- Type masses Q_T = Σ_{ω∈T}|1̂_S(ω)|² are Krawtchouk transforms, over the cubic field K = ℚ(cos 2π/7), of the *rational-integer* distance-type enumerator A(t).
- Hence σ(Q_T) = Q_{σT}, and the family of Delsarte inequalities {Q_T ≥ 0} is mapped to itself by Galois. Galois adds exactly two things beyond the type-Delsarte LP: Q_T = 0 ⇔ Q_{2T} = 0, and the norm is ≥ 1 otherwise.
- Both are satisfied at cost e^{o(d)} by giving each type a tiny positive mass. So the "Galois obstruction", rediscovered 8 times, cannot separate Θ from ϑ unless it is combined with something non-LP.
- Corollary: at d ≤ 2, V^Gal = 0 (Lemma C1), so every Lovász-exact spectrum is Galois-inconsistent. Example: the R29-1 adversary has power at (1,3) but none at its conjugate (2,−1). That is Stage 20 Lemma A1 seen through types; it is the irrationality of ϑ^d, nothing more.

**N4 — R29-1 triple balance.** [Proved that it is implied by anchored 3-point positivity]
- R29-1(1) is Cauchy–Schwarz for the measure M = 1_S/ρ ≥ 0, combined with E[H³] = 0 on 3-sum-free slabs: (E[HM])² ≤ E[H²M]·E[M].
- E[H²M] needs only the matrix (y_{x,y,z})_{y,z} ⪰ 0 for each fixed x. That is the anchored block of the level-2 moment matrix, i.e. a 3-point condition.
- So R29-1 is valid on the 3-point relaxations the record proves tend to ϑ (Gen 11 S37; Stages 32/35 Las₁.₅, THETA+SA₃+CLQ+MET). It cannot conflict with Branch A.
- Caveat: I am relying on S37 / Las₁.₅ containing this anchored block; this needs a check against the Stage 32 definitions.

**N5 — dual optimal face.** [Proved; Stage 26 cycle4, MS-W5-2]
- By complementary slackness, ν_S must approach the primal face: supp ⊆ {0} ∪ K, up to the N1 budget.
- B_d-symmetrised face dimension = #mixed stop-band types = d(d−1)(d+4)/6. I checked this by enumeration for d = 2, 3, 4: 2, 7, 16 [hand].
- So **the free directions of the face are exactly the mixed types** (some ±3 and some ±1/±2). The d pure-{0,±3} type masses are slaved to them by the d edge-type equations.
- This matches the data: mixed stop-band carries 79% of C₇²(10) and 87.5% of EF[5,3]₇.

**N6 — marginal realizability (MR).** [Proved; nearest priors: r12 gluing identity D_n = 7A_n − 2A_{n+1}, Wall 36A clique constraints, Stage 30 Track 30-2 "positivity is rank-one", Stage 20 Lemma A1]
- For any coordinate block I with |I| = k, let P_I be the normalised fibre profile on ℤ₇^k. Then:
  - (a) P_I ≥ 0, ΣP_I = 1, and P_I(Q) ≤ α(C₇^{d−k})/|S| for every clique Q of C₇^{⊠k} (the union of fibres over a clique is independent);
  - (b) ν_S restricted to modes supported in I equals 7^{k−d}|S|·|P̂_I|², so the I-marginal of a_S is |S|·P_I⋆P_I.
- Delsarte sees only a_S ≥ 0 and â_S ≥ 0. MR adds that these marginals are **autocorrelations of genuine clique-bounded probability vectors**, which is a rank-one, non-convex condition.
- Consequences:
  - **(N6.1) Ratio window.** α_d ≥ 3α_{d−1} (take the product with {0,2,4}) and α_d ≤ 3.5α_{d−1} (fibres). So q_d := α_{d−1}/α_d ∈ [2/7, 1/3] for every d. [Proved]
  - **(N6.2) ν* is fake in one coordinate.** ν* := (ϑ/7·δ₀ + (1−ϑ/7)/2·(δ₃+δ₋₃))^{⊗d} is the "natural" pure-±3 Lovász-tight spectrum, i.e. â for a* = a₁^{⊗d}, with a₁ = (1, 0, 0.802, 0.357, 0.357, 0.802, 0).
    - Its one-coordinate marginal needs |P̂(3)|² = t₁ = 0.555 with P̂(±1) = P̂(±2) = 0.
    - Any probability vector on ℤ₇ supported in frequency on {0,±3} has |P̂(3)| ≤ 1/(2cos π/7) = t₁, so |P̂(3)|² ≤ t₁² = 0.308. [Proved: the 7 equally spaced phases include one within π/7 of π]
  - **(N6.3) Product-fake lemma.** Suppose a = ⊗b_i over blocks of bounded size k_i, and a is feasible (zero on E). Then each b_i is zero on E_{k_i}. Any S whose pair law is supported in supp a is then independent in the OR-product of the blocks, so |S| ≤ Πα(C₇^{k_i}) and ρ ≤ Π(α_{k_i}/ϑ^{k_i}), which decays exponentially. [Proved]
    - This kills the tensor-powered R29-1 adversary (≤ 10^{d/2}) and every product or Gibbs-flat ghost. It is the primal mirror of Σ-2 ("no product rule for certificates") and gives the primal reason behind r8 §6.2 ("Gibbs-flat failed because it is a product").
  - **(N6.4) Every coordinate uses ±1 differences.** If q_d < 1/3 (i.e. α_d > 3α_{d−1}, which is Branch A for most d), the fraction m_j of pairs differing by ±1 in coordinate j is > 0. It is bounded below by a 7-variable Motzkin–Straus program; at q = 1/ϑ, m_j ≳ 0.25 [hand, unverified]. Uniform profiles give 2/7.
- **What satisfies MR.** Uniform low-order marginals satisfy MR at every k: P(clique) ≤ (2/7)^k ≤ ϑ^{−k}, with slack (3.5/ϑ)^k = 1.055^k. The exact d = 2 R29-1 adversary already has *uniform* one-coordinate marginals [hand: marginal at t = 0 is 1.5724/11.007 = 1/7, at ±1 it is 2/7].

**N7 — non-product / gluing.** [Proved from N6.3; priors r12, Stage 29 missing axiom 1, Σ-2]
- For every partition into bounded blocks, all but o(d) blocks must carry pairs whose block-difference is an edge, repaired by other blocks.
- Known families fail this structurally. S₁₀ = S₅² shows the block-product signature n̄₀/d = 0.553 (discovery_v5 §4.4), and ρ is multiplicative on products.

**N8 — Lemma P / regularity.** [Proved]
- Branch A needs only that L_n = −ln(α_n/ϑ^n) is positive, subadditive (by supermultiplicativity) and o(n).
- It needs no regularity: C₅ is a Branch-A graph whose ratios oscillate permanently (Lemma P). Ratios stay in [3, 3.5] (N6.1) and need only average to ϑ.
- So regularity is a Branch-B tool (r12 §10), never a Branch-A obstruction.

**N9 — NonPerron and jamming.** [Proved citations; these constrain the *production* of S_d, not S_d itself]
- NonPerron: no finite-state family reaches ϑ. [Conjecture] Finite-state families have bounded strength (their k-marginals are fixed by the automaton), so the N6/N7 ansatz below is automatically non-finite-state.
- Jamming (MS-W4-5, lattice 3.21, rigid cores): S_d is not reachable by local moves from glued cores. That is consistent with N7.

## 3. The tension asked about (±3 vs Parseval vs Galois) — resolved

1. **Parseval vs ±3.** [Proved] Parseval is only normalisation, ν_S(0) = |S|/7^d. With the cap ν(ω) ≤ ν(0), the kernel can hold all the mass as long as the support has ≥ ϑ̄^d modes. The pure shell alone has 3^d·ν(0) = ρ(3ϑ/7)^d = ρ·1.422^d ≥ 1 [hand]. There is no conflict.
2. **±3 vs Galois.** [Proved]
   - ×2 maps pure-±3 lines onto pure-±1, i.e. edge-neighbourhood, modes. So ν* puts nonzero conjugate power exactly where N1 says mass must vanish.
   - The required conjugate power is only ≥ 1/(norm-cofactor) (S42), which is negligible.
   - The genuine fix is to put the mass on V^Gal, the all-three-class modes, whose whole orbits stay in K. These are r8's "rational directions"; r8 §3 already noted that idempotence pushes mass there.
   - Thin-Bragg modes (n₃ ∈ {1,2}, with n₁, n₂ linear in d), which carry 99% of S₁₀, are in V^Gal.
3. **What actually kills ν*.** Neither Parseval nor Galois does. MR does (N6.2), in one coordinate: its marginal is the 1-D Lovász ideal, which is not the power spectrum of any probability vector. That is "α(C₇) = 3 < ϑ" transported to every coordinate.

## 4. Do the conditions conflict?

**Classification.** [Proved, with the N4 caveat]

| Class | Conditions | Relaxation that already implies them | Its limit |
|---|---|---|---|
| 2-point linear | N1, N2, N5, Thm 16-B1, ±3 face | Delsarte / ϑ′ | ϑ (Lean) |
| arithmetic | N3, N3′, W29.1 | type-Delsarte + norm ≥ 1 | ϑ (S42) |
| 3-point | R29-1 (N4) | anchored Las₁.₅ / 3-point Las₂ | ϑ (S37; Stages 32/35) |
| sequence / production | N8, N9 | (no constraint on S_d) | — |
| **rank-one marginal** | **N6, N7** | **none at fixed level** | **open** |

- So **no contradiction can be derived from the first four rows**: each has a feasible point at ϑ^d·e^{−o(d)}.
- The only candidate is MR, and its known convex consequences (clique bounds, N6.4's m_j bound) are satisfied by uniform low-order marginals.
- **Consistency therefore reduces to one LP-type question, Q-Ψ:**
  > Q-Ψ: does the B_d-symmetrised Delsarte type-LP (O(d³) variables) keep value ϑ^d·e^{−o(d)} when ν is forced to vanish on all types of Hamming weight ≤ τd, for some τ > 0?
  - **Yes** ⇒ the ansatz below is LP-consistent at every order, and no fixed-size necessary-condition clash exists.
  - **No** (exponential drop for every τ > 0) ⇒ Branch-A sets must have non-uniform low-order marginals, and MR becomes a live candidate for a Branch-B contradiction.
- Evidence for "yes": the d = 2 exact optimum already has strength 1 (uniform 1-marginals). The symmetrised face has ~d³/6 free mixed directions, while strength ≤ τd removes only ~τ³ of them [hand].
- If MR is ever made to clash, it will be at block size growing with d. That is a growing-level object, i.e. Face II of the round-2 synthesis. This agrees with r8's Conjecture Las-ϑ: constant-degree relaxations are expected to be Galois-blind and limit to ϑ.

## 5. Ansatz Ψ-N (blueprint for a ϑ-achieving family) [Conjecture]

A family S_d whose spectral type law (large deviations on p = (p₀,p₁,p₂,p₃)) satisfies:
1. **Strength.** ν = 0 on all types of weight ≤ τd, i.e. near-uniform projections onto any τd coordinates (an orthogonal array of linear strength).
   - The Rao bound allows this only for τ ≲ 0.64 (H(r) + r·ln 6 ≤ ln ϑ at r = τ/2 ≈ 0.32) [hand].
   - MR then holds with 1.055^k slack (N6).
   - Strength growing with d forces non-product structure (N7) and non-finite-state structure (NonPerron).
2. **Galois-safe kernel.** Mass on V^Gal (p₁, p₂, p₃ > 0), preferably thin-Bragg: p₃ small but n₃ ≥ 1. Galois leakage is then zero at the support level.
3. **Active leakage only in the cheap zone** 0.2207p₁ + 1.0303p₂ ≥ 0.7467 (±2-heavy), with total weight e^{o(d)}·ν(0) (N1).
4. **Spatially:** one-coordinate pair marginals ≈ uniform (m_j ≈ 2/7), zero on E, Delsarte-positive.

Checks against the record:
- It **predicts** Stage 29 Ceiling-1/2: codes look random to every low-order statistic. That is the signature of a strength-τd array, not a failure.
- It matches the data on thin-Bragg (W21.1′), mixed stop-band (R29-1 table) and V^Gal (r8 §3).
- It is consistent with every condition in §2.

## 6. Weakest points

- **N4's inclusion.** That R29-1 is implied by a 3-point relaxation the record proves tends to ϑ rests on S37 / Las₁.₅ containing the anchored block (y_{x,y,z})_{y,z} ⪰ 0. If they do not, R29-1 moves to the "open" row (it is still implied by full Las₂, whose limit is open in [3.2721, ϑ]).
- **The ansatz is unbuilt.** Q-Ψ is open. Even a "yes" gives LP-consistency only: MR is non-convex, and no set has been shown to realise these marginals and pair laws jointly.
- **Branch A with ρ → 0 slowly (A2)** loosens all single-mode bounds by 1/ρ. The sharpest statements (single-coordinate spectra ε₁, ε₂ ≈ 0, profiles near uniform) are proved only in the ρ ≥ c regime (A1).
- **Hand numbers.** m_j ≳ 0.25, Rao τ ≲ 0.64 and the τ³ count are hand estimates and unverified.

## 7. For Seat Ψ-C (construction principles)

1. **Do not aim at ν* (pure-±3 product) or at tensor powers of any finite optimum.** Both are provably unrealizable (N6.2, N6.3). Any bounded-block gluing inherits Π ρ_{k_i} (this is why the C23 line decays).
2. **Aim at a nonlinear orthogonal array of linear strength whose spectrum lives on V^Gal.** Growing strength is what escapes NonPerron and the product-fake lemma simultaneously.
3. **Concrete template: keyed linear codes S = L + K.**
   - Keyed Core-Sum identity [Proved; special case of Thm 16-B1, extends Step 12]: if S = L + K is independent with |S| = |L||K|, then
     |S| = ϑ^d / (1 + Σ_{ξ∈L^⊥∩Core∖0} w(ξ)|1̂_K(ξ)|²/|K|²).
   - Branch A in this family ⇔ the key K is a weighted Fourier annihilator of L^⊥ ∩ Core, while K stays independent in the quotient hole graph.
   - Choose L with large dual distance (giving strength) and with L^⊥ ∩ Core concentrated on few Galois lines.
   - This *is* the Stage 39 T4 hole-graph framework. Stage 41's Edmonds re-pairing showed the near-F₀ extremisers were basis artefacts, so work basis-free (via L^⊥ ∩ Core) and do not re-run T4.
   - Lemma A36-1 (keyed-flat C₅⁴) is the C₅ proof of concept.
4. **Use idempotence as the mass-mover.** r8 §3: Ŝ∗Ŝ = 7^d·Ŝ sends {±3}+{±3} → {±1} and {±3}+{±1} → {±2}, i.e. toward V^Gal. A construction should make this flow land on V^Gal and not on the expensive zone.
5. **Cheapest discriminating check, if the lead wants one:** Q-Ψ at d ≤ 12 (a seconds-scale type-LP). Its answer decides whether item 2 is LP-consistent, i.e. whether Ψ-C's target is sound or MR is a live Branch-B lever.
