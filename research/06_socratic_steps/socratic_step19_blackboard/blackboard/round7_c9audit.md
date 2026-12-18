# Round 7 — Seat Ω report: independent audit, C₉, red team

Scripts and logs are in `research/06_socratic_steps/socratic_step19_blackboard/round7_c9audit/`. All code is my own; nothing is imported or copied
from `verify/` or from other seats.

After the user's correction (relayed by the lead), all exploratory compute stopped. The one compute request was withdrawn.
Everything below that is not tagged [NUMERICAL] or [VERIFIED] is by reasoning.

## 1. Plain-language summary

- **The audit holds up.**
  - R7, R8′ (with the odd-cycle classification) and BD are correct. BD is in fact stronger than stated: its "finite
    derivative" hedge is unnecessary.
  - R8 is correct as a theorem, but two scope bullets overstate it:
    - "linearly disjoint field" must be *jointly* disjoint;
    - perfect graphs are covered by G0, not by R8 itself.
  - R10 has a real gap. Its weakened admissibility does not give continuity at s = 0. The fix is to restore R9's support
    condition. That condition is automatic for single-point faces such as the 42-core's.
- **§18's C₉ scoping is wrong.**
  - Its 27-vertex piece cannot exist. Any part taken from C₉^{⊠k} has irrational ϑ, so it is not a clique, so ϑ(part) > 2.
    The 27-vertex part would have ϑ = 1.487.
  - With the corrected floors, an exhaustive exact enumeration shows that **no C₉² target can be filled**.
  - The smallest conceivable C₉ certificate therefore targets C₉³ (729 vertices) and needs compressions from C₉⁵ (59,049
    vertices). This restores §17(c)'s "j ≥ 3", for a different reason.
- **C₉ structure.**
  - A *parity* version of the Galois curve shows any C₉ certificate must move material across an odd power gap.
  - No spectral-point budget can do better than χ̄_f on C₉. So an obstruction to C₉ compressions, if there is one, must be
    geometric: whether C₉^{⊠k} has proper "parts", i.e. zeros in the optimal face of TH(C̄₉^{*k}).
  - Before the compute ban, a probe indicated [NUMERICAL] that C₉² has **no** proper parts.
- **Red team.**
  - Γ's Γ-2 kill is correct in both requested steps. Its scope excludes exact per-line integer realizability; the same
    ghost should cover the convexified version (sketch in §4).
  - Δ's DV/Sion step is sound, and their Leibniz criterion's converse can be proved. But J failing Leibniz does not by
    itself open the BD door.

## 2. Audit — verdict per item

### R7 — PASS [PROVED; VERIFIED]

Every step was re-derived.

1. **Parts.** Write ⊔_{parts→T} for the parts sent to a target T.
   - Distinct parts landing in one target come from different source components, so the cohomomorphism maps their
     disjoint union into T. Hence Σ_{parts→T} ϑ(S) ≤ ϑ(T).
   - Subadditivity under vertex partition gives ϑ(M) ≤ Σ_{parts of M} ϑ(S).
   - Tightness forces equality in both. VT plus ϑ(H)ϑ(H̄) ≥ |V(H)| then gives ϑ(S) = |S|ϑ(M)/|V(M)|.
2. **Conjugate identity.** The coefficients are rational, so m | (yʲ − Pⱼ), and hence Σw_e(r₂/ϑ)^e = 1.
3. **Clique-cover budget.**
   - χ̄_f is a spectral point, and χ̄_f(S) ≥ |S|/(ω(A)2ᵏ).
   - χ̄_f(A⊠C₇ʲ) = |A|3.5ʲ/ω(A).
   - In shares this reads Σw_eλ^e ≤ 1, with λ = 3.5/ϑ.
4. **Farkas margins.**
   - For e ≥ 1: h ≥ (λ − 1) − α.
   - For e = −n: λ^{−n} − 1 ≥ −n ln λ (convexity) and (ϑ/r₂)ⁿ − 1 ≥ n(ϑ/r₂ − 1) (Bernoulli).
   - Numerics (60 digits): min h(e) = 0.02416 over 1 ≤ e ≤ 3000, and min h(−n)/n = 0.02810.
   - Analytic tails: 0.004958 for e ≥ 1, and 0.026693·n for e = −n.
   - The window of valid α is (0.03336, 0.05496).
5. **Counting.** All of a_k's material lands in power-k targets, which absorb exactly b_k|A|7ᵏ. So a_k = b_k.

Independent HiGHS LP: the maximum off-diagonal share mass is 0 for |e| ≤ 8, 15, 30. Without χ̄_f it is 1. For C₅ the system
is feasible (off-diagonal mass 1). `om_audit_r7_r8.py`.

*Minor.* T6's "ϑ(part) = 0.745 < 1" is subsumed by the stronger floor ϑ(part) > 2 of §3.1.

### R8 — theorem PASS; scope list REPAIRED [PROVED]

**Steps 1–5 re-derived.**
- Step 1 uses VT only for sources. Targets are VT automatically in ℕ[𝒢₀].
- Step 3 needs σϑ > 0 for every monomial, which is guaranteed by the hypothesis on generators.
- Exactness along the curve uses d_{G⊠H} = d_G + d_H, i.e. multiplicativity of ϑ and of σ.
- Spot check: K̄₇ ≤ C₇⊠C̄₇ gives Q(f(τ)) = 0 to 10⁻⁴⁰ (`om_audit_r7_r8.py`, part D).

**Repair (a): the scope bullet "any graph whose ϑ-field is linearly disjoint from ℚ(cos 2π/7)".**
- Linear disjointness has to hold for the **compositum** of all the other ϑ-fields in the family. Graph by graph is not
  enough.
- Counterexample to the per-graph wording. Cubic Dirichlet characters mod 63 form C₃×C₃ = ⟨χ₇, χ₉⟩. Let K₁ be the field
  of χ₇χ₉ (conductor 63) and K₂ = ℚ(cos 2π/9), the field of χ₉ and of ϑ(C₉).
  - Each meets ℚ(cos 2π/7) = field(χ₇) only in ℚ.
  - But ⟨χ₇χ₉, χ₉⟩ ∋ χ₇, so K₁K₂ ⊇ ℚ(cos 2π/7).
  - σ is then forced on K₁ once it is fixed on K₂ and on ℚ(ϑ₇), and positivity can fail.
- The formal hypothesis (one σ positive on all generators) is correct; only the bullet is wrong.

**Repair (b): perfect graphs.**
- Perfect graphs need not be VT, so R8's step 1 does not apply to them.
- They are covered by G0 instead: α = χ̄ gives G ≤ K̄_α (map each vertex to its clique of a minimum cover) and K̄_α ≤ G.
- The same holds for every graph with α = χ̄.

### R8′ and the odd-cycle classification — PASS [PROVED; VERIFIED]

**R8′** is R8 with d normalised at G. It needs only 0 < σϑ(G) < ϑ(G) and σ positive on 𝒢₀.

**Classification.**
- The conjugates of cos(π/n) are cos(kπ/n) for odd k coprime to n.
- f(c) = nc/(1+c) is increasing and has rational coefficients, so ϑ is primitive and its conjugates are f(cos kπ/n).
- Hence C_n is obstructed iff some odd k with 1 < k < n/2 is coprime to n.

**Clean proof of "silent iff n ∈ {3, 5, 9}".** Let p be the smallest odd prime with p ∤ n. Then n is divisible by
P = ∏_{odd q<p} q.
- p = 3: k = 3 works iff n > 6.
- p = 5: 3 | n, and k = 5 works iff n > 10. This leaves n ∈ {3, 9}.
- p = 7: 15 | n, so n ≥ 15 > 14.
- p ≥ 11: let q′ be the largest prime below p. By Bertrand p < 2q′, so 2p < 4q′ < 15q′ ≤ P ≤ n.
- With n = 5 (p = 3, but 3 > 5/2), the silent set is exactly {3, 5, 9}.

**Verification.**
- Exact sympy minimal polynomials for odd n ≤ 25: the positive conjugates below ϑ match the formula exactly.
- The formula over odd n ≤ 5001 gives {3, 5, 9}.

**Caveat (structural, not an error).** Silence is not stable under powers. ϑ(C₉)² has the positive conjugate
3.5768 < 19.010, so C₉⊠C₉ is *not* silent. Any "Θ = ϑ iff silent" principle therefore cannot hold for general VT graphs:
C₉ and C₉² are either both Θ = ϑ or both not. See also §3.2.

### BD — PASS, hedge removed [PROVED]

Steps (Vrana path, convexity, additivity, Leibniz, monotonicity on ϑ-tight pairs, D(C₇) via uniform P) were checked
against Stage 34-T2.1.

**New: D is always finite.**
- F₁(G,P) is a limit of n-th roots of F₁ evaluated on nonempty graphs. Since K₁ ≤ H gives F₁(H) ≥ 1, we get F₁(G,P) ≥ 1.
- Take P* optimal for ϑ(G,·). Then ln F_t(G) ≥ ln ϑ(G) + t(ln F₁(G,P*) − ln ϑ(G)), so D(G) ≥ −ϑ(G) ln ϑ(G).
- By convexity, D(G) ≤ ϑ(G)(ln F₁(G) − ln ϑ(G)) ≤ ϑ(G) ln(χ̄_f(G)/ϑ(G)).
- So D is a real-valued monotone ϑ-derivation on all graphs, and the Farkas corollary applies verbatim.

### R10 — REPAIRED [PROVED]

**Gap in (a).** Let S_Z be the maximal support of Z_G (the support of its relative interior).
- For v ∉ S_Z, every z ∈ Z_G has z_v = 0, so those terms vanish for s > 0.
- Hölder on S_Z gives the upper bound, and a fixed pair gives the lower bound. Hence
  lim_{s→0⁺} Φ_s(G) = max_{x∈F_G} Σ_{v∈S_Z} x_v.
- This equals ϑ(G) iff some x ∈ F_G has supp x ⊆ supp z for some z ∈ Z_G. That is exactly R9's admissibility, not
  R10's weakened form.
- Without it, Φ_s jumps at 0, and a non-tight relation with G on its right side can fail for every small s > 0. (Gadgets
  only on left sides are fine, because the Hölder upper bound is continuous.)
- In the same situation Danskin's derivative is −J = −∞.

**Repair.** Define admissible as in R9. This is automatic when F_G is a single point x*: then A_G^σ = {σx*}, and σx*_v ≠ 0
wherever x*_v ≠ 0.

**Scope repair.** "Every affine hull in play" must include the components G⊠M themselves. Their hulls can need a larger
field than the factors'. So the third door should read: "the affine-hull field of some *component* has no real embedding
extending ϑ₇ ↦ r₂".

**Checked and passing.**
- (c) The push-forward f_*F_a ⊆ F_b, via the pull-back of orthonormal representations. f_* commutes with σ. Superadditivity of x^{1−s}z^s.
- (d) Additivity on ⊔.
- (e)/R11 The row-sum lemma, using (1/ϑ(H))𝟙 ∈ TH(H̄). (U), (L), and the Galois-proportional case.
- (f) Danskin, under the repaired admissibility.
- The K̄₃₆₇ threshold: s ≤ 0.0190.

## 3. C₉ — theorems and structure

### 3.1 Part floors; §18 refuted [PROVED]

**Lemma Ω-1.**
- Setting: G is VT and ϑ(G)ᵏ ∉ ℚ for k ≥ 1. In a ϑ-tight relation in ℕ[G], let S be a part from G^{⊠k}, k ≥ 1.
- Then ϑ(S) = |S|(ϑ/|V|)ᵏ is irrational. So S is neither a clique nor perfect, and
  ϑ(S) > α(S) ≥ max(2, ⌈|S|/χ_f(G)ᵏ⌉).
- *Proof:* α ≤ ϑ, and ϑ = α for perfect graphs. α(H)χ_f(H) ≥ |V(H)|, and χ_f(S) ≤ χ_f(G)ᵏ by product colourings. ∎

**For C₉.**
- k = 1 parts are whole C₉'s, since proper induced subgraphs are linear forests.
- The minimal part sizes for k = 2…8 are 9, 18, 37, 75, 155, 320, 660. §18 used 5, 9, 19, 38, …
- §18's fill 6 + ϑ + 63ϑ³/9³ + 27ϑ⁴/9⁴ has a C₉⁴ part with ϑ = 1.4872 < 2. That part would have to be a 27-clique, but
  ω(C₉⁴) = 16. So the fill is impossible.
- Also: every part is ϑ-balanced, ϑ(S)ϑ(S̄) = |S|.

### 3.2 Parity curve [PROVED]

**Proposition Ω-2.**
- Setting: G is VT, and σ is a real embedding with σϑ(G) < 0 and |σϑ(G)| < ϑ(G).
- Consider any finite set of relations in ℕ[G] in which every *ϑ-tight* relation has only even offsets k − j.
- Such a set cannot certify Θ(G) ≥ ϑ(G).
- *Proof:* per target, Σw_e(σϑ/ϑ)^e = 1 and all e are even, so Σw_e|σϑ/ϑ|^e = 1. R8 steps 2 and 4 then apply verbatim to
  f_s(G) = ϑ^{1−s}|σϑ|^s. Non-tight relations are handled by continuity. ∎

**For C₉ (|σϑ| = 1.8912).** From the two conjugate identities, using the signs of ρ̂ᵢ^e − 1:
- every nontrivial C₉ target needs an even offset e ≥ 2 (from ρ̂₁ = −6.759);
- and an even offset e ≤ −2 (from ρ̂₂ = −0.4338);
- and some tight relation needs an odd-offset part.

Consequences:
- Targets C₉¹ admit only trivial fills. This also follows from the Farkas combination h = (λ^e − 1) − 0.01(ρ̂₂^e − 1) > 0
  on e ≥ −1.
- C₅ has a valid even-only certificate (K̄₅ ≤ C₅²) because ϑ(C₅)² is rational. For C₉ this is impossible.

### 3.3 No C₉² target can be filled [PROVED reduction + exact exhaustive enumeration; run before the ban]

**The bound on source powers.**
- Σw_eλ^e ≤ 1 and Σw = 1 give Σw_e(λ^e − λ^{−j}) ≤ 1 − λ^{−j}.
- An active power k ≥ 2 has share > 2/ϑʲ.
- So λ^e < λ^{−j} + (ϑʲ/2)(1 − λ^{−j}). For j = 2 this gives k ≤ 15.

**The search.**
- k = 0 and an even k ≥ 4 are forced by §3.2.
- Each budget-feasible active set (119 of them) was solved by exact integer Cramer over the lattice, with semigroup
  decomposability of the aggregates. The result is 0 fills (`om_c9_exhaust_j2.py`).
- Calibration: the old floors give 8 fills, including §18's. A separate CP-SAT model built on Gauss's lemma (t = ϑ/9 is a
  root of the primitive polynomial 3t³ + 9t² − 3t − 1) finds the same minimum, total 89.

**Conclusion.** Nontrivial targets have j ≥ 3.

An arithmetic-level fill of C₉³ is 14 singletons, 12 whole C₉'s, 41 vertices from C₉², 81 from C₉⁴ and 93 from C₉⁵. The
ϑ check: 14 + 12ϑ + 41ϑ²/81 + 81ϑ⁴/9⁴ + 93ϑ⁵/9⁵ = ϑ³. Its 41-vertex C₉² part is excluded by §3.5.

### 3.4 Spectral-point budgets cannot obstruct C₉ [PROVED]

- For any spectral point φ, φ(S)φ(S̄) ≥ |S|, since the diagonal is independent in S⊠S̄. Also φ(complement of the k-th
  power) ≤ φ(C̄₉)ᵏ.
- So φ(S) ≥ |S|/φ(C̄₉)ᵏ, and the per-target budget becomes Σw_e q^e ≤ (φ(C₉)φ(C̄₉)/9)ʲ, with q = 9/(ϑφ(C̄₉)).
- This has q ≤ 1, and a right-hand side ≥ 1, unless φ(C̄₉) < ϑ(C̄₉), which would be a Branch-B point for C̄₉. So it never
  penalises compressions.
- Only χ̄_f has the stronger clique bound χ̄_f(S) ≥ |S|/ω. Its rate λ₉ = 1.032 is LP-feasible (§17).
- H_f^F equals χ̄_f on C₉ (Thm A21.1) and on C̄₉ (Thm 34-T2.2).

Hence any obstruction to C₉ compressions must be geometric.

### 3.5 Where the geometry sits

**Lemma Ω-4 [PROVED].**
- Setting: M is VT, F_M and F_{M̄} are the optimal faces of TH(M) and TH(M̄), and L_M is the direction space of F_M.
- Then ⟨x, y⟩ = 1 for all x ∈ F_{M̄}, y ∈ F_M. Hence x ⊥ L_M.
- Proper parts of M exist iff some x ∈ F_{M̄} has a zero coordinate.
- *Proof:*
  - The antiblocker gives ⟨x, y⟩ ≤ 1.
  - The uniform y lies in relint F_M, because averaging a relative-interior point over Aut(M) gives a constant vector.
    At that point ⟨x, y⟩ = ϑ(M̄)ϑ(M)/|V| = 1.
  - A linear function that attains its maximum at a relative-interior point is constant on the set.
  - Parts are exactly the supersets of supports of points of F_{M̄}. ∎
- Corollary: if aff F_M is the whole hyperplane, M has no proper parts.

**[NUMERICAL, measured before the ban; not to be extended] C₉² has no proper parts.**
- On the δ-optimal complement face, min x₀ = uniform − 0.46√δ for δ = 10⁻⁴, 10⁻⁵ and 10⁻⁶. This is the clean √δ scaling
  of a single point. So F(C̄₉^{*2}) = {uniform}, and C₉² material moves only as whole copies.
- The G-side face of C₉² is *not* full. Only the classes (1,4) and (2,4) opened among the 12 tested; (3,4) and (4,4) are
  untested. So Ω-4 cannot be tensored up to all powers.

**Structural principle (reasoning).** A finite ℕ[C₉] certificate exists only if some C₉^{⊠k} with k ≥ 4 has a proper part,
i.e. a boundary point of its complement face. Such a part must be ϑ-balanced and non-perfect, and must satisfy Ω-1's floor.

- The decisive object is the complement face F(C̄₉^{*k}). By Ω-4 it is cut out by orthogonality to the G-side face
  directions.
- The G-side directions seen are carried by Fourier classes containing C₉'s λ_min frequency 4.
- If the G-side face's affine hull covered every Fourier class for some k₀, all powers that are multiples of k₀ would have
  no proper parts. This follows by the tensor-span argument: the affine hull of F^{⊗m} is the full hyperplane when F's is.
- That would leave only the other residues of k as possible compression sources. This is an open structural question, not
  a computation request.

## 4. Red team

### Seat Γ

**Γ-1 (a)–(d): correct.**
- Galois orbits are punctured lines.
- Orbit data is the DFT of N_ξ.
- Integer data gives an all-or-none zero pattern and norm ∈ ℤ_{≥1}.
- Mixed-product certificates enter only linearly.

**Γ-1′: correct, and holds for every odd n, not only primes.** The C_n umbrella is single-harmonic at (n−1)/2 with ratio
1/(2cos π/n), which is the ℤ_n single-harmonic maximum. So the local defect is not Galois-specific: C₅'s and C₉'s ghosts
fail it identically.

**Γ-2 (i): convolution and relabelling, correct.**
- π_ξ(⊗g) = ∗_b π_{ξ^b}g.
- π_{cη}g = π_ηg∘μ_{c⁻¹}, so P_t(cη) = P_{ct}(η).
- A zero block contributes δ₀, the identity for convolution.
- The minimum is preserved because (φ∗ψ)/mean ≥ min φ/mean.
- Independent check without the convolution argument: a direct phase search finds a positive witness on all 8 lines of
  ℤ₇² and all 400 lines of ℤ₇⁴, with worst min 0.2065. The ghost itself checks: f(0) = 1, f = 0 on edges to 3·10⁻¹⁶, and
  Σf = ϑ².

**Γ-2 (ii): the ε-floor, correct.**
- Here P′ = λP + (1−λ), 1−λ = ε/s and s ≥ ϑ^{2j}/2. So ε = 2ϑ^{−2j} ≥ 1/s, and Π_tP′_t ≥ (ε/s)³ ≥ s^{−6}.
- Realizability: |√P′ − √P| ≤ √(P′−P) ≤ √(ε/s), since P_t ≤ 1. So the witness moves by ≤ 12ϑ^{−2j}.
- Independent numbers at j = 2: min_ℓ ΠP′·s⁶ = 7.6 and min witness 0.224.

**Scope point.**
- The no-go uses integrality only as "norm ≥ 1 plus a consistent zero pattern".
- *Exact* per-line integer realizability is stronger and not covered as stated: P(ℓ) ∈ R_s := {power spectra of N ∈ ℤ≥0⁷
  with ΣN = s}, s ∈ ℤ.
- Suggested extension to conv(R_s):
  - Choose ε ∈ [ϑ^{−2j}, 2ϑ^{−2j}] so that s is an integer.
  - Witnesses have margin ≥ 0.2, so rounding sφ/7 gives integer N with spectra within O(1/s).
  - The map N ↦ triple is locally submersive at interior points. So conv(R_s) contains the ghost triple for large s.
- I recommend stating either the extension or the scope limit.

### Seat Δ

**DV/Sion: sound.**
- u ln(u/z) = sup_φ[uφ − z e^{φ−1}] holds for finite φ, including at z = 0. There the value is +∞ if u > 0, and 0 if
  u = 0; no φ = −∞ is needed.
- L is linear in (x, z) and concave in φ.
- Sion needs compactness only on the (x, z) side. F_G is compact, and Z_G is compact since z ≥ 0 and Σz = σϑ > 0.
- J = +∞ when Z_G = ∅, consistently on both sides.

**x-side reduction: correct.** For additive φ the minimum over F_{G⊠H} depends only on the marginals, which the row-sum
lemma places in the scaled factor faces. Product points attain the separate minima.

**Criterion "Leibniz iff ρ_G⊗ρ_H ⊥ σ(L_{G⊠H})" for single-point faces: both directions hold.**
- (⇐) Use DV with φ = ln ρ_G ⊕ ln ρ_H + 1, and note ⟨ρ⊗ρ′, z⟩ is constant on the conjugate affine hull.
- (⇒) The contrapositive is a primal perturbation of z₀ = σx*⊗σx′* along a direction d with ⟨ρ⊗ρ′, d⟩ ≠ 0. This is
  legitimate because z₀ is relatively interior: every x ∈ F_{G⊠H} has supp x ⊆ supp x*×supp x′* by the row-sum lemma, and
  the corresponding zero equations are rational, so they transfer to A^σ.

**Caveat (logic).** Strict sub-Leibniz of J shows only that *this* derivation fails on G⊠H. The BD door needs *every*
monotone ϑ-derivation to be forced to D(C₇) ≥ 0. A J-failure alone neither opens the door nor yields a certificate.

## 5. Kill list

| Item | Status | Precise failed assumption |
|---|---|---|
| §18 "smallest integral fill" (target C₉², 27-vertex C₉⁴ piece) | KILLED | Floor ϑ(part) ≥ ϑ̄^k is too weak; the truth is ϑ(part) > α(part) ≥ 2 (Ω-1) |
| §18 "minimal ϑ-core of C̄₉ has ≥ 4 vertices" | CORRECTED | It is exactly 9 (proper subsets are perfect) |
| Any C₉² target fill | KILLED (exhaustive) | Needs a part below the Ω-1 floor or a budget overrun |
| C₉ obstruction via other spectral points (H_f, O_p-type budgets) | KILLED (Ω §3.4) | Rate q_φ ≤ 1 unless φ(C̄₉) < ϑ(C̄₉) |
| R10 under weakened admissibility | REPAIRED | Continuity at s = 0 needs a support-compatible pair |
| R8 per-graph linear disjointness | REPAIRED | Needs joint disjointness of the compositum (conductor-63 example) |
| "Galois-silent ⇒ finite certificate possible" for general VT graphs | KILLED as a principle | Silence is not power-stable (C₉ vs C₉²) |

## 6. History log

Queries run with `scripts/archive_search.py`:
- "independent audit Galois obstruction R7 R8"
- "Vrana probabilistic refinement spectral path derivative"
- "C9 Galois silent compression"
- "theta part clique alpha floor irrational"
- "fractional Haemers odd cycle C9"
- "Galois affinity admissible support"
- "monotone derivation Fritz Vergleichsstellensatz"

Relevant hits:
- Vrana Thm 1.1 (r3_literature §1a). Stage 34-T2.1, whose proof of the interpolation I read and which BD uses.
- A21.1, H_f = (2m+1)/2 on odd cycles, used in §3.4.
- The "C9" hits are unrelated stage-25/26 theorem labels.
- No prior α-floor argument and no prior parity argument.

## 7. Files

All under `research/06_socratic_steps/socratic_step19_blackboard/round7_c9audit/`:
- `om_audit_r7_r8.py` and `.out`: R7 margins and LP, ϑ by SDP, minimal polynomials, odd-cycle classification, R8 identity, C₉² conjugate.
- `om_c9_fills.py` and `.out`: support ≤ 5 fill search, old vs new floors.
- `om_c9_cpsat.py` and `.out`: exact CP-SAT model via Gauss's lemma. j = 1 both modes INFEASIBLE; j = 2 old floors OPTIMAL 89. The j = 2 new-floor run hit the time limit.
- `om_c9_exhaust_j2.py` and `.out`: the rigorous exhaustive j = 2 test.
- `om_redteam_probe.py`, `om_redteam_probe_P1.out`, `om_redteam_probe_P2.out`: Γ-2 ghost and line witnesses; C₉² sparse face points.
- `om_c9_face_probe.py` and `.out`: min x₀ scaling on the C₉² complement face.
- `om_c9_gface_span.py` and `.out`: G-side face classes of C₉², 12 of 14 classes.

The report is `blackboard/round7_c9audit.md`. The scratch directory is empty. No commits.

## 8. Compute log

All runs were before the user's ban. Wall times; ≤ 4 cores (the P2 run briefly averaged about 4.3 cores before I pinned with
taskset).

| Run | Purpose | Time |
|---|---|---|
| om_audit_r7_r8 | R7 margins and LP; R8′ classification | 1.6 s |
| om_c9_fills v1 | Fill search; too slow, no output | 120 s (timeout) |
| om_c9_fills v2, v3 | Fill search (v2 had an rhs-scaling bug) | 0.9 s + 0.95 s |
| om_c9_cpsat | Exact model; j = 2 new-floor solve did not finish | 115 s (timeout) |
| om_c9_exhaust_j2 | Exhaustive j = 2 | 45 s |
| om_redteam_probe P1 (+ crashed P2) | Γ-2 witnesses | 21 s |
| om_redteam_probe P2 | C₉² sparse face points | 70 s |
| om_c9_face_probe | √δ scaling | 29 s |
| om_c9_gface_span | G-side classes | 115 s (timeout) |

Total about 8.7 minutes. One compute request was posted and then withdrawn.
