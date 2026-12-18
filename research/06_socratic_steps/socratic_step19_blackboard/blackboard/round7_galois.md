# Round 7 — Seat Γ report: a Galois mechanism for Branch B (Θ(C₇) < ϑ(C₇))

Seat Γ, 2026-12-15. Working directory: `research/06_socratic_steps/socratic_step19_blackboard/round7_galois/`.

Status tags: [PROVED], [VERIFIED] (exact arithmetic or two independent methods), [NUMERICAL], [HEURISTIC],
[KILLED], [CONJECTURE].

The corridor is unchanged: 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Nothing here is a new bound on Θ(C₇).

---

## 1. Plain-language summary

**The task.** Find a mechanism, neither PSD nor an algebraic identity, that could prove the Galois-shaped code
bound α(C₇^{⊠k}) ≤ ϑᵏ(r₂/ϑ)^{ck}, where r₂ = 1.2741. Or prove that a stated broad class of mechanisms cannot.

**Result: a no-go theorem for the whole "Galois-orbit" class.**

1. **What the Galois group actually sees (Γ-1).**
   - The Galois group of ℚ(ζ₇) acts on a code's Fourier data by rescaling frequencies, ξ ↦ mξ. So a Galois orbit
     of frequencies is exactly a line through the origin.
   - The Fourier data on that line is exactly the Fourier transform of a 1-D shadow of the code: how many
     codewords lie on each of the 7 parallel hyperplanes ⟨s,ξ⟩ = x.
   - The brief's two leads are the same object:
     - "Galois twist" of the Fourier data = "multiply the code by m" = "read it in the conjugate graph Γ_m".
   - Certificates of the conjugate graphs evaluated on a code are linear in its pair statistics. They therefore
     add nothing to Delsarte's LP, which is already exactly ϑᵏ.
   - The genuinely non-linear Galois content is per-line:
     - each 1-D shadow is a nonnegative (integer) function;
     - its Fourier zeros are Galois-invariant;
     - its Galois norm is ≥ 1.
2. **That per-line content is not enough (Γ-2).**
   - I found an exact "ghost" on C₇⊠C₇:
     - it achieves ϑ(C₇)² in Delsarte's LP;
     - every one of its 8 one-dimensional shadows is the power spectrum of a strictly positive function on ℤ₇.
   - Its tensor powers, with a tiny floor added, pass every per-line test simultaneously in every even power. The
     tests are nonnegativity, complete positivity, Galois zero-pattern and Galois norm ≥ 1. The value stays
     ≥ ϑ^{2j} − 2.
   - So no mechanism of the form "Delsarte + constraints that look at one Galois orbit at a time" can prove any
     exponential gap below ϑ. That includes the Galois-shaped one.
   - Verified in exact arithmetic over ℚ(cos 2π/7) by a standalone script.
   - The known product ghost X_Lov^{⊗k} does **not** do this: it fails exactly on the k coordinate lines. The
     ratio identity f̂₁(3)/ϑ = 1/(2cos π/7) makes it miss by q against q². That is why a new ghost was needed.
3. **The interpolation lead (Γ-3).**
   - The three conjugates ϑ, r₂, r₁ are the values of the three "vertex" test functions of the one-letter
     Delsarte program.
   - F_cᵏ is the value of a *mixed* product of them, with fraction c of the letters on the r₂-branch.
   - Averaging over which letters are mixed gives harmonic (not log-linear) interpolation, which claims even
     more.
   - All of these are indefinite certificates. Validity is equivalent to a spectral "parity balance" of codes,
     and Γ-2 shows that per-orbit data cannot supply it.
4. **What survives.**
   - A Galois-shaped bound, if true, must come from joint information across many Galois orbits.
     - Equivalently: 3-point and higher statistics, i.e. shadows onto planes and higher-dimensional quotients.
     - The r-point Galois data is exactly the (r−1)-dimensional shadow data.
   - Prior art (B7) says every fixed dimension is absorbed by Lovász-type ghosts and the break needs dimension
     proportional to k.
   - So in any proof the Galois shape would be an output, not an input. No local "Galois mechanism" can carry it.

Calibration:
- C₅: the relaxation equals 5 on C₅² and 25 on C₅⁴, so there is no over-kill (G1).
- C₉: it equals ϑ(C₉)² on C₉², so it says nothing new.
- C₇¹: it equals exactly α(C₇) = 3. This is a one-letter effect that disappears at C₇².
- G₂₇: outside the class (it is not an abelian Cayley graph). The no-go claims nothing there, as a positive
  control requires.

---

## 2. Theorems

Notation:
- ζ = e^{2πi/7}; for S ⊂ ℤ₇ᵏ, Ŝ(ξ) = Σ_{s∈S} ζ^{⟨s,ξ⟩}.
- f = 1_S∗1_{−S}/|S|, so f(0) = 1 and Σf = |S|; p(ξ) := f̂(ξ) = |Ŝ(ξ)|²/|S|, so p(0) = |S|.
- E_k = {0,±1}ᵏ∖{0} (strong-product edge differences).
- The Delsarte–Schrijver program is: p ≥ 0, f(0) = 1, f|_{E_k} = 0, f ≥ 0, maximize p(0). Its value on C₇^{⊠k} is
  ϑᵏ.
- q := 1/(2cos(π/7)) = 0.5549581321, ϑ = 7/(1+2q), r₂ = 1.2741.
- The line through ξ is ℓ = ℤ₇ξ. Its triple is P_t(ℓ) := p(tξ)/p(0), t = 1,2,3, where t and −t give the same value.
- R₇ := conv{(|φ̂(1)|², |φ̂(2)|², |φ̂(3)|²) : φ a probability vector on ℤ₇}.

### Theorem Γ-1 (Galois orbits are lines; distance-class mixing is linear) [PROVED]

(a) For m ∈ ℤ₇*, σ_m: ζ ↦ ζ^m satisfies σ_m(Ŝ(ξ)) = Ŝ(mξ) = (mS)^(ξ).
- So the Galois orbit of ξ is the punctured line ℤ₇*ξ.
- Galois conjugation of a code's Fourier data is the same as replacing S by its multiplier image mS. That image
  is an independent set of Γ_{m}^{⊠k}, where Γ_a = Cay(ℤ₇,{±a}) ≅ C₇.

(b) The orbit data (Ŝ(tξ))_{t∈ℤ₇} is the discrete Fourier transform of the 1-D shadow
N_ξ(x) := #{s∈S : ⟨s,ξ⟩ = x}.
- In particular, P(ℓ) = (|N̂_ξ(t)|²/|S|²)_{t=1,2,3}. This is the normalized power spectrum of a nonnegative
  integer function with total |S|, so P(ℓ) ∈ R₇.
- The projected autocorrelation π_ξf(x) := Σ_{⟨d,ξ⟩=x} f(d) equals N_ξ∗Ñ_ξ/|S|. It is completely positive as
  a circulant on ℤ₇.

(c) **Integrality on a line.** If N is integer-valued, then N̂(1) = 0 ⇔ N̂(2) = 0 ⇔ N̂(3) = 0 (Galois zero-pattern).
Otherwise Π_{t=1}^{3}|N̂(t)|² = Norm_{ℚ(ζ)/ℚ}(N̂(1)) ∈ ℤ_{≥1}, i.e. Π_t P_t(ℓ) ≥ |S|^{−6}.

(d) **Mixed-product certificates are linear.**
- Take any test function h on ℤ₇ᵏ, for example a Lovász/Hoffman certificate of a mixed product
  Γ_{a₁}⊠…⊠Γ_{a_k}, or its Galois conjugate.
- It enters a bound on S only through the Parseval identity |S|·Σ_d h(d)f(d) = 7^{−k}Σ_ξ ĥ(ξ)|Ŝ(ξ)|². Both sides
  are linear in f.
- Every inequality obtained this way is therefore valid on the Delsarte–Schrijver feasible set or not valid at
  all. Its best value is ≥ ϑᵏ, attained by X_Lov^{⊗k}.

(e) **r-point data.** Galois acts on r-point spectra Ŝ(ξ₁)⋯Ŝ(ξ_{r−1})·conj Ŝ(Σξᵢ) by simultaneous scaling. These
are Fourier coefficients of the shadow of 1_S onto the quotient ℤ₇ᵏ → ℤ₇^{dim U}, where U = span(ξᵢ). So r-point
Galois data is (r−1)-dimensional shadow data.

*Proof.*
- (a) Apply σ_m termwise; ζ^{m⟨s,ξ⟩} = ζ^{⟨ms,ξ⟩}. The map x ↦ mx sends Cay(ℤ₇,{±1}) to Cay(ℤ₇,{±m})
  coordinatewise.
- (b) Ŝ(tξ) = Σ_x N_ξ(x)ζ^{tx}. Also
  π_ξf(x) = |S|^{−1}#{(s,s′) : ⟨s−s′,ξ⟩ = x} = (N_ξ∗Ñ_ξ)(x)/|S|. Mixtures of codes keep P(ℓ) in R₇, because R₇
  is convex and the weights are |S_j|.
- (c) 1, ζ, …, ζ⁶ satisfy only the relation Σζ^x = 0. So N̂(1) = 0 forces N constant, hence N̂(t) = 0 for all
  t ≠ 0. The norm of a nonzero algebraic integer is a nonzero rational integer, and here it equals
  Π_{m∈ℤ₇*}N̂(m) = Π_{t=1}^{3}|N̂(t)|² > 0.
- (d) Standard Delsarte duality: a linear functional of f is bounded on codes only through its bound on the
  feasible cone, and X_Lov^{⊗k} is feasible with value ϑᵏ (Family 1 ghost; `Thm D21-1`).
- (e) The same computation as (b), with U in place of ℤ₇ξ. ∎

### Lemma Γ-1′ (the product ghost fails exactly on coordinate lines) [PROVED; VERIFIED exact]

Let n be an odd prime and f₁ the one-letter ϑ-function of C_n. Then f̂₁ is supported on {0, ±(n−1)/2} and
f̂₁(±(n−1)/2)/ϑ(C_n) = 1/(2cos(π/n)) =: q_n. This is exactly the largest single-harmonic ratio |φ̂(t)|/φ̂(0)
allowed for a nonnegative φ on ℤ_n.

Consequently, for X_Lov^{⊗k} = f₁^{⊗k} on ℤ_nᵏ:
- every "mixed" line has a zero triple;
- every "pure" line of weight w has exactly one nonzero entry, equal to q_n^w;
- and q_n^w is realizable by a nonnegative function iff q_n^w ≤ q_n², i.e. iff w ≥ 2.

So f₁^{⊗k} violates the line condition exactly on the k coordinate lines, and the weight-2 lines are exactly tight.
Here a line is "mixed" if its nonzero coordinates lie in different classes ±a, and "pure" if they all lie in one.

*Proof.*
- **Support and ratio.** Delsarte for C_n puts all spectral mass on the most negative cosine. With f₁(0) = 1,
  ϑ + 2f̂₁(t*) = n, and ϑ = n cos(π/n)/(1+cos(π/n)), we get f̂₁(t*)/ϑ = 1/(2cos(π/n)).
- **Single-harmonic maximum.** A nonnegative φ ∝ 1 + A cos(2πtx/n + θ) needs A·max_θ(−min_x cos) ≤ 1. For n odd
  and t a unit, the best phase gives min cos = −cos(π/n), so A/2 ≤ q_n.
- **Lines.** A pure line of class ±a contains exactly one multiple in the class ±(n−1)/2. A mixed line contains
  none. The product spectrum is a product of one-letter values. ∎

For n = 7: q = 0.5549581321 and q² = 0.3079785284. Calibration: C₅ has the same structure, with q₅ = 0.618 equal
to the golden-ratio conjugate.

### Theorem Γ-2 (Galois-orbit ghost; no-go for per-orbit mechanisms) [PROVED; VERIFIED exact]

**(i) Base ghost on C₇⊠C₇.** Define p on ℤ₇² by:

| Frequencies | p / ϑ² |
|---|---|
| (0,0) | 1 |
| A = {(0,±3),(±3,0)} | 2q−1 = 0.10991626 |
| B = {(±1,±3),(±3,±1)} | q²−q+½ = 0.25302040 |
| C = {(±2,±3),(±3,±2)} | q−½ = 0.05495813 |
| D = {(±3,±3)} | q²(1−q) = 0.13706334 |
| all others | 0 |

Then:
- p ≥ 0, f(0) = 1, f = 0 on E₂, and f ≥ 0, with f = 0 exactly at (0,±3),(±3,0) and f ≥ 0.13999 elsewhere off
  E₂. So p(0) = ϑ(C₇)²: p is a point of the 2-D optimal face F_Lov(C₇²).
- The 8 line triples are:
  - (0,0,2q−1) on the two coordinate lines;
  - (0,0,q²(1−q)) on lines (1,1) and (1,6);
  - (0, q−½, q²−q+½) on lines (1,2) and (1,5);
  - its Galois cyclic shift (q²−q+½, 0, q−½) on lines (1,3) and (1,4).
- Each triple is the power spectrum of a single strictly positive real function on ℤ₇ with mean 1:
  - 1 + 0.663072·cos(2π·3x/7), min 0.4026;
  - 1 + 0.740441·cos(2π·3x/7), min 0.3329;
  - a two-harmonic witness 1 + 2√(q−½)cos(4πx/7+α) + 2√(q²−q+½)cos(6πx/7+β), with α = 2π·13/360 and
    β = 2π·296/360, min 0.2022;
  - its Galois image, min 0.2002.

**(ii) All even powers.**
- For j ≥ 1, g^{⊗j} (on ℤ₇^{2j}, blocks of two letters) is Delsarte–Schrijver feasible with value ϑ^{2j}.
- Every line triple of g^{⊗j} is the power spectrum of a strictly positive real function on ℤ₇ with mean 1 and
  min ≥ 0.200.

**(iii) Galois-integral floor.**
- For j ≥ 2, let ε = 2ϑ^{−2j} and p_j := (1−ε)·(spectrum of g^{⊗j}) + ε·𝟙. Here 𝟙 is the spectrum of δ₀, which is
  feasible with value 1.
- Then p_j is Delsarte–Schrijver feasible with s := p_j(0) ≥ ϑ^{2j} − 2. Every line triple has all three entries
  > 0 (Galois-consistent zero pattern), satisfies Π_t P_t ≥ s^{−6} (Galois norm ≥ 1 at scale s), and is the power
  spectrum of a strictly positive real function on ℤ₇.

**(iv) No-go.**
- Call a mechanism *per-orbit* if it consists of:
  - the Delsarte–Schrijver constraints;
  - for every line ℓ, a constraint P(ℓ) ∈ L_s, where L_s contains every triple that is:
    - the power spectrum of a strictly positive real function on ℤ₇, and
    - entrywise positive with Π_t P_t ≥ s^{−6}.
- Every such mechanism has value ≥ ϑ^{2j} − 2 on C₇^{⊠2j}. The bound is per-orbit because each constraint involves
  only the Fourier data on one Galois orbit.
- In particular, none proves α(C₇^{⊠k}) ≤ ϑᵏe^{−ck} for any c > 0. Its limiting per-letter value is exactly ϑ.
- The convexified version (each π_ξf completely positive; the "Radon-CP Delsarte" relaxation ϑ_R) is included.

*Proof.*

(i) Exact computation in ℚ(cos 2π/7) (`round7_galois/v_ghost_exact.py`).
- Write c₁ = cos 2π/7 with minimal polynomial 8x³+4x²−4x−1. Then cos(π/7) = −(4c₁³−3c₁), q = 1/(2cos π/7) and
  ϑ = 7/(1+2q).
- f(d) = 49^{−1}Σ_ξ p(ξ)cos(2π⟨d,ξ⟩/7) is computed as an exact field element. It checks f(0) = 1, f|_{E₂} ≡ 0
  (8 exact zeros), 4 further exact zeros, and positivity of the remaining 36 values (60 digits). It also checks
  Σf = ϑ².
- **Line triples.** The triples are read off exactly. Positivity of the witnesses is evaluated at 60 digits.
  - The amplitudes are exactly 2√P_t, so each witness's spectrum equals the triple exactly.
  - The phases are free, and positivity holds with margin ≥ 0.2.
- The single-harmonic cases need P < q². This is checked exactly: 2q−1 < q² ⇔ (q−1)² > 0, and q²(1−q) < q².

(ii) **Delsarte–Schrijver feasibility is ⊗-closed.**
- p ≥ 0 is closed under products.
- f = ⊗f_b has f(0) = 1 and f ≥ 0.
- f vanishes on E_{2j}: d ∈ E_{2j} has every block in E₂ ∪ {0}, not all 0, and some block factor vanishes.
- **Lines.** For ξ = (ξ¹,…,ξ^j), π_ξ(⊗g) = ∗_b π_{ξ^b}g (convolution on ℤ₇).
  - The spectrum is the entrywise product of block spectra: P_t(ℓ) = Π_b P^{(b)}_t.
  - If ξ^b = cη^b with η^b a normalized line representative, then P^{(b)}_t = P_{ct}(ℤ₇η^b), and the witness is
    N_{η^b}∘μ_{c^{−1}}, still positive. A zero block contributes δ₀.
  - The convolution of mean-1 witnesses φ_b is a witness for the product. Its minimum is ≥ the minimum of any one
    nonconstant factor, because (φ∗ψ)(x) ≥ min φ · Σψ. So min ≥ 0.200.

(iii) **The floor.**
- Feasibility is convexity of the Delsarte–Schrijver cone, and s = (1−ε)ϑ^{2j} + ε ≥ ϑ^{2j} − 2.
- **Line triples.** P′ = λP + (1−λ)(1,1,1) with 1−λ = ε/s. So every entry is ≥ ε/s > 0, and
  Π_t P′_t ≥ (ε/s)³ ≥ s^{−6}, because ε ≥ 1/s. Indeed s ≥ ϑ^{2j}/2 when ε ≤ ½, which holds for j ≥ 1.
- **Realizability.** Keep the witness's phases (choose phase 0 for a newly nonzero harmonic) and change the
  amplitudes from √P_t to √P′_t.
  - Since 0 ≤ P′_t − P_t ≤ 1−λ, each amplitude moves by ≤ √(1−λ).
  - So the witness moves pointwise by ≤ 6√(1−λ) ≤ 6√(4ϑ^{−4j}) = 12ϑ^{−2j} ≤ 12/ϑ⁴ = 0.099 < 0.200 for j ≥ 2.
  - It stays strictly positive.

(iv) p_j is feasible for every per-orbit mechanism. Then
liminf_k (value)^{1/k} ≥ lim_j (ϑ^{2j}−2)^{1/(2j)} = ϑ. ∎

**Remarks.**
- The convex relaxation ϑ_R is ⊗-supermultiplicative, by the convolution closure of completely positive (CP)
  circulants.
- Its one-letter value is exactly α(C₇) = 3:
  - a CP circulant with zeros at ±1 is a mixture of N∗Ñ with N supported on an independent set of C₇;
  - then Σg ≤ 3g(0) by Cauchy–Schwarz.
- So the line condition is very strong at one letter and worthless from two letters on.
- **Not covered:** per-line *exact integer realizability* (|N̂_ξ(t)|² equal to specific values in the lattice
  ℤ[ζ₇]⁺/|S|). This is a Diophantine exactness condition, not an inequality. Jointly over all lines it is Radon
  inversion, i.e. the code itself.
  - I expect a density argument to dispose of the per-line version, since the Delsarte feasible set has ~7ᵏ/2
    free coordinates against ~3ᵏ equalities and each frequency lies on exactly one line.
  - This is not proved [HEURISTIC].

### Theorem Γ-3 (the interpolation lead: mixed critical points and an exact identity) [PROVED]

Take the one-letter test functions h_β = δ₀ + β(δ₁+δ₋₁) on ℤ₇. Then ĥ_β(t) = 1 + 2β cos(2πt/7), which is affine in β.

(a) ĥ_β vanishes on a whole Galois class t ∈ {±j} iff β = β_j := −1/(2cos(2πj/7)). The value 7/ĥ_{β_j}(0) is the
Hoffman ratio −7λ_j/(2−λ_j) at λ_j = 2cos(2πj/7). The three values are ϑ (j = 3, β₀ = 0.554958 = q), r₂ (j = 2,
β₂ = 2.24698) and r₁ = −11.59 (j = 1). These are the three conjugates, and σ₄(β₀) = β₂.

(b) For B ⊂ [k] with |B| = ck, set h_B := ⊗_{i∉B}h_{β₀} ⊗ ⊗_{i∈B}h_{β₂}. For every independent set S of
C₇^{⊠k}, there is the exact identity

  |S| = F_c(C₇)ᵏ · (1 + D_B(S)),  D_B(S) := −Σ_{ξ≠0} ĥ_B(ξ)|Ŝ(ξ)|² / (7ᵏ|S|),

where F_c = ϑ^{1−c}r₂^c. Here ĥ_B(ξ) < 0 exactly when an odd number of B-coordinates of ξ lie in {±3}. So the F_c
code bound is equivalent to a *spectral parity balance*: the mass of codes on odd-±3-parity frequencies over B is
compensated, up to e^{o(k)}, by the even-parity mass.

(c) If B is random with independent density c, then E_B h_B = h_{β̄}^{⊗k} with β̄ = (1−c)β₀ + cβ₂. Its "value"
7/ĥ_{β̄}(0) is the *harmonic* interpolation 1/v = (1−c)/ϑ + c/r₂. That is below F_c (harmonic ≤ geometric), so
it claims more.

(d) The Γ-2 ghost p_j satisfies every per-orbit constraint and has
1 + D_B = p_j(0)/F_cᵏ ≥ (ϑᵏ−2)/(ϑ^{(1−c)k}r₂^{ck}) = (ϑ/r₂)^{ck}(1 − 2ϑ^{−k}), which is exponentially large. Hence
no argument that controls D_B using only Delsarte + per-orbit data can exist.

The inertia version fails as well. M = (I + βA)^{⊗k}, with β ∈ (β₀,β₂) or β > β₂, gives
α ≤ (7ᵏ+3ᵏ)/2 or (7ᵏ+(−1)ᵏ)/2, both above 3.5ᵏ. This is consistent with B2.5.

*Proof.*
- (a) Direct: β_j makes the factor 1 + 2β cos(2πj/7) vanish, and 7/(1+2β_j) = −7λ_j/(2−λ_j). The values satisfy
  m(y) = y³+7y²−49y+49 (r7 §1).
- (b) h_B is supported on {0,±1}ᵏ, and S is independent, so Σ_{s,s′}h_B(s−s′) = |S|. Parseval gives
  7ᵏ|S| = ĥ_B(0)|S|² + Σ_{ξ≠0}ĥ_B(ξ)|Ŝ(ξ)|², with ĥ_B(0) = (7/ϑ)^{k−|B|}(7/r₂)^{|B|}. Rearrange. The sign
  statement holds because ĥ_{β₀} ≥ 0 everywhere, while ĥ_{β₂}(±3) < 0, ĥ_{β₂}(±2) = 0 and ĥ_{β₂}(±1) > 0.
- (c) Affinity of β ↦ h_β, plus independence across coordinates.
- (d) The same identity holds for any Delsarte-feasible f (normalized f(0) = 1). With p(0) ≥ ϑᵏ − 2,
  1 + D_B = p(0)/F_cᵏ ≥ (ϑ/r₂)^{ck}(1 − o(1)).
- **Inertia.** n₋ of ⊗(I+βA) counts ξ with an odd number of coordinates in the negative classes: {±3} (2 of 7
  values) or {±2,±3} (4 of 7). That gives n₋ = (7ᵏ−3ᵏ)/2 or (7ᵏ−(−1)ᵏ)/2, and α ≤ 7ᵏ − n₋. ∎

**Interpretation.** The meaningful interpolating quantity the brief asked for exists, and it is natural:
- F_cᵏ is the value of the mixed critical point of the Delsarte program that sits on the λ₂-branch in a fraction c
  of the letters.
- Its validity is *exactly* the parity-balance statement (b), and per-orbit data provably cannot decide it.

### Corollary Γ-4 (where a Galois-shaped bound would have to come from) [PROVED as stated; the rest CONJECTURE]

By Γ-1(e) and Γ-2:
- any proof of the F_c code bound (c > 0) must use constraints coupling at least two Galois orbits nontrivially;
- equivalently, constraints on shadows of dimension ≥ 2, i.e. 3-point or higher statistics;
- and those constraints must not be implied by per-orbit constraints.

**Conjecture Γ-C.** For every fixed r, Delsarte + CP on all r-dimensional shadows has per-letter value ϑ on C₇.
- Mechanism: a block ghost at block size r+1 or so. Shadows of codimension ≥ 1 inside a block lose all edge zeros,
  exactly as the m = 2 block did for r = 1.
- This matches B7 (fixed-r torus seal, breaking point r ≥ n/2).
- If true, a Galois-shaped bound needs shadows of dimension proportional to k. The Galois shape would then be an
  output of a global integrality argument, not a local Galois mechanism.

---

## 3. Kill list (each with the precise failed assumption)

| # | Candidate | Status | Failed assumption |
|---|---|---|---|
| K-Γ1 | Distance-class mixing via mixed products Γ_{a₁}⊠…⊠Γ_{a_k} and multiplier images (brief lead 1, naive form) | KILLED (Γ-1(d)) | That joint certificates across the conjugate graphs carry non-linear information. They enter only through Parseval identities linear in the autocorrelation, so the Delsarte LP (= ϑᵏ via X_Lov^{⊗k}) already contains them. |
| K-Γ2 | Galois-orbit integrality on Fourier data: zero-pattern invariance and norm ≥ 1 (brief lead 1, integrality form; cf. atlas 3d) | KILLED (Γ-2(iii)) | That integrality per orbit costs at exponential scale. A spectral floor ε = 2ϑ^{−2j} (additive cost 2) makes every orbit Galois-consistent with norm ≥ 1. It is Liouville-scale, as Stage 36 T1.4 found for norms. |
| K-Γ3 | "Radon-CP Delsarte" ϑ_R: complete positivity of every 1-D shadow (the non-PSD content of the orbit) | KILLED (Γ-2(i–ii)) | That the sealed ghost X_Lov^{⊗k} was the only obstacle. It fails only on coordinate lines (Lemma Γ-1′), and a different exact point of F_Lov(C₇²) passes all 8 lines. Its tensor powers pass all lines in every even power. |
| K-Γ4 | Log-linear / harmonic interpolation of the Hoffman ratios at λ_min and λ₂ as a bound (brief lead 2) | KILLED as a mechanism (Γ-3) | That the interpolating test function could be certified. It is indefinite on odd-±3-parity frequencies (B2.5 territory). Its validity is the parity-balance statement (b), which the Γ-2 ghost violates exponentially while passing all per-orbit tests. |
| K-Γ5 | Inertia (Cvetković) bound on Galois-twisted Lovász matrices (I+βA)^{⊗k} | KILLED | That signature counting could see the λ₂ branch. It gives ≥ (7ᵏ+3ᵏ)/2, the B2.5 floor ≥ 3.5ᵏ. |

---

## 4. Calibration

- **C₅ (Galois-silent, Θ = √5).**
  - Per-line relaxation values: C₅¹ = 2 (= α), C₅² = 5, C₅³ = 5^{3/2} = 11.1803, C₅⁴ = 25.
  - Inner and outer approximations of R₅ agree to 10 digits at m ≥ 2.
  - No over-kill. G1 is passed, including the keyed-flat C₅⁴ size 25 from `calibration_suite.py`.
- **C₉ (Galois-silent, odd-cycle control).**
  - C₉¹ gives 4 (= α), and C₉² gives 19.0103811581 = ϑ(C₉)².
  - The mechanism says nothing new on C₉, as required.
  - Lines were taken over elements of order 9; elements of order 3 lie on those lines. This respects Ω's
    observation that C₉⊠C₉ is not Galois-silent.
- **C₇.** C₇¹ gives 3 (= α, exact argument in the Γ-2 remarks); C₇² and C₇³ give ϑ² and ϑ³ (inner = outer).
- **G₂₇ (positive control).** Outside the class: it is not a Cayley graph of ℤ₇ᵏ, and the mechanism is
  abelian-Fourier.
  - The no-go does not touch rank (Haemers) mechanisms, so it does not over-claim.
  - For ℤ₂ⁿ-Cayley gap graphs the Galois group of ℚ(ζ₂) is trivial and the line condition is vacuous. That is
    also consistent.
- **G0 / A38-3.**
  - The Γ-2 ghost is a positive-measure fractional object that per-orbit tests cannot separate from codes. That is
    exactly the G0 failure mode, now proved for this class.
  - The A38-3 null is not applicable: no empirical pattern is claimed.
- **W32.3.** Not applicable, since no new point of Δ(𝒢) is proposed. The class's limiting value on C₇ is ϑ, inside
  the window by default.
- `scripts/calibration_suite.py --selftest` passes: ϑ(C₇) = 3.3176672, ϑ(G₂₇) = 9.0000001, Haemers rank of
  G₂₇ = 7, C₅⁴ keyed-flat = 25.

---

## 5. Most promising direction

1. **The Galois picture is now fully localized.**
   - The Galois content of a code's Fourier data is its 1-D shadows (Γ-1).
   - 1-D shadows are provably blind at exponential scale (Γ-2).
   - So if the F_c bound is true, it is a statement about joint statistics on shadows of growing dimension.
   - The concrete target is the parity-balance inequality Γ-3(b).
   - **Most promising formulation:** prove Γ-3(b) for B of density c using the idempotence identity
     Ŝ∗Ŝ = 7ᵏŜ, i.e. {0,1}-integrality, the atlas "repair clue".
     - It is the only known constraint that couples different lines.
     - It is rational, so it is Galois-equivariant: σ_m maps it to itself at scaled frequencies.
2. **Cheapest decisive next test (optional; see the compute request below).**
   - Does Conjecture Γ-C hold at r = 2? Take Delsarte + CP on all 57 two-dimensional shadows of C₇^{⊠3}, or all 400
     of C₇^{⊠4}.
   - Find a ϑ^m-optimal point whose 2-D shadows are CP on ℤ₇², using an inner approximation by autocorrelations of
     nonneg functions on ℤ₇².
   - Prediction (85%): a ghost exists at m = 3 or 4. That would seal the 3-point Galois rung and confirm that only
     proportional-dimension coupling can work.

---

## 6. History log (`scripts/archive_search.py`)

| Query | Relevant hits and what they tell us |
|---|---|
| "Galois orbit distance class" | gen12 `Thm S40(c)′`: the orbit {ω,2ω,3ω} always meets Lovász's active box. This is a support fact, not a bound; Γ-1 explains it (orbit = line). |
| "multiplier x to 2x" | Stage 17 R3.4 (K(θ) Galois identity, a lattice desert): lower-bound-side; not used. |
| "second eigenvalue Hoffman ratio" | Only r7 §15 / BREAKTHROUGHS §6.3. Discovery-v5 M2 (Hoffman negative spectrum) is a different object. No prior interpolation. |
| "Galois conjugate theta 1.274" | c7_frontier_v2 UB-S3-1 (W32.3 bifurcation; cubic identities c₂²+c₃ = 1): consistent with Γ-3(a); a bifurcation result, not a mechanism. Stage 7 ub_pisot: Liouville. |
| "Galois twisted Lovasz" | Only this session (r7 §15–16). gen5 `W5-P3` ("Galois-3 zones" LP probe) was specified but is not a theorem. Stage 26 cycle 6 Frobenius-orbit probes are lower-bound constructions. |
| "Hoffman ratio interpolation" | No interpolation of Hoffman ratios exists in the archive; Stage 26 cycle 3 minimax "pushing a path" is a different path. |
| "mixed product Cayley different connection set" / "multiplier automorphism Z7 product code" | Only lower-bound mask constructions (mixed700, stage23 wedge b). No upper-bound use of conjugate graphs. |
| "fixed-r torus" | B7 / `Thm D20-2`: fixed-codimension shadows are absorbed; breaking point r ≥ n/2. This is the prior art for Conjecture Γ-C. |
| "completely positive circulant projection" | Nothing combining Delsarte with CP of shadows. |
| "line projection marginal nonnegative" | Atlas B1 (`Thm D21-1`, "3-Line DNN impossibility"; repair clue "CP ⊊ DNN or rank-1 quantization") and B9 (keyed selection). Γ-2 is a CP-not-DNN relaxation and is still killed. That answers the D21-1 repair clue negatively for 1-D shadows. |
| "hyperplane fiber counts Fourier coefficient" | No hit on fiber counts as Galois data. |
| "Galois-3 active zone" | Stage 26 `Thm F16-Galois-Y2-3AP`: the Galois 3-cycle on frequency classes forbids 3-AP and 4-AP steps. It is a 3-point object, so it lives in Γ-4's multi-orbit territory and is not killed here. It vanishes on quiet codes, so it is not a bound either. |
| "Radon transform code projection" | No relevant hit. |
| "1D-line seal" / "F1-B(b)++" | Chronicle: "1-point, 1D-line, fixed-r torus" seals (Subcube-Kraft/tilt relaxations, `F17`, `D19-2`, `D20-2`). These are a different relaxation from Delsarte + shadow-CP; Γ-2 is the Delsarte/Galois analogue. |
| "Thm D21-1 DNN impossibility" | X_Lov^{⊗d} is DNN; escaping needs CP or quantization. Γ-1′ shows X_Lov^{⊗d} *does* fail shadow-CP. Γ-2 shows another ghost does not. |
| "marginal completely positive Delsarte" / "projection onto line nonnegative measure power spectrum" | No relevant hit. Atlas 3a (F_Lov(C₇²) has 4 extreme vertices; V2 has m_{(0,3)} = 0) is the face that contains the Γ-2 ghost. |

---

## 7. Files

All files are in `research/06_socratic_steps/socratic_step19_blackboard/round7_galois/`.
- `g1_region_R.py` builds the Galois-orbit region R_n (n = 5, 7, 9).
  - Inner polytope: convex hull of about 50k exact power spectra.
  - Outer polytope: same normals, with the exact support function computed by KKT enumeration over all supports.
  - Writes `R{n}_region.npz`. Run it before g2/g3. Use `9 inner` for n = 9.
- `g2_line_cp_lp.py n m mode` is the Delsarte + Schrijver + per-line relaxation on C_n^{⊠m}, with HiGHS.
  mode ∈ {none, inner, outer}.
- `g3_face_m2.py`: anatomy of F_Lov(C₇²) and the symmetric ghost. Writes `ghost_m2_symmetric.npy`.
- `v_ghost_exact.py`: standalone exact verification of Γ-2(i) and Lemma Γ-1′ over ℚ(cos 2π/7) (sympy + mpmath,
  no shared code).
- `R5_region.npz`, `R7_region.npz`, `R9_region.npz`, `ghost_m2_symmetric.npy`: small data files.
- The report is this file. The board posts are in `blackboard/round7_shared.md`.

---

## 8. Compute log

Everything ran on the CPU with ≤ 4 threads and no GPU. Total about 1.5 minutes.

| Run | Purpose | Duration |
|---|---|---|
| `g1_region_R.py 5`, `7`, `9 inner` (twice; the second time without the generator dump) | R₅, R₇, R₉ inner/outer polytopes | 0.9 s, 2.0 s, 1.0 s (each time) |
| `g2_line_cp_lp.py 7 m {none,inner,outer}`, m = 1, 2, 3 (9 runs, then 3 reruns after the ℤ₉ patch) | C₇ per-line relaxation | each < 3 s |
| `g2_line_cp_lp.py 5 m {inner,outer}`, m = 1, 2, 3; `5 4 outer` | C₅ calibration (G1) | each < 5 s |
| `g2_line_cp_lp.py 9 m inner`, m = 1, 2 | C₉ calibration | < 3 s |
| `g3_face_m2.py` | Symmetric ghost and face ranges | ≈ 2 s |
| Phase-grid one-liner | Strict positivity of the two-harmonic witness | ≈ 10 s |
| `v_ghost_exact.py` (once failing on an over-strict f > 0 assert, since four exact zeros are legitimate; then passing) | Exact verification | 0.2 s + 1.8 s |
| `calibration_suite.py --selftest` | Calibration quartet | 1.2 s |

The scratch directory `scratch/` is empty. No binaries were made and nothing was committed.

---

## 9. Board items

- **Answered.** The lead's "for Γ" line: the requested non-PSD, non-identity mechanism class (Galois-orbit /
  1-D-shadow / integrality) has a proved no-go, Γ-2. The interpolation lead is resolved in Γ-3.
- **Asked of Ω (red team).** Check the convolution and multiplier-relabelling step of Γ-2(ii) and the ε-floor
  inequality of Γ-2(iii).
- **For Δ.** The ghost is an exact, explicit point of F_Lov(C₇²) with algebraic coordinates in ℚ(q).
- **[COMPUTE REQUEST] (optional, low priority).**
  - *Decides:* Conjecture Γ-C at r = 2, i.e. whether 3-point Galois data (2-D shadows) is also blind.
  - *Method:* Delsarte + CP on all 2-D shadows of C₇^{⊠3} (57 planes) or C₇^{⊠4} (400 planes). CP on ℤ₇² is
    approximated from inside by about 10⁵ autocorrelation generators with column generation.
  - *Estimated cost:* 10–40 min CPU on 4 cores.
  - *Odds:* about 85% that it finds a ghost (seal); about 15% that the value drops strictly below ϑ^m. A drop would
    not by itself prove Branch B, because the relaxation is supermultiplicative, but it would be the first local
    Galois-type separation.
  - Not run.
