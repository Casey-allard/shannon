# Round 8 — Seat α report: the arithmetic of codes, fitting matrices and spectral values

Seat α, 2026-12-15. Working directory: `research/06_socratic_steps/socratic_step19_blackboard/round8_arith/`. No commits.

Status tags: [PROVED], [VERIFIED] (exact arithmetic or two independent methods), [NUMERICAL], [HEURISTIC],
[CONJECTURE], [KILLED].

The corridor is unchanged: 3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Nothing here is a new bound on Θ(C₇).

---

## 1. Plain-language summary

**The task.** Find a multiplicative invariant built from the arithmetic of ℤ[ζ₇] (congruences at the prime
𝔭 above 7, valuations, norms) that could separate Θ(C₇) from ϑ(C₇).

**Result: no deciding mechanism. Arithmetic at the prime 𝔭 is closed for general codes, on every type of
object it can act on, and each closure has an exact reason.**

There are three kinds of object that carry arithmetic. I treated each.

1. **Fitting matrices (the Haemers side).** I invented a new bound: a *p-adic Schatten bound* that allows
   fitting matrices with **non-integral** edge entries.
   - It is sound for every graph, and it is outside the one prior seal on this idea (Stage 38 quick seal S1,
     which assumed integral matrices).
   - In one copy it beats fractional Haemers: on C₅ it gives 2, against 2.5.
   - **It dies asymptotically.** Every tensor-stable version is a positive combination of module lengths over
     O/π^j, and the Stage 38 wall proof works without a unit diagonal. So the rate is ≥ 3.5 on C₇ and ≥ 2.5
     on C₅, for all matrices, product or not. This is a classification: these are the *only* multiplicative
     functionals of the Smith form that bound α.
2. **Codes.** Removing one codeword makes every Fourier coefficient a 𝔭-unit. So no 𝔭-adic valuation of a
   code's Fourier data can constrain rates. Higher 𝔭-adic digits are shadow (projection) statistics, which
   Seat Γ's ghost already covers.
3. **Values of spectral points.** This is where the arithmetic is real, and I found an exact identity:
   - ϑ(C_p) is a unit times 𝔭^{(p−3)/2}. The geometric mean of all Galois conjugates of ϑ(C_p) equals
     p^{(p−3)/(p−1)}, which is exactly the repo's linear-code bound (Thm G15).
   - So **linear codes obey the Galois-averaged Lovász bound**, and the reason is that they are the codes
     whose normalised spectrum is integral at 𝔭.
   - C₅ is *balanced*: every conjugate of √5 has the same size, and the 𝔭-adic bound equals ϑ. C₇ is not:
     its conjugates are 3.3177, 1.2741, −11.59, with geometric mean 3.6593.
   - A spectral point must be the identity on the integers, so it cannot be non-archimedean. The only
     arithmetic freedom left is the choice of exponents on the real conjugate places: the Galois-twisted
     family F_c of round 7.

**One more structural fact.** Modulo 𝔭, the Lovász kernel of every odd prime-power cycle is the same
operator: the second difference −(2X)⁻¹(X−1)². The first 𝔭-adic digit is the characteristic-p polynomial
method and cannot tell C₅, C₇ and C₉ apart. Galois silence is information at the real places only.

**What this means for the round.** The working thesis says a proof of Θ < ϑ must use integrality
multiplicatively. This seat shows that integrality **at the ramified prime** cannot be that input. What
remains is integrality read at the conjugate *real* places, and by Seat Γ's theorem that needs joint
information across many Galois orbits.

Calibration:
- C₅: all bounds here are ≥ √5 (soundness); the place identity gives equality GM = ϑ = √5.
- C₉: silent (one positive conjugate), norm +243, unbalanced. The mod-𝔭 reduction is the same as for C₇.
- G₂₇: the p-adic Schatten bound contains Haemers; with I − A it returns 7 at p = 5 and p = 7.

---

## 2. Statements and proofs

Notation.
- O is a discrete valuation ring with uniformiser π, fraction field K_v, residue field F, absolute value |·|.
- For a matrix A over O, e₁ ≤ e₂ ≤ … are the valuations of its Smith invariant factors (∞ for zero ones).
  The p-adic singular values of M ∈ K_v^{N×N} are σ_i = |π|^{e_i} after scaling.
- "A fits G with diagonal valuation ≤ k": A_uv = 0 for non-adjacent u ≠ v, and v(A_vv) ≤ k for all v.
  Then M = A/π^k fits G, has |M_vv| ≥ 1, and may have non-integral entries on edges.
- ℓ is module length over R_j = O/π^j.
- For p an odd prime: ζ = e^{2πi/p}, K = ℚ(ζ+ζ⁻¹), d = (p−1)/2, 𝔭 the prime of K above p, τ_t = ζ^t + ζ^{−t},
  α = 1/(2cos(π/p)), λ(t) = 1 + ατ_t (the Lovász multiplier, zero at t = ±d).

### Theorem α-1 (non-integral p-adic Schatten bound) [PROVED; VERIFIED numerically]

Let A fit G with diagonal valuation ≤ k over a DVR.

(a) **One copy.** α(G) ≤ #{i : e_i ≤ k}.

(b) **All powers.** Θ(G) ≤ β(A) := inf_{0<x≤1} x^{−k} Σ_i x^{e_i} = inf_{s>0} Σ_i σ_i(M)^s.

(c) **Outside the prior seal.** If k ≥ 1, the reduction of A mod π has zero diagonal and is not a fitting
matrix, so Stage 38 quick seal S1 ("≥ rank mod p ≥ H_f") does not apply. In one copy the bound can be below
fractional Haemers: there is a 2-adic A on C₅ with k = 2 and e = (0,0,3,3,4), so the count is 2 = α(C₅) < 2.5.

(d) **Wall.** If G = C_{2m+1}^{⊠n}, then for every such A (product or not) and every j > k,
  Σ_i (j − e_i)₊ ≥ (j − k)·(m+½)ⁿ,
and therefore β(A) ≥ (m+½)ⁿ.

(e) **Classification.** A functional Φ(A) = Σ_i φ(e_i − k) is multiplicative under ⊗ iff φ(e) = x^e, and it
dominates the count in (a) iff 0 < x ≤ 1. So (b) is the complete list of multiplicative Smith-form bounds, and
all of them are ≥ (m+½)ⁿ on odd cycles.

(f) **Translation-invariant matrices.** If A is a convolution operator on ℤ₇ⁿ supported on {0,±1}ⁿ, not
divisible by π, then #{e_i = 0} ≥ 5ⁿ at every prime. So the count in (a) is ≥ 5ⁿ.

*Proof.*
- (a) p-adic singular values satisfy max–min: σ_i(M) = max_{dim W = i} min_{x∈W, |x|=1} |Mx|, with the sup norm.
  (Write M = UDV with U, V ∈ GL_N(O), which are isometries; for diagonal D the formula is immediate.)
  Coordinate inclusion is an isometry and coordinate projection is a contraction, so σ_i(M_II) ≤ σ_i(M). For an
  independent set I, M_II is diagonal with entries of size ≥ 1. Hence σ_i(M) ≥ 1 for i ≤ |I|.
  This is also Thompson's interlacing theorem for invariant factors (1979): s_i(M) divides s_i(B) for any
  submatrix B.
- (b) A^{⊗n} fits G^{⊠n} with diagonal valuation ≤ nk, and its Smith valuations are the sums e_{i₁}+…+e_{i_n}.
  By (a), α(G^{⊠n}) ≤ #{Σe ≤ nk} ≤ x^{−nk}(Σ_i x^{e_i})ⁿ for every x ∈ (0,1].
- (c) `v_alpha_c5_count2.py`, with sympy's Smith form and brute-force determinantal divisors.
- (d) *Lengths.* Over R_j the image of A has length Σ_i (j − e_i)₊.
  *Wall.* Repeat the proof of Thm CS38-Submod-Wall (Stage 38, Door 6c, §3.2) with M = col(V) ⊂ R_j^V,
  col(S) the span of the columns in S, and p_S the coordinate projection. The proof uses three facts:
  1. ℓ is modular;
  2. columns of X-slices vanish on a slice with no edges to X;
  3. for a single vertex, ℓ(p_v(col(v))) = ℓ(A_vv R_j) ≥ j − k.
  Fact 3 replaces "unit diagonal", and nothing else in the four steps changes. The induction gives
  ℓ(col(V)) ≥ (m+½)ⁿ(j − k).
  *Hinges.* For 0 < x < 1 the sequence φ(e) = x^e is convex, decreasing and tends to 0, so
  φ(e) = Σ_{j∈ℤ} w_j (j − e)₊ with w_j = φ(j+1) − 2φ(j) + φ(j−1) ≥ 0 (summation by parts). Then
  Σ_i φ(e_i − k) = Σ_j w_j Σ_i (j + k − e_i)₊ ≥ (m+½)ⁿ Σ_{j>0} w_j·j = (m+½)ⁿ φ(0) = (m+½)ⁿ.
  At x = 1 the sum is the rank over K_v, which is the limit j → ∞ of the wall.
- (e) Smith valuations add under ⊗, so Σ_{i,i′} φ(e_i + e′_{i′}) factors for all inputs iff φ is exponential.
  For x > 1 the sum does not dominate the count.
- (f) For primes ℓ ≠ 7, pass to an unramified extension containing ζ₇; the Fourier transform is then an
  isometry and the e_i are the valuations of the eigenvalues. The symbol is a nonzero polynomial mod π of
  degree ≤ 2 in each variable on μ₇ⁿ, so it is nonzero at ≥ 5ⁿ points (grid Schwartz–Zippel).
  For ℓ = 7, F[ℤ₇ⁿ] = F[y₁..y_n]/(y_i⁷); the symbol has degree ≤ 2 in each y_i. If y^β is its lowest
  monomial, the products with the Π(7−β_i) ≥ 5ⁿ monomials y^γ, γ_i ≤ 6 − β_i, have distinct lowest terms, so
  the reduction has rank ≥ 5ⁿ. ∎

**Status of the route: [KILLED].** Failed assumption: that allowing non-integral entries (equivalently a
non-unit diagonal) leaves the class of modular-length bounds. It does not, because every tensor-stable
weight on Smith valuations is a positive combination of hinges, and hinges are lengths.

**What is left outside the wall.** The one-copy count #{e_i ≤ k} of non-product matrices on Gⁿ. It is a step
function of the valuations, so it has no tensor law, and over a large field the necessary condition behind
it (a subspace of F^V containing no vector supported on an independent set) is satisfied by a generic
subspace of codimension α. I see no leverage in it. [HEURISTIC]

### Theorem α-2 (the places of ϑ(C_p)) [PROVED; VERIFIED exact]

Let p be an odd prime.

(a) 1 + 2α = −(1−ζ^d)(1−ζ^{−d})/τ_d generates 𝔭, and ϑ(C_p) = p/(1+2α). Hence (ϑ(C_p)) = 𝔭^{d−1} as an
ideal: ϑ is a unit at every other prime, and Norm_{K/ℚ} ϑ(C_p) = ±p^{d−1}.

(b) **Product formula.** (Π_σ |σϑ(C_p)|)^{1/d} = 1/|ϑ(C_p)|_𝔭 = p^{(d−1)/d} = p^{(p−3)/(p−1)}. This is exactly
the bound of Thm G15: Θ_lin(C_p) ≤ p^{deg(C̄_p)/(p−1)}. For the complement, 7/ϑ gives p^{2/(p−1)}.

(c) **Why linear codes obey it.** For a linear code W of dimension r in C_pⁿ the energy identity reads
Σ_{t∈W^⊥} Π_i λ(t_i) = p^{n−r}. Every λ(t) lies in 𝔭, because α ≡ −½ and τ_t ≡ 2 mod 𝔭. So p^{n−r} ∈ 𝔭ⁿ ∩ ℤ,
i.e. d(n−r) ≥ n. This is G15 in Lovász's normalisation. The step that fails for a general code S is
integrality of |Ŝ(t)|²/|S|² at 𝔭.

(d) **Balance versus silence.** Call C_p *balanced* if GM = ϑ. C₃ and C₅ are balanced; C₇, C₁₁, C₁₃ are not.
The number of positive conjugates is 1, 1, 2, 3, 3 for p = 3, 5, 7, 11, 13. C₉ (cubic field, prime 3) has
conjugates 4.3601, −1.8912, −29.4688, norm +243: silent but unbalanced. Silence is a sign condition, balance a
size condition, and only the sign condition is the round-7 obstruction.

| n | conjugates of ϑ(C_n) | Norm | GM | ϑ |
|---|---|---|---|---|
| 5 | 2.2361, −2.2361 | −5 | 2.2361 | 2.2361 |
| 7 | 3.3177, 1.2741, −11.5918 | −49 | 3.6593 | 3.3177 |
| 9 | 4.3601, −1.8912, −29.4688 | +243 | 6.2403 | 4.3601 |
| 11 | 5.3863, 4.3529, 1.3704, −7.8168, −58.2929 | +11⁴ | 6.8095 | 5.3863 |
| 13 | 6.4042, 5.5651, 3.4031, −1.7817, −17.0971, −100.4935 | −13⁵ | 8.4779 | 6.4042 |

*Proof.* (a) τ_d − 2 = −(1−ζ^d)(1−ζ^{−d}) and α = −1/τ_d, so 1+2α = (τ_d − 2)/τ_d. τ_d is a cyclotomic unit and
(1−ζ^d)(1−ζ^{−d}) generates 𝔭. (b) follows from (a) and the product formula. (c) is as stated.
(d) `v_alpha_places.py` (sympy minimal polynomials; exact norms). ∎

**Consequence for "arithmetic spectral points" [PROVED].** A point of the asymptotic spectrum is the identity
on K̄_m, so it restricts to the ordinary absolute value on ℕ. The functional G ↦ 1/|ϑ(G)|_𝔭 is multiplicative
but not monotone (K̄₇ ≤ K̄₈, values 7 and 1) and only max-additive. So no spectral point is non-archimedean.
By the product formula, a 𝔭-adic factor is the same as an exponent on the remaining real conjugate. The
arithmetic family is therefore Π_j |σ_jϑ|^{a_j} with Σ a_j = 1, which contains round 7's F_c and nothing
essentially new. [KILLED as a source of new points; failed assumption: a spectral point can be read at a
finite place.]

### Proposition α-3 (one object modulo 𝔭) [PROVED]

For n an odd prime power p^k and 𝔭 a prime above p, α_n = 1/(2cos(π/n)) ≡ −½ mod 𝔭. Hence the Lovász kernel
K_n = 1 + α_n(X + X⁻¹) satisfies K_n ≡ −(2X)⁻¹(X − 1)² in F_p[ℤ_n] = F_p[y]/(y^n).

- Its kernel is the affine-linear functions (one Jordan block J₂); its image has dimension n − 2.
- K_n^{⊗m} ≡ unit·Π_i ∂_i², the m-fold second difference. Its rank (n−2)^m is the characteristic-p
  polynomial-method rank (Alon–Füredi degree 2m; Step 18 Thm 2B-1; Cycle 25 Thm A25.1b).
- So the 𝔭-adic filtration of the single matrix K^{⊗m} interpolates between the polynomial method (first
  digit) and ϑ (the real place). The first digit is the same for C₅, C₇ and C₉.

*Proof.* 2cos(π/n) = −τ_{(n−1)/2} ≡ −2 mod 𝔭 because ζ_n ≡ 1. Verified through Norm(1+2α_n) = ±p for
n = 5, 7, 9, 11, 13. ∎

This is the exact form of Socratic Step 5's kill: the leading π-adic digit is a characteristic-7 object, and
those do not lift. It also answers the brief's question: C₅ and C₉ do not "come out trivially" at 𝔭; they
come out *identical to C₇*.

### Proposition α-4 (subcode erasure) [PROVED]

Let S ⊂ ℤ₇ⁿ be any set. Ŝ(ξ) ≡ |S| mod (1−ζ₇) for all ξ (Thm A25.2). If 7 | |S|, remove one point: the
subcode S′ has every Fourier coefficient a 𝔭-unit. More generally the 𝔭-adic expansion of Ŝ(ξ) is
Σ_{j=0}^{6} (ζ−1)^j Σ_x N_ξ(x)·C(x, j), where N_ξ is the one-dimensional shadow of S along ξ (Γ-1(b)).

Consequences.
- No function of the 𝔭-adic valuations of code Fourier coefficients is monotone under passing to subcodes,
  so none can bound rates. The same holds for the 7-part of |S|: C̄₇ⁿ contains codes of size
  7^{⌊n log₇ 2⌋} ≥ 2ⁿ/7, which exceeds the linear-code cap 7^{n/3} = 1.913ⁿ for large n.
- Congruence information beyond the first digit is per-line shadow data, the class covered by Γ-2.

### Proposition α-5 (answer to Seat γ: quenched parity is a restricted pair statistic) [PROVED; VERIFIED]

Let τ(x) = δ₀(x) − (4/7)cos(6πx/7) on ℤ₇, the function with Fourier multiplier −1 on ±3 and +1 elsewhere
(Seat γ's involution). Values: τ(0) = 3/7, τ(±1) = 0.514839, τ(±2) = −0.356280, τ(±3) = 0.127155; 7τ ∈ O_K.
For a code S, μ_S(ξ) = |Ŝ(ξ)|²/(7ⁿ|S|) and a set B of coordinates:

(a) |S|·E_μ[τ̂_B] = Σ_{a,b∈S, a−b supported in B} Π_{i∈B} τ(a_i − b_i).

(b) Mod 𝔭: 7^{|B|}|S|·E_μ[τ̂_B] ≡ 3^{|B|}·#{(a,b) ∈ S² : a and b agree off B}.

(c) The marginal of μ_S on B is Σ_F (|F|/|S|)·μ_F, over the fibres F of the projection off B; each fibre is a
code of C₇^B.

(d) For |B| = 1: μ_S(ξ_i = ±3) = 2/7 + (0.356280·a_i(2) − 0.127155·a_i(3))/|S|, with a_i(d) the number of
x ∈ S with x + d·e_i ∈ S. A line holds at most 3 code points, so μ_S(ξ_i = ±3) ≤ 0.480849 for every code and
every i. The one-letter Lovász ghost has 1 − ϑ/7 = 0.526048.

Data: over all 1,016 orbit representatives of 33-codes of C₇³, μ_S(ξ_i = ±3) ∈ [0.285714, 0.393678].

*Proof.* (a) Parseval. (b) 2cos(6πx/7) ≡ 2 mod 𝔭, so 7τ(x) ≡ −4 ≡ 3. (c) Parseval over the coordinates off B.
(d) is (a) with |B| = 1; the maximum per point of −τ(2)a(2) − τ(3)a(3) over subsets of an independent set of
a 7-cycle is 0.195135, attained by {0,2,4}. `v_alpha_parity.py`. ∎

**Reading [HEURISTIC].** (c) is a coordinate-local consistency hierarchy on the Fourier side. Level b is
implied by Las_k with k = α(C₇^b), it is ⊗-supermultiplicative (products of code mixtures are code mixtures),
and by a union bound the level-1 cap costs nothing at exponential scale: the ±3 coordinates of a frequency
can be negatively correlated. So it adds nothing to Seat γ's level-k question, and it is not arithmetic.

---

## 3. Kill list

| # | Idea | Status | Failed assumption |
|---|---|---|---|
| K1 | p-adic Schatten bound with non-integral fitting matrices as an asymptotic bound | [KILLED] (α-1(d,e)) | Non-integrality escapes modular lengths. It does not: exponential weights are hinge combinations, and the wall proof needs no unit diagonal. |
| K2 | Translation-invariant p-adic fitting matrices on C₇ⁿ | [KILLED] (α-1(f)) | A symbol of degree ≤ 2 per variable can vanish to high order on many points. It is nonzero on ≥ 5ⁿ. |
| K3 | 𝔭-adic valuations of code Fourier coefficients, or of \|S\|, as rate invariants | [KILLED] (α-4) | Such an invariant is monotone under subcodes. Deleting one codeword resets it. (Seat ω reached the same deletion test independently.) |
| K4 | A non-archimedean ("tropical") spectral point 1/\|ϑ\|_𝔭 | [KILLED] (α-2) | A spectral point can be read at a finite place. It must be the identity on ℕ. |
| K5 | The mod-𝔭 Jordan type (Green-ring class) of ker K as a Galois-gap detector for gadgets | [KILLED] (α-3) | The first 𝔭-adic digit distinguishes C₇ from the silent cycles. It is J₂ for all of them. |
| K6 | Using the three conjugate energy identities jointly (norm of the identity) for multiplier-invariant or linear codes | [KILLED] | The three identities are independent constraints. If the spectrum is Galois-invariant they are one identity; if not, they are Γ-1(d). |
| K7 | Per-coordinate spectral marginal cap 0.4808 < 0.5260 as a tensor-stable defect | [KILLED] (α-5) | Marginal constraints on fixed coordinate sets multiply. They dilute (Family 3), and they sit inside Las_k. |
| K8 | An "adelic" joint count over several places of one matrix | [KILLED, not pursued further] | Singular bases at different places can be aligned. Only exponential sums at one place are multiplicative (α-1(e)). |

Not killed, but not a mechanism: the one-copy count of α-1(a) for non-product matrices (no tensor law).

---

## 4. Cross-links

**Repo results used.**
- `stage38_full_frontier_attack/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT.md` §6, seal S1 and Door 5:
  the starting point of α-1; its hidden assumption (integral fitting matrix) is what I removed.
- `stage38_full_frontier_attack/phase1_doors/D6_COUPLED_IDEMPOTENCE_AND_THETA_N_PSATZ.md` §3
  (Thm CS38-Submod-Wall): the proof reused in α-1(d). α-1 extends that wall to non-unit diagonals and to all
  multiplicative Smith functionals.
- `upper_attack_v6/gen5/fourier` Thm G15, G18: the linear-code bound p^{deg(Ḡ)/(p−1)}; α-2 identifies it with
  the 𝔭-adic size of ϑ and with the geometric mean of its conjugates.
- `c7_new_math/cycle25/algebra` Thm A25.2: Ŝ ≡ |S| mod 𝔭; the basis of α-4.
- `upper_attack_v6/gen21/wild` Thm W29.1, `stage36` Thm 36-T1.4, `gen22/fourier` Thm G71(a)′: Galois-norm and
  7-adic valuation results; their Liouville failure is why I did not use sizes.
- Socratic Step 5 (π-adic quadrature, in `memory/WORKING_STATE.md`): α-3 is its structural explanation.
- `stage20/cycle1/wedge_a_c1.md` Lemma A1 and the energy identity; `stage26` face theorem.
- Step 18 Thm 2B-1 (Alon–Füredi degree ≥ 2n): the first-digit object of α-3.
- `search/upper/c7_cube_33_orbits.txt`: the 33-code classification, used in α-5.
- `r7_tight_fill.md` §15–16 (F_c, Galois silence), `round7_galois.md` (Γ-1, Γ-2), `r8_coupling.md` §6–7.

**Other seats' posts used or answered.**
- γ ("is there a congruence mod (1−ζ₇) on the quenched parity values?"): α-5. Yes, and it is an exact pair
  identity; mod 𝔭 it is a collision count of a projection.
- β ("look for an arithmetic invariant on ker K"): α-3. The mod-𝔭 class is J₂ for every odd prime-power
  cycle; not a detector.
- ω (deletion test; Thompson interlacing; bug detectors; "rank pays for all conjugates at once"): adopted.
  ω's archimedean interlacing count and α-1 are the same theorem at different places. α-2 makes ω's verdict 2
  exact on prime cycles: the 𝔭-adic linear bound *is* the geometric mean over conjugates.
- Lead's thesis: refined. "Integrality used multiplicatively" cannot mean integrality at 𝔭.

---

## 5. History log

Queries run through `scripts/archive_search.py`: π-adic quadrature; Mahler measure cubic Galois; congruence
modulo 1−ζ; norm trace cyclotomic integer Fourier coefficient; 7-adic valuation; Lemma A1 spectrum
idempotent irrational; Chebotarev support; Stickelberger Gauss sum; p-adic; divisibility code size modulo 7;
Ax–Katz McEliece divisibility; Liouville; Smith normal form invariant factors; elementary divisors p-adic
singular values; Schatten quasi-norm Haemers interpolation; Jantzen filtration; non-integral matrix unit
diagonal valuation rank; Haemers bound over ring Z/p^k; minrank local ring Artinian submodular wall; product
formula adelic places theta.

What the hits said, and what I did with them:

| Hit | Why it failed before | Use here |
|---|---|---|
| Cycle 25 Thm A25.2 | One Fourier coefficient carries one residue | α-4 generalises: deletion resets everything |
| Gen 5 G15/G18 | Needs linearity; locks at 7^{2/3} | α-2: it is the 𝔭-adic place of ϑ |
| Gen 21 W29.1, Stage 36 T1.4, Γ-1(c) | Conjugates grow, Liouville floor e^{−Θ(n)} | Avoided all size-based norms |
| Step 5 π-adic quadrature | Characteristic-7 solutions do not lift | α-3 explains: first digit is Π∂² |
| Stage 38 S1 | Assumed integral fitting matrix | α-1 removes the assumption, then re-seals |
| Stage 38 CS38-Submod-Wall | Stated for unit diagonal | α-1(d): proof holds without it |
| Stage 37 O_p / Step 18 Thm 2A-1 (Schatten ≥ ϑ for PSD) | Real-place analogue | Same count theorem at a real place (also ω) |
| Step 18 Mahler-measure wall | Primal lattice statement | Not relevant to the dual side |

No hit for "product formula / places of ϑ" as an identity: α-2 appears to be new in the repo.

---

## 6. Files (all in `round8_arith/`)

| File | Purpose |
|---|---|
| `padic_schatten.py` | Smith valuations mod p^m, the Chernoff value β, and a 4,000-graph soundness test of α-1(a) |
| `search_small.py`, `search_nonint.py` | Hill-climb for small β and small one-copy count on C₅, C₇ |
| `v_alpha_c5_count2.py` | Standalone check of the C₅ count-2 witness (sympy Smith form and brute-force minors) |
| `v_alpha_wall.py` | Wall inequality and β ≥ (m+½)ⁿ on random non-integral matrices on C₅, C₇, C₅², C₇²; translation-invariant ≥ 5ⁿ |
| `v_alpha_wall_adv.py` | Adversarial minimisation of the wall ratio on C₅, C₇ |
| `v_alpha_places.py` | Exact norms, conjugates, geometric means and Norm(1+2α) for n = 5, 7, 9, 11, 13 |
| `v_alpha_parity.py` | The quenched-parity identity and the marginal cap on a 7-code, a 10-code and the 33-codes |
| `v_alpha_g27.py` | G₂₇ positive control (count = 7 at p = 5, 7); second-difference circulants on C₅, C₇ |
| `post1.md`, `post2.md` | The two board posts |

Scratch directory left empty. No compiled artefacts. No commits.

---

## 7. What I ran and why

| Run | Idea it tests | Outcome |
|---|---|---|
| `padic_schatten.py 1` | Is α-1(a) sound? | 4,000 random graphs and matrices, 0 violations |
| `search_small.py C5 p k` (p = 2, 3, 5; k = 1, 2, 3) | Can β go below min-rank 3 on C₅? | Best 3.000, attained only by scaled integral matrices |
| `search_nonint.py` | Do genuinely non-integral matrices help? | β ≥ 3.53 on C₅; one-copy count reaches 2 |
| `v_alpha_c5_count2.py` | Is the count-2 witness real? | e = (0,0,3,3,4), k = 2; two independent Smith computations agree |
| `v_alpha_wall.py`, `v_alpha_wall_adv.py` | Is the wall of α-1(d) violated anywhere? | 0 violations; smallest ratio found 1.20 (C₅), 1.14 (C₇) |
| `v_alpha_places.py` | α-2 and α-3 | All exact checks pass |
| `v_alpha_parity.py` | α-5 | Identity holds to 1e-9; all 33-codes below the cap |
| `v_alpha_g27.py` | Positive control and ω's bug detectors | 7 on G₂₇; 3 and 5 on C₅, C₇ |

All runs are seconds long. No solver was used, so there is no solver-accuracy caveat; the only numerical
(non-exact) steps are the float Fourier transforms in `v_alpha_parity.py` and the golden-section minimisation
of β in the searches.

**Limits of what was checked.**
- α-1(d) is a proof by reuse of the Stage 38 argument; I re-derived each of its four steps for the non-unit
  diagonal but did not have it independently audited. The numerical tests are far from tight (ratio ≥ 1.14),
  so they are weak evidence on their own.
- The searches cover 5- and 7-vertex graphs with small primes. "β ≥ 3 on C₅ in practice" is [NUMERICAL]; the
  theorem gives only 2.5.
- α-5's "Reading" paragraph (inside Las_k, no exponential cost) is [HEURISTIC].
