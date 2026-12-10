# Independent finite-product upper bound

**The independence number of the strong product of two pentagons and two heptagons is at most 54.** The computation uses a rational positive semidefinite matrix and four marginal distributions that count physical vertices. The only enumeration is over labeled integer profiles of length seven.

For a cycle on `q` vertices let `Fᵩ` be the circulant matrix with diagonal one, value `cᵩ` on adjacent vertices, and zero elsewhere. Use `a = c₅ = 618033/10⁶`, `b = c₇ = 554958/10⁶`, `u = 1+2a`, and `v = 1+2b`. The Fourier eigenvalues are `1+2cᵩ cos(2πk/q)`. The smallest is positive in both cases. For the pentagon this follows from `1−a−a²>0`. For the heptagon, `t=2cos(π/7)>3/2` solves `t³−t²−2t+1=0` by the cyclotomic identity for a primitive fourteenth root. The polynomial increases on `[3/2,∞)`, `1/b>3/2`, and substitution at `1/b` gives positive numerator `1−b−2b²+b³`.

Suppose an independent set contains a subset of 55 vertices. For its indicator, the quadratic form of `F₅⊗F₅⊗F₇⊗F₇` equals 55 because all its off-diagonal contributions vanish. Each Fourier term is nonnegative. The zero-frequency term is `55²u²v²/1225`.

Write `(x,y)` for the heptagon coordinates. Define four profiles by counting points in each residue class of `x`, `y`, `x+y`, or `x−y`. Each sums to 55. On one diagonal fiber the induced graph has the form `C₅² ⊠ C₇`. For an axis profile two neighboring slices lie in `C₅² ⊠ K₂ ⊠ C₇`; projecting away the clique coordinate preserves independence and cardinality. The zero-frequency bound for `F₅⊗F₅⊗F₇` gives `α(C₅² ⊠ C₇) ≤ 175/(u²v) < 17`. Thus diagonal entries are at most 16, and neighboring axis entries sum to at most 16.

For a profile `n` put `S=Σ nⱼ²`, `T=Σ nⱼ nⱼ₊₁`, and `U=Σ nⱼ nⱼ₊₂`, with cyclic indices. The nonzero frequencies on an axis in the two-dimensional heptagon dual have total contribution

$$\frac{u^2v}{1225}\left[7(S+2bT)-55^2v\right].$$

The nonzero frequencies on a diagonal have contribution

$$\frac{u^2}{1225}\left[7\big((1+2b^2)S+4bT+2b^2U\big)-55^2v^2\right].$$

These formulas follow by the seven-point Fourier inversion identity. For the diagonal, the two frequency weights multiply into the square of the heptagon eigenvalue. The inverse Fourier kernel of that square has entries `1+2b²`, `2b`, and `b²` at cyclic distances zero, one, and two. The two axes and two diagonals have pairwise disjoint nonzero frequency sets.

Enumerating all 12,320,868 labeled diagonal profiles, including all 28 admissible axis profiles, gives minimum bracket numerators `1812436` with denominator `10⁶` and `468903154704` with denominator `10¹²` respectively for the axis and diagonal. The loop bounds in the C++ file assign six entries, restrict each to the feasible interval for the remaining sum, and determine the seventh. Every intermediate integer in its arithmetic has absolute value less than `10¹⁷`, within signed 64-bit range. The Python driver also checks the diagonal profile count by inclusion–exclusion. Adding the four contributions and the zero term exceeds 55 by exactly

$$\frac{29453845169577534277}{78125000000000000000000}>0.$$

This contradicts the physical quadratic form. Run `python3 check.py` from this directory with a C++17 compiler available. [Exhaustive profiles](minima.cpp) · [Exact arithmetic](check.py)

## Small certificate

The same minima have a short certificate using only Python's standard library. The script also checks positive definiteness of both circulant matrices directly. It completes squares in succession using rational Schur complements and verifies that every pivot is positive. For the axes the edge deficits `16−nᵢ−nᵢ₊₁` are nonnegative and sum to two. Their 28 possible placements uniquely determine the profile by alternating sums around the odd cycle.

For a diagonal write `tᵢ=nᵢ₋₁+nᵢ₊₁`, `Lᵢ=nᵢ+b tᵢ`, and `μ=55v/7`. Its bracket is `D=7Σ(Lᵢ−μ)²`. The profile `(5,10,7,7,10,5,11)` gives `D<47/100`, so every minimizing profile also satisfies this bound. Put `zᵢ=9nᵢ+5tᵢ−149`. Then `Σzᵢ=2`, and

$$7z_i-2=9(7L_i-7\mu)+(5-9b)(7t_i-110).$$

Since each profile entry is between zero and sixteen, `|7tᵢ−110|≤114`. The Euclidean triangle inequality gives

$$\|7z-2\mathbf1\|_2\le9\sqrt{7D}+(5-9b)114\sqrt7<18.$$

The final inequality follows by squaring the rational upper estimates `1814/1000` for `√(7·47/100)` and `265/100` for `√7`. Expanding the left square gives `49Σzᵢ²−28`, so `Σzᵢ²<8`. This integer has the parity of `Σzᵢ=2` and is therefore at most six. Exactly 483 vectors of integers satisfy these two restrictions. The cyclic convolution inverse of the coefficients `(9,5,0,0,0,0,5)` has numerator `(−559,505,−350,125,125,−350,505)` and denominator 19, as direct convolution verifies. Applying it to `z+149` leaves seven integral profiles with entries in the required range, precisely the rotations of the stated profile. Run `python3 short_certificate.py` from this directory to verify the counts, inverse, both minima and final rational excess. [Small certificate](short_certificate.py)

## Every auxiliary graph of theta at most five

For every finite simple graph `H` with Lovász number `θ(H)≤5`,

$$\alpha(H\boxtimes C_7\boxtimes C_7)\le54.$$

In fact the same conclusion holds whenever `θ(H)≤15312632046687/3062500000000≈5.000043117285551`. The proof uses the preceding heptagon profile minima without requiring any symmetry of the auxiliary graph.

Assume `H` is nonempty, since the empty case is immediate. For any `s≥θ(H)` take a Lovász orthonormal representation of `H` by unit vectors `uₕ` and a unit handle `c`. Distinct nonadjacent vertices have orthogonal vectors, and the signs can be chosen so that every `⟨c,uₕ⟩≥1/√s`. Define

$$w_h=\frac{u_h}{\sqrt{s}\,\langle c,u_h\rangle},\qquad
v_h=w_h+\sqrt{1-\|w_h\|^2}\,e_h,$$

where the `eₕ` are mutually orthogonal unit vectors in a space perpendicular to the handle and all the original vectors. Every `vₕ` is a unit vector whose handle component is `c/√s`. The Gram matrix `K` has diagonal one and zero entries on distinct nonedges. Subtracting the common handle component gives the Gram matrix `K−J/s`, which is positive semidefinite. Here `J` is the all-ones matrix indexed by `V(H)`.

Let `f` be the indicator of a 55-vertex independent subset of the product. Its quadratic form for `K⊗F₇⊗F₇` equals 55 because every distinct pair has a nonedge in at least one coordinate. Since `F₇` is positive semidefinite, dropping `(K−J/s)⊗F₇⊗F₇` gives a lower estimate for that same energy. The resulting expression is `1/s` times the quadratic form of `F₇⊗F₇` on the 7-by-7 array of fiber counts. The constant Fourier mode contributes `55²v²/(49s)`. The two axis and two diagonal contributions have coefficients `v/(49s)` and `1/(49s)` multiplying their respective brackets. At `s=5` the zero mode and each line carry `5/u²>1` times their coefficients in the pentagon-square calculation.

For a single heptagon the same argument applied to an independent set of size `t>0` gives `t≥t²v/(7s)` from the constant mode alone. Consequently `α(H⊠C₇)≤7s/v`. A pair of adjacent coordinate slices projects injectively to this graph, and each diagonal slice is isomorphic to it. Whenever `7s/v<17`, exactly the same integer restrictions on all four marginal profiles follow. Write `A=453109/250000` and `D=29306447169/62500000000` for their minimum brackets. Define

$$s_* = \frac{55^2v^2+2vA+2D}{49\cdot55}
       = \frac{15312632046687}{3062500000000}.$$

The exact inequality `s*<17v/7` guarantees the slice restrictions for every `s≤s*`. The five retained Fourier contributions sum to at least `55s*/s`. There is also a positive contribution on the unused line of frequencies `(k,2k)`. Indeed, the integer profile that counts the residues of `x+2y` sums to 55. As seven does not divide 55, this profile is nonconstant and has some nonzero Fourier coefficient away from zero. The rational matrix `F₇` is positive definite, so that coefficient has positive weight. Thus `55>55s*/s`, which excludes every `s≤s*`. Choose `s=θ(H)`. At `s=5` the four-line lower estimate exceeds 55 by `1452513557/3062500000000`. Both fractions are checked by the small certificate.

The pentagon-square four-marginal argument originated in the stage's state-dependent encoder investigation. The extension above replaces its pentagon-specific matrix with the standard Lovász handle representation. [Original encoder calculation](../../primal/cycle3_feedback/README.md) · [Independent exact certificate](short_certificate.py)
