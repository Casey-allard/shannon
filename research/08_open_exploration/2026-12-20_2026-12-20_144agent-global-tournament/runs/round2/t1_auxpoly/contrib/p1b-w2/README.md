# p1b-w2 — Round-2 T-1: matrix-valued auxiliary polynomials, polynomial systems/ideals, and algebraic-geometry degree bounds

**Agent:** `p1b-w2` · **Pod:** `pod1_transplant` · **Workstream:** `t1_auxpoly`
**Status:** **killed** as a sub-θ theorem; exact new matrix-valued computation + reduction theorem (`result_status: computer-assisted (exact arithmetic) + written reduction theorem`). No Species-2 candidate; gate v6 not run (best rate `7/2 = 3.5 > θ(C7) = 3.3176672074`).

Artifacts: `script.py` (pure Python, ~3.6 s, `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`, one JSON object), `output.json` exact stdout, `submission.json`.

## 1. Matrix-valued auxiliary polynomials — exact improvement over `5^d`, then exact collapse to fractional Haemers

Setup: `V = F_7^d`, `D_d = {0,±1}^d`, `P: V → M_r(F_7)` with `P(0) = I_r` invertible and `P(a) = 0` for all non-edges `a ∉ D_d`. Let `M_P` be the block-convolution matrix indexed by `V` with `r×r` blocks `M_P[b,a] = P(b-a)`. For an independent set `I ⊆ C7^{⊠d}`, distinct `a,b∈I` have `b-a∉D_d`, so the `I×I` block submatrix of `M_P` is block-diagonal with blocks `I_r` (off-diagonal blocks vanish). Hence

\[
|I| \le \operatorname{rank}(M_P)/r.
\]

### Exact `d=1, r=2` example over `F_7` (beats scalar `5`)

Take `P(0)=I_2`, `P(1)=U=[[5,5],[2,2]]`, `P(6)=V=[[3,2],[6,4]]`, `P(2)=P(3)=P(4)=P(5)=0`. Exact modular Gaussian elimination gives

\[
\operatorname{rank}(M_P) = 7,\qquad \operatorname{rank}(M_P)/r = 7/2 = 3.5 < 5.
\]

`P(0)` has det 1; all four non-neighbour values vanish. A second sparse witness `U=[[0,0],[5,0]]`, `V=[[6,3],[2,1]]` also has rank 7. The `3` columns for the independent set `{0,2,4}` (times `r=2`) have rank 6 ≤ 7.

**Characteristic-7 effect:** the integer lift (entries 0..6) has determinant `823543 = 7^7` and rank 14 over `Q`/primes 5,11; the rank-7 drop is modular (`s=X-1` nilpotent in `F_7[Z_7] ≅ F_7[s]/(s^7)`).

### Exact `d=1, r=2` minimality (no rank ≤ 6)

Normalize `P(0)=I` by left multiplication. In `F_7[X]/(X^7-1)`, `G(X)=I+UX+VX^6`; multiplying by `X` gives `H(s)=V+I(1+s)+U(1+s)^2`, a matrix polynomial of degree ≤2 in `s=X-1`. Over the principal ideal ring `F_7[s]/(s^7)`, `rank(M_P)=∑_i (7-min(a_i,7))` for Smith exponents `a_i`. Let `A=G(1)=I+U+V`:

* `rank A = 2`: `G` is a unit in the local ring → rank 14.
* `rank A = 1`: one unit invariant factor (`a_1=0`), so rank `=7+(7-min(a_2,7)) ≥ 7`; equality 7 occurs (our examples have `det H(s) ≡ 0`, `a_2=∞`).
* `A = 0`: exact enumeration of all `7^4=2401` choices of `V` with `U=-I-V` gives rank histogram `{10:49, 11:336, 12:2016}`, min 10.

Therefore the exact minimum for `d=1, r=2` is **7**, i.e. ratio **7/2**; a sub-`7/2` counterexample would need `rank(M_P) ≤ 6`, which is impossible by this case split. (All arithmetic is exact in `script.py`.)

### All-`d` theorem: exact optimum is `(7/2)^d`

* **Upper bound (explicit all-d construction):** let `P_d = P_1^{⊗d}` on `F_7^d` with `r=2^d`. Then `P_d(0)=I` invertible, `P_d(a)=0` whenever any coordinate is outside `{0,±1}`, and `rank(M_{P_d}) = rank(M_{P_1})^d = 7^d` (Kronecker). Thus `|I| ≤ (7/2)^d` for every `d`. At `d=2`, direct exact rank of the `196×196` (`49` vertices × `r=4`) block matrix is **49**, ratio `49/4 = 12.25 = (7/2)^2` (script).
* **Lower bound (reduction to a closed lane):** for every matrix-valued `P` over any field, `M_P` is a (translation-invariant) block fitting matrix of `C7^{⊠d}` with diagonal blocks `I_r` and zero blocks on non-edges. The fractional Haemers bound gives
  `rank(M_P)/r ≥ H_f^F(C7^{⊠d}) = (7/2)^d`
  (exact `H_f^F(C7)=7/2` from `StructuralBounds.lean`/Bucket 16; multiplicativity of fractional Haemers, Bukh–Cox / BEAT1). Hence the exact optimum over all matrix-valued auxiliary polynomials is **`(7/2)^d`**, attained by `P_1^{⊗d}`.
* **Verdict:** this is a genuine **all-d improvement over Round-1's scalar `5^d`** (factor `(10/7)^d` per `d`; at `d=1,2,3,4`: `3.5, 12.25, 42.875, 150.0625` vs scalar `5,25,125,625`), but the rate is `3.5 > θ(C7)=3.3176672074` (ratio `1.05496` per copy). It coincides exactly with the known fractional-Haemers/circulant-minrank lane (Bucket 16 / 2 / 24); **killed as a sub-θ theorem**. The scalar `5^d` was the `r=1` special case; non-scalar matrices improve it to `7/2` and stop there.

**Precise falsifier:** any `P: F_7^d → M_r(F)` with `P(0)` invertible, `P(a)=0` for `a∉D_d`, and `rank(M_P)/r < (7/2)^d` refutes the exact-optimum theorem (it would violate `H_f^F(C7^{⊠d})=(7/2)^d`). Smallest check: `d=1, r=2` rank `≤6` (excluded above); or `r=3` rank `≤10` (contradicts fractional Haemers `7/2`).

## 2. Polynomial systems / modules / ideals — no improvement; collapse to the principal ideal `(P*)`

Work in the function ring `R_d = F_7[x_1..x_d]/(x_j^7−x_j)` (all functions `F_7^d→F_7`). Let `q(t)=∏_{a=2}^5(t−a)=t^4+t^2+1` with values `[1,3,0,0,0,0,3]` on `F_7`, and `P*(x)=∏_{j=1}^d q(x_j)` (checked for `d=1,2,3`: vanishes exactly on `N_d = F_7^d \ D_d`, nonzero on `D_d`).

* **`I(N_d)={f∈R_d : f|_{N_d}=0}` is the principal ideal `(P*)`:** for any `f` vanishing on `N_d`, define `g=f/P*` on `D_d` (where `P*` is nonzero) and `g=0` on `N_d`; then `f=P*g` in `R_d`. `dim I(N_d)=|D_d|=3^d`.
* Every finite **scalar polynomial system** `{P_j}` vanishing on non-edges lies in `(P*)`. If some linear combination `P` has `P(0)≠0`, the Round-1 scalar theorem gives `dim span{τ_a P}≥5^d`, so the translate module of the whole system has dimension `≥5^d` and cannot improve the scalar `5^d` bound. If every `P_j(0)=0`, the order-0 evaluation matrix on any independent set is identically zero (no bound); higher-order Hasse-jet fitting falls in the multiplicity lane already killed (`≥6.156^d`).
* **Matrix-valued systems** lie in `M_r(I(N_d))`; if some combination has invertible value at 0, it is a single matrix-valued `P` and the fractional-Haemers lower bound `(7/2)^d` applies; otherwise the diagonal block is singular and the order-0 evaluation argument gives no bound. No module/ideal improves on `(7/2)^d`.

**Hilbert function of the coordinate ring of `N_d`** (rank over `F_7` of evaluation on `N_d` of reduced monomials of total degree ≤D; `[D, #monomials, rank]` in `output.json`):
- `d=1` (`|N_1|=4`): `1,2,3,4,4,...` (saturates at `D=3`).
- `d=2` (`|N_2|=40`): `1,3,6,10,15,21,28,34,38,40,40,...` (saturates at `D=9`; rank at `D=8` is 38<40, kernel dimension first appears at degree 8 generator `P*`).
- `d=3`: ranks through `D=10`: `1,4,10,20,35,56,84,117,153,190,226`; target saturation `|N_3|=316`.
Saturation rate `|N_d|=7^d−3^d` is **7**, far above `θ`; the first fitting polynomial with `P(0)≠0` has degree `4d` (Alon–Füredi, attained by `P*`).

## 3. Algebraic-geometry degree/regularity and Fourier basis — recorded rates, all killed

* **Alon–Füredi / Combinatorial Nullstellensatz:** any `P` with `P(0)≠0` vanishing on `N_d` has total degree `≥4d`; equality `P*`. Total-degree monomial count gives rate `Γ_7(4)=7`.
* **Bézout / effective Nullstellensatz:** the `d` degree-4 generators `q(x_j)` have common zero set the product grid `N^d` of size `4^d`, not the union `N_d`; the ideal of `N_d` is generated by the single product `P*` of degree `4d`. Grid/Bézout counts give rates `≥4` or `7`, both `>θ`.
* **Projective closure / Cayley–Bacharach:** `N_d` is a finite affine set of `7^d−3^d` points; the coordinate-ring Hilbert function saturates at that size (rate 7; explicit `d=1,2,3` tables above). No sub-5 rate emerges.
* **`C7`-character Fourier basis:** over `F_7` the cyclic group algebra is local (only the trivial character), and `F_7[X]/(X^7−1) ≅ F_7[s]/(s^7)` with `s=X−1` is the Hasse-jet/Fourier basis at the identity; scalar rank floor `5^d`, matrix floor `(7/2)^d`. Over `C` the group algebra is semisimple: a scalar `d=1` fitting polynomial with support `{0,±1}` becomes a quadratic in `X` after multiplying by `X`, so it has at most 2 zeros among the 7th roots and rank `≥5`; matrix fitting matrices are bounded below by `H_f^C(C7)=7/2`. Neither reaches `θ`.
* **Characteristic dependence:** the rank-7 `r=2` example is modular mod 7 (integer lift det `7^7`, rank 14 over `Q`).

**Recorded rates:** scalar total-degree `7`; scalar multidegree/downset `5`; scalar translate rank `5`; matrix-valued translate rank `7/2=3.5`; fractional Haemers exact `3.5`; `θ(C7)=3.3176672073940954`; certified `Θ(C7)` lower `3.258840066218353`.

## 4. Closed-bucket check

Closest buckets: **2** (Haemers/minrank), **3** (Hilbert/PSD), **8** (char-p slice rank), **11** (CLP/Tao polynomial methods), **16** (fractional/non-commutative Haemers), **24** (non-self-dual cone-Bessel / tensor functors). This work is a negative/classification result. The matrix-valued operation breaks the Round-1 scalar `r=1`/principal-translate restriction and strictly improves `5^d → (7/2)^d`, but its block fitting matrix lands exactly in Bucket 16's fractional-Haemers lane whose exact value `7/2` is already the closed obstruction (`7/2 > θ`). Scalar polynomial systems/ideals collapse to the same scalar `5^d`/principal-ideal lane. No closed-bucket bound is beaten; no gate-v6 candidate exists.
