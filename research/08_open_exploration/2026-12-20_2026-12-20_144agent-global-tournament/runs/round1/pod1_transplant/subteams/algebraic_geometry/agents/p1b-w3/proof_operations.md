# Global-in-d proof operations from algebraic geometry / auxiliary polynomials

Agent `p1b-w3`, subteam `algebraic_geometry`, pod `pod1_transplant`.
Companion files: `script.py` (exact, 16 s, one JSON object) → `output.json`;
prior-art audit in `prior_art.md`.

## 0. Quotient problem and calibration anchors

For `d >= 1`, `C7^{boxtimes d}` has vertex set `F_7^d` and difference set
`D_d = {0,±1}^d`, `|D_d| = 3^d`.  An independent set `I` satisfies
`(I-I) ∩ (D_d \ {0}) = ∅`.  Target: `phi(C7) < vartheta(C7) = 7 cos(π/7)/(1+cos(π/7)) = 3.3176672073940954`.
Calibration: `alpha(C5^{boxtimes 2}) = 5 = (√5)^2`, `alpha(C7^{boxtimes 2}) = 10`
(Bucket 19; our bound 25 ≥ 10 respects it), record codes
`M = 108, 367, 1109, 3686` at `d = 4,5,6,7` (re-verified independent).

Summary verdict: every algebraic/auxiliary-polynomial operation below is **global in all
d coordinates** (it counts monomials / tensor slices / grid points / zero-sum structures
over the whole product, not `O(1)`-vertex conditioning).  Every one that is closed in
Buckets 6/11 transfers only with a non-θ-beating quantitative bound; the one genuinely new
exact computation (Operation 3, multidegree/downset Hilbert function) breaks the total-degree
assumption of Bucket 11 and improves the polynomial-method bound from `7^d` (total degree)
to `5^d` (multidegree), but is **killed** because `5 > vartheta(C7)`, and it coincides with
the known `d`-dimensional circulant minrank floor `>= 5^d` (Buckets 2/16 lane; cycles 8/9/17).

---

## Operation 1 — Croot–Lev–Pach–Tao slice rank / partition rank

**(a) Operation / invariant.**  A `k`-variable polynomial `P(x^(1),...,x^(k))` over `F_7`
on `(F_7^d)^k` that is nonzero on the diagonal and vanishes on pairwise non-adjacent
non-diagonal `k`-tuples restricts to a diagonal tensor on `I^k`, so `|I| <= srank(P)`.
Tao's symmetric splitting of total degree `D` gives
`|I| <= sum_{r=1}^k N(floor(D/k))` with `N(m) = #monomials of degree <= m` in one `d`-block,
i.e. rate `k * Γ_7(D/(kd))` where `Γ_7(m) = min_{0<u<=1} u^{-m}(1+u+...+u^6)`.
Global in `d`: the monomial count is a `d`-fold exponential; every coordinate is summed
simultaneously by the polynomial vanishing condition.

**(b) Closest closed buckets / specific assumption.**  Bucket 11 (CLP/Tao slice rank on
`F_7^d`), Bucket 8 (characteristic-`p` `P_3` slice rank).  Closed assumption: the
*univariate total-degree budget* `D` with a **balanced symmetric split** `D/k` to every
block, and (Bucket 8) a scalar flattening rank over `F_p`.

**(c) Transplant to Θ(C7).**  Killed.  Alon–Füredi (Thm A25.1b, `cycle25_algebra.md:92-113`)
forces `D >= 4d` for every `k>=2`: fix all blocks but the first to `0`, then
`g(y)=P(y,0,...,0)` vanishes on the grid `{0,2,3,4,5}^d \ {0}` and `g(0) != 0`, so the
Combinatorial Nullstellensatz gives `deg g >= 4d`.  Therefore the best possible Tao rate is
`k Γ_7(4/k)`: `k=3` gives `4.800575^d`, `k=4` gives `3.965093^d`, both `> 3.317667^d`.
The exact `d=1` minima over `F_7` are `D_min(k=2)=4`, `D_min(k=3)=10`, `D_min(k=4)=14`
(`cycle19_packing.md:28`), giving `Γ_7(2)=6.156205` and `Γ_7(10/3)=7.000000` — even worse.
Bucket 8's `P_3`-tensor flattening ranks are `4,4,5` (C5) and `6,6,7` (C7) with
`minrk_F(C7)=4` via diagonal Haemers minors; order-`k` tensors cannot cancel the diagonal.  Any transplant must break
the diagonal/minrank floor, which is already sealed at `>= 4 > vartheta`.
Calibration: C5 `alpha(C5^2)=5` gives `5 <= Γ_5(...)`-type bound `> sqrt(5)`; not killed.

**(d) Calibration.**  C5: `k=3` `D_min=6` over `F_5`, `Γ_5(2) ≈ 3.834 > √5 = 2.236` (no kill).
C7: `4.800575^d > 3.317667^d` and `7.000000^d > 3.317667^d`; `|I_2| = 10 <= 11.0069`.
Smallest falsifying instance for any claimed sub-θ CLP bound: `d=2, D<=?` already impossible
since `Γ_7(4/3)^2 > 11`.

---

## Operation 2 — Combinatorial Nullstellensatz / Alon–Füredi grid-root count

**(a) Operation / invariant.**  If `P` has degree `<= Σ(|B_i|-1)` and vanishes on the whole
grid `B_1×...×B_d` except one point, then `P` is determined at that point by the coefficient
of `∏ x_i^{|B_i|-1}` (Lagrange/CN coefficient formula), so a nonzero value forces
`deg P >= Σ(|B_i|-1)`.  Applied to `B = {0,2,3,4,5}` (the closed non-neighbourhood of 0 in
C7) this is `deg P >= 4d`.  Global in `d`: the product grid has `5^d` points and the degree
bound grows linearly in `d`.

**(b) Closest closed buckets / specific assumption.**  Bucket 11, Bucket 6 (higher-degree
polynomial/tensor cones); also G33(a)'/G35/G41 in `upper_attack_v6`.  Closed assumption:
the vanishing certificate is tested against a **single product grid** and measured by one
total degree; multiplicity versions (`∂^δ F`) are the already-sealed fixed-`s` multiplicity
CLP extension.  It sees only the box `{0} ∪ N`, not the cyclic adjacency structure.

**(c) Transplant to Θ(C7).**  Survives as an exact theorem but is quantitatively killed.
As a dimension bound with total degree `D=4d`, the space of reduced monomials of degree
`<=4d` has exponential rate `Γ_7(4)=7` (all of `F_7^d` asymptotically); combined with Tao
splitting it yields `>= 4.800575^d`.  Our Operation 3 sharpens the *same* vanish-on-grid
condition to a multidegree/downset boundary of exactly `5^d`, still `> 3.317667^d`.
The floor `deg >= 4d` is tight (attained by `∏_j ∏_{a∈N}(x_j-a)`), so no choice of grid
weights can beat it.  Calibration C5: analog grid `{0,2,3}`, floor `2d`, matching
`q5(t)=(t-2)(t-3)`; does not kill `alpha(C5^2)=5`.

**(d) Calibration.**  C5: grid `{0,2,3}^d`, `deg >= 2d`; `d=2` total-degree first feasible
`D=4` with 15 monomials (exact, `output.json`), bound 15≥5.  C7: `d=2` first feasible
`D=8` with 39 reduced monomials; `D<=7` infeasible (34 monomials, full rank 34).
Smallest falsifying instance of the total-degree bound: none below `4d` (matches AF).

---

## Operation 3 — Multivariate CN / multidegree downset & translate-space Hilbert function (original exact test; breaks total-degree assumption of Bucket 11)

**(a) Operation / invariant.**  Instead of measuring `P` by a single total degree, give the
function space `V_d = F_7[x_1..x_d]/(x_j^7-x_j)` its full monomial downset structure.
For a feasible `P` (P(0)≠0, vanishing on all non-edges `F_7^d \ D_d`):
- `B(P) = |↓supp(P)|` is the dimension of the coordinatewise-downward closure of its
  reduced support; every translate `τ_a P` lies in that closure, so `|I| <= B(P)`.
- `T(P) = dim span{τ_a P : a∈F_7^d} = rank of convolution by P` is the sharper Hilbert
  function of the principal translation module; `T(P) <= B(P)` and again `|I| <= T(P)`
  because `τ_a P` evaluated at `b∈I` is `P(0) δ_{a,b}`.
- `B_d := min_P B(P)`, `T_d := min_P T(P)`.
This acts on all `d` coordinates simultaneously (the downset is a subset of `[0..6]^d`).

**(b) Closest closed buckets / specific assumption.**  Bucket 11 (and Bucket 6).
Specific closed assumption broken: the **total-degree budget** (only the total degree `D`
of the fitting polynomial, counted via `{#monomials: |α|<=D}`).  We replace it by the exact
**multidegree/downset** (and the even sharper translate-space rank), i.e. weight every
coordinate arbitrarily, without symmetric splitting.  Prior art overlap: the `d`-dimensional
circulant minrank `>=5^d` (cycles 8/9/17, `algebra_stage6_report.md:36`,
`cycle9_algebra.md:43`) is the dual form of `T_d = 5^d`; the novelty here is the explicit
Hilbert-function/downset formulation, the exact `d=2` enumeration, and the total-degree
improvement 7^d → 5^d.

**(c) Transplant to Θ(C7): exact theorem and kill.**

**Theorem (exact, written proof).**  For every `d>=1`,
`T_d = B_d = 5^d`.

*Proof.*
(i) *Reduction to the group algebra.*  Identify `F_7^d` with the group algebra
`A = F_7[X_1,...,X_d]/(X_j^7-1)`; `G_P = Σ_x P(x) X^x`.  Translation is multiplication by
`G_P`, so `T(P) = rank(M_{G_P})`.  Since `P` is supported on `D_d = {0,±1}^d`,
`G_P ∈ W_d := span{X^a : a∈{0,1,6}^d} = V^{⊗d}` with `V = span{1, X, X^6}`.
(ii) *Leading forms.*  Put `s_j = X_j-1`, so `A ≅ R = F_7[s_1,...,s_d]/(s_1^7,...,s_d^7)`.
In `R`, `V = span{1, s, s^2 u(s)}` with `u(s)=1-s+s^2-s^3+s^4` a unit (`(1+s)^6 - 1 + s = s^2 u(s)`),
so `V` has an adapted basis of orders `0,1,2` with leading symbols `1, s, s^2`.
Consequently the leading form of order `m` of any element of `W_d` lies in
`H_m = span{s_1^{k_1}...s_d^{k_d} : k_i ∈ {0,1,2}, Σ k_i = m}`, and `W_d ∩ (s)^m = 0`
for `m>2d`.
(iii) *Rank floor.*  If `G_P(1,...,1) != 0`, `G_P` is a unit and `rank(M_{G_P}) = 7^d >= 5^d`.
Otherwise let `m>=1` be its order and `h_m ∈ H_m` its nonzero leading form.  The matrix
of `M_{G_P}` in the degree filtration is block upper triangular with diagonal blocks
`M_{h_m}: R_j → R_{j+m}`; hence `rank(M_{G_P}) >= rank(M_{h_m})`.  Take any monomial order
and let `u = LM(h_m)`, with exponents `u_i <= 2`.  For all `α ∈ {0,...,4}^d`, the product
`s^α h_m` has all exponents `α_i+k_i <= 6`, so no relation `s_i^7` occurs; its leading
monomial is `s^{α} u`, and these `5^d` monomials are distinct.  Hence the `5^d` products
`s^α h_m` are linearly independent in `(h_m) ⊆ R`, giving `rank(M_{h_m}) >= 5^d`.
Therefore `T(P) >= 5^d` for every feasible `P`, and `B(P) >= T(P) >= 5^d`.
(iv) *Attainment.*  Let `q(t)=∏_{a∈{2,3,4,5}}(t-a) = t^4+t^2+1 ∈ F_7[t]`
(`q(0)=1`, `q(t)=0` on `N={2,3,4,5}`, and `q` is nonzero on `{0,±1}`).
Then `P*(x_1,...,x_d)=∏_j q(x_j)` is feasible (`P*(0)=1`, any non-edge has a coordinate in
`N` so `P*` vanishes there).  Its group-algebra element is
`G=(Σ_{t∈F_7} q(t) X^t)^{⊗d}`.  In `d=1` the `7×7` matrix `q(t-a)` over `F_7` has rank
`5` (exact computation; equivalently `Σ q(t) X^t` has order 2 and principal ideal
dimension 5 in `F_7[s]/(s^7)`), so `rank(M_G)=5^d`.  Its support is `{0,2,4}^d`, whose
downward closure is `{0,...,4}^d` of size `5^d`, so `B(P*)=5^d`. ∎

*Consequences.*  Every independent set `I ⊂ C7^{boxtimes d}` obeys
`|I| <= T_d = B_d = 5^d`, hence `Θ(C7) <= lim_d (5^d)^{1/d} = 5`.
This is a strict exponential improvement of the total-degree/Alon–Füredi dimension bound
(rate `7`, and `d=2`: 39 monomials for `D=8` versus 25 for the optimal downset), and it
also beats the naive unreduced count `C(5d,d) ~ 12.2^d`.  It is however **strictly vacuous**
against `vartheta(C7)=3.317667`: `5 > 3.317667` (factor `1.507` per copy), and it is not a
new spectral point — it is the polynomial-side shadow of the known circulant-minrank floor
`>=5^d` (Bucket 2/Haemers-rank lane).  **Verdict: killed.**

*Exact computational evidence (`script.py`, `output.json`).*
- `d=1`: feasible `P` space `{P(0)=1, P(2..5)=0}` (49 elements); min translate rank `5`
  (`5:1, 6:6, 7:42`); `q` attains it.
- `d=2`: exhaustive over all `3432` downsets of `[0..6]^2` gives
  `B_2 = 25`, **unique minimizer** `h=(4,4,4,4,4,-1,-1)` = box `{0,...,4}^2`
  (the support of `q(x)q(y)`).  Total-degree downsets: `D<=7` infeasible (in particular
  `D=7`, `|Λ|=34`; the prior `SLICE_RANK_PROBE_2026-12-17.md:19-21` claim of a degree-7
  nullspace is refuted), first feasible `D=8` with `|Λ|=39` (Alon–Füredi `4d=8` tight).
  Local-ring analysis of `W_2`: `dim W_2∩(s,t)^m = [8,6,3,1,0]` for `m=1..5`;
  leading-form spaces `H_1,H_2,H_3,H_4` have dims `2,3,2,1` and projective rank
  distributions `{42}`, `{35:8,36:49}`, `{30:8}`, `{25:1}` respectively, so
  `T_2 = 25`, attained by `q(x)q(y)` (translate rank 25).
- `d=3`: `dim W_3∩(s,t,u)^m = [27,26,23,17,10,4,1,0]` for `m=0..7`, max order `6`;
  `H_m` dims `[3,6,7,6,3,1]` for `m=1..6`; monomial leading forms have ranks
  `[294,245,210,175,150,125]`, so the theorem's universal lower bound `5^3=125` is attained
  by `s^2t^2u^2` (`∏ q`), exactly the `125` in `cycle9_algebra.md:43`.
- The theorem's proof covers every `d`; the script checks `d=1,2,3` explicitly and
  `5^d` for `d=1..7`.

**(d) Calibration on C5 (must not kill C5) and C7.**
For `C5` (`p=5`, non-neighbourhood `{2,3}`, `D_1={0,±1}`):
`q_5(t)=(t-2)(t-3)=t^2+1`, `q_5(0)=1`, `q_5=(1,2,0,0,2)`;
1D `min translate rank = 3` (49 feasible polynomials; `q_5` attains 3);
`d=2`: exhaustive over 252 downsets gives `B_2 = 9` unique box `(2,2)`, attained by
`q_5(x)q_5(y)`; total-degree first feasible `D=4` with 15 monomials.  `9 >= 5 =
alpha(C5^{boxtimes 2})` and `9 >= (√5)^2`; rate `sqrt(9)=3 > √5 = 2.236`, so C5 is not
killed and the operation is consistent with `Theta(C5)=√5`.  For `C7`:
`B_2=T_2=25 >= alpha(C7^2)=10` and `25 >= vartheta(C7)^2 = 11.006916`; rate `5 > 3.317667`.
Smallest falsifying instance of any claim that this multidegree operation beats `vartheta`:
`d=2`, where the exact optimum is `25 > 11.006916` (already vacuous).

---

## Operation 4 — Chevalley–Warning / Ax–Katz / Olson zero-sum

**(a) Operation / invariant.**  If `I ⊆ F_7^d` is the common zero set of polynomials
`P_1,...,P_m` with `Σ deg P_j < d`, then `7 | |I|` (Chevalley–Warning); more generally
Ax–Katz bounds `ν_7(|I|)` via `Σ deg P_j`.  Olson/zero-sum: subsets of `Z_7^d` of large
density contain forbidden zero-sum/difference patterns.  Global in `d`: divisibility and
`v_7` constraints apply to the whole `7^d` cube.

**(b) Closest closed buckets / assumption.**  Bucket 11/12, Bucket 8 (characteristic `p`).
Closed assumption: the set is an arbitrary algebraic zero locus whose defining-degree sum
is small; for a general set no such low-degree equations exist.  In `F_7^d` every function
has reduced degree `<= 6d`, and the indicator polynomial of an independent set has a rigid
top-coefficient law.

**(c) Transplant to Θ(C7).**  Killed.  Thm A25.2 (`cycle25_algebra.md:114-136`):
the reduced indicator `F_I` has `[x_1^6...x_d^6] F_I = (-1)^d |I| mod 7`, so if `7 ∤ |I|`
then `deg F_I = 6d` (maximal): no low-degree zero-locus description exists.  The record
codes have `|I| mod 7 = 108≡3, 367≡3, 1109≡3, 3686≡4 ≠ 0`, so their indicators have full
degree `6d`; CW/Ax–Katz give no constraint.  For `7 | |I|`, the Galois Chevalley–Warning
bound caps at `7^{2/3}=3.659306 > vartheta` (`STAGE29...:70,114`; Lean
`LinearPrimeCayley.lean:37-44` gives linear rate `1/3`).  Olson zero-sum in `Z_7^d` gives
only polynomial-size / `7^d`-scale bounds for avoiding the entire set `D_d\{0}` (whose
complement has density `1-(3/7)^d→1`).  Calibration C5: `alpha(C5^2)=5≡0 mod5`, so the
divisibility lane is consistent and gives nothing below √5; C5 not killed.

**(d) Calibration / smallest falsifier.**  Any independent set of size not divisible by 7 is
automatically maximal-degree; the smallest example is `I={0,2,4}⊂C7`, `|I|=3`, `deg F_I=6`
(full).  No Chevalley–Warning contradiction at `|I|=10` (`d=2`, `10≡3 mod7`).

---

## Operation 5 — Stepanov / Bombieri multiplicity method on Z_p^d

**(a) Operation / invariant.**  Build an auxiliary polynomial `F` with high-order zeros
(multiplicity `m` via Hasse derivatives) on the forbidden configurations and degree
`< (number of zeros counted with multiplicity)`; a nonzero derivative at one point gives
a contradiction.  Stepanov's method bounds additive-character / difference-set sizes on
`Z_p^d`; global in `d` through root-counting over the whole product.

**(b) Closest closed buckets / assumption.**  Bucket 11/12 (growing-degree polynomial
method); also `EXTERNAL_FRONTIER_AUDIT.md:79-84` item I2 (Stepanov–Bombieri + tensor rank).
Closed assumption: simple-root/vanishing degree budget with scalar degree; multiplicity
`m` raises the effective degree by a factor (Hasse derivative `∂^δ F` of order `|δ|`).

**(c) Transplant to Θ(C7).**  Killed / no gain.  The existing audit
`upper_attack_v6/gen11/fourier/gen11_phase_d.md:19-29` (Thm G33(a)') already runs Hasse
multiplicity on the grid `{0,2,3,4,5}^d`: if some `∂^δ F(0)≠0` with `|δ|<=2s-2`, then
`H=∂^δ F` vanishes on the grid with `H(0)≠0`, forcing `deg F >= (p-3)d + |δ|`; the
resulting slice-rank base is at least `6.156205` for all fixed `s>=2` (actually
`6.7254 → 6.75`), strictly above `vartheta`.  Scaling `s=αd` needs super-linear degree
`Θ(d^2)` for the known shell-patching constructions (`gen11/redteam/diagnosis_fourier.md:39-40`;
`gen12/fourier/gen12_proposal.md:42`), so the exponential base cannot improve.  A plain
Stepanov polynomial on `F_7^d` has at most `deg` roots per line but the forbidden set is
all `(3^d)`-dense directions; root counting with multiplicities cancels in the ratio
`#zeros/deg`.  Calibration C5: same conclusion, no violation of `alpha(C5^2)=5`.

**(d) Calibration.**  `d=1`: degree-4 `q` is the optimal simple-root witness (4 roots on
`N`), multiplicity `m` would require degree `>=4m` to keep `Q(0)≠0`; rate unchanged.
Smallest falsifier: any Stepanov inequality forcing `|I_d| < (√5)^d` on C5 would kill C5
and is impossible since `alpha(C5^d)=(√5)^d` (even `d`).  On C7 the method is at best
`>=6.156^d > vartheta^d`.

---

## Operation 6 — Dimension of polynomial space / Reed–Muller (total-degree count)

**(a) Operation / invariant.**  If `P` vanishes on non-edges with `P(0)≠0`, the translates
`{τ_a P : a∈I}` are linearly independent polynomials of degree `<=D`, so
`|I| <= #{α∈[0,6]^d : |α|<=D}` (Reed–Muller / truncated polynomial dimension).  Global
in `d`: binomial monomial counts over all coordinates.

**(b) Closest closed buckets / assumption.**  Bucket 11 (exact `D_min` computation over
`F_7`), Bucket 6.  Closed assumption: `P` is graded only by total degree `D`; the test is
`D >= 4d` via Alon–Füredi and the count `C(D+d,d)` (or reduced `#monomials`) grows with
rate `Γ_7(D/d)`.  This is the "before" version of Operation 3.

**(c) Transplant to Θ(C7).**  Killed.  `D_min = 4d` exactly (Alon–Füredi tight), so the
reduced count has rate `Γ_7(4)=7` (trivial `7^d`); even the non-reduced count
`C(5d,d)~(3125/256)^d=12.2^d` is worse.  For the `k`-tuple tensor version the same count
with Tao splitting gives `3·Γ_7(4/3)^d = 3·4.800575^d > vartheta^d`.  The exact `d=2`
falsification of the prior probe: `D=7` has 34 reduced monomials and full column rank
(no nullspace), first feasible `D=8` with 39.  C5 calibration: `D_min=2d`, count rate
`Γ_5(2)=3.83 >√5`; `d=2` first feasible `D=4`, 15 monomials, `>=5`.

**(d) Calibration.**  C5 `D_min=2d`; C7 `D_min=4d`; both also satisfy
`alpha(C5^2)=5<=15`, `alpha(C7^2)=10<=39`.  Smallest falsifier: a nonzero reduced
polynomial of total degree `<4d` vanishing on the grid `B^d\0` with nonzero value at 0
(nonexistent by CN).

---

## Operation 7 — Auxiliary polynomial certificate for the cube difference set `(I-I)∩{0,±1}^d={0}`

**(a) Operation / invariant.**  Explicitly produce coordinate-factorized auxiliary
polynomials `P(x)=∏_{j=1}^d q(x_j)` (`q(t)=∏_{a∈{2,3,4,5}}(t-a)`) or finite-field Fourier
certificates (`\hat 1_I`, group-algebra idempotents) that witness the forbidden cube
difference set.  Global in `d`: `P` factors over all `d` coordinates; the group algebra
element `Σ P(x)X^x = (Σ q(t)X^t)^{⊗d}` is a pure `d`-fold tensor power.

**(b) Closest closed buckets / assumption.**  Bucket 6 (product polynomial cones),
Bucket 11, Bucket 2 (circulant minrank).  Closed assumption: the certificate uses only
single-coordinate marginals / a product ansatz; its ideal dimension is a `d`-fold product
`5^d`, and its Fourier transform is a pure tensor power.

**(c) Transplant to Θ(C7).**  Killed quantitatively, and it is exactly the extremal object
of Operation 3: `P*` attains `B_d=T_d=5^d` and its convolution matrix has rank `5^d`.
No non-product certificate can improve `T_d` by the theorem.  The certificate proves the
valid bound `|I| <= 5^d` but not `|I| < (varth. - ε)^d`.  Calibration C5: `q_5(t)=t^2+1`
gives `3^d` certificate (`d=2` size 9), `9 >= 5`, does not kill C5.

**(d) Calibration.**  C5: `q_5` values `[1,2,0,0,2]`, 1D rank 3, d=2 rank 9.
C7: `q` values `[1,?,0,0,0,0,?] = q(t)=t^4+t^2+1 → [1,3,0,0,0,0,3]` (mod 7:
`q(0)=1,q(±1)=3`), 1D rank 5, d=2 rank 25.  Smallest falsifier: any feasible `P` with
`T(P)<5^d` (proved impossible) or any independent set `>5^d` (impossible).

---

## Operation 8 — Polynomial partitioning (Guth–Katz sign/zero-cell decomposition)

**(a) Operation / invariant.**  Partition the ambient space by the sign/zero pattern of a
degree-`D` auxiliary polynomial into `O(D^d)` cells (over `R`) and bound the number of
independent points per cell; global in `d` through the cell-count polynomial in `D`.

**(b) Closest closed buckets / assumption.**  Bucket 11/12 (growing degree `D`),
Bucket 18 (global Fourier structure).  Closed assumption: over a finite field `F_7^d` with
`7` small, a nonzero polynomial can vanish on nearly the whole space (e.g.
`1 - ∏(x_j - x_j^0)^6` is a delta-type polynomial of degree `6d`), so the zero set can
contain an arbitrary large subset and cell counts do not control independent sets;
moreover `F_7^d` has no incidence/volume geometry to apply the polynomial-partitioning
theorem (which is a real Euclidean incidence result).

**(c) Transplant to Θ(C7).**  Killed as stated; to get a finite-field analogue one must
pass to Chevalley–Warning / Reed–Muller degree bounds (Operations 4/6), which are already
closed above `varth.`  No known construction yields a sub-θ rate.  C5 calibration:
likewise vacuous; does not kill C5.  Prior-art: `W1_OPALG.md:20-30`,
`stage29_GRAND_HISTORY_POSTMORTEM.md:139-146` list non-linearizable `F_7^n` AG as white
space with no construction.

**(d) Calibration.**  On `C7^1` a degree-`D` polynomial partitions 7 points into at most
7 cells — no improvement over `varth`; on `C5^1` same.  Smallest falsifying instance for
any claimed polynomial-partitioning bound: `d=1` where `|I|<=3` is already sharp.

---

## Operation 9 — Alon–Tarsi (Combinatorial Nullstellensatz coefficient / list-colouring method)

**(a) Operation / invariant.**  Alon–Tarsi extracts a nonzero coefficient
`[x_1^{d_1}...x_n^{d_n}] F` via a signed sum over permutations/orientations of a graph;
it proves existence of list colourings/transversals and can produce grid-root
non-vanishing certificates.  Global in `d`: the coefficient extraction runs over all
`d` coordinates simultaneously.

**(b) Closest closed buckets / assumption.**  Bucket 11/6 (polynomial coefficient method);
`HISTORICAL_BASELINE_V2.md:173-203` lists "CLP/Alon–Tarsi/Hilbert lanes" as closed.
Closed assumption: the object being certified is a colouring/choosability coefficient, not
an independent-set upper bound; the coefficient method only gives lower bounds on
`chi`/list-chromatic numbers, which for Cayley graphs of `F_7^d` are polynomial/constant
and cannot certify `alpha < varth.^d`.

**(c) Transplant to Θ(C7).**  Killed: Alon–Tarsi is an existence (lower-bound) tool and
does not supply an upper bound on `|I|`; the graph `C7^{boxtimes d}` is vertex-transitive
with `omega=2`, and known list-chromatic results give nothing sub-θ.  At best it can
produce another auxiliary polynomial fitting the grid, which by Operation 2 gives the
same `deg >= 4d` floor and by Operation 3 the same `5^d` dimension bound.  C5: no
violation of `alpha(C5^2)=5`.

**(d) Calibration.**  `C7^1`: `chi_f=3.5`, `varth=3.3177`; any Alon–Tarsi bound on
`C7^{boxtimes d}` is an integer/ceil `>= varth` and cannot beat it.  Smallest counterexample
to claiming Alon–Tarsi proves an upper bound: `C5` itself (`chi_f=2.5 >√5`).

---

## Operation 10 — Delsarte polynomial / association-scheme LP on `Z_7^d`

**(a) Operation / invariant.**  A degree-`D` dual polynomial `P` on the Hamming /
`Z_7^d`-translation association scheme with `P(0)>0` and `P(x)<=0` on forbidden
differences gives an LP bound on `|I|` via positive-definite Fourier coefficients; global
in `d` (Fourier on `F_7^d`).

**(b) Closest closed buckets / assumption.**  Bucket 10 (non-self-dual matrix cones /
Delsarte LP = `varth'` = `varth` on `C7`), Bucket 3 (Hilbert/PSD), Bucket 18.
Closed assumption: the Boolean/independent-set constraint is replaced by a
nonnegative-entrywise (Delsarte) relaxation `X >= 0`/PSD; on `C7` the optimal theta matrix
`X_th` is entrywise nonnegative, so Delsarte LP = `varth` identically (map Bucket 10).

**(c) Transplant to Θ(C7).**  Killed as a spectral point; any genuinely new Delsarte
polynomial must break the `X>=0`/association-scheme symmetry and is then no longer a
valid LP (or is a fixed-level Lasserre SDP -> Bucket 27 asymptotically `varth`).  Higher
multidegree Fourier polynomials are covered by Operations 3/6 and yield `5^d > varth^d`.
C5: Delsarte LP gives `sqrt(5)` exactly; our bound `9` at d=2 does not kill C5.

**(d) Calibration.**  `C7`: `Delta`-LP `= varth = 3.317667...`; `C5`: `=√5`; neither is
beaten.  Smallest falsifier: a Delsarte dual polynomial on `C7` with value `<varth`
(nonexistent, since LP = varth).

---

## Consolidated closed-bucket map

| Operation | Closest buckets | Closed assumption broken? | C7 result | C5 calibration | Verdict |
|---|---|---|---|---|---|
| 1 CLP/Tao slice rank | 11, 8 | no (total degree D; diagonal rank floor) | `>=4.8006^d` (AF), exact `7^d` | `>=3.83^d>√5`, safe | killed |
| 2 Alon–Füredi / CN grid | 11, 6 | no (single total degree on product grid) | `deg>=4d`, count rate 7 | `deg>=2d`, safe | killed |
| **3 multidegree downset / Hilbert function** | **11, 6** (+2 overlap) | **yes: replaces total degree by exact downset/translate-space; proved `B_d=T_d=5^d`** | **`5^d` (exact), rate 5** | **9 at d=2, rate 3>√5, safe** | **killed (5>varth; dual to known circulant minrank floor)** |
| 4 Chevalley–Warning / Ax–Katz / Olson | 11, 12, 8 | no (zero-locus degree sum; `7∤|I|`⇒deg 6d) | `7^{2/3}=3.659>varth` | safe | killed |
| 5 Stepanov / Bombieri multiplicity | 11, 12 | no (Has secant multiplicity already sealed G33) | `>=6.1562^d` | safe | killed |
| 6 Reed–Muller / total-degree dimension | 11, 6 | baseline for 3 | `D_min=4d` ⇒ rate 7 | `D_min=2d`, safe | killed |
| 7 cube-difference auxiliary certificates | 6, 11, 2 | product ansatz; extremal `5^d` | `T_d=5^d` | `3^d`, `9>=5` | killed |
| 8 polynomial partitioning | 11, 12, 18 | finite-field `F_7` zero sets can be huge; no incidence theorem | vacuous | safe | killed |
| 9 Alon–Tarsi | 11, 6 | existence/coefficient only, not upper bound | none | safe | killed |
| 10 Delsarte polynomial | 10, 3, 18 | `X>=0` LP = `varth` exactly | `=varth` | `=√5` | killed |

**Bottom line for the pod:** the only operation that genuinely breaks a Bucket-11 closed
assumption is Operation 3 (multidegree/downset Hilbert function instead of total degree),
and we proved its exact sharp value `5^d` for all `d` (with the exact `d=2` optimal downset
being the unique box `{0,...,4}^2` of size 25, and falsifying the prior probe's degree-7
claim).  `5 > varth(C7)`, so it is a clean quantitative kill rather than a candidate; in
addition it coincides with the known `d`-dimensional circulant-minrank floor `5^d`, so it
offers no new spectral point.  No Species-1 margin is produced; no candidate directory is
created (`is_candidate=false`, `gate_passed=false`).
