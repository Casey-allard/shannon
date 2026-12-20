# Operator inequalities invoked by the claimed `alpha*(C7^2)=10` proof

Task-7 adversarial audit (`operator-tester`). Date: 2026-12-20.

## 0. Bottom line

* **Verified / proved standard facts (and numerically stress-tested):**
  Powers–Størmer `||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1` for PSD `A,B`; its
  equivalent fidelity form; the reverse upper bound; Hilbert–Schmidt and
  twisted-PSD Cauchy–Schwarz; the unitary variational formula for the trace
  norm; block-PSD Schur-complement Cauchy–Schwarz; block-unitary orthogonality;
  the elementary `||X||_1 <= sqrt(d)||X||_2 <= d||X||_2` norm fact; an explicit
  analytic Lovász-theta dual certificate for `C_n`; and exact Hamming-distance /
  2x2-clique bookkeeping on `C_n^2`.
* **Explicit counterexamples constructed** to eight plausible wrong candidate
  forms, including: dropping the PSD hypothesis in Powers–Størmer (both a
  complex non-Hermitian scalar and a real symmetric indefinite pair), dropping
  the `M >= 0` hypothesis in twisted Cauchy–Schwarz, a missing dimension factor
  in a unitary bound, and applying `||R_B||_1 <= d_B||B||_2` to unrelated
  `R_B, B`.
* **Unavailable from the public manuscript:** the exact definitions of `R_B`,
  `d_B`, `B`, the equation meant by “unitary Cauchy–Schwarz estimate”, the
  Lovász Gram slack, the “halved clique-defect” inequality, the trace-norm
  alternation criterion, and the 25-page proof. The preview is 4 of 25 pages and
  contains no proof, no definitions, no lemma statements and no proof equations; only the headline formulas are displayed (see `source_status.md`).
* **Consequence:** this audit confirms the standard inequalities that a proof of
  this shape would invoke and refutes several easy misstatements; it **does not
  verify or refute** Mergen's claimed `alpha*(C7^2)=10` theorem. The claimed
  numerical bound itself is arithmetically consistent with the known values:
  `theta(C7)^2 = 11.006915699...`, `(7^2-9)/4 = 10`, and the classical Hales
  value is `alpha(C7^2)=10`; similarly for `C9^2`, `theta(C9)^2=19.010381158...`,
  bound `18`, Hales value `18`.

Reproduction: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W
error checks/operator_inequalities.py`; it writes
[`results/operator_inequalities.json`](../results/operator_inequalities.json)
and exits 0. Result: **25 test records, 23 passed, 0 failed, 2
`unavailable`**. Full machine-readable details (trials, worst cases, exact
counterexample entries) are in that JSON; the script is
[`checks/operator_inequalities.py`](../checks/operator_inequalities.py).
The preview text has SHA-256
`f3e3e42ef5d4fd606a3eefda2dc0d7caf8543594f49b07d1eb17ac84edb3d197`.

## 1. Definitions used

These are the standard definitions; they agree with the local definition quoted
in `research/02_discovery_stages/stage13/seminar/pos1_e5.md` (lines 57–58) and
with Beigi's entanglement-assisted model (arXiv:1002.2488):

* `alpha*(G)` is the largest `m` for which there are a finite-dimensional shared
  state and, for each message `a`, a POVM `{E_{a,u}: u in V(G)}` such that Bob's
  unnormalized conditional operators
  `B_{a,u} = rho^{1/2} E_{a,u}^T rho^{1/2} >= 0`
  satisfy `sum_u B_{a,u} = rho` and, for distinct messages `a != b`,
  `B_{a,u} B_{b,v} = 0` whenever `u = v` or `u ~ v` (confusable closed
  neighbourhood).
* `theta(G)` is the Lovász theta number, and `theta(C_n) = n cos(pi/n) /
  (1+cos(pi/n))`; `C_n^2 := C_n boxtimes C_n` is the strong square.
* `||X||_1` is the trace norm (sum of singular values), `||X||_2` is the
  Hilbert–Schmidt/Frobenius norm, and `||X||_F^2 = ||X||_2^2 = Tr(X*X)`.
  `||X||_inf` is the operator norm. All traces are the ordinary unnormalized
  finite-dimensional traces unless stated.
* For PSD `A,B`, write `X=A^{1/2}`, `Y=B^{1/2}`, and
  `G(A,B) = Tr(XY) = Tr(A^{1/2}B^{1/2}) >= 0`,
  `F(A,B) = ||X Y||_1 = Tr sqrt(X B X)`. `F` is the (unnormalized) fidelity.

The preview does not state any equation involving these operators.

## 2. Powers–Størmer inequality

### 2.1 Exact statement and normalization

For all Hermitian positive semidefinite `A,B` on a finite-dimensional Hilbert
space,

```
||A^(1/2) - B^(1/2)||_2^2  <=  ||A - B||_1 .
```

Equivalently,

```
Tr(A) + Tr(B) - 2 Tr(A^(1/2) B^(1/2))  <=  Tr|A-B| .
```

**Normalization checklist.**

* The left side is the *square* of the Hilbert–Schmidt/Frobenius norm
  `||A^(1/2)-B^(1/2)||_2^2 = Tr((A^(1/2)-B^(1/2))^2)`; it is not itself a norm.
* There is **no factor 2** on the left and **no factor 1/2** on the right in
  this statement. A factor `1/2` only appears in the equivalent fidelity
  difference `Tr(A+B)-Tr|A-B| <= 2Tr(A^(1/2)B^(1/2))`.
* Both sides are homogeneous of degree one under `(A,B) -> (cA,cB)`, `c>0`.
  Therefore normalizing `Tr A = Tr B = 1` changes neither the truth nor the
  optimal ratio. For arbitrary subnormalized POVM elements the unnormalized
  statement is the applicable one.
* The hypothesis `A,B >= 0` cannot be dropped:
  * non-Hermitian 1x1: `z=-1-0.1i`, `w=-1+0.1i` with the principal complex
    square root gives
    `|sqrt(z)-sqrt(w)|^2 = 4.009975124... > |z-w| = 0.2`;
  * real symmetric indefinite: `A=[[2,1],[1,0]]` (eigenvalues `1±sqrt2`),
    `B=[[-2,0],[0,0]]` gives
    `||A^(1/2)-B^(1/2)||_2^2 = 4.561841656... > ||A-B||_1 = 2 sqrt5 =
    4.472135955...`.

### 2.2 Short derivation

Let `X=A^{1/2}`, `Y=B^{1/2}`, `D=X-Y`, `S=X+Y`, and let
`U = sign(D)` (Hermitian unitary, `UD=DU=|D|`). Since `S±D=2X,2Y >= 0`,
we have `-S <= D <= S`. **The tempting matrix inequality `|D| <= S` is false
for noncommuting matrices** (e.g. `S=[[2,1],[1,2]]`, `D=sqrt(3)diag(1,-1)`
has `S±D>=0` but `S-|D|` has eigenvalue `1-sqrt(3)<0`). Instead diagonalize
`D=sum_i lambda_i |i><i|` in an orthonormal eigenbasis. From `-S <= D <= S`,
`|lambda_i| = |<i|D|i>| <= <i|S|i>` for every `i`, and therefore

```
Tr(|D| S) = sum_i |lambda_i| <i|S|i>
           >= sum_i lambda_i^2 = Tr(D^2).
```

Also `X^2-Y^2 = X D + D Y`. Therefore

```
||A-B||_1
 = ||X^2-Y^2||_1
 >= |Tr(U (X^2-Y^2))|
 = Tr(U X D) + Tr(U D Y)
 = Tr(|D| X) + Tr(|D| Y)
 = Tr(|D| S)
 >= Tr(D^2) = ||X-Y||_2^2 .
```

Here `|Tr(U M)| <= ||M||_1` is the unitary variational inequality for the
trace norm (Section 3). The final trace comparison is the eigenbasis argument
above; it does not assert `|D| <= S`.

### 2.3 Related exact inequalities and the fidelity chain

With `G=Tr(A^{1/2}B^{1/2})` and `F=||A^{1/2}B^{1/2}||_1`:

```
Tr(A)+Tr(B)-2F  <=  Tr(A)+Tr(B)-2G = ||A^(1/2)-B^(1/2)||_2^2
                <=  ||A-B||_1
                <=  sqrt((Tr(A)+Tr(B))^2 - 4F^2).
```

The first inequality is `G <= F` (von Neumann's trace inequality), the middle
is Powers–Størmer, and the last is the unnormalized Fuchs–van de Graaf upper
bound. Also

```
||A-B||_1 <= ||A^(1/2)+B^(1/2)||_2 ||A^(1/2)-B^(1/2)||_2
          <= sqrt(2(Tr A+Tr B)) ||A^(1/2)-B^(1/2)||_2 ,
```
and `(sqrt(Tr A)-sqrt(Tr B))^2 <= ||A^(1/2)-B^(1/2)||_2^2`. These are the
exact “two-sided” bounds an alternating trace-norm argument can use.

### 2.4 Numerical audit (seed 20261220)

All ratios are `lhs/rhs` with `lhs=||A^(1/2)-B^(1/2)||_2^2`, `rhs=||A-B||_1`.

| family | trials | max ratio | max `rhs-lhs` | max equiv.-form residual |
|---|---:|---:|---:|---:|
| general complex Wishart PSD, d=2..6 | 400 | 0.708688 | 28.0993 | 1.56e-13 |
| density matrices Tr=1 | 250 | 0.676156 | 0.822510 | 3.66e-15 |
| rank-deficient PSD (ranks 1..d) | 300 | 0.999673 | 23.6776 | 7.82e-14 |
| pure states | 150 | 0.999872 | 0.499357 | 2.89e-15 |
| common scaling c in {0.07,1,4.3} | 225 | 0.729161 | 104.143 | 3.34e-13 |

* No violation anywhere (`max ratio <= 1` up to roundoff). The equivalent form
  `Tr(A)+Tr(B)-2G <= ||A-B||_1` has max residual `3.34e-13`.
* Reverse bound, fidelity chain and Fuchs–van de Graaf upper bound have no
  violation in any family (all recorded in JSON; e.g. max
  `rhs - ||A^(1/2)+B^(1/2)||_2 ||A^(1/2)-B^(1/2)||_2 = -0.000255` in pure states
  and `-0.0243` in general PSD).
* Homogeneity spread across the three scalings = `2.89e-15`.
* Sharpness: `A=diag(1,0), B=0` gives ratio exactly `1`; orthogonal rank-one
  projectors give ratio exactly `1`; a commuting interior pair gives `1/3`.
* A candidate extension with `|A|^{1/2}` (Hermitian, possibly indefinite) was
  also sampled (750 trials, d=2..4): max ratio `0.634715`, 0 violations. It is
  **not** the standard Powers–Størmer inequality and is not used here; recorded
  only to avoid confusing it with the false principal-root extension.

### 2.5 Wrong candidate forms and explicit counterexamples

| candidate | matrices | lhs | rhs | violated? |
|---|---|---:|---:|---|
| `||sqrtA-sqrtB||_1^2 <= ||A-B||_1` | `A=I_2, B=0` | 4 | 2 | yes (ratio 2) |
| `||A-B||_1 <= ||sqrtA-sqrtB||_2^2` | `A=diag(1,0,0), B=diag(1/4,0,0)` | 0.75 | 0.25 | yes (ratio 3) |
| `2||sqrtA-sqrtB||_2^2 <= ||A-B||_1` | `A=diag(1,0), B=0` | 2 | 1 | yes (ratio 2) |
| non-Hermitian principal sqrt | `z=-1-0.1i, w=-1+0.1i` | 4.009975124 | 0.2 | yes (ratio 20.05) |
| Hermitian indefinite principal sqrt | `A=[[2,1],[1,0]], B=[[-2,0],[0,0]]` | 4.561841657 | 4.472135955 | yes (ratio 1.02006) |

The non-Hermitian counterexample is a branch-point discontinuity: as
`eps -> 0`, the principal roots of `-1 ± i eps` approach `-i` and `+i` while
`|-1-i eps - (-1+i eps)| = 2 eps -> 0`.

## 3. Unitary / Hilbert–Schmidt / block Cauchy–Schwarz

The preview supplies no equation for its “unitary Cauchy–Schwarz estimate”.
The following are all standard candidates; all were proved and stress-tested.
Which one appears in the unavailable proof is not determined.

### 3.1 Candidate lemmas and derivations

1. **Hilbert–Schmidt Cauchy–Schwarz.**
   For all complex matrices `X,Y`,
   `|Tr(X*Y)|^2 <= Tr(X*X) Tr(Y*Y)`, equality iff `X,Y` are proportional.
   This is the ordinary Cauchy–Schwarz inequality for the HS inner product;
   it gives `|<U X V, Y>| <= ||X||_2||Y||_2` for unitaries `U,V`.
2. **Trace-norm variational formula.**
   For any matrix `X`, `||X||_1 = max_{U unitary} |Tr(U X)|`. If
   `X = U_SVD diag(s) V*`, the polar unitary `U=V U_SVD*` attains the maximum.
   Corollary `|Tr(U X)|^2 <= ||X||_1^2 <= d ||X||_2^2`; the factor `d` in the
   last bound is necessary (take `U=X=I_d` gives `d^2 = d * d`).
3. **Twisted Cauchy–Schwarz (Beigi's matrix-space form).**
   For `M >= 0`, `(X,Y)_M := Tr(X* Y M)` is a positive semidefinite Hermitian
   form, so
   `|Tr(X* Y M)|^2 <= Tr(X* X M) Tr(Y* Y M)`.
   For `M = (S*S)^T` this is the inner product used in Beigi's proof of
   `alpha*(G) <= theta(G)` on `d x d` matrices. When `M=I` it reduces to HS CS.
   `M >= 0` is essential (explicit counterexample below).
4. **Block-PSD Cauchy–Schwarz / Schur complement.**
   If `W=[[A,C],[C*,D]] >= 0`, then
   `C = A^(1/2) K D^(1/2)` with `||K|| <= 1` (on the supports of `A,D`),
   `|x* C y|^2 <= (x* A x)(y* D y)` for all vectors `x,y`, and
   `||C||_1 <= sqrt(Tr A Tr D) <= (Tr A+Tr D)/2`.
   Proof: factor `W=ZZ*` with `Z=[P;Q]`; then `A=PP*`, `C=PQ*`,
   `D=QQ*`, and polar `Q* = K* P*` gives `C=A^(1/2)KD^(1/2)`.
5. **Block-unitary identities.** For a `2x2` block unitary
   `U=[[U11,U12],[U21,U22]]`:
   `U11*U11 + U21*U21 = I`, `U11*U12 + U21*U22 = 0`, and consequently
   `|Tr(U11*U12)| <= ||U21||_2 ||U22||_2`. (Haar trials, residuals below.)

### 3.2 Numerical audit (seed 20261220)

| candidate | trials | measured quantity | result |
|---|---:|---|---|
| HS CS, d=2..6 | 500 | max `|Tr(X*Y)|^2/(||X||_2^2||Y||_2^2)` | 0.787440 |
| unitary sandwich `|<U X V,Y>|` | 500 | max ratio | 0.805355 |
| HS unitary invariance `|<U X V,U Y V>|` | 500 | max absolute residual | 1.07e-14 |
| twisted CS, `M>=0` (incl. singular) | 243 | max ratio | 0.984475 |
| twisted CS `a=<X,X>_M, b=<Y,Y>_M` | 243 | max `|Im a|+|Im b|` | 1.55e-15 |
| trace-norm variational, d=2..5 | 400 | polar `|Tr(UX)|/||X||_1` | min 0.999999999999999, max 1.0 |
| trace-norm variational | 400 | random unitary ratio | max 0.926080 |
| `|Tr(UX)|^2/(d||X||_2^2)` | 400 | max ratio | 0.995657 |
| block-PSD CS, 2+2 and 3+3 blocks | 200 | max of all four ratios | 1.00000000000001 (roundoff at sharp block-unitary family) |
| block-unitary orthogonality, 2+2 and 3+3 | 160 | max unitarity/orthogonality residual | 0.0 |
| block-unitary off-diagonal CS | 160 | max `|Tr(U11*U12)|/(||U21||_2||U22||_2)` | 0.857124 |

The sharp block-PSD equality is attained at `W=[[I,U],[U*,I]]`, where
`||C||_1=||U||_1=d` and `sqrt(TrA TrD)=d`.

### 3.3 Wrong candidate forms

* `|Tr(U X)|^2 <= ||X||_2^2` (omitting the dimension factor) fails at
  `U=X=I_2`: lhs 4, rhs 2, ratio 2. The correct bound is
  `|Tr(UX)|^2 <= ||U||_2^2||X||_2^2 = d||X||_2^2`, and the sharper
  `|Tr(UX)| <= ||X||_1`.
* Twisted CS with indefinite `M=diag(1,-1)`, `X=I_2`, `Y=diag(1,0)` fails:
  `a=0`, `b=1`, `|Tr(X*YM)|^2=1`, so lhs 1 > rhs 0.

## 4. Indefinite remainder: `||R_B||_1 <= d_B ||B||_2`

### 4.1 Exact ambiguity from the preview

The accessible preview contains **no definition** of `R_B`, `d_B`, or `B`.
It only mentions “the Powers–Størmer inequality for generically indefinite
clique remainders”. Therefore the claimed estimate is not directly testable as
stated. The following is what can be proved under natural readings.

### 4.2 What is true

**(a) Universal finite-dimensional norm fact.** For every complex `d x d`
matrix `X`,

```
||X||_1 <= sqrt(rank X) ||X||_2 <= sqrt(d) ||X||_2 <= d ||X||_2.
```

Proof: write singular values `s_i`; `sum s_i <= sqrt(r sum s_i^2)` by
Cauchy–Schwarz, and `r <= d`. The constant `sqrt(d)` is sharp at `X=I_d`.
Numerical audit (500 random matrices, d=2..6): max `||X||_1/(d||X||_2) =
0.703920`; exact full-rank values `1/sqrt(d)` are `0.707107, 0.577350, 0.5,
0.447214, 0.408248` for d=2..6.

**Consequence.** If `R_B=B` (the remainder is the operator itself), the claimed
estimate holds automatically in the stronger form `||B||_1 <= sqrt(d_B)||B||_2`.
Without a relation between `R_B` and `B` it fails: for `d_B=2`,
`R_B=I_2`, `B=10^-3 I_2`, lhs `||R_B||_1=2` and rhs
`d_B||B||_2 = 2*10^-3*sqrt2 = 0.002828427...`, ratio `707.107`.

**(b) Loewner sandwich (indefinite remainder).** If `B >= 0` and
`-B <= R_B <= B` (equivalently `R_B=P-Q` with `0 <= P,Q <= B`), then

```
||R_B||_1 <= Tr B <= sqrt(d_B) ||B||_2 <= d_B ||B||_2.
```

Proof: write `S = sign(R_B)` and use the unitary/variational formula
`||R_B||_1 = Tr(S R_B) = max_{|T|<=I} Tr(T R_B)`. For any Hermitian
contraction `T`, split `T = T_+ - T_-` with `T_± >= 0` and `T_++T_- = |T| <= I`.
Since `R_B <= B` and `T_+ >= 0`, `Tr(T_+ R_B) <= Tr(T_+ B)`. Since
`R_B >= -B` and `T_- >= 0`, `Tr(T_- R_B) >= -Tr(T_- B)`. Hence
`Tr(T R_B) <= Tr((T_++T_-)B) = Tr(|T|B) <= Tr B`. Maximizing the left side over
`|T|<=I` gives `||R_B||_1 <= Tr B`, and Cauchy–Schwarz on eigenvalues gives
`Tr B <= sqrt(d_B)||B||_2`.

Numerical audit: 320 random trials, d=2..5, plus direct Hermitian-interval
samples `R_B = sqrt(B) K sqrt(B)` with `-I <= K <= I`: max
`||R_B||_1/TrB = 0.876656` (direct-interval max `0.982013`), max
`||R_B||_1/(d_B||B||_2) = 0.554077` (direct max `0.668955`), all `<=1`. The
bound `Tr B` is sharp at `R_B=B` (rank-one `B` gives ratio 1).

**Caution:** the stronger operator-order claim `|R_B| <= B` is **false** in
general. Explicit 2x2 rational example: `B=diag(1,2)`, `R_B=[[0,1],[1,-1]]`
satisfies `B±R_B >= 0` (`min eig = 0`) but `B-|R_B|` has minimum eigenvalue
`-0.143765101`. Only the trace-norm inequality is used above; this wrong
candidate operator-order form is recorded in the JSON result and should not be
substituted into an argument.

**(c) PSD remainder.** If `0 <= R_B <= B`, then
`||R_B||_1=Tr R_B <= Tr B <= sqrt(d_B)||B||_2 <= d_B||B||_2`. Audit: 320
trials, max `||R_B||_1/(d_B||B||_2) = 0.421286`.

**(d) Rank/Frobenius hypothesis (the reading that makes the exact constant
`d_B` natural and sharp).** If `rank(R_B) <= d_B` and
`||R_B||_2 <= sqrt(d_B)||B||_2`, then
`||R_B||_1 <= sqrt(rank R_B)||R_B||_2 <= sqrt(d_B)*sqrt(d_B)||B||_2 = d_B||B||_2`.
The bound is sharp at
`R_B=I_{d_B}`, `B=I_{d_B}/sqrt(d_B)` (then `||B||_2=1`,
`||R_B||_1=d_B`). Audit: 500 trials with `rank R<=d`, max
`||R_B||_1/(d_B||B||_2)=0.953715`, sharp d=4 example ratio `1.0`.

This is the cleanest repair of the stated estimate: a `d_B`-dimensional rank
bound plus an independent Frobenius-norm comparison. Neither hypothesis is
available in the preview, so whether the author's `R_B` satisfies them cannot
be checked here. If `d_B` instead denotes something other than the matrix
dimension (e.g. a count of blocks), the normalizations would need the exact
definition.

### 4.3 Suggested verification target for the proof-reconstructor

The missing manuscript should specify:

1. the explicit formula for `R_B` in terms of the POVM operators `B_{m,u}` and
   the shared state `rho` (and whether it is a block operator, an operator on
   Bob's space, or a Gram-matrix block);
2. whether `B` is a PSD operator on Bob's space (possibly `rho` or a compression
   of it), and what `d_B` is (Hilbert dimension, block size, or rank bound);
3. the relation giving `||R_B||_2 <= sqrt(d_B)||B||_2` or a Loewner sandwich,
   without which the estimate is false (counterexample above).

## 5. Hamming-distance Lovász slack / halved clique-defect

### 5.1 Exact combinatorial bookkeeping on `C_n^2`

For odd `n` (tested n=5,7,9), on `G=C_n boxtimes C_n` with `N=n^2` vertices:

| quantity | formula | n=5 | n=7 | n=9 |
|---|---|---:|---:|---:|
| vertices | `n^2` | 25 | 49 | 81 |
| edges | `4n^2` | 100 | 196 | 324 |
| maximal 4-cliques (2x2 blocks) | `n^2` | 25 | 49 | 81 |
| cliques per vertex | `4` | 4 | 4 | 4 |
| fractional clique-cover with weights 1/4 | `n^2/4` | 6.25 | 12.25 | 20.25 |
| ordered Hamming distance 1 pairs | `2 n^2(n-1)` | 200 | 588 | 1296 |
| ordered Hamming distance 2 pairs | `n^2(n-1)^2` | 400 | 1764 | 5184 |
| unordered within-clique side pairs (h=1) | `2n^2` | 50 | 98 | 162 |
| unordered within-clique diagonal pairs (h=2) | `2n^2` | 50 | 98 | 162 |

Verified exactly: every listed 2x2 block is a 4-clique; every edge is in at
least one such clique; every vertex is in four; the weight-1/4 cover has
coverage 1 with residual 0. The **Hamming decomposition identity** for a
symmetric `W` and vector `x` is

```
x^T W x = sum_u W_uu x_u^2
        + 2 sum_{u<v, d_H(u,v)=1} W_uv x_u x_v
        + 2 sum_{u<v, d_H(u,v)=2} W_uv x_u x_v
```

(residual `0` at n=5, `2.84e-14` at n=7, `1.42e-14` at n=9 for random
symmetric `W` with nonedge entries `-1`).

**Clique-incidence / “halving” identity.** A side edge (Hamming distance 1,
adjacent) belongs to two of the 2x2 cliques; a diagonal edge (Hamming distance
2, adjacent) belongs to one. Let `S_clique` be the ordered sum of `W_uv x_u x_v`
over all pairs inside all cliques, and `D_diag` the ordered sum over diagonal
edges. Then the ordered sum over all graph edges `E_ord` satisfies

```
E_ord = (S_clique + D_diag) / 2 .
```

This was checked directly to residual `1.33e-15` (n=5), `1.42e-14` (n=7),
`4.53e-14` (n=9). This is an exact bookkeeping identity: if an argument drops
the “within-clique cross terms” it changes `S_clique`, and if it retains them
it must respect this factor `1/2` and the side/diagonal incidence distinction.
It is **not** a reconstruction of Mergen's “halved defect”.

### 5.2 Explicit theta dual certificate for `C_n`

For odd `n`, `theta(C_n)=n cos(pi/n)/(1+cos(pi/n))`. The circulant symmetric
matrix `W^(n)` with

```
W_ii = theta(C_n)-1,
W_{i,i±1} = e_n := theta(C_n)/(2 cos(pi/n)) - 1,
W_ij = -1  (all nonedges)
```

is PSD and satisfies `W^(n)=theta(C_n) I - J + Y` with `Y` supported on edges.
Indeed its eigenvalues are `lambda_0=0` and, for `k != 0`,
`lambda_k = theta(C_n)+2(e_n+1) cos(2 pi k/n) >= 0`, with equality at
`k=(n-1)/2`; `lambda_0=0` is exactly
`theta(C_n)=2(e_n+1)cos(pi/n)`. Verified for n=5,7,9,11,13: minimum
eigenvalues `0,0,-1.89e-15,-2.26e-15,0`, respectively; edge entries
`0.381966, 0.841166, 1.319955, 1.806849, 2.297916`.

For `C_n^2`, `theta(C_n^2)=theta(C_n)^2` by multiplicativity of theta under
strong product. Arithmetically:

| n | `theta(C_n)^2` | claimed `(n^2-9)/4` | Hales `alpha(C_n^2)` | defect `D=n^2-4 alpha` |
|---:|---:|---:|---:|---:|
| 7 | 11.0069156990 | 10 | 10 | 9 |
| 9 | 19.0103811581 | 18 | 18 | 9 |
| 11 | 29.0122590595 | 28 | 27 | 13 |

For integer `alpha*`, the claimed inequality
`alpha* <= (n^2-9)/4` is equivalent to `D := n^2-4 alpha* >= 9`. For odd `n`,
`D` is `1 mod 4`, so the values below 9 are only `1` and `5`; theta alone
leaves integer `D>=5` possible (`n^2-4 theta(C_n)^2 = 4.97234` at n=7,
`4.95848` at n=9). Thus the claimed improvement over theta is exactly the
exclusion of `D=5`. At n=7,9 the Hales value realizes `D=9` (the upper-bound
conjecture would be tight there); for n>=11 the formula exceeds the Hales
independence number, so those values are not exact.

The phrase “halved clique-defect” is not present in any equation in the
preview. The only concrete halving identities that can be checked without the
manuscript are the `1/2` in the clique-incidence identity above and the factor
`2` between ordered/unordered pair sums; the defect arithmetic above is
independent of the proof.

## 6. Classification ledger

| item | status |
|---|---|
| Powers–Størmer PSD inequality, equivalent fidelity form | **proved standard**, numerically audited |
| Reverse norm bound, `G<=F`, Fuchs–van de Graaf upper bound | **proved standard**, numerically audited |
| HS CS, unitary sandwich, trace-norm variational formula | **proved standard**, numerically audited |
| Twisted CS for `M>=0`; block-PSD CS / Schur factorization; block-unitary identities | **proved standard**, numerically audited |
| `||X||_1<=sqrt(d)||X||_2<=d||X||_2` | **proved standard**, numerically audited |
| Loewner-sandwich remainder estimate, PSD remainder estimate | **proved structural sufficient conditions**, numerically audited |
| `rank R_B<=d_B` and `||R_B||_2<=sqrt(d_B)||B||_2` implies claimed bound | **proved conditional**, sharp |
| `|A|^{1/2}` variant for Hermitian matrices | numerically not refuted (750 trials); not standard/used |
| eight wrong candidate forms in Sections 2.5, 3.3, 4.2 | **explicit counterexamples**, verified in JSON |
| `R_B,d_B,B` exact definitions; actual “unitary Cauchy–Schwarz estimate”; Lovász Gram slack; halved defect; trace-norm alternation criterion | **unavailable / ambiguous** from the 4-page preview |
| claimed full theorem `alpha*(C7^2)=10`, `alpha*(C9^2)=18` | **not verifiable** from public manuscript; only primitive arithmetic consistent |

## 7. Reproduction

Environment: Python 3.15.0, NumPy 2.5.4, macOS arm64; `CUDA_VISIBLE_DEVICES`
empty. The script uses fixed `numpy.random.default_rng(20261220)` streams and
CPU-only dense linear algebra.

```
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error checks/operator_inequalities.py
```

Output written: `results/operator_inequalities.json` (only file written by the
script). Expected stdout ends with
`tests=25 passed=23 failed=0 unavailable=2` and exit status 0.

## 8. Follow-up: reconstructed clique remainder from `proof_reconstruction.md`

After task-7 was first completed, `proof-reconstructor` (task-6) supplied a
defensible reconstruction of a proof-specific remainder in
`notes/proof_reconstruction.md`. It is **not** a quotation from the preview.
In ensemble form,

```
H >= 0,  Tr H = 1,  rho_i^u >= 0,  sum_u rho_i^u = H,
rho_i^u rho_j^v = 0  for i != j and u ~= v  (u=v or u adjacent v).
```

For every 2x2 clique `Q` of `C_n^2`, set

```
A_i(Q) = sum_{u in Q} rho_i^u,   S(Q) = sum_i A_i(Q),
R(Q) = H - S(Q),                  d(Q) = Tr R(Q) = 1 - sum_i Tr A_i(Q).
```

These objects were audited and the results are stored in the JSON under
`tests[remainder_proof_dependent_ambiguity].result.reconstructed_clique_remainder_followup`.

* **Exact double counting.** Since `TrH=1` and each of the `n^2` vertices lies
  in four 2x2 cliques,
  `sum_Q d(Q) = n^2 - sum_i sum_u 4 Tr(rho_i^u) = n^2 - 4m`.
  Hence the claimed theorem `m <= (n^2-9)/4` is *equivalent* to the gap lemma
  `sum_Q d(Q) >= 9`. Numerically verified for `(n,m)` in
  `{(5,1),(5,2),(5,3),(7,1),(7,2),(7,3)}` with arbitrary diagonal ensembles:
  residual `0` (n=5) or `7.1e-15` (n=7).
* **Indefinite explicit clique remainder.** With
  `H=[[1/2,3/10],[3/10,1/2]]`, `A_1=(8/25)e_1e_1`, `A_2=(8/25)e_2e_2`:
  `0<=A_i<=H` (eigenvalues of `H-A_i` are `0, 0.68`), `A_1A_2=0`, but
  `R(Q)=H-A_1-A_2` has eigenvalues `-3/25=-0.12` and `12/25=0.48`, with
  `Tr R(Q)=0.36>0`. So `R(Q)` is **generically indefinite** for nonuniform `H`,
  consistent with the preview's phrase; this is an algebraic clique-level
  example, not a complete protocol witness.
* **Trace defect is nonnegative at clique level.** If `A_i>=0` are pairwise
  orthogonal and `A_i<=H`, let `P_i` be the support projections (mutually
  orthogonal). Then `A_i = P_i A_i P_i <= P_i H P_i`, so
  `sum_i Tr A_i <= sum_i Tr(P_i H P_i) = Tr(H sum_i P_i) <= TrH = 1`.
  Therefore `d(Q)>=0`. Audited on 240 random orthogonal-contraction instances
  (d=2..4): min `d(Q)=0.0491434`, max `H-A_i` Loewner violation `0`.
* **Uniform `H` makes `R(Q)` PSD.** For `H=I/d`, `A_i<=H` and pairwise
  orthogonality give `sum_i A_i <= H` (on the orthogonal supports each
  `A_i<=H`). Audited on 90 random instances: min eigenvalue `0`.
* **No `||R(Q)||_1 <= d_B||B||_2` claim.** In particular, the preview contains
  no such bound for this `R(Q)`. At clique level the only general facts are
  `d(Q)>=0` and `R(Q)` Hermitian; its trace norm is not controlled by
  `d_B||B||_2` without extra structure. The task-7 norm lemmas from Section 4
  apply to `R(Q)` only when one additionally assumes/proves the corresponding
  Loewner or rank/Frobenius relation.
