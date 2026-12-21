# c7-a-w1 — PSD sign-rank / box-secant / negative-obtuse Gram invariants and multiplicative closures

**Agent:** `c7-pod-a/c7-a-w1` (direct worker, Pod A)
**Tree/task:** tree-6be26c8968d658d3, shared task-50
**Date:** 2026-12-21
**Status of this file:** living checkpoint (updated as computations land).

## 0. Summary / verdict (current)

The negative-obtuse PSD sign-rank parameter
`r_+(G)=min{rank X : X PSD, X_ii=1, X_uv<0 for every non-edge uv}`, `Phi_Box(G)=1+r_+(G)`,
is calibrated exactly on `C5` and `C7` (`r_+ = 2`, `Phi_Box = 3`), and the lower-bound
lemma `alpha(G) <= 1+r_+(G)` is proved below.

`Phi_Box` is **not** submultiplicative on the strong product: exactly
`Phi_Box(C7)^2 = 9 < 10 = alpha(C7^2) <= Phi_Box(C7^2)`.
The failure is structural: the Kronecker product of two PSD fitting matrices is
PSD with the right diagonal, but its entry on a pair of non-edges in **both**
coordinates is a product of two negative numbers (positive), not negative.
The same obstruction is certified by a **rank budget**: a strict Gram matrix of
`C7 boxtimes C7` must have rank `>= alpha(C7^2)-1 = 9`, while the tensor product
has rank `4`, the natural affine-sum kernel has rank at most `5`, and the Schur
homogenised lift has rank `8`; none can fit `C7^2`.

New multiplicative candidates examined:

1. **Semiring operator-norm closure** `Phi_op(G)=sup_H Phi_Box(G boxtimes H)/Phi_Box(H)`.
   Laws proved: submultiplicative, monotone on induced subgraphs, and normalized
   (`Phi_op >= alpha`, using empty graphs `E_n`). Evaluation:
   `Phi_op(C5) >= 7/3 > sqrt(5)` and `Phi_op(C7) >= 10/3 > vartheta(C7)`.
   Hence this closure is a valid all-`n` upper bound but is provably **overkill**
   at both calibration graphs; it cannot prove `Theta(C7)<vartheta(C7)`.
   (The `10/3` ratio is already recorded in Stage 18 Thm 3B.1; we re-verified it
   and fixed the normalization proof to use empty graphs, since `Phi_Box(K1)=2`.)
2. **Asymptotic/fractional PSD sign-rank**
   `R(G)=limsup_n Phi_Box(G boxtimes n)^{1/n}`.
   Laws: `R >= Theta >= alpha`, monotone on induced subgraphs; submultiplicativity
   is equivalent to a uniform product inequality for `Phi_Box`.
   At `C7`, `R(C7) >= sqrt(10) = 3.1623 < vartheta(C7)` and `R(C7) >= Theta(C7)`.
   No all-`n` upper bound is known; finite `n=2` does **not** refute it.
3. **Entrywise polynomial / Schur lift obstruction (new elementary no-go).**
   For any bivariate polynomial `f(x,y)=sum_{i,j>=0} c_ij x^i y^j` with `c_ij>=0`,
   the kernel `[f(X_uv,Y_ab)]` is PSD for PSD `X,Y` (Schur powers).  If
   `f(1,1)>0`, one needs `f(x,1)<0` and `f(1,y)<0` for all `x,y in [-1,0)`
   (pairs equal in one coordinate and non-adjacent in the other), and
   `f(x,y)<0` for `x,y in [-1,0)` (both coordinates non-adjacent).  No such
   nonnegative-coefficient polynomial exists: the limit `x->0-` forces the
   constant and `x`-only/y-only coefficients to vanish; then the lowest `x`
   power with positive coefficient and the lowest `y` power with positive
   coefficient must both be odd, making `f(-eps,-eps)>0` for small `eps>0`.
   This blocks the whole natural class of tensor-built Schur-polynomial lifts.
4. **Flat / near-flat band lifts** collapse to Lovász `vartheta` (prior Stage 19
   Thm C2.1–C2.3, Proposed Wall 32).  They give no sub-`vartheta` all-`n` bound.
5. **Rank/inertia variants without PSD** do not repair multiplicativity: the
   sign-product obstruction remains, and dropping PSD destroys the nullity-1
   M-matrix lemma.
6. **PSD contraction lift (Stage-19 NCBC escape) tested and obstructed.**
   For the canonical rank-3 augmentation `a_u=(alpha v_u,1) in R^3` of the
   rank-2 `C7` Gram, with tensor features `z_{u,a}=a_u otimes a_a`, we solved
   the SDP over *arbitrary* PSD contractions `Q` (9x9): maximize the margin
   `m` subject to `z_p^T Q z_p=1` and `z_p^T Q z_q <= -m` on non-edges of
   `C7^2`.  The optimum is
   `m* = -(1-cos(pi/7))/2 = -0.0495155660488... < 0`, i.e. **no** PSD
   contraction of these 9-dimensional tensor features can make all non-edge
   inner products negative.  A verified primal-dual certificate is saved.
   By contrast `C5^2` is feasible in the same ansatz (`m*=0.25`), so the
   calibration passes.  Five random rank-3 strict embeddings of `C7` gave
   negative optimal margins as well (least negative `-0.496`).  This falsifies
   the natural "arbitrary Q instead of constant projection" escape for these
   rank-3 embeddings; it does not cover all possible rank-3 embeddings or
   higher-dimensional lifts (if `r_+(C7^2)=10` exactly, every rank<=9 Gram
   fails automatically by the rank budget).

**Bottom line:** no new all-`n` bound strictly below `vartheta(C7)` was obtained.
The exact obstruction of the PSD sign-rank route is recorded, together with two
fully defined multiplicative closures (one provably overkill, one with an open
all-`n` product/upper-bound lemma). Finite-level numbers are laboratory data, not
bounds on `Theta(C7)`.

## 1. Objects and exact definitions

All graphs are finite simple graphs.  `G boxtimes H` is the strong product:
`(u,a) ~ (v,b)` iff `(u~v or u=v)` and `(a~b or a=b)` and `(u,a)!=(v,b)`.

**Object O1 (PSD sign-rank / negative-obtuse rank).**
For a graph `G=(V,E)`,
```
r_+(G) := min { rank X : X in S^n_+, X_ii = 1 for all i, X_uv < 0 for all non-edges uv }.
```
Equivalently (diagonal congruence), one may use any PSD `X` with
`X_ii > 0` and `X_uv < 0` on non-edges; this is a strict vector colouring of
`\bar G` (rows of a Gram factor `V` normalized to unit length).
`X` is called a *strict Gram matrix* of `G`.
**Box-secant / topology number:**
```
Phi_Box(G) := 1 + r_+(G).
```
For `K1`, `r_+(K1)=1` and `Phi_Box(K1)=2`; for a complete graph `K_n`, `r_+(K_n)=1`.
For the empty graph `E_n`, `r_+(E_n)=n-1`, `Phi_Box(E_n)=n`.

**Object O2 (semiring operator-norm closure).**
```
Phi_op(G) := sup_H Phi_Box(G boxtimes H) / Phi_Box(H),   H over nonempty finite graphs.
```

**Object O3 (asymptotic / fractional PSD sign-rank, capacity form).**
```
R(G) := limsup_{n->infinity} Phi_Box(G^{boxtimes n})^{1/n}.
```
(One may equally use `liminf` for a lower-bound object; the limsup is the
natural upper-bound candidate.)

**Object O4 (banded negative-obtuse Gram families, diagnostic).**
For `0<gamma<=Rho<=1`, let `r_+(G;Rho,gamma)` be the minimum rank of PSD `X`
with `X_ii=1` and `X_uv in [-Rho,-gamma]` for all non-edges (a "flat/near-flat"
family).  `gamma/Rho -> 1` is the flat limit.

## 2. Laws table

| object | domain | normalization | monotonicity | submultiplicativity |
|---|---|---|---|---|
| `r_+`, `Phi_Box` | finite graphs, strong product | `alpha(G) <= 1+r_+(G) = Phi_Box(G)` (proved §3) | `G` induced subgraph of `H` => `r_+(G)<=r_+(H)` | **FALSE**; `Phi_Box(C7^2) >= 10 > 9 = Phi_Box(C7)^2` |
| `Phi_op` | finite graphs | `Phi_op(G) >= alpha(G)` (proved §4.1) | yes, induced subgraphs | **yes** (proved §4.1) |
| `R` | finite graphs | `R(G) >= Theta(G) >= alpha(G)` | yes | open; needs a constant-factor/product inequality for `Phi_Box` |
| band lift `r_+(.;Rho,gamma)` | finite graphs | `alpha <= 1+r_+` | yes | not product-closed; flat limit collapses to `vartheta` (Stage 19) |

## 3. Proved lemma: `alpha(G) <= 1+r_+(G)`

**Lemma 3.1 (obtuse-rank lemma).** Let `X in S^m_+` satisfy `X_ii>0` and
`X_ij<0` for all `i != j`.  Then `nullity(X) <= 1`, hence `rank(X) >= m-1`.

*Proof.*  Put `D=diag(X_ii)>0` and `P = I - D^{-1/2} X D^{-1/2}`.  Then `P` is
entrywise nonnegative (`P_ij = -X_ij/sqrt(X_ii X_jj) > 0` for `i != j`, `P_ii=0`)
and irreducible.  `X = D^{1/2}(I-P)D^{1/2}`.  Since `X>=0`, the spectral radius
`rho(P)<=1`.  If `X` is singular then `1` is an eigenvalue of `P`, so `rho(P)=1`.
For an irreducible nonnegative matrix, the Perron eigenvalue `rho(P)` is
geometrically simple (Perron-Frobenius); hence `dim ker(I-P) <= 1` and
`nullity(X)<=1`.  If `X` is nonsingular, `rank(X)=m`.  In both cases
`rank(X)>=m-1`. ∎

**Corollary 3.2.** `alpha(G) <= 1+r_+(G)`.
*Proof.* For an independent set `I` of size `m`, the principal submatrix
`X_II` is PSD, has positive diagonal and strictly negative off-diagonals.
Every principal submatrix of a PSD matrix is PSD, and `X_II` may be
diagonal-rescaled to diagonal 1 without changing its rank or strict signs.
Lemma 3.1 gives `rank(X_II)>=m-1`; since `rank(X_II)<=rank(X)`,
`m <= 1+r_+(G)`.  Taking the maximum over independent sets gives the claim. ∎

**Sharpness of the constant +1.**  For the regular simplex Gram matrix of `m`
unit vectors in `R^{m-1}` (diagonal 1, off-diagonal `-1/(m-1)`), rank is `m-1`,
so `r_+ >= alpha-1` is tight.  In particular the additive `+1` is not removable
and is exactly what breaks product normalization at `K1`.

## 4. Multiplicative candidates: definitions, laws, proofs, evaluations

### 4.1 `Phi_op` — semiring operator-norm closure (proved laws; overkill C5/C7)

**Lemma 4.1 (laws).** Let `Phi` be any positive function on nonempty finite
graphs with `Phi(G) >= alpha(G)`, monotone on induced subgraphs, and with
`Phi(E_n)=n` for every empty graph `E_n` (here `Phi=Phi_Box`).  Then
```
Phi_op(G) = sup_H Phi(G boxtimes H)/Phi(H)
```
satisfies:
1. *(normalization)* `Phi_op(G) >= alpha(G)`.
2. *(monotonicity)* `G` induced subgraph of `G'` implies
   `Phi_op(G) <= Phi_op(G')`.
3. *(submultiplicativity)* `Phi_op(G boxtimes H) <= Phi_op(G) Phi_op(H)`.

*Proof.*
(1) Take `H=E_n`.  `alpha(G boxtimes E_n)=alpha(G) n`, `alpha(E_n)=n`, and
`Phi(E_n)=n`, so `Phi(G boxtimes E_n)/Phi(E_n) >= alpha(G)n/n = alpha(G)`.
(2) `G boxtimes H` is an induced subgraph of `G' boxtimes H`; apply monotonicity
of `Phi`.
(3) For any `H`,
```
Phi(G boxtimes H' boxtimes H)/Phi(H)
 = [Phi(G boxtimes (H' boxtimes H))/Phi(H' boxtimes H)] [Phi(H' boxtimes H)/Phi(H)]
 <= Phi_op(G) Phi_op(H'),
```
take the supremum over `H`. ∎

**Evaluation at `C5` and `C7` (using exact anchors).**
`Phi_Box(C5)=3`, `alpha(C5^2)=5` (MILP here) gives
`Phi_op(C5) >= 5/3`; using `H=E_n` gives `>=2`; using known
`Phi_Box(C5^2)=7` gives `>=7/3=2.3333... > sqrt(5)=2.2361`.
`Phi_Box(C7)=3`, `alpha(C7^2)=10` (MILP here) gives
```
Phi_op(C7) >= alpha(C7^2)/Phi_Box(C7) = 10/3 = 3.3333... > 3.317667... = vartheta(C7).
```
So `Phi_op` is sound but provably **cannot** yield `Theta(C7)<vartheta(C7)`.
This is the exact same `10/3` obstruction recorded as Stage 18 Thm 3B.1;
our normalization proof above uses `E_n` because `Phi_Box(K1)=2 != 1`.

### 4.2 `R` — asymptotic/fractional PSD sign-rank

**Lemma 4.2.** `R(G) >= Theta(G) >= alpha(G)` and `R` is monotone on induced
subgraphs.  *Proof.* `Phi_Box(G^n) >= alpha(G^n)` for all `n`, so
`limsup Phi_Box(G^n)^{1/n} >= lim alpha(G^n)^{1/n}=Theta(G)`; monotonicity is
from induced subgraphs of powers. ∎

**Evaluation data.**
At `C7`:
`R(C7) >= Phi_Box(C7^2)^{1/2} >= sqrt(10)=3.1623 < vartheta(C7)=3.3177`, and
`R(C7) >= Theta(C7) >= 3.2588407547`.  Trivially `R(C7)<=7` (since
`Phi_Box(G)<=|V(G)|`).  At `C5`: `R(C5)>=sqrt(5)`; finite values
`Phi_Box(C5)=3`, `Phi_Box(C5^2)=7`, and prior `Phi_Box(C5^3)<=21` give
`<=` only finite-level numbers, not a limsup upper bound.
**Submultiplicativity is open.**  It would follow from a constant-factor
product inequality
`Phi_Box(X boxtimes Y) <= C Phi_Box(X) Phi_Box(Y)` (any absolute `C`): then
along `n`-fold products the constant becomes `C^{1/n}->1` and Fekete gives
`R(G boxtimes H)<=R(G)R(H)`.  No such inequality is proved; `Phi_Box(C7^2)>Phi_Box(C7)^2`
does not contradict a constant `C>1`.

### 4.3 Entrywise polynomial kernel no-go (new)

**Lemma 4.3.** Let `f(x,y)=sum_{i,j=0}^D c_ij x^i y^j` with all `c_ij>=0`.
Suppose `f(1,1)>0`.  Then it is impossible that simultaneously
```
f(x,1) < 0  for all x in [-1,0),
f(1,y) < 0  for all y in [-1,0),
f(x,y) < 0  for all x,y in [-1,0).
```
*Proof.*  Since `f(0,1)=sum_j c_0j >=0` and `f(x,1)<0` for `x->0-`, we get
`c_0j=0` for all `j`; similarly `c_i0=0` for all `i`.  Let `i0>=1` be the
least `i` with `c_ij>0` for some `j`, and `j0>=1` least `j` with `c_ij>0`.
From `f(x,1)<0` as `x->0-`, the coefficient of the lowest `x` power must make
`x^{i0}` negative, so `i0` is odd.  Similarly `j0` is odd.  Then the
lowest-order term of `f(-eps,-eps)` as `eps->0+` is
`c_{i0,j0} (-eps)^{i0+j0} > 0` (both odd), so `f(-eps,-eps)>0` for small
`eps>0`, contradiction. ∎

*Interpretation.*  `f(X_uv,Y_ab)` with nonnegative coefficients is a PSD kernel
for any PSD `X,Y` (it is a nonnegative sum of Schur powers `X^{circ i} otimes Y^{circ j}`).
The required sign pattern for a strict Gram matrix of `G boxtimes H` includes
`(x,1)` and `(1,y)` on non-edges and `(x,y)` when both coordinates are
non-edges.  Lemma 4.3 says no such entrywise polynomial kernel works.  For
example `f=x+y-c` has rank at most `r_X+r_Y+1`, and for `C7^2` that is `5<9`.
This does not rule out non-polynomial or non-entrywise PSD contractions; it
rules out a large natural class of tensor-built lifts.

### 4.4 Flat / near-flat band lifts — collapse to `vartheta` (prior)

Stage 19 `wedge_c_c2.md` proves: flat strict colourings (`<v_x,v_y>=-eps`
constant on non-edges) with `k+1` dimensions satisfy `k+1>=vartheta(G)`;
near-flat compactness implies the same in the limit; bilinear Schur lifts with
constant projection need a narrow band whose deviation is amplified by
`(1+rho)/rho>=1/eps` at every iteration, so iteration forces the flat limit and
rate `>=vartheta`.  The `C7^2` finite beat `Phi_Box(C7^2)<=11<vartheta(C7)^2`
cannot be lifted.  Our `C7^2` rank budget gives an even shorter reason for the
specific rank-2 homogenised lift: its rank is `8<9`, impossible.

### 4.5 PSD contraction lift test on `C7^2` (new)

Stage 19 left open whether an *arbitrary* PSD contraction `Q` on the augmented
tensor features `\hat a_u \otimes \hat b_a` could repair the sign failure.
We tested the natural rank-3 augmentation:
```
v_u=(cos(2pi u/7),sin(2pi u/7)),   a_u=(alpha v_u, 1) in R^3,
z_{u,b}=a_u \otimes a_b in R^9,
```
with `alpha>0` chosen so `a_u\cdot a_b<0` on non-edges (three values
`alpha^2=(1+eta)/0.2225209...`, `eta=0.2,0.8,2.0`).  For an arbitrary PSD
`Q in S^9_+`, `G_{p,q}=z_p^T Q z_q` is PSD of rank `<=9`.  We solved
```
max m   s.t.  z_p^T Q z_p = 1 (all p),  z_p^T Q z_q <= -m (all non-edges p<q), Q>=0.
```
Results (`scripts/03_psd_contraction_lift.py`, `scripts/04_contraction_dual_and_embeddings.py`):

- `C7^2`, all three `eta`: optimum `m* = -0.0495155660488...` which matches
  `-(1-cos(pi/7))/2 = -0.04951556604879043` to `~1e-12`
  (`G_max_nonedge_dot=+0.0495155660`).  No strict contraction exists.
  `Q_rank=8`, `G_rank=8` in the returned optimum, but the SDP proves the
  `<=9` contraction class is infeasible as a strict Gram family.
- Primal-dual certificate (`outputs/contraction_dual_certificate_C7sq.npz`):
  dual multipliers `y_p` (diag equalities) and `lambda_uv>=0` (non-edges)
  satisfy `sum lambda=1`, `sum lambda>1e-14`, `S=sum y_p M_pp+sum lambda M_uv`
  has `lambda_min(S) ~ -5.6e-12`, `lambda_max(S)=0.95048`, and
  `sum y_p = -0.04951556604895 < 0`, certifying `m*<=sum y<0`.
- Calibration: `C5^2` in the same ansatz is feasible with `m*=0.25`
  (`G_max_nonedge_dot=-0.25`, `Q_rank=G_rank=8`).
- Five random rank-3 strict embeddings of `C7` (from L-BFGS on `C7` in `R^3`)
  were also all infeasible under the contraction SDP: optimal margin
  `-0.4960` (three seeds with base max non-edge `-0.3829`), `-0.5928`,
  `-0.6901`.

Scope: this rules out arbitrary PSD contractions for these rank-3 embeddings
(and, conditionally on the numerically supported `r_+(C7^2)=10`, any rank-9
Gram construction regardless of embedding).  It does not rule out all
higher-dimensional lifts, nor give an all-`n` multiplicative parameter.

### 4.6 Spectral "box theta" variants (tested; collapse/overkill to `vartheta`)

The theta dual writes `vartheta(G)=min lambda_max(W)` over symmetric `W` with
`W_ii=1` and `W_uv=1` on non-edges.  We tested the natural weakening
`W_uv >= 1` and the operator-norm normalization `||W||_op<=t`, both of which are
tensor-compatible (entries `>=1` multiply to `>=1`; operator norm multiplies
for Kronecker products, and `lambda_max(W_II)>=|I|` for independent sets).
Results (`scripts/06_box_theta_variants.py`, `outputs/06_box_theta_variants.json`):

| graph | theta (=1) | `>=1`, min lambda_max | `>=1`, min `||W||_op` | `W>=0` variant |
|---|---:|---:|---:|---:|
| C5 | 2.236068 | 2.236068 | 2.236068 | 5.000000 |
| C7 | 3.317667 | 3.317667 | 3.317667 | 7.000000 |
| G27 | 9.000000 | 9.000000 | 9.000000 | 27.000000 |
| C5^2 | 5.000000 (theta^2) | 5.000000 | 7.725425 | 25.000000 |

Thus relaxing `=1` to `>=1` does **not** lower the value on the calibration
graphs (it collapses to `vartheta`); the operator-norm variant equals
`vartheta` on C5,C7,G27 and is strictly larger on C5^2; requiring `W>=0`
gives the trivial `n` lower-order value.  No strict sub-`vartheta` spectral
box variant was found.



## 5. Calibration (verified in this workspace)

All values below are read from `outputs/01_box_calibration.json`; MILP is exact
optimal via HiGHS (`scipy.optimize.milp`, `mip_rel_gap=0`).  The SDP values use
CVXPY/CLARABEL (`~1e-11` tolerances) as cross-checks only.

| graph | n,m | alpha (exact MILP) | vartheta (SDP) | r_+ evidence | Phi_Box |
|---|---:|---:|---:|---|---:|
| `C5` | 5,5 | 2 | 2.2360679775 | **2 exact**: regular-pentagon rank-2 Gram, max non-edge dot `-0.8090169944`; r=1 impossible (non-edge 5-cycle not bipartite) | **3** |
| `C7` | 7,7 | 3 | 3.3176672074 | **2 exact**: regular-heptagon rank-2 Gram, max non-edge dot `-0.2225209340`; r>=2 since alpha-1=2 | **3** |
| `C5^2` | 25,100 | 5 | — | numeric r=4: max dot `+0.002634`; r=5: `+0.002318`; **r=6: `-0.118549`** (strict, matches prior exact pin `r_+=6`) | **7** (prior exact pin; witness here) |
| `C7^2` | 49,196 | 10 | — | r>=9 by alpha=10; prior rank-10 witness re-verified here; our random optimizer at r=9,10 did not find it (best `+0.00279` / `+0.00352`) | **in [10,11]**; prior witness => `<=11`, `>=10` |
| `G27` | 27,135 | 6 | 9.0000000000 | r=5,6,7 numeric max dots `+0.00116,+0.00143,+0.00175`; **r=8 strict** (`-0.125000` from the 01 run; saved witness `-0.023199`) => `r_+<=8` | `Phi_Box<=9`; `>=7` from alpha=6 |

Notes.
- `G27` is the line-graph SRG(27,10,1,5) built standalone in script 01; the
  SRG identities were asserted.
- `Phi_Box(G27)<=9` equals `vartheta(G27)=9`; this is not a strict gap, unlike
  the Haemers rank-7 bound.
- The `C5^2` value `7` is a prior exact topological pin (Stage 18 Thm 3A.1:
  homomorphism `M(C5 v C5) -> \overline{C5^2}` plus a verified `R^6` strict
  vector colouring; hence `r_+>=6`).  Our optimizer independently exhibits a
  strict rank-6 Gram.  Non-feasibility of ranks 4,5 is numerical here.
- `C7^2`: `alpha=10` is exact MILP here; `r_+>=9` follows.  The rank-10 strict
  witness is from Stage 18 (`witness_svc_c7_2_r10.json`, saved copy in the
  2026-12-19 repo checks); our `02` script re-reads it and verifies the Gram
  PSD-ness, rank, diagonal, and strict negativity independently.
- No finite-level `Phi_Box` value is claimed as a bound on `Theta(C7)` unless
  an all-`n` multiplicative law is proved (none is).

## 6. Falsifiers / exact obstructions

1. **Naive multiplicativity fails at C7.**
   `Phi_Box(C7)=3`, but `alpha(C7^2)=10` (exact MILP) and
   `alpha<=Phi_Box`, so `Phi_Box(C7^2)>=10>9=Phi_Box(C7)^2`.
   *Exact failed step:* for fits `X` of `G` and `Y` of `H`, write
   `Z=X otimes Y`.  `Z>=0`, `Z_ii=1`, and `Z_{(u,a),(v,b)}=X_uv Y_ab`.
   If `(u,a),(v,b)` is a non-edge of `G boxtimes H`, the three cases are:
   (i) `u=v`, `ab` non-edge: `Z=1*Y_ab<0`;
   (ii) `uv` non-edge, `a=b`: `Z=X_uv*1<0`;
   (iii) `uv` non-edge **and** `ab` non-edge: `Z=(-)(-)>0` — the failed case.
   The product is PSD and has the right rank product, but is not a strict Gram
   matrix of the strong product.
2. **Rank-budget obstruction for rank-2 `C7` factors.**
   Any strict Gram matrix of `C7^2` must have rank `>=9`.  The tensor product
   has rank `4`; the affine-sum kernel `f=x+y-c` has rank `<=5`; the Schur
   homogenised lift has rank `(2+1)(2+1)-1=8`; all are strictly below `9`, so
   they are impossible independently of any band analysis.
3. **`Phi_op` over-kill.** `Phi_op(C5)>=7/3>sqrt(5)` and
   `Phi_op(C7)>=10/3>vartheta(C7)`: the standard semiring operator-norm closure
   is sound but too large at both calibration graphs.
4. **Entrywise polynomial lifts.** Lemma 4.3 rules out every nonnegative
   coefficient bivariate polynomial kernel, including all degree-`(1,1)` Schur
   lifts with constant projection.
5. **Flat/near-flat band lifts** collapse to `vartheta` by Stage 19 Thm C2.1–C2.3
   (prior record); the phase-multiplicative complex/quaternion analogue fails by
   recurrence in a compact group (Stage 19 Thm C2.4).
6. **Dropping PSD does not help.** Without PSD the nullity-1 M-matrix argument
   fails (a symmetric `Z`-matrix can have nullity `>1`); and the sign-product
   obstruction under tensor is unchanged.
7. **PSD contraction lift.** Canonical rank-3 augmented tensor features of
   `C7` have SDP optimum `m*=-(1-cos(pi/7))/2<0` for every PSD contraction
   `Q in S^9_+`; so this `9`-dimensional contraction class cannot fit `C7^2`.
   Five random rank-3 embeddings also fail; `C5^2` feasible (`m*=0.25`).
8. **Spectral box-theta variants.** Replacing non-edge equality `W_uv=1` by
   `W_uv>=1` in the theta dual gives the same value as `vartheta` on
   C5,C7,G27; the operator-norm version equals `vartheta` on C5,C7,G27 and is
   larger on C5^2; the PSD version gives the trivial `n`.  No strict
   sub-`vartheta` value is obtained.

## 7. Numerical observations (not proofs)

- `r_+` optimizer: unit-row factors `V in R^{n x r}`, L-BFGS-B on
  `logsumexp(beta * nonedge dot)/beta`, `beta=30,100,300`, float64.  It is a
  local method; positive best margin is not an infeasibility certificate.
  Data in `outputs/01_box_calibration.json`.
- For `G27`, rank 8 reaches an apparently clean margin `-1/8` (many starts), so
  `Phi_Box(G27)<=9`, matching `vartheta(G27)=9`; rank 7 best margin `+0.00175`.
  Whether `r_+(G27)=8` exactly is a conjecture/numerical here.
- For `C5^2`, rank 6 reaches `-0.11855` and ranks 4,5 remain positive
  (`+0.00263,+0.00232`); consistent with the prior exact pin `r_+=6`.
- For `C7^2`, random optimization at rank 10 is trapped near `0` (positive
  `+0.00352`); the non-circulant prior witness (`-0.01634858`) is required.
  This confirms the cross-polytope trap documented in Stage 18.

## 8. Single sharp missing lemma

**Missing lemma (PSD-sign-rank strong-product lift).** Find a tensor-compatible
strictification of negative-obtuse Gram matrices: for `G=C7`, produce
`X_n in S^+_{7^n}` with `(X_n)_ii=1`, `(X_n)_uv<0` on all non-edges of
`C7^{boxtimes n}` and
```
limsup_{n->infinity} (1 + rank X_n)^{1/n} < vartheta(C7)
```
(or prove the weaker constant-factor product inequality
`Phi_Box(X boxtimes Y) <= C Phi_Box(X) Phi_Box(Y)` together with an all-`n`
upper bound on `limsup Phi_Box(C7^n)^{1/n}`).  Equivalently, a submultiplicative
nonconvex PSD-Gram parameter that is `>=alpha` and `<vartheta` at `C7` — the
constant `+1` in `1+r_+` and the sign product `(-)(-)>0` are the two exact
places where all current closures die.

## 9. Reproduce

From this directory:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_box_calibration.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_verify_witnesses_and_obstructions.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_psd_contraction_lift.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_contraction_dual_and_embeddings.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_verify_contraction_dual.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_box_theta_variants.py
```
Outputs: `outputs/01_box_calibration.json`, `outputs/01_box_calibration.log`,
`outputs/02_obstructions.json`, `outputs/02_obstructions.log`,
`outputs/03_psd_contraction_lift.json`, `outputs/03_psd_contraction_lift.log`,
`outputs/04_contraction_dual.json`, `outputs/04_contraction_dual.log`, `outputs/05_verify_dual.json`, `outputs/05_verify_dual.log`,
`outputs/06_box_theta_variants.json`, `outputs/06_box_theta_variants.log`,
`outputs/contraction_dual_certificate_C7sq.npz`,
`outputs/contraction_dual_certificate_C5sq.npz`, `outputs/contraction_Q_C5sq.npy`,
`outputs/witness_G27_r8.npy`, `outputs/witness_C5sq_r6.npy`.

## 10. Prior-art pointers (diagnostic, not bans)

- `research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/README.md`
  (Track H calibrations, Stage-18 witness).
- `research/02_discovery_stages/stage18/round3/spectrum_r3.md` (Phi_Box pinning,
  `10<=Phi_Box(C7^2)<=11`, semiring operator norm `>=10/3`, explicit statement
  that submultiplicativity fails on `C7^2`).
- `research/02_discovery_stages/stage19/cycle2/wedge_c_c2.md` (Proposed Wall 32:
  flat/near-flat/band/phase iteration collapses).
- `research/02_discovery_stages/stage19/cycle1/wedge_c_c1.md` (§1.2 Schur
  homogenisation lift and its failure).
