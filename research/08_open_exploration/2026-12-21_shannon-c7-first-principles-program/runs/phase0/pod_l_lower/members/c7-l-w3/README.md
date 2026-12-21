# c7-l-w3 — Structural equality architecture and mechanism limits

Worker: `c7-l-w3` (Pod L, lower/equality architecture).
Scope: structural equality conditions in `alpha(C7^n) <= theta(C7)^n`, exact theta
dual/spectrum for all strong powers, and a finite optimization / LP dual model of
row-dependent substitutions. No capacity value is claimed as solved.

Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.
All scripts run CPU-only with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

---

## 1. Exact single-copy theta structure (proved + exact arithmetic)

Let `theta = theta(C7) = 7 cos(pi/7)/(1 + cos(pi/7))`.
Exact arithmetic in `Q(theta)` (script `theta_exact.py`) gives:

* Minimal polynomial `p(x)=x^3+7x^2-49x+49` (irreducible over Q: no rational root).
* Decimal roots: `theta = 3.31766720739409539273320829807238...`,
  `theta_2 = 1.2741266790854493564...` (positive, `< theta`),
  `theta_3 = -11.5917938864795447...`.
* **Theorem 1.1 (irrationality of all powers).** For every `n>=1`, `theta^n` is
  irrational (in fact degree 3 over Q). Proof: if `theta^n=q in Q`, then all
  conjugates satisfy `theta_i^n=q`; in particular `(theta_2/theta)^n=1`, impossible
  since `0<theta_2/theta<1`. Consequently `alpha(C7^n) < theta^n` for every finite
  `n`: the finite-level Lovasz chain is never tight for C7.

### Optimal primal and dual at n=1
Let `y=(7-theta)/2=1.8411663963029523...`.

* **Unique optimal dual**
  `M* = theta I - J + y A(C7)`.
  Eigenvalues: `0` on Fourier modes `k in {0,+-3}` (multiplicity 3), `alpha` on
  `k=+-1` (multiplicity 2), `beta` on `k=+-2` (multiplicity 2), where
  `alpha = theta+(7-theta)cos(2pi/7) = 5.613564150633868...`,
  `beta = theta+(7-theta)cos(4pi/7) = 2.498271075245466...`.
  Hence `rank(M*)=4`, `ker M* = span{1, Re chi_3, Im chi_3}`, and the spectral gap
  on its image is `beta`.
  *Proof of uniqueness:* any optimal dual has `t=theta` (strong duality). For
  optimal primal `X*`, `1` lies in its image (`X* 1=(theta/7)1`). Complementary
  slackness gives `M' X*=0`, hence `M'1=0`, i.e. `Y'1=(7-theta)1`. If `y'_i` is the
  value on edge `(i,i+1)`, then `y'_{i-1}+y'_i=(7-theta)` for all `i`; on an odd
  cycle this forces all `y'_i=(7-theta)/2=y`. So `M'=M*`.

* **Unique optimal primal** (computer-assisted + linear algebra)
  `X*` is the circulant matrix with first row
  `f = (1/7, 0, f2, f3, f3, f2, 0)`,
  `f2=(cos(pi/7)+cos(2pi/7))/(7(1+cos(pi/7))) = 0.114562533686405...`,
  `f3=(cos(pi/7)+cos(4pi/7))/(7(1+cos(pi/7))) = 0.050985123984601...`.
  Eigenvalues: `theta/7=0.473952458199156...` at mode 0, `(1/2 - theta/14)=0.263023770900422...`
  at modes `+-3`, and `0` at modes `+-1,+-2`. Hence `rank(X*)=3`,
  `X* 1=(theta/7)1`, `Tr X*=1`, entries on edges are 0, and `<J,X*>=theta`.
  Exact field checks: `M* X*=0`, `<J,X*>=theta`, `X*_{i,i+1}=0` over `Q(theta)`.
  Uniqueness: write every optimal primal as `X=U C U^T` in an orthonormal basis
  `U` of `K=span{chi_0,Re chi_3,Im chi_3}`, `C` symmetric 3x3, `Tr C=1`,
  `C_00=theta/7`, edge constraints `u_i^T C u_{i+1}=0` (7 real-linear equations).
  The affine parameter space has dimension 4 (`C01,C02,C12,C11-C22`); the 7x4
  constraint matrix has rank 4 (singular values 0.5345,0.2673,0.1682,0.1682), so
  `C = diag(theta/7,(1-theta/7)/2,(1-theta/7)/2)` and `X*=X` is unique.
  In addition, direct SDP max/min of all 49 entries over the optimal face collapses
  to `X*` within `4.3e-7` (`face_rigidity.py`).

Both calibrations agree: C7's theta SDP has a **unique primal point and unique dual
point**; their kernels/supports are complementary (primal support `{0,+-3}`, dual
kernel `{0,+-3}`).

---

## 2. Exact theta dual for every strong power (proved, exact Q(theta))

**Theorem 2.1 (explicit extremal dual; `dual_structure_theorem.py`, `dual_spectrum.py`).**
For `n>=1`, let `D_n={-1,0,1}^n minus {0}`, and let `w` on `Z/7` be

```
w(0)=7,  w(+-1)=alpha,  w(+-2)=beta,  w(+-3)=0,
alpha=theta+(7-theta)cos(2pi/7), beta=theta+(7-theta)cos(4pi/7).
```

Define `M_n = theta^n I - J_{7^n} + Y_n`, where
`(Y_n)_{x,z}=g(z-x)` for `z-x in D_n`, `g(d)=theta^{n-|supp d|} y^{|supp d|}`,
and `0` otherwise. Then:

1. `M_n` is dual feasible (`Y_n` symmetric, zero diagonal, supported on edges of
   `C7^{boxtimes n}`), has value `theta^n`, and is optimal. Its eigenvalues are

   `muhat_n(a) = prod_i w(a_i) - 7^n delta_{a,0}` , `a in Z_7^n`.

2. `muhat_n(a)=0` iff `a=0` or some coordinate `a_i=+-3`; i.e.
   `ker M_n = {0} union {a : some |a_i|=3}` (dimension `7^n-5^n+1`), and
   `muhat_n(a)=prod_i w(a_i)>0` for `a in B_0 minus {0}`, `B_0={0,+-1,+-2}^n`.
   The minimum positive eigenvalue is `beta^n`; the maximum on `B_0 minus {0}` is
   `7^{n-1} alpha`.

3. Equivalently, on `Z/7` define `h(0)=theta, h(+-1)=y, h(+-2)=h(+-3)=0`; then
   `h^{*n}(d)=theta^{n-|supp d|} y^{|supp d|}` on `D_n`, `h^{*n}(0)=theta^n`, and
   `M_n` is convolution by `h^{*n}` minus `J`. Thus the theorem is a product
   factorization at the level of the dual kernel.

Proof sketch: DFT of `h` is `w(a)=theta+(7-theta)cos(2pi a/7)`; convolution powers
give characterization (2) since `alpha,beta,7>=0`; `M_n>=0`; `X*^{tensor n}` is
primal feasible with value `theta^n`; complementary slackness. Exact
`Q(theta)` arithmetic verifies all identities and the Fourier identity for
`n=1,2`; float checks for `n=3,4` have error `1e-13,2.5e-12`.

The translation-invariant hyperoctahedral-invariant dual LP (variables
`g_1,...,g_n,t`, orbits = multisets of `{0,1,2,3}^n`) has `theta^n` as optimum
and its active constraints have rank `n+1` for `n=1..6`: the invariant dual is a
unique LP vertex (`dual_spectrum.py`). Exact numbers:
`alpha/theta=1.692021471630096...`, `beta/theta=0.7530203962825330...`.

---

## 3. Equality architecture for C7 (what Theta=theta would require)

**Theorem 3.1 (exact defect identity; proved).** For every `n>=1` and every
independent set `S subset Z_7^n`,

```
(1/7^n) sum_{a in B_0 minus {0}} muhat_n(a) |hat 1_S(a)|^2 = |S| (theta^n - |S|).   (star)
```

Proof: `1_S^T M_n 1_S = theta^n|S| - |S|^2 + 1_S^T Y_n 1_S`; `Y_n` is supported on
edges and has zero diagonal, and `S` is independent, so the last term is 0.
Diagonalising `M_n` by characters gives the LHS.

Since `beta^n <= muhat_n(a) <= 7^{n-1} alpha` on `B_0 minus {0}`, with
`phi_n(S)=sum_{a in B_0 minus {0}} |hat 1_S(a)|^2 / (7^n |S|)`:

```
(theta/alpha)(theta/7)^{n-1} (1 - |S|/theta^n) <= phi_n(S)
      <= (theta/beta)^n (1 - |S|/theta^n).                     (star-bounds)
```

**Corollaries / equality characterization.**
(a) `Θ(C7)=theta` iff there are independent sets `S_n` with
`delta_n := 1-|S_n|/theta^n -> 0`. Then necessarily
`phi_n(S_n) <= (theta/beta)^n delta_n -> 0`: the fraction of Fourier energy of
`1_{S_n}` on the forbidden band `B_0 minus {0}` must vanish. Conversely, if one
can produce independent sets with `phi_n(S_n) -> 0` faster than `(theta/alpha)^n`
then the lower bound of (star-bounds) forces `delta_n->0`, so `Theta=theta`.
(b) For every finite `n`, `delta_n>0` (Theorem 1.1), with `alpha(C7)=3`,
`alpha(C7^2)=10` (MILP exact); `theta=3.3177`, `theta^2=11.0069`.
(c) **Candidate strict-branch lemma (open, not proved).** A uniform Fourier-defect
or Booleanity gap: e.g. `inf_{n,S independent, |S|>=(1-eps)theta^n} phi_n(S) >= c(eps)>0`
with `c` not decaying faster than `(theta/alpha)^n`. Equivalently, a uniform
`Phi_d <= c<1` bound on the theta face polytope
`P_d(theta)={0<=x<=1: clique sums<=1, sum x=theta^d, hat x=0 on B_0 minus {0}}`
of the prior `2026-12-20_optimal-face-booleanity` campaign (there `Phi_2<=0.7677`
is proved, but `sup_d` is open). This is the precise missing comparison/Booleanity
lemma on this route; it is not a consequence of (star) alone.
(d) **Diophantine/irrationality is not enough.** Irrationality only says
`alpha_n <= floor(theta^n)`. `frac(theta^n)` can be arbitrarily close to 0 or 1
(e.g. `d=14,20,21` tiny defects), and the resulting loss is subexponential
(`(1-r/theta^n)^{1/n}->1`). It cannot give a strict multiplicative gap below
theta. C5 confirms this: `theta_5^2=5` is an integer and the 5-word code attains
equality at d=2; at odd d `theta_5^d` is irrational with exponentially small
rounding loss, yet `Theta(C5)=theta_5`.
(e) **No general theorem found forcing either branch for C7.** Lovasz theta is
multiplicative under the strong product (`theta(G⊠H)=theta(G)theta(H)`; tensor
primal/dual), so `theta(C7^n)=theta^n` is exact, but that alone does not say
whether an independent set of size `theta^n(1-o(1))` exists. Theta-tight examples
(C5: equality at d=2; Kneser `KG(n,k)`: `theta=alpha=C(n-1,k-1)`, Petersen
`theta=4=alpha`) and theta-loose examples (`G_27`: `theta=9`, `Theta<=7` via
Haemers rank `rank(I-A)=7`) show both behaviours occur. Deciding C7 is the open
problem, not a corollary of the SDP spectrum.

---

## 4. Mechanism ceiling for row-dependent substitutions

Full model and exact LP dual are in `scripts/mechanism_lp.py`; results in
`outputs/mechanism_lp.json`.

A finite layout `L` consists of aligned block widths `l_1,...,l_m`, `d=sum l_j`,
rows `r=1..R`, and a finite menu `M_r` of configurations `c=(r,c)`. A
configuration assigns to every block `j` a code `F_{r,c,j} subset (Z/7)^{l_j}`,
with weight `w_{r,c}=prod_j |F_{r,c,j}|`. Two configurations are separated iff
some block `j` has no related pair between `F_{r,c,j}` and `F_{s,e,j}`; otherwise
they conflict.

**Exact finite optimization.**

```
M(L) = max  sum_{r,c} w_{r,c} x_{r,c}
       s.t. x_{r,c}+x_{s,e} <= 1     for every conflicting pair,
            sum_{c in M_r} x_{r,c} = 1  for every row r,
            x_{r,c} in {0,1}.
```

This is exactly the largest size obtainable by ALL row-dependent substitutions
in `L` (one configuration per row; non-separated pairs cannot coexist).

**Dual potential / LP certificate.** The LP relaxation has dual

```
U(L) = min  sum_e y_e + sum_r mu_r
       s.t. sum_{e incident to v} y_e + mu_{r(v)} >= w_v   for all v=(r,c),
            y_e >= 0, mu_r free.
```

Every feasible `(y,mu)` is a rigorous upper bound on `M(L)` and on all
row-dependent substitutions; conversely the LP's optimal `(y,mu)` certifies
`U(L)` (strong LP duality). Clique-cover potentials `sum_C lambda_C` with
`sum_{C containing v} lambda_C >= w_v` are the equivalent clique formulation.

**Computational calibration (exact MILP/LP with HiGHS).**

* Layout A (`3` rows, fixed max independent block `I=[0,2,4]`, menus
  `{I x {j}: j=0..6}`, weight 3 each): `M(L)=9`, `U(L)=9`, dual value `9`,
  max dual violation `0` (tight).
* Layout B (3 rows, mixed inside/outside-type menus, total 9 configurations):
  `M(L)=6`, `U(L)=17.5`, integrality gap `11.5`, dual value `17.5`, dual
  violation `0`. Note `U(L)=17.5 > theta^2=11.0069`: the plain pairwise-conflict
  LP dual is too weak even to certify the theta ceiling at `d=2`.
* Universal closure: width-1 blocks with rows having menus `{singleton word,
  empty}` represent every independent set of `C7^{boxtimes d}`; hence
  `sup_L M(L)^{1/d(L)} = Theta(C7)`. Therefore **no mechanism-specific ceiling
  below theta exists** unless `Theta(C7)<theta` is proved; a per-layout LP
  certificate cannot prove a strict all-`n` bound.

**Per-layout facts vs missing lemma.**
* For each fixed `L` of width `d`, `M(L) <= alpha(C7^{boxtimes d}) < theta^d`
  (Theorem 1.1), so no single finite layout reaches `theta^d`; this is only a
  finite-level statement.
* **Exact missing lemma to extend to growing layouts:** a *uniform all-`n` dual
  potential*: for every layout `L` in the growing class (with `d(L)->infinity`)
  a feasible `(y^L,mu^L)` with objective `<= (theta-eps)^{d(L)}` for some
  `eps>0`, equivalently a multiplicative all-n functional below theta on the
  closure of the mechanism. Per-layout LP duality (or the paper's min-cut
  certificates on implication subsets) supplies no uniformity; obtaining it is
  the same obligation as the strict upper-bound branch (new monotone
  multiplicative functional / tensor spectral point). Dually, the equality
  branch needs a growing sequence of layouts with `M(L)^{1/d}->theta`.
* Connection to the external row-dependent paper: its `J_k,Q_k,E_k,R_k` and
  min-cut choices are finite instance data; its 700 coordinate bound
  `3.258840854198...` is an `M(L)` lower bound for one layout `L` with
  `M(L)<theta^{700}`. The LP dual above is the natural upper certificate for
  arbitrary substitutions inside that layout; no all-n statement follows from
  the finite instance.

---

## 5. Calibration summary (`calibration.py`, `calibration.json`)

| Object | theta | Theta/alpha | Behavior |
|---|---|---|---|
| `C5` | `sqrt5=2.2360679` | `alpha=2`, `alpha(C5^2)=5=theta^2` | equality attained at d=2; the 5-word subgroup code indicator lies in `ker M_5^{(2)}`; Fourier energy on `{0,+-1}^2 minus {0}` is 0; `theta_5^d` integer for even d, irrational odd d |
| `C7` | `3.3176672` | `alpha=3`, `alpha(C7^2)=10`, `theta^2=11.0069157` | strict at all finite d; `phi_1=0.09058`, `phi_2=0.06746`, both inside `(star-bounds)`; exact defect identity verified to 1e-13 |
| `KG(5,2)=Petersen` | `4` | `alpha=4` | theta-tight, `Theta=4` |
| `KG(6,2)` | `5` | `alpha=5` | theta-tight |
| `G27=complement Schlaefli` | `9` | `Theta<=7` (Haemers; `rank(I-A)=7`) | theta not tight; strict branch realized by a different multiplicative bound |

For C7 n=1 (max independent set `{0,2,4}`): `phi_1=0.09058`, lower bound
`0.05659`, upper bound `0.12715`. For n=2 (exact max set of size 10):
`phi_2=0.06746`, lower bound `0.02562`, upper bound `0.16133`; weighted defect
identity error `3.2e-14`.

---

## 6. Blockers / honest status

* No proof of `Theta(C7)<theta` and no construction attaining `theta`: the
  strict-branch/equality-branch obligations remain open.
* The exact defect identity (star) and the explicit dual spectrum are structural
  facts, not an all-n gap; the missing uniform Fourier-defect / Booleanity-gap
  lemma (Section 3c) or a new multiplicative functional/tensor spectral point is
  still required.
* The row-dependent mechanism LP dual is per-layout only; the missing uniform
  dual-potential lemma (Section 4) is equivalent in difficulty to the strict
  branch.
* No binaries, installs, network, git usage, or writes outside this member dir.
* Files in this dir: `scripts/{theta_exact.py, dual_spectrum.py,
  dual_structure_theorem.py, calibration.py, face_rigidity.py,
  mechanism_lp.py}`, `outputs/*.json`, `README.md`, `submission.json`.
