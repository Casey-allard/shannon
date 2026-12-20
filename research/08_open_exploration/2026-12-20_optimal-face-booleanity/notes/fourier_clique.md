# Fourier–clique coupling for `P_d(vartheta)` and `Phi_d`

Campaign: `research/08_open_exploration/2026-12-20_optimal-face-booleanity`
Task: task-19 (proof-reconstructor / p2b), tree `tree-9397f39c91e7da39`
Date: 2026-12-20.
Files written by this task: only `notes/fourier_clique.md`,
`checks/fourier_clique_probe.py`, `results/fourier_clique.json`.

## 0. Bottom line

**Verdict: partial analytic result + no-go for the naive Fourier-moment
route; no constant-gap d-uniform upper bound on `Phi_d` was obtained.**

Proved rigorously here (elementary, valid for every finite `d`):

\[
\Phi_d(x)=\frac{\|x\|_2^2}{\sum_a x(a)}
\le 1-\frac{r_d(1-r_d)}{\theta^d},
\qquad r_d=\{\theta^d\}=\theta^d-\lfloor\theta^d\rfloor. \tag{0.1}
\]

The proof uses only `0<=x_a<=1` (from `P_d(vartheta)`) and the fixed sum
`sum_a x_a=theta^d`; the minimum of the concave Booleanity defect
`sum x(1-x)` on the slice `[0,1]^N cap {sum=theta^d}` is `r_d(1-r_d)`.
For `C_7`, `theta^d` is irrational for every `d`, so `r_d in (0,1)` and
(0.1) is strictly `<1` for every finite `d`.  For `C_5^2`, `theta_5^2=5`
is an integer, `r_2=0`, and the bound is exactly `1`; this matches the
classical 5-code, which is in `P_2(vartheta_5)` with `Phi=1`.

However, (0.1) is **not** a constant-gap d-uniform bound: its gap is
`<=1/(4 theta^d)` and it becomes numerically negligible when `theta^d` is
close to an integer (e.g. `d=21`: `r=0.9988636098...`, gap
`1.31e-14`, computed with 100-digit Decimal arithmetic).  The words
"d-uniform" in the task are therefore met only in the weak sense of a
closed formula valid for every `d`; a statement
`sup_d max_{P_d} Phi_d < 1` was not proved.

Numerical findings (`checks/fourier_clique_probe.py`, CPU-only):

* exact `d=1` vertex enumeration: `max_{P_1} Phi = 0.491760140388`
  (7 vertices, all cyclic shifts; the affine slice has dimension 2);
* sampled/local vertex + Frank–Wolfe search: best found
  `Phi = 0.432756632478` at `d=2` and `0.363409700986` at `d=3`
  (heuristic lower bounds only, not certified maxima);
* the no-clique point `x=(theta^3/49) 1_H` on
  `H=(1,2,3)^perp` has `Phi=theta^3/49=0.745250678963`, satisfies the
  Fourier zeros and nonnegativity, but **violates a 2^3-clique inequality**:
  `max_Q |Q cap H|=2`, so a clique attains sum `2 theta^3/49=1.4905>1`.
  It is not in `P_3(vartheta)`;
* the `C_5^2` classical 5-code is verified feasible with `Phi=1`;
* single-coordinate maximization over `P_d(theta)`: `0.603875`, `0.788847`,
  `1.000000` for `d=1,2,3`.  At `d=3` a feasible point with `x(0)=1` exists
  (`Phi=0.28115`), so no strict bound of the form `x_a<=c<1` can hold for
  `d>=3`; the trivial pointwise bound cannot be improved via max entry;
* the quadratic Fourier-moment LP (Parseval constraints for `x` and `g`,
  pointwise `[0,1]` quadratic consequences, `w_chi<=s^2`) gives upper
  bounds on `A=sum_{allowed,nonzero}|hat x|^2` exceeding the target
  `s(N-s)` by factors `1.000`, `1.403`, `2.242` at `d=1,2,3`; hence that
  moment relaxation cannot prove `Phi<1` for `d>=2`.

---

## 1. Setup and basic consequences

Let `p=7`, `G=Z_7^d`, `N=7^d`, and let `K=1_{\{0,1\}^d}` with convolution
\[
(K*x)(a)=\sum_{b\in\{0,1\}^d}x(a-b)
\]
(translations `a+{0,1}^d` give the same family).  All maximal `2^d`-cliques
of the toroidal king graph are translates of `{0,1}^d`.

For `C_7`, put
\[
\theta:=\vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}
      =3.3176672073940953927332082980\ldots
\]
and `s_d:=theta^d`.  Define
\[
B_0:=\{\chi\in Z_7^d:\ \chi_j\notin\{\pm3\}\ \forall j\}
    =\{0,\pm1,\pm2\}^d,
\qquad
A_0:=Z_7^d\setminus(B_0\cup\{0\}).
\]
`A_0` is exactly the set of nonzero frequencies having at least one
coordinate equal to `+-3` (the allowed 1D theta-primal support is
`{0,+-3}`; the product Fourier support of the theta face is the set of
frequencies with at least one `+-3` coordinate, not only `{0,+-3}^d`).
The polytope is
\[
P_d(\vartheta)=\Big\{x\in\mathbb R^N:\ x\ge0,\quad
g:=1-K*x\ge0,\quad \widehat x(\chi)=0\ \forall\chi\in B_0\setminus\{0\},
\quad \sum_a x(a)=\theta^d\Big\}. \tag{1.1}
\]
Write `s=sum x = theta^d`, `G:=sum g = N-2^d s`.

Immediate pointwise facts (all used below and verified numerically):

* `0<=x_a<=1`.  Indeed choose any clique `Q` containing `a`: its sum is
  `<=1` and all terms are `>=0`, so `x_a<=1`.
* `0<=g_a=1-(K*x)(a)<=1` because `K*x>=0`.
* `x_a+g_a<=1`.  Since `K` contains `0` and `x>=0`, `(K*x)(a)>=x(a)`;
  hence `g(a)=1-(K*x)(a)<=1-x(a)`.
* `x_a(1-x_a)>=x_a g_a`, because `x>=0` and `1-x_a-g_a>=0`.

The last two are the elementary "Booleanity defect" inequalities; they
are the only pointwise input of the Fourier identities below.

### 1.1 Calibration: `C_5^2` must be allowed value 1

For `p=5`, the allowed 1D frequencies are `{0,+-2}` (since
`(p-1)/2=2`), so `B_0={0,+-1}^2`.  The explicit independent set
\[
S=\{(0,0),(1,2),(2,4),(3,1),(4,3)\}\subset Z_5^2
\]
is a maximum independent set of `C_5^2` (checked: no two points have both
cyclic coordinate differences `<=1`).  Let `x=1_S`.  Then:

* `sum x=5=theta_5^2`;
* every `2^2`-clique meets `S` in at most one point, so `K*x<=1`;
* all forbidden nonzero Fourier coefficients vanish
  (`max|hat x| on B_0\\{0} < 1e-15`); support is on allowed frequencies;
* `Phi=sum x^2/sum x=5/5=1`.

Thus any valid d-uniform bound must give `<=1` at `C_5^2`; a strict
constant `<1` for all graphs is impossible.  In this note the
`C_5^2` calibration is checked in the JSON (`calibration_C5_square`).

---

## 2. Fourier–clique coupling identities

Use the unnormalized transform
`\hat f(\chi)=\sum_{a\in G} f(a) e^{-2\pi i\chi\cdot a/7}`.  Then
\[
\widehat K(\chi)=\prod_{j=1}^d(1+e^{-2\pi i\chi_j/7}),\qquad
q_\chi:=|\widehat K(\chi)|^2
=\prod_{j=1}^d 4\cos^2(\pi\chi_j/7). \tag{2.1}
\]
The 1D factors are
\[
\begin{array}{c|cccc}
\chi_j & 0 & \pm1 & \pm2 & \pm3\\ \hline
4\cos^2(\pi\chi_j/7) & 4 & 4\cos^2(\pi/7)\approx3.2473 &
4\cos^2(2\pi/7)\approx1.5550 & 4\cos^2(3\pi/7)\approx0.19806.
\end{array}
\]
Note `q_chi` can be `<1` on allowed high-weight modes (e.g. all
coordinates `+-3` give `q=(0.198)^d`) and can be `>1` on low-weight
allowed modes; this is what defeats the naive moment bound below.

Let `g=1-K*x`.  Fourier transforming `K*x+g=1`:
\[
\widehat g(0)=G=N-2^d s,\qquad
\widehat g(\chi)=-\widehat K(\chi)\widehat x(\chi)\quad(\chi\ne0). \tag{2.2}
\]
In particular `hat x` and `hat g` **both** vanish on `B_0\\{0}` (the
preview/task observation).  Parseval (`sum_a|f(a)|^2=(1/N)sum_chi|hat f|^2`)
gives
\[
\begin{aligned}
N\|x\|_2^2-s^2
  &=\sum_{\chi\in A_0}|\widehat x(\chi)|^2=:A,\\
N\|g\|_2^2-G^2
  &=\sum_{\chi\in A_0}q_\chi|\widehat x(\chi)|^2=:C,\\
N\langle x,g\rangle-sG
  &=-\sum_{\chi\in A_0}\operatorname{Re}\widehat K(\chi)\,
     |\widehat x(\chi)|^2=:-D,\\
N\|K*x\|_2^2
  &=4^d s^2+C. \tag{2.3}
\end{aligned}
\]
Here `A_0=A_0(d)` is the allowed nonzero set.  Consequences of
`0<=x,g<=1` and `x+g<=1`:
\[
A\le s(N-s), \qquad C\le NG-G^2=2^d s\,G, \tag{2.4}
\]
\[
\langle x,g\rangle\ge0\iff D\le sG, \tag{2.5}
\]
\[
\sum_{\chi\in A_0}(1+q_\chi-2\operatorname{Re}\widehat K(\chi))
 |\widehat x(\chi)|^2
 \le (s+G)(N-s-G). \tag{2.6}
\]
The left side of (2.6) is `sum_{chi!=0}|1-Khat(chi)|^2 |xhat|^2`
and comes from `||x+g||_2^2<=||x+g||_1=s+G`.

All identities were checked on feasible points at `d=1,2,3` and on
interior convex combinations; residuals are `<4e-13`
(`d2_identities`, `d3_identities`, `interior_identities` in the JSON).
The minimum of `x+g<=1` and nonnegativity checks also pass to machine
precision.  Example values on the best sampled points:

| d | `s` | `G` | `x·g/s` | `1-Phi` | `max(x+g)` |
|---:|---:|---:|---:|---:|---:|
| 1 (exact vertex) | 3.317667 | 0.364666 | 0.050332 | 0.508240 | 0.643104 |
| 2 (sampled) | 11.006916 | 4.972337 | 0.109301 | 0.567243 | 0.858533 |
| 3 (sampled) | 36.517283 | 50.861734 | 0.107845 | 0.636590 | 0.770601 |

### 2.1 A useful pointwise consequence

Because `x_a+g_a<=1` and `x_a,g_a>=0`,
\[
\sum_a x_a(1-x_a)\ge\langle x,g\rangle
\quad\Longrightarrow\quad
\Phi\le1-\frac{\langle x,g\rangle}{s}. \tag{2.7}
\]
(Verification `defect-xg>=0` was checked numerically; it is the identity
`x(1-x)-xg=x(1-x-g)>=0`.)  A uniform lower bound on
`<x,g>/s` would therefore give a constant-gap bound — this is the most
natural "coupling" target we could isolate, but no proof is known (see
§5).

---

## 3. Rigorous elementary upper bound (valid for all finite d)

### Proposition (concavity/extreme-point bound)

Let `N>=1`, `s>0` with `s<=N`, and let `x in [0,1]^N` satisfy
`sum_a x_a=s`.  For `r:=s-floor(s)`,
\[
\sum_a x_a(1-x_a)\ge r(1-r),\qquad
\|x\|_2^2\le s-r(1-r),\qquad
\Phi(x):=\frac{\|x\|_2^2}{s}\le1-\frac{r(1-r)}{s}. \tag{3.1}
\]
Equality is attained by a vector with `floor(s)` entries 1, one entry
`r`, and the rest 0.

Proof.  The function `F(x)=sum_a x_a(1-x_a)` is concave on `[0,1]^N`
(each `t(1-t)` is concave) and the slice `{sum x=s}` is a compact convex
polytope whose extreme points are exactly the vectors with
`floor(s)` ones and one fractional `r`.  A concave function attains its
minimum over a compact polytope at an extreme point.  At such a point
`F=r(1-r)`.  ∎

### Apply to `P_d(vartheta)`

Every `x in P_d(vartheta)` satisfies `0<=x_a<=1` and `sum x=theta^d`.
Hence (0.1):
\[
\boxed{\ \Phi_d(x)\le B_d:=1-\frac{r_d(1-r_d)}{\theta^d}\ },\qquad
r_d=\{\theta^d\}. \tag{3.2}
\]

### `theta^d` is irrational

`theta` satisfies the irreducible cubic
\[
\theta^3+7\theta^2-49\theta+49=0
\]
(substitute `x=2cos(pi/7)` into `x^3-x^2-2x+1=0`, `theta=7x/(2+x)`).
Its three real conjugates are
`theta=7cos(pi/7)/(1+cos(pi/7))≈3.317667`,
`theta_2=7cos(3pi/7)/(1+cos(3pi/7))≈1.273... >0`, and
`theta_3=7cos(5pi/7)/(1+cos(5pi/7))≈-11.59`.
If `theta^d=q in Q`, then all conjugates would satisfy `theta_i^d=q`;
in particular `theta_2^d=theta^d`, so `(theta_2/theta)^d=1`.  But
`0<theta_2/theta<1` is a positive real different from 1, contradiction.
Thus `theta^d` is irrational for every `d>=1`, so `r_d∈(0,1)`, and
`B_d<1` for every finite `d`.  ∎

### What this bound does and does not give

* It **passes `C_5^2`**: there `s=5`, `r=0`, so `B=1`, consistent with
  the classical code `Phi=1`.
* It is **not a constant-gap d-uniform bound**: `r(1-r)<=1/4`, so
  `1-B_d<=1/(4 theta^d)->0`.  It is tiny when `r_d` is close to 0 or 1.
  With 100-digit decimal arithmetic:
  `r_14=0.002223153252...` gives gap `1.1333e-10`;
  `r_20=0.9930949023...` gives gap `2.6273e-13`;
  `r_21=0.9988636098...` gives gap `1.3108e-14`.
* Numerical values:
  \[
  B_1=0.9346665,\quad B_2=0.9993760,\quad B_3=0.9931621,\quad
  B_4=0.9989350,\quad B_5=0.9998655.
  \]
  These are very loose compared with the observed optima
  (`0.49176`, `0.43276`, `0.36341`).

`checks/fourier_clique_probe.py` stores the whole `d=1..10` table and the
high-precision examples in `theta_fractional_bound`.

---

## 4. Small-`d` numerical tests

The linear constraints of `P_d(vartheta)` are built exactly:
Fourier-zero rows from a real orthonormal basis of the constraint space,
the sum row `sum x=theta^d`, `x>=0`, and clique rows `C x<=1`.
Dimensions: `d=1`: `7` vars, `5` independent equalities → affine
dimension `2`; `d=2`: `49` vars, `25` equalities → dimension `24`;
`d=3`: `343` vars, `125` equalities → dimension `218`.

### 4.1 Exact `d=1` vertex enumeration

Enumerating all pairs of active inequalities in the 2D slice (`x>=0` and
`7` clique rows) gives **7 vertices**, all cyclic shifts of one vector,
all feasible, and all with the same value
\[
\Phi_1^{\max}=0.491760140388,\qquad
\arg\max x\approx(0.3569,0.6039,0.3569,0.5550,0.4450,0.4450,0.5550).
\]
Since `||x||^2` is convex, its maximum over the polygon is at a vertex;
this is the exact `d=1` maximum up to floating-point vertex enumeration.
The bound `B_1=0.93467` is far from tight.

### 4.2 Sampled/Frank–Wolfe searches for `d=2,3`

We sampled vertices by solving random linear objectives over the polytope
and then ran Frank–Wolfe steps (maximizing the convex quadratic by moving
to vertices).  This yields only heuristic lower bounds on the maximum:

| d | affine dim | sample vertices | best sampled `Phi` | max entry | support size |
|---:|---:|---:|---:|---:|---:|
| 2 | 24 | 800 | 0.432756632478 | 0.619077 | 31 |
| 3 | 218 | 60 | 0.363409700986 | 0.657230 | 169 |

All returned points satisfy the equalities to `1e-14`, are nonnegative,
and have max clique sum `1.0` to `1e-13`.  The numbers should be read as
lower bounds on `max_{P_d} Phi`; the true maxima could be larger.
Additional exploratory restarts (not part of the saved deterministic run)
reached `0.3777` for `d=3`; the table reports only the reproducible run.

Tensor products of the `d=1` vertex are feasible (Fourier support and
clique constraints tensorize) and give `Phi=0.241828` (`d=2`) and
`0.118921` (`d=3`), well below the sampled non-product optima.

### 4.3 No-clique `1_H` benchmark at `d=3`

Let `H={x in Z_7^3: x_1+2x_2+3x_3=0}`, `|H|=49`, and
`x=(theta^3/49) 1_H`.  Then:

* `sum x=theta^3`, `x>=0`;
* Fourier support of `1_H` is `H^perp=span{(1,2,3)}`; every nonzero multiple
  `t(1,2,3)` (`t=1,...,6`) has a coordinate equal to `+-3`, so
  `hat x=0` on `B_0\\{0}` (numerically forbidden energy `~3e-29`);
* `Phi=theta^3/49=0.745250678963` (this is the `0.7453` benchmark);
* **but** `max_Q |Q cap H|=2`: for the clique anchored at `(0,0,6)`,
  both `(0,0,0)` and `(1,1,6)` lie in `H`, so
  `sum_Q x=2 theta^3/49=1.490501>1`.

Hence the no-clique candidate is cut off by the clique inequalities; it
is not feasible in `P_3(vartheta)`.  This is an important comparison:
the clique constraints are essential, not redundant.

### 4.4 `C_5^2` calibration

The explicit 5-code in §1.1 gives `sum=5`, max clique intersection 1,
forbidden Fourier energy `<1e-31`, and `Phi=1`.  It is a genuine extreme
point of `P_2(vartheta_5)`; any proposed bound that gives `<1` at `C_5^2`
is false.

### 4.5 Max-entry LP: the pointwise bound cannot be strictly improved

Maximizing `x(0)` over `P_d(vartheta)` (linear program) gives

\[
\max_{P_1}x(0)=0.603875,\quad
\max_{P_2}x(0)=0.788847,\quad
\max_{P_3}x(0)=1.000000.
\]

At `d=3` the maximizing vector is feasible with `x(0)=1` and
`Phi=0.281149`.  Thus for `d>=3` there is no `c<1` with
`sup_{P_d} x_a <= c`; the trivial pointwise bound `Phi<=||x||_infty<=1`
cannot be improved through sup-norm.  (It also means that spreading mass
away from a value-1 entry is essential to keep `Phi` below 1.)

---

## 5. What the naive Fourier-moment and pointwise routes can/cannot do

### 5.1 The quadratic Parseval moment LP fails for `d>=2`

Using (2.3)–(2.6) as constraints on arbitrary nonnegative Fourier weights
`w_chi=|hat x(chi)|^2` at allowed frequencies, together with
`0<=w_chi<=s^2`, maximize `A=sum w_chi`.  If its maximum were
`<=s(N-s)`, these moment constraints would prove `Phi<=1`.  The LP
bounds and ratios to target `s(N-s)` are:

| d | modes | target `s(N-s)` | LP upper on `A` | ratio |
|---:|---:|---:|---:|---:|
| 1 | 2 | 12.216755 | 12.216755 | 1.000000 |
| 2 | 24 | 418.186676 | 586.665292 | 1.402879 |
| 3 | 218 | 11191.916184 | 25088.083116 | 2.241625 |

Only the `d=1` single-mode case accidentally gives the target; for
`d=2,3` the moment relaxation permits `A` much larger than `s(N-s)`.
So the four global Parseval/pointwise quadratic inequalities do **not**
force `Phi<1`.  The reason is visible in the optimal samples: at `d=2`
the Fourier weights concentrate on modes like `(3,4),(4,3)` where
`q_chi≈0.0392`, so `C=sum q w` and `D=sum Re K w` stay small even for
large `w`.  More detailed Fourier-phase information (or the linear
Fourier-zero structure of `x` beyond the two moment inequalities) is
needed.

### 5.2 The `x·g` / defect route

From (2.7), a lower bound on `<x,g>` would give
`Phi<=1-<x,g>/s`.  On feasible points we saw
`<x,g>/s=0.0503, 0.1093, 0.1078` at `d=1,2,3` (positive, not tiny), and
the defect `1-Phi` is much larger than `<x,g>/s` (e.g. `0.567` vs
`0.109` at `d=2`).  So `<x,g>` is a plausible sufficient coupling
quantity, but I found no uniform lower bound from the Fourier identities:
`<x,g>=(sG-D)/N` and `D` can in principle approach `sG` within the
moment constraints.  No failure witness for `<x,g>≥c s` was found either;
it remains an open candidate (and cannot be uniform over all graphs
because at `C_5^2` the classical code has `x·g=0`).

### 5.3 What was not established

* No constant `c<1` with `max_{P_d} Phi_d<=c` for all `d` was proved.
* No feasible `x in P_d` with `Phi` approaching 1 was found
  (the largest sampled values are `0.492, 0.433, 0.363` for `d=1,2,3`),
  so there is no counterexample to a constant-gap bound either.
* The exact `d>=4` problem was not run here (other campaign tasks address
  `d=4` Frank–Wolfe and degree-4 SDPs).

---

## 6. Lemma/claim ledger

| ID | Statement | Status |
| :--- | :--- | :--- |
| D0 | `P_d(vartheta)`, `B_0`, `A_0`, `K`, `g`, `Phi_d` definitions | fixed from campaign task descriptions |
| P1 | `0<=x,g<=1`, `x+g<=1`, `x(1-x)>=xg`, `sum g=N-2^d s` | proved elementarily; numerically verified |
| F1 | `hat g(0)=G`, `hat g(chi)=-Khat(chi) hat x(chi)` (`chi!=0`), zeros on `B_0\\{0}` | proved; residuals `<1e-14` |
| F2 | Parseval identities (2.3) for `A,C,D` | proved; residuals `<4e-13` (d=2), `<3.2e-12` (d=3) |
| F3 | inequalities (2.4)-(2.6) from `0<=x,g<=1`, `x+g<=1` | proved; verified |
| E1 | `Phi<=1-r_d(1-r_d)/theta^d`, `r_d=frac(theta^d)` | proved (concavity/extreme point); strict `<1` for every `d` on `C_7`; equals 1 at `C_5^2` |
| E2 | `theta^d` irrational for every `d>=1` | proved via cubic conjugates |
| N1 | `max_{P_1} Phi=0.491760140388` | exact vertex enumeration (2D polygon, 7 vertices) |
| N2 | sampled max `Phi=0.432756632478` at `d=2` | heuristic LP vertex sampling + FW |
| N3 | sampled max `Phi=0.363409700986` at `d=3` | heuristic LP vertex sampling + FW; exploratory restarts reached `0.3777` |
| N4 | no-clique `theta^3/49 1_H` has `Phi=0.745250678963` but violates clique (`max|=2`) | verified; not in `P_3` |
| N5 | `C_5^2` 5-code has `Phi=1` and is feasible in `P_2(vartheta_5)` | verified |
| N6 | max entry over `P_d`: `0.6039, 0.7888, 1.0000` for `d=1,2,3` | LP; at `d=3` feasible `x(0)=1` |
| N7 | quadratic Fourier-moment LP ratios `1.000, 1.403, 2.242` for `d=1,2,3` | numerically solved LP; cannot prove `Phi<1` for `d>=2` |
| W1 | `exists c<1: sup_d max_{P_d}Phi_d<=c` | open; no proof, no counterexample |
| W2 | `exists c>0: <x,g> >= c theta^d` for `C_7` protocols | open; sufficient via (2.7), not uniform over `C_5^2` (there `xg=0`) |

---

## 7. Reproducibility

Run from the campaign directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error checks/fourier_clique_probe.py
```

It writes only `results/fourier_clique.json` (exit code 0 in this run).
The JSON contains:
`d1_exact`, `d2_search`, `d3_search`, `d1_identities`, `d2_identities`,
`d3_identities`, `interior_identities`, `max_entry_LP`, `moment_LP`,
`calibration_C5_square`, `no_clique_H_benchmark_d3`,
`theta_fractional_bound`, and `summary`.
The run uses only numpy/scipy on CPU; `theta` values for fractional-part
illustrations use a 100-digit Decimal Taylor cosine (Python float is not
accurate enough for `frac(theta^21)`).
