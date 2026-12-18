# Independent verification — variable-split closure of the theta body

Verifier: `split-verifier`, shared task `task-8` (tree `tree-6737c631310d6779`), 2026-12-18.

Files reviewed: `README.md` (at review time still the unfilled template), `checks/README.md`,
`checks/split_closure_sdp.py`, `checks/split_closure_results.json`. Only this `verify.md` was written.

## Verdict

Claims 1 and 2 are correct as stated: the symmetry reduction is valid and the perspective SDP is an
exact representation of the variable-split convex hull, not a relaxation. The four pairs of numerical
values and the direction of the inequality in Claim 4 reproduce independently (CLARABEL and SCS).
The key warning is Claim 5: **no all-n conclusion about Theta(C7) follows from the C7^2 value.** The
level-2 value improves only the level-2 relaxation. VSC is not multiplicative (the C5 values below
directly refute that), and the usual theta-body route to all n (submultiplicativity) is unavailable.
A tempting statement `Theta(C7) <= sqrt(10.936722) = 3.30707... < theta(C7)` is unjustified. The
current README contains no completed claim or log entry, so there is no overclaim in it to flag; the
constraints on what may be written there are listed in section 5.

## 1. Symmetry reduction: valid

Let `C_v = conv(TH(G) cap {x_v=0} union TH(G) cap {x_v=1})` and `VSC(G) = cap_v C_v`.
`TH(G)` is invariant under every automorphism of G, so `C_v` maps to `C_{sigma(v)}` and
`VSC(G)` is convex and invariant under a vertex-transitive group `Gamma`.

For any `x in VSC`, the group average `bar x = (1/|Gamma|) sum_{sigma in Gamma} sigma x` is in
`VSC`, has the same objective `1^T x`, and is uniform because Gamma is transitive on vertices. Hence
the optimum over VSC is attained at a uniform point `x = c 1`. For a uniform point, choose for every
v an automorphism `sigma` with `sigma(v0)=v`. Then `C_v = sigma(C_{v0})` and `sigma x = x`, so
`x in C_v` if and only if `x in C_{v0}`. Therefore intersecting all variable splits on the uniform
subspace is exactly the single split at `v0=0` used in the perspective SDP. (This is an average in
the continuous convex set; no integrality or divisibility is involved.)

As an empirical check, I also solved the full non-symmetry-reduced SDP (a separate perspective
block for every vertex split) at default CLARABEL tolerance: C5 gave 2.0000000096 (symmetric run
2.0000000002), C7 gave 3.0000000206 (symmetric 3.0000000007), and C5^2 (all 25 splits, solver
status `optimal_inaccurate`) gave 4.99999967 (symmetric 5.0000000000). These agree, as the proof
requires.

## 2. Perspective SDP: exact, not a relaxation

Write `R(a) = [[1,a^T],[a,F_a]]` for a lift of `a in TH(G)`. If `a in TH cap {x_0=0}`,
`b in TH cap {x_0=1}` and `lambda in [0,1]`, then `U=lambda R(a), W=(1-lambda)R(b)` satisfies
every constraint in the script: `U,W>=0`, `U00=lambda`, `W00=1-lambda`, the diagonal identities,
the edge zeros, `U01=0`, `W01=1-lambda`, and `U[0,1:]+W[0,1:] = lambda a+(1-lambda)b`.
Conversely, if `0<lambda<1`, define

    a = U[0,1:]/lambda,   F_a = U[1:,1:]/lambda,
    b = W[0,1:]/(1-lambda), F_b = W[1:,1:]/(1-lambda).

Then `U/lambda` and `W/(1-lambda)` are PSD lifts (the diagonal identities, edge zeros and
`a_0=0`, `b_0=1` are exactly the constraints), so `a in TH cap {x_0=0}` and
`b in TH cap {x_0=1}`. At the boundary `lambda=0`, PSD plus `U00=0` forces `U=0` (row/column 0
must vanish), leaving `W` a valid lift with `W00=1`; `lambda=1` is symmetric. Hence the projection
of the feasible set onto `x` is exactly `conv(TH cap {x_0=0} union TH cap {x_0=1})`.
The additional constraint `U[0,1:]+W[0,1:]=c 1` is just the intersection with the uniform subspace;
at vertex 0 it forces `c=1-lambda`. Thus this is an exact representation of the uniform slice of the
variable split, not a relaxation.

## 3. Independent numerical recomputation

I built the graphs from scratch as `A(C_q^n) = (A(C_q)+I)^{\otimes n} - I` (so C7^2 is the strong
square: 49 vertices, 196 edges; C5^2: 25 vertices, 100 edges) and solved the diagonal-lift theta SDP
and the perspective SDP independently, without importing `checks/split_closure_sdp.py`. Environment:
a fresh `/tmp` venv with numpy 2.5.5, cvxpy 1.9.4, clarabel 0.11.1, scs 3.4.0; runs with
`python -B -W error`. Closed forms: `theta(C_n) = n cos(pi/n)/(1+cos(pi/n))`, so
`theta(C5)=sqrt(5)=2.23606797749979`, `theta(C7)=3.3176672073940954`,
`theta(C7)^2=11.0069156990181356`; `theta(C5^2)=5`.

| G | theta closed form | theta CLARABEL (default) | theta SCS (default) | VSC CLARABEL (default) | VSC CLARABEL (tol 1e-10) | VSC SCS (default) |
|---|---:|---:|---:|---:|---:|---:|
| C5 | 2.23606797749979 | 2.23606797729292 | 2.23606795207162 | 2.00000008357107 | 2.00000000019694 | 2.00000092000208 |
| C7 | 3.31766720739410 | 3.31766720367411 | 3.31766724426113 | 3.00000001211727 | 3.00000000071308 | 3.00000290247469 |
| C5^2 | 5 | 5.00000000233515 | 5.00000535608268 | 5.00000000466036 | 5.00000000001425 | 5.00005113384372 |
| C7^2 | 11.00691569901814 | 11.00691567193628 | 11.0069174878435 | 10.93672207259753 | 10.93672206990910 | 10.9364674119876 |

Notes on tolerance: my default CLARABEL runs reproduce the four theta-body values and the four VSC
values in `split_closure_results.json` to all printed digits. SCS agrees with CLARABEL to about
1e-5 at default SCS settings. Tightening SCS on C7^2 gives VSC = 10.9367220403371 at
`eps_abs=eps_rel=1e-8` (and theta = 11.0069156990181 at `eps=1e-7`), confirming the CLARABEL value.
Tightening CLARABEL to `tol_feas=tol_gap_abs=tol_gap_rel=1e-10` gives the `VSC CLARABEL (tol 1e-10)`
column; the theta solves at that tolerance report `optimal_inaccurate` (their values do not move by
more than 2.5e-9), so the default CLARABEL theta values remain the appropriate like-for-like
comparison with the reported JSON. The small C7^2 discrepancy of the theta SDP from the closed form
(2.7e-8) is solver error and is two orders of magnitude smaller than the 0.07 gap below.

The two C7^2 conclusions survive with large margins: `10.9367220699 < 11.0069156990` by
0.0701936291 (0.0701936020 against the direct numeric theta SDP), and `10.9367220699 > 10` by
0.9367220699. A separately solved MILP (HiGHS through scipy, mip_gap=0) confirms
`alpha(C5)=2, alpha(C7)=3, alpha(C5^2)=5, alpha(C7^2)=10`.

## 4. Direction of the inclusion: correct

For every v, `C_v subset TH(G)` since TH is convex and contains both pieces, hence
`VSC(G) = cap_v C_v subset TH(G)`. Also every independent-set incidence vector `chi_S` lies in
TH and, for each v, lies in the appropriate branch (`x_v=0` if v not in S, `x_v=1` if v in S); hence
`chi_S in C_v` for all v and `STAB(G) subset VSC(G)`. Thus

    alpha(G) <= max_{x in VSC} 1^T x <= theta(G).

If `t1(G)` denotes the optimum over the full first split closure (all split disjunctions), the
variable splits are among the disjunctions, so `t1(G) <= max_{VSC} 1^T x`. At C7^2:

    10 = alpha(C7^2) <= t1(C7^2) <= VSC(C7^2) = 10.936722... < table theta(C7^2) = 11.006916...

so 10.9367 is an upper bound on alpha (and on t1), not a lower bound; alpha=10 is the lower
bound for the relaxation value. The strict reduction is only of the level-2 theta relaxation. A
numerically convenient `sqrt(10.936722...) = 3.3070715... < theta(C7)=3.3176672...` must not be
read as a bound on Theta(C7) (section 5). For C5^2 the closure value is 5, equal to both alpha(C5^2)
and theta(C5^2), so there is no strict level-2 improvement there.

## 5. All-n implication: none; C5 calibration; README

`alpha` is supermultiplicative (`alpha(G^{m+n}) >= alpha(G^m) alpha(G^n)`), so a bound on one
finite level, such as alpha(C7^2) <= 10.9367, is a lower-bound ingredient (`Theta(G) >= alpha(G^2)^{1/2}`)
not an upper bound. The theta-body all-n bound uses Lovasz multiplicativity
`theta(G box H) <= theta(G) theta(H)`. The variable-split closure does not have it: independently,

    VSC(C5) = 2.0000000002  (theta(C5) = sqrt(5) = 2.2360679775),
    VSC(C5^2) = 5.0000000000 > VSC(C5)^2 = 4.

C5 is therefore a direct warning: a strict one-level VSC gap below theta (2 < sqrt(5)) does not
persist; at level 2 the VSC value is the full theta value 5. So `VSC(C5^2)=5 > VSC(C5)^2`
refutes submultiplicativity of VSC, and there is no valid iteration `VSC(C7^{2k}) <= VSC(C7^2)^k`
or rate conclusion from the single level-2 number. Whether deeper/finite split depth can produce a
limsup rate below theta(C7) remains open; this computation neither proves nor refutes it.

README status at review: it is the unedited campaign template (no Plan/Log/Claims entries yet),
so there is **no overclaim in README to flag**. Do not later write that this proves
`Theta(C7) <= 3.30707`, `Theta(C7) < theta(C7)`, or that the level-2 value is a rate or all-n bound.
The accurate claim is: the numerical variable-split closure value at level 2 is 10.93672207
(alpha=10 <= t1 <= this < theta(C7)^2), with no asymptotic implication.

## 6. Residuals, branch reconstruction, dual certificate (C7^2)

Tight CLARABEL solution (`tol_gap_abs=tol_gap_rel=tol_feas=1e-10`, status `optimal`):
value = 10.936722069909104, c = 0.22319840958998172, lambda = 0.7768015904097327.

* PSD slack: min eigenvalue U = -2.14e-11, W = -1.50e-11 (within solver tolerance).
* Linear residuals: `max |U00-lambda| = 1.46e-13`, `|W00-(1-lambda)| = 4.07e-13`,
  `|U01|=5.18e-14`, `|W01-(1-lambda)|=8.06e-14`; diagonal identities 3.40e-13 (U),
  3.84e-13 (W); max edge entry 3.90e-13 (U), 5.64e-13 (W); `max |U[0,1:]+W[0,1:]-c|` = 1.53e-13.
* Reconstructed branches: `a=U[0,1:]/lambda`, `b=W[0,1:]/(1-lambda)`:
  `a_0 = -6.67e-14`, `b_0 - 1 = 3.61e-13`; `max |lambda a+(1-lambda)b - c1| = 1.53e-13`.
  Lifts `R(a), R(b)` have min eigenvalues -2.75e-11 and -6.87e-11, diagonal defects
  4.38e-13 and 1.72e-12, and edge defects 5.02e-13 and 2.53e-12. Hence (up to floating-point
  tolerance) `a in TH cap {x_0=0}`, `b in TH cap {x_0=1}`, and `x=c1 = lambda a +(1-lambda)b`.
  The branch sums are `1^T a = 10.99610059` and `1^T b = 10.73006590` (weighted average = value).
* Raw Clarabel dual on the same canonicalized problem: primal `10.936722069909104`, dual objective
  upper bound `10.936722069949333` (gap 4.02e-11); solver residuals `r_prim=2.36e-11`,
  `r_dual=4.89e-12`; explicit residuals `||Ax+s-b||=1.82e-10`, `||Px+q+A^T z||=4.62e-10`,
  `s^T z=2.76e-9`. Unpacked PSD cone blocks of the dual have min eigenvalues 1.10e-11 and 3.45e-11;
  the two nonnegative dual coordinates are >= 3.58e-11; the zero-cone slack is exactly 0.
  Thus the numerical dual upper bound is 10.9367220699493, still 0.07019362907 below theta(C7)^2.
  These are floating-point certificates, not exact rational interval bounds; the result should be
  labeled numerical.

Overall: the SDP/reduction claims and reported numerical values are verified. Any claim that this
finite-level improvement bounds Theta(C7), or that finite split depth already gives a rate below
theta, is not supported and should be excluded from the campaign claims.