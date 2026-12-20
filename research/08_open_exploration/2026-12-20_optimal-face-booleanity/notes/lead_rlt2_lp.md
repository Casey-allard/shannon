# Lead's independent RLT2+PSD upper bound on $\Phi_2(\vartheta)$

Campaign: `research/08_open_exploration/2026-12-20_optimal-face-booleanity/`

Script: [`../checks/lead_rlt2_lp.py`](../checks/lead_rlt2_lp.py)
Raw result: [`../results/lead_rlt2_lp.json`](../results/lead_rlt2_lp.json)

This is a lead-side independent calculation, **not** the official task-18 SDP
result. It should be checked against the independently derived SDP of
`npa-specialist`.

## Result

For `C7^2`, the symmetry-reduced RLT2+Shor/PSD relaxation gives

```
Phi_2(theta) <= 0.767705812620266... < 1.
```

The second-order cone/LP dual certifies the LP optimum to stationarity residual
`3.1e-14`; objective upper and dual lower agree to `1e-16`. The supplied LP
value `.429810` is compatible: this is

```
0.429810 <= true Phi_2(theta) <= 0.767706.
```

Calibrations in the same script:

| graph | RLT2 upper | comment |
|---|---:|---|
| C7, d=1 | 0.6038754716 (`= theta/7+(1-2theta/7)/(cos(2pi/7)-cos(3pi/7))`) | matches the previously known first-level vertex-cap value `U_1^*`; exact baseline Phi1 is .491760 |
| C7, d=2 | **0.7677058126** | certified upper below 1 |
| C5, d=1 | 0.6180339887 | not the actual Phi1; base RLT bound |
| C5, d=2 | **1.0000000000** | must allow 1; passes calibration |

The C5 calibration uses the analogous theta-kernel support
`B0(C5)={0,±1}^d`. The separate direct LP/Frank–Wolfe baseline
`Phi_1(sqrt5)=0.497058...` is a different quantity from the RLT2 upper bound
reported here (`0.6180339887`); the RLT2 bound at d=2 is 1.0 (no overkill).

## Derivation of the relaxation

Let `x∈P_2(theta)` and let `X=xx^T`. Average `(x,X)` over the full automorphism
group of `C7^2`. The averaged `x` is constant because Aut contains translations:
`x_v=c:=theta^2/49=0.224630932633023...`. The averaged `X` is translation and
D4 invariant: `X_uv=a_{orb(v-u)}`, ten real orbit values
`a_(0,0),a_(0,1),a_(0,2),a_(0,3),a_(1,1),a_(1,2),a_(1,3),a_(2,2),a_(2,3),a_(3,3)`.
Objective `sum x_v^2 = Tr X = 49 a_(0,0)` is unchanged by averaging, and every
linear/PSD constraint below is invariant, so restricting to this symmetric
form preserves the SDP upper bound.

The relaxed constraints are:

1. **Moment PSD.** In the Fourier basis, `M=[[1,c1^T],[c1,X]]>=0` is equivalent
   to the 49 Fourier eigenvalues `lambda_k>=0` and `lambda_0>=49c^2`.
2. **RLT from the Fourier equalities.** Multiply each real Fourier equality
   `l_chi(x)=0` by `x_w` and by `1-x_w`. Since `x_w=c`, both give
   `sum_u l_chi(u) X_wu=0`, i.e. `lambda_k=0` for all `k∈B0\{0}`.
3. **RLT from the normalization equality.** Multiply `sum_u x_u=theta^2` by
   `x_w`; this gives row sum of `X` = `c theta^2`, i.e.
   `lambda_0=49c^2`.
4. **RLT from x_i>=0 and 1-x_i>=0.** Products give
   `0<=X_ij<=c` for all `i,j` (since `x_i x_j>=0` and `x_i(1-x_j)>=0`).
5. **RLT from clique inequalities.** For every `2x2` clique `Q`,
   `g_Q=1-sum_{u in Q}x_u>=0`. Multiplying by `x_w>=0` and `1-x_w>=0` gives
   `b_w:=sum_{u in Q}X_wu` satisfying
   `5c-1 <= b_w <= c`.
6. **PSD bottom block** `X>=0`, already included in step 1.

These are exactly the constraints of `scipy.optimize.linprog` in the script.
The only matrices involved are 10 orbit variables plus 49 Fourier eigenvalue
inequalities; all are linear in `a`. Thus this is an RLT2+PSD relaxation of the
degree-2 SDP, not a degree-4 Lasserre relaxation.

## Dual certificate

The script does not trust `linprog`'s optimal value. From the solver marginals
it forms `y>=0` for the inequalities and free `nu` for equalities and checks
independently

```
49 e_0 = A_ub^T y + A_eq^T nu,
0 <= y,
49 a_0 <= b_ub^T y + b_eq^T nu = 8.450073161157...,
Phi_2 = 49 a_0 / theta^2 <= 8.450073161157... / theta^2 = 0.767705812620...
```

The maximum dual stationarity residual is `3.1e-14`, `min y >= -1e-15`.
Nonzero multipliers (compact certificate):

* `y` for `a_(0,1) >= 0`: `47.4585117843`;
* `y` for `b_(0,3) <= c`: `157.1797962177`;
* `y` for `lambda_(0,2) >= 0`: `0.9094610939`;
* `y` for `lambda_(0,3) >= 0`: `2.2236704518`;
* equality multipliers `nu` at frequencies
  `(0,1):0.7293311704`, `(1,1):29.8189221877`, `(1,2):26.5413376592`,
  `(2,2):5.9060032444`, `(0,0):-10.8624627161`.

The certificate is numerical, verified to `3e-14` in double precision and has a
large margin below 1; no exact rational/algebraic certificate is claimed in
this lead note. Both the primal LP solution and dual check are reproduced by the
script.

## Scope / caveats

* This certifies an upper bound on the **RLT2+PSD relaxation** at `d=2`, not
  directly on the exact original nonconvex quadratic maximum. Since every
  feasible `(x,xx^T)` satisfies all relaxation constraints, it is a valid upper
  bound on `Phi_2(theta)`.
* It does **not** give a uniform-in-d upper bound, does not close Theta(C7), and
  does not improve any asymptotic frontier bound by itself.
* It is not a degree-4 Lasserre SDP; the requested RLT2 variant is the one
  verified here. A degree-4 Lasserre SDP may give a sharper number, but is not
  needed to get a certified `<1` at d=2.
* The upper `0.767706` is above the known local lower `.429810`; it proves a
  genuine gap between the relaxation and the best found lower, but not the
  exact Booleanity optimum.
