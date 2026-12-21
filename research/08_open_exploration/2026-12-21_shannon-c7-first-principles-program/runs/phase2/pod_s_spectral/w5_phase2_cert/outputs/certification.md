# w5 Phase-2 certification report — exact/lab checks of Pod S candidates

## 1. Anchors recheck (`anchors_recheck.json`)

Re-run against Phase-0 w5 output: PASS, no discrepancies.
`theta(C5)=sqrt5`; `theta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.3176672073940954...`
(root of `t^3+7t^2-49t+49=0` in (3,4)); `theta(C7bar)=7/theta=2.109916264174742...<sqrt5`;
`alpha(C5^n)=2,5,10,25` (n=1..4; n=3 exact slice DP); `alpha(C7)=3`, `alpha(C7^2)=10`
(exact B&B 3725 nodes), `alpha(C7^3)=33` cited prior Lean; G27 SRG(27,10,1,5), `alpha=6`,
`rank_Q(I-A)=7`, `theta=9` exact rational PSD.

## 2. Reflexive homomorphism densities (`hom_density_cert.json`)

Exact rational values (own integer formulas; no floats):
- `t(K2,C5^refl)=3/5`, `t(K2,(C5^2)^refl)=9/25`, `t(K2,C7^refl)=3/7`,
  `t(K2,(C7^2)^refl)=9/49`; also `Kbar_m`: `t(K2,Kbar_m)=1/m`, etc.
- Multiplicativity `t(F,(G boxtimes H)^refl)=t(F,G^refl)t(F,H^refl)` verified for
  F in {K2,K3,P3,C4} and products (C5,C5),(C5,C7),(C7,C7),(K2,C5) with exact Fractions.
- **Complement hom-density non-multiplicativity** (exact):
  `t(K2,C5bar)=2|E|/n^2=10/25=2/5`;
  `t(K2,(C5^2)bar)=2*200/625=16/25 != (2/5)^2=4/25`.
  **Discrepancy in lead notes:** `PHASE2_LEAD_NOTES.md` quotes `0.2` and `0.32`, which
  are `|E|/n^2` (half the hom density).  Correct hom densities are `2/5` and `16/25`;
  conclusion (nonmultiplicative) unchanged.
- **Single-density monotonicity/validity kills:**
  `f=1/t(K2,G^refl)=n^2/(n+2|E(G)|)` gives `f(C5)=5/3<2=alpha(C5)` and
  `f(C7)=7/3<3=alpha(C7)` — fails validity.  Explicit monotonicity counterexample:
  `G=K2 disjoint_union K1 <=_c H=P3` via `Gbar=P3 -> Hbar=K2+isolated`, map `0->0,1->0,2->2`;
  but `t(G)=5/9<T(H)=7/9` so `f(G)=9/5 > 9/7=f(H)`.

## 3. Reflexive-monomial LP (`reflexive_lp_repro.json`, `reflexive_counterexample.json`)

- Lead 9-F LP reproduced independently with our own exact `t` table: optimum
  `f(C7)=3.5` (log `1.2527629685`), edgeless exponent `=1`, validity margins on the
  20-graph lead testbed nonnegative to `1e-14`.  The optimal exponents are **nonunique**
  and ill-conditioned (different optimal solvers report `e` entries with magnitude
  up to hundreds; our minimizer `[4.922,0,-1.58,0.441,-10.609,1.961,0.89,-0.459,5.035]`
  gives the same 3.5).  It is a numerical LP value, not a proof of a global optimum or
  of an all-graph admissible monomial.
  **Dual/tight-constraint check (numerical HiGHS):** dual marginals `y<=0`
  (max `1.24e-14`), only `C6` (`-1.0`) and `edgeless` (`-0.154151=ln(6/7)`) are
  nonzero; dual objective `b.y=1.25276296849537` equals primal log `f(C7)` to
  `2e-15`; dual stationarity `c - A^T y` residual `6.4e-15`; complementary slackness
  residual `2.4e-15`.  Tight primal constraints at this minimizer:
  `Petersen,P3,P7,C6,C8,K2,3,K2,4,K2,5` (all margins `<1e-9`).  The dual is therefore
  numerically consistent, though not a rational proof of the global optimum.
- w2 extended 38-F LP (adds C6..C9, P6..P8): `f(C7)=sqrt(10)=3.16227766017`,
  `f(C7^2)=10`; with added `f(C7)>=Theta_lo`: `f(C7)=3.258840754747` (pinned at the
  input lower bound); no-edgeless also sqrt10.  But these are finite-testbed values.
- **FALSIFICATION on disconnected graphs (exact rational t, exact component alpha):**
  Validity `f(G)>=alpha(G)` must hold for all graphs, including disconnected unions.
  Evaluating the reported LP minimizers with our own exact hom counts:
  - w2 `extended_LP`: `G=K2⊔K1⊔K1` (n=4, alpha=3) gives `f~0.187<3`
    (margin `-2.81`); `G=P3⊔K1` (alpha=3) gives `f~1.470<3` (margin `-1.53`).
  - w2 `extended_LP_with_Theta_lo`: same two graphs `f~0.195<3`, `f~1.455<3`.
  - lead 9-F LP: `G=K3⊔K1` (alpha=2) gives `f~0.590<2`; `G=P3⊔K1` gives `f~2.847<3`.
  (Alpha values exact by component additivity and alpha(K3)=1, alpha(K2)=1, alpha(K1)=1,
  alpha(P3)=2; all structural.)  Margins are huge relative to float64 exponent noise.
  w2's wider validation covered only connected graphs plus edgeless graphs, so it missed
  these; w2 additionally reports monotonicity failures on connected pairs for the same
  candidates (`02_validate_reflexive_candidates.json`).  **Verdict: the sub-theta
  reflexive-monomial LP points sqrt(10) and 3.25884 are invalid**, not spectral points.

## 4. Variable-split closure VSC (`vsc_recompute.json`)

Independent perspective-SDP implementation (CLARABEL + tight SCS), two solvers:
- `VSC(C5)=2.000000084 / 1.9999999998`; `VSC(C7)=3.000000012 / 2.9999999956`;
- `VSC(C5^2)=5.0000000047 / 5.0000001447` -> **exact 5** by sandwich
  `alpha(C5^2)=5=theta(C5^2)`;
- `VSC(C7^2)=10.9367220726` (CLARABEL), tight SCS `10.9367220403`;
  (Phase-1 w4 default SCS `10.936467412` is `2.5e-4` low — tolerance issue; CLARABEL
  and tight SCS agree to `3e-8`).
- Non-submultiplicative finite-level trap exact: `VSC(C5)=2<sqrt5` but
  `VSC(C5^2)=5>4`; no all-n bound.

## 5. PSD box-secant / `Phi_box=1+r_+` (`phi_box_cert.json`)

- **Exact `r_+(C5)=r_+(C7)=2`, `Phi_box=3`.**  Integer rank-2 Gram factors:
  C5 vectors `[(10,0),(3,10),(-8,6),(-8,-6),(3,-10)]`, C7 vectors
  `[(10,0),(6,8),(-2,10),(-9,4),(-9,-4),(-2,-10),(6,-8)]`: positive diagonals,
  strictly negative dot products on every nonedge, rank 2 over GF(prime).  Rank 1
  impossible: `X=vv^T` with `X_ij<0` on nonedges would 2-colour the nonedge graph;
  C5 nonedge graph is C5 (odd cycle), C7 nonedge graph contains triangle `{0,2,4}`.
- **`r_+(C7^2) in [9,10]`, `Phi_box<=11`:** exact integer factor `Vint` 49x10 from
  Phase-0 w4 re-verified: exact integer Gram `V V^T`, positive diagonal, all **980**
  nonedges strictly negative (max nonedge integer `-16,348,207,668`), rank 10 mod
  1,000,003 (hence rank 10 over Q, shape bound 10).  Lower 9 from `alpha=10<=1+r_+`.
  `sqrt(11)=3.31662479036 < theta(C7)` exact via rational bracket (theta_lo^2>11).
- **`r_+(C7^4)<=146`, `Phi_box<=147`:** Phase-1 integer witness 2401x146 re-verified:
  positive diagonal, all **2,785,160** nonedges strictly negative; but `147^(1/4)=3.482>theta`
  so no sub-theta finite bound.
- `Phi_box` non-submultiplicative: `Phi_box(C7)^2=9 < 10 <= Phi_box(C7^2)`.

## 6. Inertia bounds (`inertia_bounds.json`)

Adjacency inertia (eigenvalues of `A(C_q^n)` are `prod_j(1+lambda_j)-1`;
`I+A` is not an admissible zero-diagonal adjacency for Cvetkovic):
- C5 n+=3,n0=0,n-=2 -> bound 2; C7 (3,0,4)->3; C7bar (3,0,4)->3;
  G27 (21,0,6)->6 = alpha exact; C5² (9,0,16)->9;
  C7² (21,0,28)->21; C7³ (117,0,226)->117; C7⁴ (825,0,1576)->825.
- Matches w3 `02_inertia_bounds.json` exactly for n=1..4 (n+ counts 3,21,117,825).
  Bounds are far above alpha on C7^n; no gain.  `min_abs_eigenvalue` gaps recorded
  (0.07..0.62) justify sign counting.
  (An earlier draft of our script wrongly used Kronecker-sum eigenvalues; corrected
  against the exact strong-product identity and w3's independent tables.)

## 7. ESH (exact-subgraph hierarchy) recheck (`esh_recheck.json`)

- Rebuilt Aut(C_p^d)-orbits independently with own permutation generators:
  matches all 9 w3 orbit files: p5d1 k3/4/5 = 2/1/1; p7d1 k3/4/5 = 4/4/3;
  p7d2 k3/4/5 = 63/627/5061.  File representatives are valid subsets, one per orbit.
- Probe values on C7²: k3 `11.006915728062`, k4 `11.006915716282`.
  Exact `theta(C7)^2=11.006915699018`; both raw values exceed it by `2.90e-8` and
  `1.73e-8` — solver tolerance only (CLARABEL/`optimal_inaccurate`).  They are
  theta²-tight to tolerance, **not** strict improvements; `alpha(C7^2)=10`.
- w3 `03_other_bounds`: `theta'` matches theta on C5/C7 within ~1e-8; its C7² theta
  entry `11.006930759467` differs from exact `theta^2=11.006915699018` by `1.51e-5`
  (status `optimal_inaccurate`) — do not use it for tight comparisons.

## 8. w4 asymmetric corner `C_lambda` (`asymmetric_corner_cert.json`)

Exact rational-bracket verification of thresholds
`f_lambda(G)=1/max(1/theta(G), lambda*alpha(G)/n)`:
- C5: `2/5 < 1/sqrt5` exactly -> `f_lambda(C5)=sqrt5` for all `lambda<=1`.
- C7 below theta requires `lambda > 7/(3 theta) = 0.70330542139158...`;
  C7 validity `f>=3` requires `lambda<=7/9`.
- Kbar2/C3 exact witness: `(lambda,lambda) in C_lambda(Kbar2)` has sum `2lambda>1`,
  outside the forced direct-sum simplex; `f_lambda(Kbar2)=1/lambda<2` for `lambda>1/2`.
- Incompatibility: necessary threshold `0.7033054...` vs allowed `<=1/2`;
  gap `0.2033054...` >0 exact.  Also for a multiplicative version, if
  `f_lambda(C7)<theta` then `f_lambda(C7bar)=theta(C7bar)` and product
  `<theta*theta(C7bar)=7=alpha(C7 boxtimes C7bar)` would contradict validity.
- G27 window `[9/14,3/4]` (validity/correct f<=7) lies entirely inside
  `lambda>1/2`, so killed by Kbar2.  Tensor-root `D_k` values are `theta` on
  C5/C7/G27 (theta-tight), not below theta.  Kbar2 forcing C(Kbar_m)=simplex holds
  exactly for every C1+C3 corner.

## 9. Tolerance rules and w1/w2/w3/w4 noted discrepancies

1. Any raw solver value below exact `alpha(G)` (or certified lower bound) is noise:
   examples in Phase 1/2: w2 C5²/C5×C7 SCS below alpha; w3 C7² theta 1.5e-5 high due
   `optimal_inaccurate`; ESH k3/k4 above theta² by ~2e-8; `K̄5` lead H2 case.
   Use tolerance `>=1e-4` for solver tables or exact certificates; never promote a
   finite numerical value to a proven bound.
2. **w2's sub-θ reflexive LP points are invalid** (disconnected-graph counterexamples);
   w2's own validation also finds monotonicity violations on connected pairs.  No
   sub-θ bound.
3. **Lead notes complement example factor-2 normalization** (0.2/0.32 edge-density
   vs hom-density 2/5,16/25) — conclusion unchanged.
4. **Lead/w2 reflexive LP optimum 3.5** reproduced numerically; nonunique and
   ill-conditioned exponents; no exact rational dual proof of 3.5 reported.
5. **w3 inertia, ESH orbit counts, w4 threshold constants** independently match;
   ESH/theta' raw values have the tolerance exceptions above.
6. w1 Phase-2 outputs (`01_vrana_obstruction`, `02_small_types_n4`,
   `03_named_types`, `03c_n7_alpha`, `05_crosscheck_h5u`): recorded values are
   numerical orbital/SCS SDP plus exact HiGHS alpha; `03c` row 1 is time-limited
   (`alpha=67`, status 1, gap 0.567) and not an exact value.  `05` full-SDP vs orbital
   θ/θ' agree to ~7.8e-6/2.7e-5 (solver tolerance).  We did not re-solve the 120
   orbital SDPs here; no additional discrepancy asserted beyond these labels.
