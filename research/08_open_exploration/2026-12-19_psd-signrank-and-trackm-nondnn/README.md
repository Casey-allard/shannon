# PSD sign-rank / Box secant and non-DNN Track M simplex QP

| Field | Value |
| :--- | :--- |
| Status | **closed — no new certified lead; n=2 sign-rank decision is r_+=10 numerically, n=3 target r<=35 not reached, Track M values are lower bounds only** |
| Started | 2026-12-19 |
| Question | PSD sign-rank / Box secant on C7^2 and C7^3; non-DNN simplex-QP evaluation of Psi_{d,k}(C7) at d=3,4,5 |
| Builds on | `PLAN.md` §1 Track H/Track M; `research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md`; `research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md`; Stage-18 sign-rank witnesses; Stage-27 Thm 3.1 |
| Assumption it breaks | non-convex PSD rank/sign structure (Track H) and non-DNN finite-d simplex QPs (Track M); it does **not** revisit HOC, DNN/Track-M SDPs, minrank, quotients, or Lasserre-1 |

## 1. Definitions and mandatory calibration

For a graph `G`, `r_+(G)=min{rank X: X>=0, X_uv<0 on all non-edges u != v}` and
`Phi_Box(G)=1+r_+(G)`.  Proof of `alpha(G) <= 1+r_+(G)` (Stage-27 Thm 3.1):
for an independent set `I` of size `m`, the PSD principal submatrix `X_II` has
strictly negative off-diagonals and positive diagonal.  A PSD matrix with all
off-diagonals strictly negative is an irreducible singular M-matrix when
singular, so its nullity is at most 1; hence `rank(X_II) >= m-1`, and
`rank(X) >= m-1 = alpha-1`.  (Equivalently a Gram matrix with all pairwise
inner products negative is a negative-obtuse set; at most `r+1` such vectors
exist in `R^r`.)  The constant `+1` is forced: the regular `(r+1)`-gon/simplex
attains `m=r+1`.

The optimization uses `X=VV^T` with unit rows and the smooth largest-nonedge
objective `logsumexp(beta * <v_u,v_v>)/beta` (L-BFGS-B, softmax beta stages
30->100, plus a 300 stage for structured starts).

### Calibration gate (all exact/known values matched)

| item | known value | this run |
| :--- | :--- | :--- |
| `r_+(C5)`, Phi_Box | 2, 3 | best non-edge dot **-0.809017** at r=2 |
| `r_+(C7)`, Phi_Box | 2, 3 | best non-edge dot **-0.222521** at r=2 |
| C5^2 r=4 / r=5 | infeasible (alpha=5 => r>=4, prior exact Phi_Box=7) | best 0.00751264 / 0.00542457 (positive) |
| `r_+(C5^2)`, Phi_Box | **6**, 7 (Stage-18 homomorphism pinning) | r=6 gives **-0.116592**; r=4,5 positive |
| C5 Psi_{2,1}, Psi_{4,2} | 5 and 25 (u1(C5)=1/(2cos(pi/5))) | **4.99999999999995**, **24.999999999999996** |
| `Psi_{2,1}(C7)` | exact record `7+theta_7=10.317667207394...` | **10.31766720735031** (diff 4.4e-11), KKT 1.8e-12 |

The Cycle-21 `10.434196` is a certified **upper bound** from the K2 odd-cycle
parity argument, not the minimization value; the table value `7+theta_7` is
reproduced.  Its support size here is 15.

## 2. Side A — PSD sign-rank

### 2.1 n=2, C7^2 (49 vertices)

- A priori: `alpha(C7^2)=10` => `r_+ >= 9`.
- **r=10 witness (Stage-18, independently rechecked here):**
  max non-edge dot **-0.0163485790**, `lambda_min(X)=-2.66e-15`,
  rank **10**, diagonal deviation `4.44e-16`.  Saved as
  `witness_c7sq_signrank_r10_verified.json`.
- r=10 re-optimization reached `-0.0148672784` and random starts at r=10
  reached `-0.0074815513`; neither beats the Stage-18 witness.
- **r=9:** 100 random starts, then 100 starts plus a truncated-witness seed,
  all give **best max non-edge dot = +0.0033352841** (best random
  +0.0096121947).  No strict negative margin was found.
- **Decision (numerical, not a proof): `r_+(C7^2)=10`**, i.e.
  `Phi_Box(C7^2)=11`.  r=9 remains formally open (no algebraic
  infeasibility certificate), but the search provides no r=9 lead.
- Symmetry: the `Z7^2`-circulant restriction is known exactly to have rank
  floor 24 (Stage-27 Thm 3.2); the rank-10 witness is strongly non-circulant.
  Circulant/block-circulant symmetry **hurts** here, so no symmetric search can
  see the Stage-18 beat.
- Tried `r=9,10`; best margins reported are exact float64 values from saved
  factors (`signrank_c7sq_results.json`, `signrank_c7sq_r10_truncV.npy`).

### 2.2 n=3, C7^3 (343 vertices)

`alpha(C7^3)=33`, so `r_+ >= 32`.  Existing Stage-18 block-simplex witness:
rank **41**, max non-edge dot **-0.0131725529**, `lambda_min=-9.67e-15`,
hence `Phi_Box(C7^3) <= 42 > theta^3=36.517277` (verified again here).
We ran at r=35,36,37,38,40: 10 random starts per r, plus structured starts
from the top-r Gram of the r=41 witness and from a product-perturbed
`U(C7^2) tensor U(C7)` seed.  None found a strict negative margin:

| r | best max non-edge dot | strict negative? |
|---:|---:|---|
| 35 | +0.0035931114 | no |
| 36 | +0.0056870725 | no |
| 37 | +0.0057225166 | no |
| 38 | +0.0048218540 | no |
| 40 | +0.0059171485 | no |
| 41 (reference) | **-0.0131725529** | **yes (known witness)** |

Thus the smallest rank attaining a strictly negative margin remains **41**;
the target `r<=35` (`Phi<=36`) was **not reached**.  No new witness was
produced for r<=40, and no impossibility proof is claimed.

## 3. Side B — Track M non-DNN simplex QP

`M_{d,k}=L_{u1}^{otimes(d-k)} otimes Q_{C7}^{otimes k}`,
`L=I+u1 A(C7)`, `u1=1/(2cos(pi/7))`, `Q=I+A(C7)`,
`Psi_{d,k}=1/min_{p in Delta} p^T M_{d,k} p`.  All matrix-vector products are
tensor contractions; no dense `7^d x 7^d` matrix is materialized for d>=4.
Warm starts: blurred independent-set seeds (`I2_10`, `I3_33`, `I4_108`,
`I5_367`), tensor-product seeds from lower minimizers, and random Dirichlet
starts; mirror-descent/multiplicative polish plus a Frank-Wolfe step.

The table reports **candidate upper bounds on `min p^T M p`** and hence
**rigorous lower bounds on `Psi_{d,k}`**.  `theta-root` positive means the
root is below theta (expected for a lower bound); it is NOT an upper bound on
Psi.  `baseline alpha` is `theta^{1-k/d} alpha(C7^k)^{1/d}`; `baseline ThetaL`
is `theta^{1-k/d} Theta_lo^{k/d}` with Theta_lo=3.2588407547461085.
Gaps are `root - baseline` (positive = lower bound above baseline).

| d,k | theta_frac | best p^T M p | Psi_lower^(1/d) | theta-root | gap vs alpha-baseline | gap vs ThetaL-baseline | support | KKT (E-gmin) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3,1 | 0.3333 | 0.0287978033 | 3.2624726522 | 0.0551945552 | +0.0542662708 | -0.0354686859 | 59 | 8.92e-16 |
| 3,2 | 0.6667 | 0.0300141061 | 3.2177936871 | 0.0998735203 | +0.0045454838 | -0.0605390659 | 36 | 9.23e-16 |
| 4,1 | 0.2500 | 0.0086232658 | 3.2815729056 | 0.0360943018 | +0.0463446363 | -0.0212888771 | 243 | 5.17e-14 |
| 4,2 | 0.5000 | 0.0089653691 | 3.2498098919 | 0.0678573155 | +0.0107691552 | -0.0383125368 | 189 | 9.89e-16 |
| 4,3 | 0.7500 | 0.0091338366 | 3.2347199721 | 0.0829472353 | +0.0000000000 | -0.0387288785 | 231 | 0.0 |
| 5,2 | 0.4000 | 0.0026813305 | 3.2683603360 | 0.0493068714 | +0.0137448086 | -0.0256499247 | 478 | 9.83e-16 |
| 5,3 | 0.6000 | 0.0027019627 | 3.2633535785 | 0.0543136289 | +0.0122117472 | -0.0188915423 | 405 | 9.58e-16 |

Known Cycle-21 comparisons: d3,k1=34.7248708858, d3,k2=33.3176672074,
d4,k3=109.4830178440, d5,k3=370.1013393861 all reproduce the report;
d4,k2 here is 111.5403043241 (the report's 111.725257 was an empirical
value not reached by these starts); d4,k1=115.965346264; d5,k2=372.949180230.
KKT checks: max over support of `Mp` minus min over support ≤2.6e-13;
`E-gmin` is ≤5.2e-14; `grad_max_all` ranges 0.019–0.114 because inactive
entries have larger gradient, as required for a local minimum.

**Honesty:** every p gives `min p^T M p <= p^T M p`, so these values are
upper bounds on the minimum and lower bounds on Psi, not upper bounds on Psi.
The only sound general upper bound is `Psi_{d,k} <= theta^d`.  Thus this
scan does not certify a strictly sub-theta `Theta_mix`; it does show that the
local lower-bound roots remain below theta and that finite-d lower bounds
sometimes lie above the product baseline (the known non-affine bump), but
**no genuine lead is produced**.

## 4. Verdict

- **Side A:** no lead.  r=10 is the numerically supported n=2 value
  (`Phi_Box(C7^2)=11`); r=9 was not found.  On C7^3 no negative margin below
  r=41 was found; target r<=35 not reached.  The only verified n=3 value
  remains the prior rank-41 witness, giving `Phi_Box(C7^3)<=42`.
- **Side B:** no lead.  Calibrations match; all seven requested `(d,k)` cases
  give strong local lower bounds on Psi (upper bounds on `min p^T M p`) but
  no certified upper bound below theta.  Their lower-bound roots are
  3.2178–3.2816, i.e. below theta; this is not evidence of a strict
  sub-theta bound and cannot establish a non-affine asymptotic lead.

## 5. Reproduce

`python3 -B checks/verify_results.py` (independent reload of witnesses and
recomputation of sign-rank margins / Track-M objectives) reports `ALL PASS`.
Run the two solver scripts from `checks/` with `CUDA_VISIBLE_DEVICES=""`:
`signrank_search.py --mode all` and `trackm_simplex.py`.  Machine-readable
results: `signrank_calibration.json`, `signrank_c7sq_results.json`,
`signrank_c7cube_results.json`, `trackm_simplex_results.json`, plus witness
`.npy`/JSON files.