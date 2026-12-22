# Phase 43 / Pod S / c7-s-w2 — P5 highspy direct model attempts (corrected; time limits)

**Write scope:** this directory only (`runs/phase43/pod_s_spectral/w2_P5_LP/`).
No git/installs/pycache/other-pod writes.

## Model construction: initial bug, corrected

Highspy 1.16.1 is available.  First attempts used `A=csr_matrix` indptr while declaring
the matrix `kColwise`, so `passModel` failed and HiGHS reported `kModelEmpty`; those
attempts were **model-building bugs, not real LP solves**.  Fixed by using
`AC=A.tocsc()` and its CSC `start/index/value`; model then built correctly
(A5=3125×16807, nnz759375, b=θ^-5 ones, p≥0, col upper inf).

Known hitting line L=[1,2,3,0,0] validated with corrected pn_lib evaluator
(`digits_n` input copied): support2401, **R2=1.488450032658642,
Rphi=1.6323564451156616, R_J=1.488450032658477, Rfull=1.488450032658581**
(A residual2.6e−18).

## Corrected highspy attempts (Gaussian c normalized unit norm unless noted)

A fresh Highs model with same CSC LP passed per attempt:
1. default dual simplex, presolve on, **time_limit45s**, Gaussian:
   `kTimeLimit`, 51.2s, simplex iter3580.  Returned incomplete p:
   A residual4.232, sum8727.99, support1172, maxp102.16 — not feasible/not a
   vertex, not evaluated for R2/Rphi.
2. **solver='ipm'**, presolve on, **time_limit45s**, Gaussian:
   `kTimeLimit`, 45.26s, IPM iterations7.  Incomplete p: A residual2.64e−6,
   sum1.009796, all16807 positive (max.000148) — not basic/vertex, not evaluated.
3. Third strategy (dual presolve off) was running when lead called wrap; killed, no
   saved result.  No further long runs.

**No P5 vertex was found: 0 P5 vertices evaluated; no mixtures.  No LP vertex
R2/Rphi or witness p exists from this block.**

## Read-only Phase43 baselines (lead w3/w4 summary; not recomputed here)

- Explicit product H×p2: **R2=.392719957, Rphi=.584176014, support1029** (best known
  P5 product baseline).
- p1^5: R2=1.319815131, Rphi=1.639784661, support3125.
- w4 line best R2=1.286922578 (line [0,1,3,2,2]); best Rphi=1.486162931
  (line [1,3,2,2,2]); pair mixtures showed humps/no lower.
- Our line L=[1,2,3,0,0] baseline above is R2 1.48845/Rphi1.63236 (worse).

No lower value than product baseline .392720/.584176 and no R2/Rphi≤0 found;
no P5 LP vertex to compare.  P5 also below-target n9/n3/n6 minima not reached by
known crystals (product .392 > n3 .081/n6 .021/n9 .006).

## Coverage/caveats
A5/nnz/known line verified; corrected attempts2 (dual/ipm) both kTimeLimit into
incomplete points, not feasible vertices; initial kModelEmpty invalid; 0 vertices,
0 mixtures; stopped at wrap.  No global minimum/counterexample claim; no finite-only
Theta(C7) claim; all numeric.

## Files
- `scripts/01_highspy_P5.py`
- `outputs/01_highspy_P5.json`, `02_summary.json`, `run.log` (corrected run; earlier
  kModelEmpty bug documented here)
