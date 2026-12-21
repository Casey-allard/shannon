# Phase 16 submission — optimize R_phi and R2 on P6 at u1

**Worker:** c7-s-w2 (task-118, tree-6be26c8968d658d3).

## Result: best remains HxH; no R_phi<=0 or lower candidate found

Best known point is H⊗H (H uniform on the n=3 hyperplane `x0+2x1+3x2=0`):
- `R_phi(HxH)=0.30498132590759086` (`2*0.15249066295379543`),
  `R2(HxH)=0.16250242217730482` (`2*0.08125121108865241`);
- target `nΛ ln(1/u1)=0.90007409401143581`, `Ephi=1.2050554199190266`,
  `EH=1.4881433647523385`;
- per-coordinate `c=R_phi/n=.050830220984598475`, `c2=R2/n=.027083737029550803`, identical
  to H n3 (R_phi/R2 additive under tensor product).

Per-level (n=6): levels 0 and 3: `Ephi=.602527709960`, `E[−lnC]=.531288258094`,
`E_adj=.254749321037`, `EC=.587847182779` (C single value); levels 1,2,4,5 deterministic
adjacent: `C=1, Ephi=0, E[−lnC]=0, E_adj=.254749321037`.  Only one branching level per
3-coordinate block pays the whole entropy target.

## Optimizations / structured families tested

| search | samples | best/min | vs H (n3) / HxH |
|---|---|---|---|
| P3 random LP vertices |80| min Rphi .79844864, min R2 .62288073 | above H (.15249/.08125) |
| P3 convex mixtures (H vs rand, rand pairs) |134| min Rphi .43221875, min R2 .26762022 | above H |
| all 8 P3 hyperplane directions |8| all Rphi .15249066295, R2 .08125121109 | equal H |
| mixtures of 8 hyperplane minimizers | uniform +40 Dirichlet | uniform Rphi1.67957; best mix1.17778813 | above H |
| P2 random LP vertices |120| best Rphi .47951126 (c .23976), best R2 .36796313 | above H per coord |
| product submanifold p⊗q, p,q∈P3 | theory+search | Rphi additive; best p=q=H → .30498133/.16250242 | best product HxH |

No non-product n6 point with lower value found.  Non-product n6 mixture evaluations were
not completed before wrap; `scripts/sparse6_lib.py` implements an exact sparse-support
n6 sequential evaluator (enumerates each x's ≤729 strong-product neighbours) and was
validated on HxH (`Rphi=.3049813259076658`, `R2=.1625024221773247`, ~10 s per HxH support).
No negative or lower candidate from it; full mixture sweep remains open.

## Verification / caveats

- n=3 values reproduce Phase14 w3: H `Rphi=.15249066295379543`, `R2=.08125121108865241`;
  per levels i=0 Ephi .60252771/Eneg .53128826/Eadj .25474932, i=1,2 C=1.
- HxH values verified two ways: additive product formula and direct sparse-n6 enumeration
  (max discrepancy <1e-13).
- All numerical (floats; LP vertices HiGHS; no exact rational/algebraic certificate).
- No finite-only Theta(C7) claim; no proof of an all-n positive constant.  Best candidate
  remains HxH; missing: a non-product n6 point with R_phi≤0/lower, or an all-n proof using
  global minimality.

## Files

- `scripts/seq_lib.py`, `scripts/01_hxh.py`, `scripts/02_p3_search.py`,
  `scripts/03_p2_search.py`, `scripts/sparse6_lib.py`
- `outputs/01_hxh_n6.json`, `02_p3_search.json`, `03_p2_search.json`,
  `03_all_hyperplane_dirs.json`, `04_mix8_hyperplanes.json`, `05_summary.json`,
  `06_sparse6_validation.json`
