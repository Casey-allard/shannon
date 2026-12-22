# Phase 41 submission — P6 LP setup + bounded random-objective attempt (no vertex at wrap)

**Worker:** c7-s-w2 (task-192, tree-6be26c8968d658d3).

## LP matrix validated
W1 first5 rows Wsel rank5; A=Wsel^{⊗6} sparse shape **15625×117649, nnz=11,390,625**,
build0.46s; b=θ^-6 ones equivalent to W^{⊗6}p=θ^-6 1; p≥0.  Known Kstar,
orbit5_R2min, leadK: support2401, sum1, max|Ap−b|=7.59e−19 feasible.

## Random-objective HiGHS attempt
One c~N(0,1) objective, `linprog(...,method='highs',options={'presolve':True,
'time_limit':25})`: **status=1 Time limit reached** (HiGHS13; primal infeasible/
incomplete), nit2284, wall27.77s.  **No vertex returned; 0 LP vertices sampled/
evaluated; no vertex R2/Rphi; no targeted objectives; no LP-vertex mixtures owned.**
w1/w4 LP processes still running at wrap (no outputs); not claimed.

## Known baselines (read-only w4 Phase41 verified)
R2-min orbit5: **R2=.02195543222542118**, Rphi=.3274220501949834, RJ=−.01156891534336,
Rfull=.04817111107855.  Rphi-min different orbit: Rphi=**.2968474043413578**,
R2=.17195478994956304,RJ=.14589101945006422.  K*: R2=.030747107974950838,
Rphi=.32819457847276823,RJ=−.020398119959694316,Rfull=.04817111107855.
leadK: R2=.19025347302616802,Rphi=.3288200505592862,RJ=.10564876689941238,
Rfull=−.06534700081814582.  Lead .030747/.296847 mixes different crystals/orbits
(corrected per w3/w4).  No R2 below n6 min, no Rphi below n6 min, no R2/Rphi≤0.

## Coverage/caveats
1 LP attempt timed out; 0 vertices; own mixture evaluations 0 (w4 local coset scans
read-only:336/56 etc no improvement).  Matrix/feasibility exact numeric verified.
Not many LP vertices; no counterexample/drop claim; no finite-only Theta(C7) claim;
no all-n proof.

## Files
- `scripts/01_p6_setup_lp.py`
- `outputs/01_p6_setup_lp.json`, `02_summary.json`, `setup_lp.log`
