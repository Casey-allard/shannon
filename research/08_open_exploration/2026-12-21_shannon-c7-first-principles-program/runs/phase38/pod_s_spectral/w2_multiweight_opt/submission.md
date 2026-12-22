# Phase 38 submission — multi-weight mixtures (partial at wrap)

**Worker:** c7-s-w2 (task-183, tree-6be26c8968d658d3).  P9 m=θ^-9 constant.

## Family B: 49 common-base shears
K_s=[(v1|(s0,0,0)),(v2|(s1,0,0)),(0|L)], v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6).
All49 hitting; singles validated: **C0 = s=(1,6)** exactly (R2=.006290758767103055,
Rphi=.5164315747914949,RJ=−.020822570099732207,Rfull=.003175784868794107,Ea=2.801243955545723,
D39); **C4 = s=(0,0)** (R2=.125286163880524,Rphi=.483797849571821,RJ=.108207721678947,
Rfull=.129422322167200,D33).  **s=(1,0) is NOT C0** (R2=.309521188916,Rphi=.503656873143,
RJ=.225728139894,Rfull=−.077177144824,D43).  Rphi-best single s=(1,2)=.477095115040;
R2-best C0 s=(1,6).  All49 table in `01_familyB_singles.json`.

### Family B m=5 mixtures (w1 exact evaluator, prepare reps31)
Subset pairs [(1,6),(1,2),(0,0),(4,4),(1,0)]; equal weights R2=1.671382072099,
Rphi=2.025296815766,RJ=1.479184893267,Rfull=1.037234400193 (equal eval15.5s).
Best of20 random Dirichlet: weights [.0158174364,.8161761252,.0168123736,
.0714729205,.0797211442], **R2=.790997840843,Rphi=1.095802355530** (25.4s total).
All far above vertices; **no drop below .006290759, no R2/Rphi≤0**.  Descent was
running at wrap, result not saved; **m=10,m=20 not run** (cost/wrap).  Partial record
`02_familyB_mixtures_partial.json`.

## Family A: C0 same-K many-coset k=10,20,50,100 (diagnostic only)
Not systematically optimized.  One random Dirichlet q each benchmarked:
k10 R2=2.349806939/Rphi2.752177940; k20 2.914040724/3.311302878; k50
3.836580507/4.246339906; k100 4.403698198/4.820243612 (eval .02/.06/.34/1.03s).
All far above vertex C0 R2=.006290758767102167,Rphi=.5164315747914952,
RJ=−.02082257009973354,Rfull=.003175784868793885.  No many-coset optimization/
uniform343/structured subsets completed; Phase37 w2/w4 sparse/pair 5730 points
already no vertex improvement.

## Family C
Not evaluated here; w1 all-pair Phase37 endpoints minima; M≥3 evaluator pending at wrap.

## Bottom line/caveats
Completed multi-weight mixtures (Family B m5 equal/random) and Family A random
benchmarks are all far above vertex; **no R2≤0/Rphi≤0, no drop below n9 R2
.006290758767**.  Partial search only; no global-minimum claim; no finite-only
Theta(C7) claim; all double precision, no exact certificate; no all-n proof.

## Files
- `scripts/01_familyB_shears.py`, `02_familyB_mixtures.py`
- `outputs/01_familyB_singles.json`, `02_familyB_mixtures_partial.json`,
  `03_manycoset_diagnostic.json`, `04_summary.json`, logs
