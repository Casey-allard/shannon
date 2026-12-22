# Phase 97 / Pod S / c7-s-w2 — rank1 multi-column/multi-coset search on nested B' records: no lower

**Write scope:** this directory only (`runs/phase97/pod_s_spectral/w2_n26_nested.../` — actual path `w2_nested_multicoset_search/`).
Exact rank1 functional U=t_A v^T over nested B' D distributions reconstructed
from Phase95 w5 candidates + Phase96 lib96 factor tables; R_A full coset
spectra; no D slicing.

## Result: NO genuine lower vs final Phase96 w1 closure
Current refs = final w1 closure (`05_nested_closure.json`; n66 corrected
2.992425431624634). All 9 targets tested (including alternative n54):
| target | current | best Rphi | delta | genuine? |
|---|---:|---:|---:|---|
|n45 A21 B24|2.0458388268806873|2.045838826880662|−2.53e−14|False (rounding)|
|n54 A12 B42|2.4507313918908102|2.4507313918905926|−2.18e−13|False (rounding)|
|n54 A21 B33|2.4507313918908102|2.4508083379688435|+7.69e−5|False (worse)|
|n57 A21 B36|2.580683479524297|2.5806834795242817|−1.55e−14|False|
|n60 A21 B39|2.713337323670894|2.713337323670879|−1.51e−14|False|
|n63 A21 B42|2.8400864301790016|2.840086430178974|−2.75e−14|False|
|n66 A21 B45|2.992425431624634|2.9924254316246293|−4.88e−15|False|
|n69 A21 B48|3.1323026108876055|3.1323026108875482|−5.73e−14|False|
|n72 A21 B51|3.2588129997531645|3.2588129997532795|+1.15e−13|False|
**All best v are coordinate basis e_j (single-column): best coords13,34,31,28,31,34,37,40,43; pair/SA over multi-coordinate v found no improvement beyond rounding.** Total ~11,272 evals; runtime37.0s.

## Method / exact formula checked
For nested B' built as Phase95 candidate (A_old,B_old,j_old),
D_B'={(y,x): y∈D_Bold, x∈K_{Aold}-coset(y_jold t_Aold)}.  For outer
U=t_A v^T (rank1 multi-column), c=v_y·y+v_x·x; objective
Rphi=R_B'+Σ_c Pr(c) R_A(−c t_A) with exact weighted histograms (no sampling).
Coset rows built directly: n21 0=7721,±t*=7517; n12 0=153,±t*=149.
Corrected evaluation reproduces Phase96 single-column nested gains to ~1e−13
(e.g n45 2.045838826880662 vs 2.0458388268806873).  **Invalid intermediate
output was withdrawn/overwritten:** first corrected-kernel run compared raw
D value −1 against digit6 (normalization loss) and used B' old A for scalar
table; it showed impossible apparent lower ~1.925; flagged INVALID and not
reported.  Corrected run saved in `01_rank1_multi.json`.

## Coverage/caveats
Rank1 linear functional U=t_A v^T searched by coordinates, pair enumerations
with top coords, SA; general rank≥2 U not searched before wrap.  No new lower;
no propagation; w3 N900 confirms closure unchanged beyond300.  All numeric
double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim.

## Files
- `scripts/01_rank1_multi.py` (corrected; old invalid run discarded)
- `outputs/01_rank1_multi.json`, `02_summary.json`, `run.log`
