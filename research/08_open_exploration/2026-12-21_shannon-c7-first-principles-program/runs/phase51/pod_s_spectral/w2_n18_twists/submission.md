# Phase 51 submission — n18 D141 twists: best Rphi .8661007 (direct), no drop below .569253

**Worker:** c7-s-w2 (task-222, tree-6be26c8968d658d3).

## Seed D141 K12
Phase50 ordered K12 rows, D141,rank4,hitting2400/0bad; Rphi=.5692533082091198,
R2=.3415892356811643,RJ=.26834323051312214,Rfull−.047301849339272284.

## Direct D141⊕K6 baselines (D=1551)
- **K6min: Rphi=.8661007125431222, R2=.5135440256307731, RJ=.4142342499632097,
  Rfull=.0008692617392740409, Ea=5.582672989202183** (= additive
  .569253308209+.296847404346=.866100712555 float).
- K6star: Rphi=.8974478866596076,R2=.3723363436561593.
- K6bestR2: Rphi=.8966753583821037,R2=.3635446679066301.
All >target .569253 because K6 adds positive Rphi.

## Twist search (K18=(K12_i|Φ_i)i1..4+(0|K6min rows), Φ∈F7^{4×6})
Note assignment φ_i∈F7²/8 params is dimension mismatch; searched full4×6 (24)
including rank1 s wᵀ. 234 evals: 90 random Φ (45 general/45 rank1) +144 single-entry
hill checks: **all Rphi≥.866100712543**, best Rphi remains Φ=0; hill_steps0.  Best
twisted R2=.42607559575840437 (positive) at Φ in JSON with Rphi=.947642917620.
No Rphi below .569253308208, no Rphi≤0.

## Witness
Best Rphi witness direct Φ=0: K18 rows K12(first12)+K6min(last6); rank6,
hitting True all117648 nonzero/0bad, D1551, values above; full rows in
`01_twists.json`.

## Coverage/caveats
Twist search K6min only: 234 evals (90 random+144 single-entry hill checks); no D141 underlying n9 shears; no
two-line/H3² K6 twists; no n18 order/local mutations beyond Φ; no mixtures.
No global minimum claim; all numeric double; no exact certificate; no finite-only
Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_n18_twists.py`
- `outputs/01_twists.json`, `02_summary.json`, `run.log`
