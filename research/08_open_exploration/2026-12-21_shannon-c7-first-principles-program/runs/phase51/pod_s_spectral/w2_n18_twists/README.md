# Phase 51 / Pod S / c7-s-w2 — n18 D141 twists/shears: Rphi stays above target

**Write scope:** this directory only (`runs/phase51/pod_s_spectral/w2_n18_twists/`).
No git/installs/pycache/other-pod writes.

## Seed D141 K12 record (validated)

K12 rows from Phase50 ordered D141 record (D141, rank4, hitting2400/0bad):
Rphi=.5692533082091198, R2=.3415892356811643, R_J=.26834323051312214,
R_full=−.047301849339272284.  Kernel size141; box syndrome lists S[t] on
3^12=531441 vectors avg221.34 precomputed.

## Constructions evaluated

K18 rows `(K12_i | Φ_i) i=1..4` + `(0_12 | K6 rows)`; any Φ∈F7^{4×6} preserves
hitting (first12 coefficients nonzero hit K12; else K6 rows hit last6).  Note
assignment wrote φ_i∈F7²/8 params but rows need 6 columns for 4+2 rank6; we
used full Φ∈F7^{4×6} (24 params), which includes rank1 Φ=s wᵀ and Φ=0.

D18 for Φ: union over d6∈D6=K6 kernel in {0,±1}^6 of S[−Φ d6]×{d6}.
For Φ=0, D=D12(141)×D6; Rphi additive.  D≤~2500 for nonzero random Φ.

### Direct Φ=0 baselines (D=1551 each)

| K6 | D6 | D18 | Rphi | R2 | R_J | R_full | Ea |
|---|---:|---:|---:|---:|---:|---:|---:|
|K6min Rphi-min|11|1551|**.866100712543**|.513544025631|.414234249963|.000869261739|5.582672989|
|K6star|11|1551|.897447886660|.372336343656|—|—|—|
|K6bestR2|11|1551|.896675358382|.363544667907|—|—|—|

K6min direct Rphi .866100712543 equals additive
.569253308209+.296847404346=.866100712555 (float) — **above target
.569253308208** because independent K6 adds positive Rphi .29685.

### Twist search (K6min, Φ∈F7^{4×6})

90 random Φ evaluations (plus144 single-entry hill checks =234 total): 45 general random,45 rank1 Φ=s wᵀ (fixed w∈F7^6);
plus local single-entry hillclimb from best Φ.  D1551–~2500; total4.3s.
- **Best Rphi remains direct Φ=0 value .8661007125431222**; all90 random twists
  had Rphi≥.8661007.  Single-entry hill from Φ=0 found no improving change
  (hill_steps0).
- Best R2 among twists **.42607559575840437** (positive) at a rank1-ish Φ
  listed in JSON with Rphi .947642917620 (worse); not Rphi target.
- **No Rphi below .569253308208; no Rphi≤0.**  n18 Rphi remains ≥.8661 in this
  family; best known n18 Rphi overall elsewhere .8593656 (n9phi² product) still
  above target.

## Witness / rank / hitting

Best Rphi witness = direct Φ=0, K18 rows from K12 rows (first12) + K6min rows
(last6), full rows in `01_twists.json` (`best_K18_rows`); **rank6,
hitting True all117648 nonzero/0bad**, D1551, values above.

## Coverage gaps/caveats
- Twist search only K6min, 234 evals (90 random+144 single-entry hill checks); no exhaustive Φ/7^24; no
  D141 underlying-n9 base all343 shears; no two-line/H3² K6 twist; no n18
  coordinate-order/local column mutations beyond Φ search.  No mixture.
- All numeric double; no exact certificate; no finite-only Theta(C7) claim;
  no all-n proof; no global minimum/counterexample claim.

## Files
- `scripts/01_n18_twists.py`
- `outputs/01_twists.json`, `02_summary.json`, `run.log`
