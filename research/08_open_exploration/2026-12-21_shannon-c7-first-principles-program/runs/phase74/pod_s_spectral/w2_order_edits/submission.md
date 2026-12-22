# Phase 74 submission — n21 D7317 current order is swap-local optimum; w1 candidate pending check

**Worker:** c7-s-w2 (timeline solve-phase74).

## Full-MITM baseline
Current ordered K21 rows: D7317,rank7,hitting823542/0bad (record),
Rphi=.9677050396350264,R2=.6110491316832682,RJ=.44878989372073175,
Rfull−.41908259929044966,Ea7.405797397545263,target4.360997153261569,
Cfull.01941101570975693 (assignment Rphi .967705039632162;2.9e−12 rounding).

## Order search (full MITM, no slicing)
Exhaustive210 swaps round0 (211 unique evals20.9s): bestswap=current
.9677050396350264 delta0 → **local optimum under any single swap**. Random30
full21 perms+100 anneal (unique339,33.4s): no improvement. BestR2
.4039017978199624 at [0,1,2,3,4,5,10,7,8,9,6,11,12,13,14,15,16,17,18,19,20]
(Rphi1.0151094898162771); bestRJ .27902571886277006 same perm. No Rphi≤0.

## Not run
Local edits/two-entry/row replacements/GL/shears/twists not run before wrap.
Sign flips invariant from prior phases.

## External w1 candidate
Lead relayed final w1 SA new best **Rphi .9644766238692446, D7633**, superseding
current ordered .967705039632162 (and earlier .9650877). K rows not provided;
NOT independently validated here; pending check.

## Caveats
Script final validation crashed on bool.all typo after base/hillclimb saved;
random/anneal values in log/02_summary. No edits by us; new w1 candidate
unverified. All numeric double; no exact certificate; no global-min/all-n proof;
no finite-only Theta(C7) claim.

## Files
- `scripts/01_hillclimb.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
