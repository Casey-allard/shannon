# Phase 76 submission — n21 D7633 current order swap-local optimum; no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase76).

## Baseline full MITM
Current K21 rows: D7633,rank7,hitting all823542/0bad, **Rphi .9606797317417337,
R2 .6198393001169062,RJ .43623425454108755,Rfull−.4941434901343822,
Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179**
(assignment .9606797317418057;7e−14 float). No Rphi≤0.

## Orders
Exhaustive210 swaps round0:211 unique evals11.8s; bestswap=current
.9606797317417337,delta0 → local optimum under any single swap. Random50 full21
perms+120 anneal (unique375,22s): no improve. BestR2
.3948703110761622 at perm [0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,15,16,17,18,19,6]
(Rphi1.01799547380958); bestRJ .2642614773017602 same perm. Validated best
order D7633,rank7,hitbad0,Rphi .9606797317417337,R2 .6198393001169062.

## Local edits
Free cols [6,7,8,9,10,11,12,14,15,16,17,18,19,20]. Time-limited scan tried385
of588 candidates (78s):385 rank7,202 hitting; best edit [2,17,2] tied baseline
.9606797317417337; no improve. Remaining203 single entries, two-entry, row
replacements/GL/shears/twists not run before wrap. No D-slicing used.

## Caveats
Edit scan incomplete; orders not exhaustive21!; no global-min/all-n proof; all
numeric double; no exact rational cert; no finite-only Theta(C7) claim.
Total100.2s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
