# Phase 77 submission — ordered n21 D7633 any-swap local optimum; no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase77).

## Baseline/validated full MITM
Current ordered K21 rows: D7633,rank7,hitting all823542/0bad,
**Rphi .959411492900557,R2 .6098371161032077,RJ .4351791882640672,
Rfull−.4941434901343822,Ea7.539485984017252,target4.43972136265206,
Cfull.01934003706397179** (assignment .9594114929005944;3.7e−14 float).
No Rphi≤0.

## Orders
210 swaps round0:211 unique evals10.9s; bestswap=current .959411492900557,delta0
→ any-swap local optimum. 50 random full21 perms+120 anneal,unique375,18.1s: no
improve. BestR2 .4611258937269245 and bestRJ .315556909592722 at perm
[0,1,2,3,9,5,6,7,8,4,10,11,12,13,14,15,16,17,18,19,20] (swap4↔9),Rphi
1.0467293244542972 tradeoff. Validated best order D7633,rank7,bad0.

## Edits
RREF pivots[0,1,2,3,4,5,12],free[6,7,8,9,10,11,13,14,15,16,17,18,19,20].
Time-limited scan tried511 of588 candidates (82s):511 rank7,278 hitting; best
edit [3,15,5] tied baseline .9594114929005562. No improve. Remaining77 singles,
two-entry,row replacements/GL,insertion/reversal,shears/twists not run.

## Caveats
Incomplete edit coverage/order not exhaustive21!; all numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
Total100.2s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
