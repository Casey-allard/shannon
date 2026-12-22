# Phase 78 submission — n21 D7721 new R2 order; Rphi unchanged; no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase78).

## Baseline full MITM
Current ordered K21 rows: D7721,rank7,hitting all823542/0bad,Z7.832192218161073,
**Rphi .9468978101682346,R2 .6035790071970384,RJ .41616886729194835,
Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,
Cfull.019341592981391726** (record .9468978101681191; float).
No Rphi below target or≤0.

## New order (R2 genuine improvement, Rphi tie)
Perm **[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20]** (swap block
9↔11). Full MITM+full hitting validated: **D7721,rank7,hitting all823542/0bad,
Rphi .9468978101681964 (vs record .9468978101681191: +7.7e−14 pure rounding,
not meaningful), R2=.603222558210156** (vs .6035790071970384; **lower by
.000356448987, genuine under full MITM**), Rfull same,Ea/target/Cfull same.
Full rows/EC in `outputs/02_order_record.json`. Any-single-swap local optimum
after block reversal: round0 found it (211 unique evals10.1s); round1 no further.
50 random full21 perms+120 anneal (unique585,29.8s): no Rphi improve.
BestR2 .3445814008316779/bestRJ .19162904081852794 at perm
[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20] (swap5↔12),Rphi
1.0415791604013327 (tradeoff).

## Edits
RREF pivots[0,1,2,3,4,7,11],free[5,6,8,9,10,12,13,14,15,16,17,18,19,20].
Time-limited scan tried347/588:347 rank7,152 hitting; best [0,18,3] tied baseline
.9468978101682337; no improve. Remaining241 singles,two-entry/rows/GL,
insertion/reversal/shears/twists not run.

## Caveats
No genuine Rphi lower; R2 order improvement only. Incomplete edit coverage,other
move classes not run; order not exhaustive21!; all numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
Total101.1s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_order_record.json`, `03_summary.json`, `run.log`
