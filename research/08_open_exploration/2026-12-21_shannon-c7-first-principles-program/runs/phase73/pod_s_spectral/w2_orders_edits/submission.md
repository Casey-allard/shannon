# Phase 73 submission — NEW n21 order record .968912503363 (full-kernel MITM verified)

**Worker:** c7-s-w2 (timeline solve-phase73).

## New order record
K21 identity RREF rows as assigned; **perm=[0,1,2,3,5,4,6,7,8,9,10,11,12,13,
14,15,16,17,18,19,20]** (swap coords4↔5). Full-kernel MITM split10+11 rebuilt D:
**D=7317,rank7,hitting all823542/0bad full enumeration,
Rphi=.9689125033626755,R2=.6110452716250192,RJ=.44878238980318397,
Rfull−.41908259929045055,Ea7.405797397545265,target4.36099715326157,
Cfull.019411015709756934.**
Beats baseline .9694505041325705 by **.000538000770**. Full ordered K rows,
EC, validation in `outputs/02_order_record.json` (same as
`02_witness_verified.json`). No Rphi≤0.

## Orders (329 unique evals30.6s)
210 single swaps+40 random full21 perms+80 anneal. Best Rphi new perm above;
best R2 .3941273561908787 at perm [1,0,2,3,5,4,10,7,8,17,13,9,11,18,20,14,19,
16,6,15,12] (Rphi1.0230362601 tradeoff); bestRJ .2734005814866105 same perm.
One-swap alternative [0,2,1,3,4,...] gave .969450490424 (small); final swap4↔5
best dominates.

## Edits (full MITM + full hitting)
Free cols [5,6,7,9,10,11,13,14,15,16,17,18,19,20]. Sample24 random singles:
24 rank7,9 hitting; best Rphi1.0370007698231234 worse. Row replacements10:1
hitting; best1.291472456452488 worse. Sign flip col0 invariant (diff0.0).
Two-entry/shears/twists not run. No kernel slicing used (Phase72 lesson).

## Caveats
Order not exhaustive21!; edit sample24 of588; no shears/twists; all numeric
double; no exact certificate; no global-min/all-n proof; no finite-only Theta(C7)
claim. Total41.1s.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_order_record.json`, `02_witness_verified.json`,
  `03_summary.json`, `run.log`
