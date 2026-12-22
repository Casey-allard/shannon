# Phase 65 submission — n15 deep order/edit/shear search: baseline holds

**Worker:** c7-s-w2 (task-255, tree-6be26c8968d658d3).

## Baseline / result
K15 rows as assigned; rank5,hitting16806/0bad,D459,
**Rphi=.711578943243? ours .7115789432392696,R2=.41531757806762526,
RJ=.333045778541301,Rfull−.0631534692015503,Ea4.793284846562089,
target2.8225862049045243,Cfull.06332768170534316** (assignment Rphi
.7115789432432673;4e−12 rounding). No Rphi below baseline/target; no≤0.

## Orders (3151 unique evals10.1s)
10 interleavings invariant1.33e−15. All105 swaps no Rphi improve;600 random
perms+2500 anneal no Rphi improve (identity optimal). Best R2 order
.21566451837609613 at [1,0,9,3,4,6,12,8,13,11,2,10,7,14,5],Rphi.777370722359
(tradeoff); best single-swap R2 .21567466154581.

## Edits (MITM)
450 single-entry:450 rank5,270 hitting2.6s; best Rphi ties baseline
.7115789432392696 (no improve). 60 two-entry:58 rank5,22 hitting; best ties
baseline. 40 row replacements:2 hitting; best .76611737818 (D587,R2.482852)
worse. No edit improved; no order opt needed.

## Shears
Lower-left row5=(t|L) 3 random t: D589,Rphi.78288985/.76775690/.77770116 all
worse; D changes with t. Upper all2401 shears Phase63 no improve (effective
c=Φv∈F7^4 covered); not rerun. No Rphi<baseline or≤0.

## Coverage/caveats
Order not exhaustive15!; edits single exhaustive, two/row sampled; lower-left3
random t; no new Φ beyond upper coverage. All numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_n15_deep.py`
- `outputs/01_n15_deep.json`, `02_summary.json`, `run.log`
