# Phase 66 submission — independent n18=n15new⊕line verified .854436835850136

**Worker:** c7-s-w2 (timeline solve-phase66).

## New n18 record independently constructed
K18 rows:5 K15new rows padded3 zeros + [0_15|1,2,3] (full JSON). **rank6,
hitting True all117648/0bad,D1617.
Rphi=.854436835850136,R2=.5104226738474202,RJ=.3994639053409968,
Rfull−.10642867614778834,Ea5.79095590796649,target3.41007738581614.**
Our evaluator built D15 via independent MITM (539) and D18=D15×Dline (1617);
additivity diff1.02e−14. Improvement vs Phase63 n18 .8559356846330468:
−.001498848783; new best n18 vs n9phi² .859365582278,D141+n6min .866100712543.
n15new own D539 rank5/hit0bad,Rphi .7019461728973959,R2 .42917146275873774.
H3 line: Rphi .1524906629527299,R2 .08125121108865302,RJ=.08125121108865235,
Rfull=.08125121108865258,Ea=.7642479631112007,target=.4500370470057176.

## Other additive products
- n21 n15new⊕n6min D5929: Rphi .9987935772498595,R2 .6011262527086076 > .988771.
- n21 n15new⊕2L3 D4851: Rphi 1.0069274988087868,R2 .5916738849362466.
- n24 n15new⊕n9bestRphi: additive pred Rphi1.131628964036319,R2.6906229504102182,
  D22099 >1.118176561 (direct n24 eval omitted: int64 prefix overflow at 7^24).
- n30 n15new² pred Rphi1.4038923457947918,R2.8583429255174755,D290521 (no direct eval).
- n27 n15new⊕n12new pred Rphi1.2610344531870123,R2.763237829737704,D82467.
All worse than current records; no further additive improvement.

## Lines/factors/orders
All8 hitting projective lines in F7³ equal (D3,Rphi.1524906629527299,R2
.08125121108865302): [1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],
[1,5,4]. n6min/n9bestRphi best factors. 5 interleavings invariant8.88e−16;
153 single swaps+100 random full18 perms no Rphi improvement; best R2 order
.33838757806283626 at [7,0,11,3,17,5,9,4,12,2,16,14,6,10,1,8,13,15] with
Rphi.9892749896575475. Script3.0s.

## Caveats
No full18 exact order DP; n24 direct eval overflow (pred only); n27/n30 pred only;
no local edits/shears n18; no global-min/all-n proof; all numeric double; no
exact rational certificate; no finite-only Theta(C7) claim.

## Files
- `scripts/01_n18_verify.py`
- `outputs/01_products.json`, `02_summary.json`, `run.log`
