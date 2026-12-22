# Phase 66 / Pod S / c7-s-w2 — independent n18=n15new⊕line record (verified)

**Write scope:** this directory only (`runs/phase66/pod_s_spectral/w2_independent_n18/`).
No git/installs/pycache/other-pod writes.

## Headline: n18 new record .854436835850136 independently constructed

Append L3=(1,2,3) line to n15new K15 rows; own evaluator built n15 kernel D15 via
independent MITM (not copied D), then D18=D15×Dline (1617).
- **Full K18 rows:** first5 K15new rows padded with 000; row6=[0_15|1,2,3] (full
  in `01_products.json`).
- **rank6, hitting True all117648 nonzero/0bad, D=1617.**
- **Rphi=.854436835850136** (predicted .8544368358573374; 7e−12 float),
  **R2=.5104226738474202, R_J=.3994639053409968, R_full=−.10642867614778834,
  Ea=5.79095590796649, target=3.41007738581614.**
  (Cfull from factors; EC in JSON.)
- Improvement vs Phase63 n18 .8559356846330468: **−.001498848783**.
  Compare n9phi² .859365582278, D141+n6min .866100712543: new best n18.
- **Additivity check:** Rphi_sum(n15new+H3)=.8544368358501258, diff 1.02e−14;
  R2 sum .5104226738473907; RJ sum .3994639053409968 (=RJ); Rfull sum
  −.10642867614778834; Ea sum5.79095590796649; target3.41007738581614.
  n15new own D539: rank5,hitting16806/0bad,Rphi .7019461728973959,
  R2 .42917146275873774 (assignment .7019461729036869 / .4291714627587324).
- H3 line factor: D3,Rphi .1524906629527299,R2 .08125121108865302,
  RJ=.08125121108865235,Rfull=.08125121108865258,Ea=.7642479631112007,
  target=.4500370470057176.

## Other additive products (checked, none improves)
- n21 n15new⊕n6min: D5929, Rphi .9987935772498595, R2 .6011262527086076
  (additive pred .9987935772439) > new n21 record .988771.
- n21 n15new⊕2L3: D4851, Rphi 1.0069274988087868, R2 .5916738849362466.
- n24 n15new⊕n9bestRphi: **additive predicted Rphi1.131628964036319,
  R2 .6906229504102182,D22099 > old n24 1.118176561** (direct evald at n24 had
  int64 prefix-code overflow; trust additive from factor evals only; no direct
  numeric claims).
- n30 n15new²: additive predicted Rphi1.4038923457947918,R2 .8583429255174755,
  D290521 (not direct eval).
- n27 n15new⊕n12new: additive predicted Rphi1.2610344531870123,
  R2 .763237829737704,D82467 (not direct eval).
- Other n6 factor (K6star etc) adds larger Rphi≥.328195 >.296847; n9bestR2 adds
  .516432 >.429683. No further additive improvement found.

## Line variants / factor alternatives
All **8 hitting projective lines in F7^3** found:
[1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4].
All have D3, **identical Rphi .1524906629527299,R2 .08125121108865302,
RJ=.08125121108865235,Rfull=.08125121108865258**; line choice does not change
metrics (signs/coordinate perms included). n6/n9 factor alternatives as above.

## Orders (D1617,n18)
- 5 product-preserving interleavings: max ΔRphi 8.88e−16, ΔR2 8.88e−16
  (additive invariant).
- All **153 single swaps** +100 random full18 permutations: **no Rphi
  improvement**; best Rphi identity .854436835850136. Best R2 order
  .33838757806283626 at perm [7,0,11,3,17,5,9,4,12,2,16,14,6,10,1,8,13,15],
  Rphi .9892749896575475 (tradeoff).
- Note n15new identity/order assumed Rphi-optimal; exact DP not rerun here.
- Total script 3.0s.

## Caveats
No full18 exhaustive order DP; n24 direct eval overflow (additive pred only);
n27/n30 additive pred only; no n18 local entry edits/shears; no global-min/all-n
proof; all numeric double; no exact rational certificate; no finite-only
Theta(C7) claim.

## Files
- `scripts/01_n18_verify.py`
- `outputs/01_products.json`, `02_summary.json`, `run.log`
