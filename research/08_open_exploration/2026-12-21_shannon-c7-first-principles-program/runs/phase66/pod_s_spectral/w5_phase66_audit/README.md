# w5_phase66_audit — Phase 66 n18/product audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-258** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase66/pod_s_spectral/w5_phase66_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n15new baseline/predicted products recorded; no Phase66 worker outputs at audit time.

## Known n15new baseline (Phase65 w1/w5 independently verified)
K15 rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]: rank5,hitting16806 bad0,D539,Z4.349988393135243; Rφ=.7019461729036869,R2=.4291714627587324,RJ=.3182126942523338,Rfull=−.1876798872364409; Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566.

## Predicted products (to verify)
- **n18=n15new⊕L3:** Rφ≈.8544368358573374 (target .854436835857), R2≈.5104226738473854,RJ≈.3994639053409874,Rfull≈−.106428676147787,Ea≈5.79095590796649,target≈3.7198471120355116,Dpred1617,rank6; old n18 .8559356846309822/.8593655822778619 → predicted improvement **.00149884877364**.
- **n21=n15new⊕n6min:** Rφ≈.9987935772501835; current n21 .9887710714387667 → predicted worse, not global improvement.
- **n24=n15new⊕n9bestRphi:** Rφ≈1.1316289640528159; current n24 1.118176561 → predicted worse, not global improvement.
- Cfull product law not predicted here; verify with workers.

## Pending
No Phase66 w1/w2/w4 full K18/product outputs/rank/hitting/product D/additivity/other product table or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — NEW n18 record .8544368358573391 independently verified
- K18 rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5,0,0,0],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0,0,0,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0,0,0,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0,0,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]] (=n15new⊕L3 block diag).
- **Independent w5 checks:** rank6; all117648 nonzero hitting bad0; product D cartesian **D1617**, **Z5.83694656835274**; clean stats **Rφ=.8544368358573391,R2=.5104226738473843,RJ=.39946390534094256,Rfull=−.1064286761477895**,Ea5.790955907966492,target3.4100773858161415,Cfull.03674883664773286. Matches w1 to~1e−15; additivity diffs≤4.1e−14.
- **Improves Phase63 n18 .8559356846309791 by .00149884877364; beats n9φ² .8593655822778619 and D141+n6 .8661007125431222.** Still far above n9 Rφ .429682791149129; Rφ positive/no≤0.
- Other n15new additive combos worse than current n21/n24: n21+n6min .998793577245 vs current .988771071439; n21+2L3 1.006927498811; n24+n9best 1.131628964053 vs current1.118176560579; n27+n12new1.261034453193; n30=n15new²1.403892345807. No better additive found. w2/w4/w3 outputs present and consistent; semi-audit; no finite-only Θ claim.

## Final SEMI-AUDIT — NEW n18 record .8544368358573391 independently verified
K18 rows (n15new⊕L3 block diag) in verify JSON; **independent w5: rank6, all117648 nonzero hitting bad0, product D cartesian D1617,Z5.83694656835274, Ea5.790955907966492,target3.4100773858161415,Cfull.03674883664773286, Rφ=.8544368358573391,R2=.5104226738473843,RJ=.39946390534094256,Rfull=−.1064286761477895**; matches w1~1e−15. Beats Phase63 .8559356846309791 by .00149884877364; beats .8593655822778619/.8661007125431222; still>n9 .429682791149129; Rφ positive/no≤0. Other combos worse than current n21/n24: n21+n6 .998793577245 vscurrent .988771071439; n24+n9 1.131628964053 vscurrent1.118176560579; n21+2L3 1.006927498811;n27+n12new1.261034453193;n30n15²1.403892345807; no better. w2/w4/w3 present consistent; semi-audit; no finite-only Θ claim.

## CORRECTION + final wrap
- **Early predicted n18 target 3.7198471120355116 was a typo; correct = n15new target2.9600403388104226 + L3 target .4500370470057176 = 3.4100773858161403**, matching w1/w2/w4 actual target3.41007738581614. Cfull=.06251426854509566×.5878471827791364=.036748836647732874. baseline JSON corrected.
- w1/w2/w4 agree within rounding: Rφ w1 .8544368358573391,w4 .8544368358573444,w2 .854436835850136(~7e−12); R2 .5104226738473852/.8473847/.8474202; RJ .3994639053409452/.9448/.9968; Rfull −.1064286761477891/−.10642867614778861/−.10642867614778834. Additivity diffs≤4.1e−14; w5 independent matches w1.
- n24/n27/n30 direct eval omitted by w2 overflow/pred only; n21/n24 worse than current. All8 hitting lines equal. w2 all153 single swaps+100 random full18 perms no Rφ improve; bestR2 order .338387578 perm[7,0,11,3,17,5,9,4,12,2,16,14,6,10,1,8,13,15],Rφ .98927499; factor-preserving interleavings invariant. w3 structure present; semi-audit; no finite-only Θ claim.
