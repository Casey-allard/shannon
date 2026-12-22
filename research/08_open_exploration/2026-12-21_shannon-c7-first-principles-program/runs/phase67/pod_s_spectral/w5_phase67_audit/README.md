# w5_phase67_audit — Phase 67 n15/n18 deep search/order/edit audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-261** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase67/pod_s_spectral/w5_phase67_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n15/n18 baselines recorded; no Phase67 worker outputs at audit time.

## Known baselines
- **n15 D539:** K15 rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]; rank5,hitting16806 bad0,D539,Z4.349988393135243; **Rφ=.7019461729036869,R2=.4291714627587324,RJ=.3182126942523338,Rfull=−.1876798872364409**; Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566.
- **n18 D1617:** K18 rows n15new padded3 zeros + line[0¹⁵|1,2,3]; rank6,hitting117648 bad0,D1617,Z5.83694656835274; canonical Rφ=.8544368358573374 (w5 independent .8544368358573391; w1/w2/w4 within rounding),R2=.5104226738473852,RJ=.3994639053409452,Rfull=−.1064286761477891; Ea5.79095590796649,target3.4100773858161406,Cfull.036748836647732874.

Targets: genuine n15 Rφ<.7019461729036869 or n18 Rφ<.8544368358573374 or ≤0; distinguish rounding; n9 .429682791149129 remains lower.

## Pending
No Phase67 w1/w2/w4 deep search/order/edit candidates (rank5/hitting16806 or rank6/hitting117648 bad0,D,stats/EC/order) or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDITION — NEW w1 n15 record independently verified
- K rows (state b; state c same within rounding) [[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]].
- **Independent w5 MITM:** rank5; all16806 nonzero hitting bad0; **D451**,Z4.349988393135242; **Rφ=.7000072712166161 (w1 .7000072712166232), R2=.4257401471622133, RJ=.33071044732192956, Rfull=−.1622792867879559**, Ea5.028424058018903,target2.9610508936797304,Cfull.060884807185510106. Matches w1~1e−14.
- **Beats old D539 .7019461729036869 by .001938901687 and Phase65 .7115789432432673**; still >n9 Rφ .429682791149129; Rφ positive/no≤0. Search state stochastic, not global proof.
- **Predicted n18=new15⊕L3:** Rφ≈.8524979341702737,R2≈.506991358250876,D1353,rank6; if additive improves prior .8544368358573374 by~.0019389. Not yet independently product-verified at urgent step. w2/w4/w3 outputs present but not fully audited. Semi-audit; no finite-only Θ claim.

## w1 n15_deep docs/validation finalized
- w1 validated BEST Rφ=.7000072712166161,D451,rank5,hitting16806 bad0,identity order; R2=.4257401471622124,RJ=.33071044732193844,Rfull=−.16227928678795545,Ea5.028424058018903,target2.9610508936797304,Cfull.060884807185510065,Z4.349988393135243. w5 independent matched raw state b within~1e−14. Improvement vs old .7019461729036869 = .00193890168707; still>n9 .129? .429682791149129; Rφ>0 no≤0.
- Partial runs main2/30,b2/20,c2/20: proposals12399,valid1576,per-run unique sum1577; killed/frozen urgent; stochastic partial not global proof. Local order hillclimb old D539 all105 swaps identity local optimum.
- Predicted n18=n15new(D451)⊕L3: Rφ=.8524979341702665,R2=.5069913582508654,RJ=.4119616584105908,Rfull=−.08102807569930287,Ea5.7926720211301035,target3.411087940685448,Cfull.035790962378053015,Z5.83694656835274,D1353,rank6; not independently product-verified by w5 at urgent step. w2/w4/w3 present not fully audited; semi-audit; no finite-only Θ claim.

## URGENT FINAL — w4 ordered n18 record independently verified
- **K18 ordered rows** (perm[1,2,0,3..17]): [[0,0,1,0,0,2,0,0,0,0,0,4,2,0,0,0,0,0],[1,0,0,0,0,0,3,5,6,2,0,0,0,1,0,0,0,0],[0,1,0,0,0,0,0,0,2,0,0,0,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]].
- **Independent w5 checks:** rank6; all117648 nonzero hitting bad0; MITM split9/9 **D1353**,Z5.83694656835274; **Rφ=.8524971950492914(w4 .8524971950493065 diff1.5e−14),R2=.5069829058406268(w4 .5069829058406499),RJ=.41193354391894355,Rfull=−.08102807569930359**,Ea5.792672021130104,target3.4110879406854484,Cfull.03579096237805303.
- **Beats identity n18 .8524979341702665 by .000000739120975, beats Phase66 .8544368358573374 by .001939640808**; still>n9 .429682791149129; Rφ positive/no≤0.
- w4 independently validates w1 n15 .7000072712166161 (~1e−14 rounding): Rφ .700007271216625,R2 .4257401471622262,RJ .3307104473219753,Rfull−.1622792867879559. w2/w3 outputs present not fully audited; semi-audit; no finite-only Θ claim.
