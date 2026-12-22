# w5_phase69_audit — Phase 69 n15 D563/n18 D1689 deep candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-267** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase69/pod_s_spectral/w5_phase69_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known final n15/n18 baselines recorded; no Phase69 worker outputs at audit time.

## Known final baselines
- **n15 D563:** K15 rows [[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]; rank5,hitting16806 bad0,D563,Z4.349988393135243; **Rφ=.6874849560509868 (w5 .6874849560509886),R2=.425035448063415,RJ=.30796384157477,Rfull=−.27497497505775**; Ea5.228641366336081,target3.078951379573974,Cfull.0605687373390242.
- **n18 D1689:** K18 rows = n15 rows padded3 zeros + line[0¹⁵|1,2,3]; rank6,hitting117648 bad0,D1689,Z5.836946568352742; **Rφ=.8399756190046421 (canonical range .8399756190046381–.0046421),R2=.5062866591520692,RJ=.3892150526633893,Rfull=−.19372376396909674**; Ea5.992889329447281,target3.5289884265796907,Cfull.035605161609234846.

Targets: genuine n15 Rφ<.6874849560509868 or n18 Rφ<.8399756190046381 or ≤0; distinguish rounding noise; n9 .429682791149129 remains lower.

## Pending
No Phase69 w1/w2/w4 deep anneal/evolution/order/edit candidates (rank5/hitting16806 or rank6/hitting117648 bad0,D,stats/EC/order) or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT current (w2/w3/w4 present; w1 final pending)
- **w4:**1040 evals/1040 valid hitting/1014 unique subspaces-orders,61.01s; best Rφ .6874849560509926 vs baseline .6874849560509868 diff+5.77e−15 rounding; below false,Rφ≤0 false; bestR2 .09453427537395 at D513,Rφ.790749485349 not lower.
- **w2:**n15 2345 unique order evals(105 swaps+500 random+1800 anneal),bestRφ identity .687484956042697 rounding;bestR2 .17694674916724873 perm[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14],Rφ .814278686636. n18 894 unique(153 swaps+150 random+600 anneal),bestRφ identity .839975618995437 rounding;bestR2 .258197960255929 same swap perm,Rφ .966769349588. Edits/twists/lower-left outputs report no lower.
- **w3:**D563 probe pivots[0,1,2,5,9],50 free degrees,sign orbit16384/stab2,base .6874849560509877;60 random single-entry mutations,33 valid,none lower (summary pending). Qualitative structure/guidance consistent.
- **w1:**initial runs seeded stale D539/.701946 caught; new final scripts 02_deep_n15_final_b/c running from D563; no completed candidate outputs yet. Do not use old seeded runs.
- No genuine Rφ<.6874849560509868 n15 or<.8399756190046421 n18 and no Rφ≤0. Semi-audit caveat; no finite-only Θ claim.

## w1 corrected deep runs present (seeded D563; partial)
- Old D539/D451 runs stopped/renamed STALE_D539_*; logs confirm SEED n15finalrecord D563 .6874849560509926, globalbest .687484956051 D563.
- Corrected partial runs: main2/30 props2854 valid574 uniq575; b2/20 props2674 valid510 uniq508; c2/20 props2674 valid498 uniq501; **total proposals8202 valid1582 sum unique per run1584**; complete=false partial (stochastic not global proof).
- Best remains final D563 baseline **.6874849560509868** (validated .6874849560509886,D563,rank5,hitting16806 bad0,Z4.349988393135243,R2 .4250354480634133,RJ .30796384157477,Rfull −.27497497505775,Ea5.228641366336081,target3.078951379573974,Cfull.0605687373390242); no lower/no Rφ≤0. Local order hillclimb all105 swaps: identity already local optimum. Semi-audit; no finite-only Θ claim.
