# w5_phase65_audit — Phase 65 n15 candidate/order/edit/shear audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-255** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase65/pod_s_spectral/w5_phase65_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n15 baseline recorded; no Phase65 worker outputs at audit time.

## Known n15 baseline (Phase63 n12new⊕L3)
K15 rows [[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]:
- **rank5, nonzero16806, hitting bad0, D459**; **Rφ=.7115789432432673,R2=.41531757806761815,RJ=.33304577854127304,Rfull=−.0631534692015503**; Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316.
- Block order n12new(12)⊕L3(3); Phase63 interleaving within-block invariant maxdiff8.9e−16.

Targets: genuine Rφ<.7115789432432673 or ≤0; distinguish rounding noise; n9 .429682791149129 remains lower.

## Pending
No Phase65 w1/w2/w4 n15 candidates/orders/edits/shears (rank5/hitting16806/D/Rφ/R2/RJ/Rfull/order integrity) or w3 structure outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3/w4 present; w1 partial running)
- **w4 independent MITM:**594 evals,594 valid hitting,583 unique,20.2s; best Rφ **.7115789432432718** vs baseline .7115789432432673 diff+4.4e−15 rounding; D459,rank5,hitting16806 bad0,R2 .41531757806762615,Rfull−.0631534692015503. bestR2 in run .09453427537 D171⊕L3,D513,Rφ.790749 (not lower). No Rφ below/no≤0.
- **w2 deep search:**3151 unique order searches (105 swaps,600 random perms,2500 anneal) best identity .7115789432392696 (rounding); bestR2 .21566451837609613 perm[1,0,9,3,4,6,12,8,13,11,2,10,7,14,5],Rφ .7773707223588455; bestRJ perm[0,9,2,3,4,5,6,7,8,1,10,11,12,13,14],Rφ .80251274,bestRJ .1561256. Single edits450 rankok270 best[0,4,5] tie baseline; two-entry60 rank58 hitting22 best tie baseline edits[[0,1,0],[2,1,0]],next D417 .721084; row replacements40 hit2 bestRφ .766117 worse; shears samples higher D589. No lower/no≤0.
- **w3 structure:** D459,Z4.349988393135243,hist;rank5,rankA12=4,rankB3=1,hitting16806 bad0,zero cols0,zero count profile[1,1,1,1,1,2,3,2,3,1,1,1,1,1,1]; b* margin .610739894; Iq15.166342108796,ratio21.313647. Old D423 Rφ.721743971,R2.422840447,RJ.349594442,Rfull.033949362; new−old Rφ−.0101650279195,R2−.007522868702.
- **w1 still running partial:** proposals13258,valid235,unique238?,29.7s,best baseline .7115789432432709; no final docs/archive audited. w2/w3 docs pending/fallback; w4 docs present. No genuine Rφ<.7115789432432673/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 n15_anneal outputs audited — NEW n15 Rφ record .7019461729036869,D539
- K15 best rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]].
- **Independent w5 MITM verification:** rank5; all16806 nonzero hitting bad0; split7/8 D enumeration **D539**,Z4.349988393135243; clean p36.stats: **Rφ=.7019461729036856,R2=.42917146275873286,RJ=.3182126942523351,Rfull=−.1876798872364409**,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566. Matches w1 .7019461729036869 to~1.3e−15.
- Beats baseline .7115789432432673 by **.00963277034**; still >n9 Rφ .429682791149129; Rφ positive/no≤0. Main improvement .709217878285 D445, variant c .704173070092 D563.
- 3 partial SA runs stopped at checkpoints total proposals50,597,valid10,808,per-run unique sum10,623 (main chain16/40,b14/28,c15/28); source variant b chain8 step146. All2401 n15 shears from new n12 scanned12.46s,D437–665,best s0 baseline no lower. Partial SA/stochastic not global proof; semi-audit; no finite-only Θ claim.
