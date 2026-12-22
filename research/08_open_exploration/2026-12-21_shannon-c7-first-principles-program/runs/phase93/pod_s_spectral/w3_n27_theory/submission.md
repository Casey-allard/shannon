# W3 Phase-93 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase93, tree-6be26c8968d658d3). **Scope:** only `runs/phase93/pod_s_spectral/w3_n27_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Baseline/natural structure
K27=blockdiag(n18D2069,n9KoptD47) identity order. Canonical pivots[0,1,2,3,5,9,18,20,22],free18,degrees9×18=**162**,rank9; hitting bad0 over40,353,606 nonzero via direct-sum factor theorem(factors hit0: n18 117648bad0,n9 342bad0). Sign stabilizer**4** (n18±I×n9±I)→orbit**33,554,432**.
MI cuts k|27−k: **18 natural (6,3)→MI0 product**;3(3,9)3ln7;6(5,9)5ln7;9(5,9)5ln7;12(6,9)6ln7;15(6,6)3ln7;21(8,3)2ln7;24(9,3)3ln7; only18|9 zero.
D direct D18×D9=**97243**,Z14.101930717569086,weight hist{0:1,3:4,4:6,5:16,6:30,7:68,8:118,9:192,10:384,11:672,12:1178,13:1976,14:3010,15:4390,16:6212,17:8348,18:10574,19:13280,20:15600,21:14660,22:9996,23:4740,24:1492,25:276,26:20};digest5a30b4d9a0504afca2334a88994b07c1.
Full trie:Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847485,**Rphi1.2391139908767395**(task1.2391139908767391443 diff~4e−16),**R2.6637649222973234**,**RJ.45875967978467447**,Rfull−.49065779007062194,gap.575349068579416,per.0458931107732126,**margin1.1694149635049085>0**,**Iq26.843005886798455,ratio21.663064160711794**.

## Comparisons
Old n27=M(D7721)⊕F(D11),D84931: Rphi1.2437452145094783,R2.7755337971462559,RJ.562059886741948,Rfull−.42000420806011984,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476,Z14.101930717569086.
New−old: **Rphi−.004631223632739;R2−.111768874848932;RJ−.103300206957273;Rfull−.070653582010502(more neg);Ea+.137340946667;target+.080874947732;Cfull−.000066085095367;D97243 vs84931.** 
Alts vs new: N18+n9old1.249831494809→new better.010717504; B15+A12 1.246573236341→.007459245; M21+F6 1.243745214509→.004631224; n9new³1.256895861650→.017781871; n24+L3 1.251879136075→.012765145; N18+n9new1.239113990876=this. New wins replacing n21+n6 by n18+n9new. Below n9 needs cut.809431199728(~65.3%).

## Probes full kernel
- rowGL1 full hit pass,D97243,Rphi1.2391139908767412,R2.6637649222973252,Rfull−.49065779007062016,17.12s exact tie.
- sign1 full hit pass,D97243,Rphi1.2391139908767395,R2.6637649222973234 exact tie.
- 100 random perms: best Rphi**1.4901626005631927**>base;minR2.6431046606388744<R2 atRphi cost; none lower.
- scalings a2..6 6:0/6 hit-pass.
- replace n9 cols18–26 (6):0/6 pass.
- replace n18 cols0–17 (6):1/6 pass,valid Rphi1.4826311016655804,R2.8609338267778597,D111761 >base.
- replace2 sample4:0/4 pass.
- shears8:7 pass/1 fail;D range96559–123731;best Rphi1.2463238793022064>base;others1.3192–1.4868;min valid R2.6721823829021814>base; **no shear lower Rphi or R2**.
**No lower Rphi candidate**.

## Bounds/guidance/propagation
Rphi≥R2 strict gap.575349068579;margin1.169414963505>0;Iq ratio21.663064160712;no Rphi≤0;no theorem/no evidence/no all-n/no finite-only Θ;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural edits outside rowGL/sign/perm can lower; hitting harsh; valid structural worse; seek structured n18↔n9 shears/multi-entry/anneal/crossover/twists; n18,n9 improvements propagate; D97243 natural product but other cuts positive.
**If lower n27 Δ>0:** new n27;n48=M⊕n27 current2.186011801045−Δ;n69=n27+M²3.132909611212979−Δ;n90=n27+M³4.079807421381099−Δ;n111..n237 each−Δ;other records without n27 unaffected;rank/D/Z/additivity.

## Files
README.md,submission.md/json,scripts/01_n27_new_gauge.py,outputs/01_n27_new_gauge.json,outputs/01_n27_new_gauge.log.

## Verdict
Verified baseline D97243 rank9 piv[0,1,2,3,5,9,18,20,22] free18 deg162 signstab4 orbit33554432 hist/digest/MI; Rphi1.2391139908767395,R2.6637649222973234,RJ.45875967978467447,Rfull−.49065779007062194,gap.575349068579416,margin1.169414963505,Iq ratio21.663064160712; old/new/alts comparisons. Probes rowGL1/sign1 exact ties; perm100 min1.490163;scalings0/6;replace9 0/6;replace18 1/6 worse;replace2 0/4;shears7/8 valid best1.246324 worse; **no lower Rphi**. Limits finite samples; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
