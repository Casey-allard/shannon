# W3 Phase-94 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase94, tree-6be26c8968d658d3). **Scope:** only `runs/phase94/pod_s_spectral/w3_n30_theory/`. No git/installs/pycache/outside writes. Pinned Python used. Full-kernel MITM/direct D; no D-slicing.

## Baseline/structure
K30=blockdiag(n21D7721,n9KoptD47) identity. Canonical pivots[0,1,2,3,4,7,11,21,23,25],free20,degrees10×20=**200**,rank10; hitting bad0 over282,475,248 nonzero via direct-sum factor theorem(n21hit823542,n9hit342 bothbad0). Sign stab**4**→orbit**268,435,456**.
MI cuts k|30−k: **21 natural (7,3)→MI0 product**;3(3,10)3ln7;6(5,10)5ln7;9(6,10)6ln7;12(7,10)7ln7;15(7,9)6ln7;18(7,6)3ln7;24(9,3)2ln7;27(10,3)3ln7.
D direct D21×D9=**362887**,Z18.92239902041133;weight hist{0:1,3:4,4:8,5:16,6:34,7:78,8:118,9:248,10:530,11:916,12:1606,13:2670,14:4410,15:7234,16:11188,17:16318,18:22702,19:30208,20:38188,21:46990,22:54596,23:53224,24:39548,25:21436,26:8196,27:2084,28:316,29:20};digest e4847370e4ac2a1c80e7f74c6fefd22b.
Full trie:Ea10.538390093780315,target6.205663851156547,Cfull.003650229308252953,**Rphi1.365863097384831**(task1.365863097384830186889 diff~8e−16),**R2.746335572989044**,**RJ.503378321004976**,Rfull−.5926985619743457,gap.619527524395787,per.045528769912828,**margin1.296692503907593>0**,**Iq29.77219277624519,ratio21.797347650177343**.

## Comparisons
Old n30=B²1.3749699121019736→new improves**.009106814717143**;per old.045832330 vs new.045528770.
Alts: n27new+L3=1.391604653830;n18+n12=1.379236983950;n24+n6=M+L+F=1.396235877463;n21+n6+L3=1.396235877463;n15+n12+L3=1.399063899294;B²=1.374969912102. **New n21+n9new1.365863097385 minimum.** Below n9 needs cut.936180306236(~68.6%).

## Gauge/probes
rowGL/sign exact gauges D/stats ties (rowGL same D; sign D sign-flipped); block-preserving edits evaluated via factor D/hit + additive exact product; no generic rank10 n30 MITM needed for block edits. Cross-block edits not sampled (limitation).
- 30 random full perms: best Rphi**1.7885004799807218**>base;minR2 1.0700949942446112>base; no lower.
- scalings: n9 all45 non± invalid(only9 sign flips valid);n21 sample8 non± invalid.
- n9 block replace1 60 attempts→**7 valid/53 invalid(11.7%)**,D30 range[362887,393771],best Rphi1.4225463958749471,R2.822288>base.
- n9 replace2 30→**1 valid/29 invalid**,D30 270235,Rphi1.547762877696,R2.875826 worse.
- n9 shears60→**21 valid/39 invalid(35%)**,D30[316561,393771],best Rphi**1.384122096110261**>base;min valid R2**.7337390872653102<base.746335573** at Rphi cost.
- n21 replace1 10→**0 valid**; replace2 3→**0 valid**; shears8→**5 valid/3 invalid**,D30[343899,391651],best Rphi**1.389000346665041**>base;minR2.771616>base.
- **No lower Rphi candidate** found; valid structural all >base; no Rphi≤0.

## Bounds/guidance/propagation
Rphi≥R2 strict gap.619527524396;margin1.296692503908>0;Iq ratio21.797347650177;no Rphi≤0;no theorem/no evidence/no all-n/no finite-only Θ;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
Only structural outside gauge/order can lower; hitting harsh (n9 replace11.7%,double3.3%,shears35%;n21 replace0/10,double0/3,shears5/8);all valid worse; seek structured n9/n21 shears/multi-entry/anneal/crossover/nonproduct cross-block; improve n21/n9 factors.
**If lower n30 Δ>0:** new n30;n51=n30+M current2.312760907553−Δ;periodic n=30+21k each−Δ;n57 candidate beats record only ifΔ>.0236965118743;other records without n30 unaffected;rank/D/Z/additivity.

## Files
README.md,submission.md/json,scripts/01_n30_theory.py,outputs/01_n30_theory.json,outputs/01_n30_theory.log.

## Verdict
Verified D362887 rank10 piv[0,1,2,3,4,7,11,21,23,25] free20 deg200 signstab4 orbit268435456 hist/digest/MI; Rphi1.365863097384831,R2.746335572989044,RJ.503378321004976,Rfull−.5926985619743457,gap.619527524395787,margin1.296692503908,Iq ratio21.797347650177; old/new/alts comparisons. Probes rowGL/sign ties;perm30 best1.7885;scalings non± invalid;n9 replace7/60 valid best1.422546,replace2 1/30,shears21/60 best1.384122,minR2.733739<base;n21 replace0/10,replace20/3,shears5/8 best1.389000; **no lower Rphi**. Limits cross-block not sampled; small samples; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
