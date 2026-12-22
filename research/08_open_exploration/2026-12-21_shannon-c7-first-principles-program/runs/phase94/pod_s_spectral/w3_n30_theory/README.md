# Pod S / W3 Phase 94 — CURRENT n30=n21 D7721⊕n9 Kopt D47: invariants, comparisons, full-kernel block probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase94, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase94/pod_s_spectral/w3_n30_theory/` only |
| status | phase-94 complete; baseline D362887 reproduced; rank10,piv[0,1,2,3,4,7,11,21,23,25],free20,degrees200; signstab4/orbit268435456; weight hist/digest/col sig; MI(21|9)=0 product; rowGL/sign exact ties; perm30 worse; scalings non± invalid; block n9/n21 single/double/shear samples: valid subsamples all Rphi>base (best shear9 1.384122), no lower; b*margin1.296692503908; no Rphi≤0; no all-n proof |

## 0. Baseline/natural structure

K30=blockdiag(n21 D7721 K rows, n9 Kopt D47 rows), identity contiguous. Canonical **pivots[0,1,2,3,4,7,11,21,23,25]**, free cols[5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,24,26,27,28,29] (20 free; RREF degrees10×20=**200**); rank10; hitting bad0 over7^10−1=282,475,248 nonzero by direct-sum factor theorem (n21 hit823542bad0; n9 hit342bad0). Sign stabilizer exact **4** ⇒ orbit2^30/4=**268,435,456**.
MI cuts k|30−k (rA|rB): **k=21 natural rA7,rB3 ⇒ MI(21|9)=0 product**; k3(3,10)3ln7;k6(5,10)5ln7;k9(6,10)6ln7;k12(7,10)7ln7;k15(7,9)6ln7;k18(7,6)3ln7;k24(9,3)2ln7;k27(10,3)3ln7; only21|9 zero.
Full D direct product D21×D9: **D=7721×47=362,887**, Z18.92239902041133; weight hist `{0:1,3:4,4:8,5:16,6:34,7:78,8:118,9:248,10:530,11:916,12:1606,13:2670,14:4410,15:7234,16:11188,17:16318,18:22702,19:30208,20:38188,21:46990,22:54596,23:53224,24:39548,25:21436,26:8196,27:2084,28:316,29:20}`; digest sha256[:32] **e4847370e4ac2a1c80e7f74c6fefd22b**; col signature saved in JSON.
Full trie: Ea10.538390093780315,target6.205663851156547,Cfull.003650229308252953; **Rphi1.365863097384831** (task1.365863097384830186889 diff~8e−16),**R2.746335572989044**,**RJ.503378321004976**,Rfull−.5926985619743457; **gap.619527524395787**; per-symbol **.045528769912828**; **b* margin1.296692503907593>0**; **Iq29.77219277624519**,ratio**21.797347650177343**.

## 1. Comparisons

**Old n30=B²=n15²:** Rphi1.3749699121019736; new improves **.009106814717143**; per-symbol old .045832330403 vs new .045528769913.
**Other n30 additive alternatives:** n27new+L3=1.2391139908767395+.15249066295365005=1.391604653830; n18+n12=.8201487036600299+.5590882802896155=1.379236983950; n24+L3? length27 not30; n24+n6=M+L+F=1.0993884731217713+.296847404341358=1.396235877463; n21+n6+L3=.9468978101681191+.296847404341358+.15249066295365005=1.396235877463; n15+n12+L3=1.399063899294; B²=1.374969912102. **New n30=n21+n9new 1.365863097385 is minimum**. Below n9 .429682791149 needs cut **.936180306236 (~68.6%)**; no theorem/no evidence; no all-n.

## 2. Gauge / structural probes

Full D product362,887. rowGL/sign exact gauges verified at D/stats level: rowGL same rowspace/D exact Rphi tie1.365863097385; sign±1 D sign-flip exact same metrics. No generic n30 rank10 MITM materialization was needed for block-preserving edits: any block-preserving edit stays direct sum, D/D30 = product of factor D sets, hitting product theorem with factor hitting; evaluated via factor exact D/stats and additive sums. (Cross-block edits not sampled; generic rank10 D/MITM too large; noted limitation.)
* **30 random full coordinate permutations** of D362,887: best Rphi **1.7885004799807218** >base; minR2 1.0700949942446112 >base; no lower.
* **scalings:** all45 n9-block non± scalings invalid (only9 sign flips valid; Phase90 exhaustive); n21-block sample8 non± scalings all hitting-invalid. Only ±1 hitting gauge.
* **n9-block single replacements (60 attempts):7 valid/53 invalid (11.7%)**, D30 range **[362887,393771]**, best Rphi **1.4225463958749471** (R2.822288>base) >base; no lower.
* **n9-block double replacements (30 attempts):1 valid/29 invalid (3.3%)**, D30=270235,Rphi1.547762877696,R2.875826 — worse.
* **n9-block shears (60 attempts):21 valid/39 invalid (35%)**, D30 range **[316561,393771]**, best Rphi **1.384122096110261** >base; **min valid R2 .7337390872653102 < base .746335572989** at some valid shear (R2 lower at Rphi cost); no lower Rphi.
* **n21-block single replacements (10 attempts):0 valid/10 invalid.**
* **n21-block double replacements (3 attempts):0 valid/3 invalid.**
* **n21-block shears (8 attempts):5 valid/3 invalid (62.5%)**, D30 range **[343899,391651]**, best Rphi **1.389000346665041** >base; min valid R2 .771616>base; no lower.
* **No lower Rphi candidate found**; all valid structural candidates Rphi≥1.384122>base; best secondary R2 tradeoff n9-shear minR2 .733739 at higher Rphi; no Rphi≤0.

## 3. Bounds/guidance/propagation

* Rphi≥R2 strict gap .619527524396; b*margin1.296692503908>0; Iq ratio21.797347650177; no Rphi≤0; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
* Only structural edits outside gauge/order can lower; hitting harsh: n9 block single11.7%,double3.3%,shears35%; n21 block single/double0 in small sample, shears62.5%; all valid worse. Seek structured n9/n21 coordinated shears/multi-entry/anneal/crossover/nonproduct cross-block twists; n21/n9 factor improvements propagate; block-preserving probes near base n9 shears but no lower.
* **If lower n30 by Δ>0:** new n30 record; **n51=n30+M current2.312760907553 lowers by Δ**; **periodic family n=30+21k each lowers by Δ**; **n57 candidate beats current record only if Δ>.0236965118743**; other records not containing n30 unaffected; rank/D/Z/additivity apply when combining. No lower found⇒no change.

## 4. Files

* `scripts/01_n30_theory.py` → `outputs/01_n30_theory.json` (+log) — invariants/base; order perms; factor block edits/scalings/hit; summary; comparisons; propagation.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict

**Verified/computed:** baseline D362887,Z18.92239902041133,Ea10.538390093780315,target6.205663851156547,Cfull.003650229308252953,Rphi1.365863097384831,R2.746335572989044,RJ.503378321004976,Rfull−.5926985619743457,gap.619527524395787,per.045528769912828,margin1.296692503907593,Iq29.77219277624519,ratio21.797347650177343; rank10,piv[0,1,2,3,4,7,11,21,23,25],free20,degrees200;signstab4/orbit268435456;hist/digest/MI21|9=0. **Comparison old B²1.374969912102 improved .009106814717;** alternatives listed. **Probes:** rowGL/sign exact ties; perm30 best1.7885>base; scalings non± invalid; n9 replace1 7/60 valid best1.422546>base,replace2 1/30 valid worse,shears21/60 valid best1.384122>base,minR2.733739<base; n21 replace0/10,replace20/3,shears5/8 valid best1.389000>base; **no lower Rphi**. **Limits:** cross-block edits not sampled; small samples; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
