# Pod S / W3 Phase 93 — CURRENT n27=n18 D2069⊕n9 Kopt D47: gauge/structural invariants + full-kernel probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase93, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase93/pod_s_spectral/w3_n27_theory/` only |
| status | phase-93 complete; baseline D97243 reproduced; rank9,piv[0,1,2,3,5,9,18,20,22],free18,degrees162; signstab4/orbit33554432; natural MI(18|9)=0 product; rowGL1/sign1 exact ties; perm100 worse; scalings0/6; replace9 0/6,replace18 1/6 valid worse; replace2 0/4; shears7/8 valid worse; **no lower Rphi**; b* margin1.169414963505; no Rphi≤0; no all-n proof |

## 0. Baseline/natural structure

K27=blockdiag(n18 D2069 K rows, n9 Kopt D47 rows), identity contiguous order. Canonical **pivots[0,1,2,3,5,9,18,20,22]**, free cols[4,6,7,8,10,11,12,13,14,15,16,17,19,21,23,24,25,26] (18 free; RREF degrees9×18=**162**); rank9; hitting by direct-sum factor theorem factors hit0 (n18 hit117648bad0; n9 hit342bad0) ⇒ product bad0 over7^9−1=40,353,606 nonzero words. Sign stabilizer exact **4** (n18±I18×n9±I9) ⇒ orbit2^27/4=**33,554,432**.
MI cuts k|27−k (rA|rB): **k=18 natural rA6,rB3 ⇒ MI(18|9)=0 product**; k=3(3,9)3ln7;k=6(5,9)5ln7;k=9(5,9)5ln7;k=12(6,9)6ln7;k=15(6,6)3ln7;k=21(8,3)2ln7;k=24(9,3)3ln7. All non-natural cuts positive; natural blockdiag is product, no other zero cut.

Full D direct product D18×D9: **D=2069×47=97,243**; **Z14.101930717569086**; weight hist `{0:1,3:4,4:6,5:16,6:30,7:68,8:118,9:192,10:384,11:672,12:1178,13:1976,14:3010,15:4390,16:6212,17:8348,18:10574,19:13280,20:15600,21:14660,22:9996,23:4740,24:1492,25:276,26:20}`; D digest sha256[:32] **5a30b4d9a0504afca2334a88994b07c1**.
Full trie: Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847485;**Rphi1.2391139908767395** (task1.2391139908767391443 diff~4e−16),**R2.6637649222973234**,RJ.45875967978467447,Rfull−.49065779007062194; **gap.575349068579416**; per-symbol **.0458931107732126**; **b* margin1.1694149635049085>0**; **Iq26.843005886798455**,ratio**21.663064160711794**.
Column signature sorted (unordered pair (#D rows digit1,#digit6), all equal): [25239×2,26085,27166,28388,28966×2,29798,31035,33104,34874,35173,35203,35391,35579×3,35908,35955,36096,37242×2,37976,38023×4,39311×2].

## 1. Comparison to old n27 / additive alternatives

**Old n27=M21 D7721⊕n6 D11 D84931 rank9:** Rphi1.2437452145094783,R2.7755337971462559,RJ.562059886741948,Rfull−.42000420806011984,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476, same Z14.101930717569086.
**New vs old:** Rphi **−.004631223632739**; R2 **−.111768874848932**; RJ **−.103300206957273**; Rfull **−.070653582010502** (more negative); Ea+.137340946667; target+.080874947732; Cfull −.000066085095367; D97243 vs84931. New significantly improves R2/RJ/Rfull while lowering Rphi.
**Other additive n27 alternatives vs new:**
* N18+n9old=.8201487036600299+.4296827911491303=1.2498314948091602 → new better by .010717503932
* B15+A12=.6874849560509868+.5590882802896155=1.246573236341 → better .007459245464
* M21+F6=.9468978101681191+.296847404341358=1.243745214509477 (old record) → better .004631223633
* n9new³=3×.4189652872167102=1.2568958616501306 → better .017781870773
* n24+L3=1.0993884731217713+.15249066295365005=1.2518791360754214 → better .012765145198682
* N18+n9new=.8201487036600299+.4189652872167102=1.239113990876740 = this new n27.
Thus new n27 wins by replacing n21+n6 with n18+n9new; driven by new n9 Kopt Rphi .418965 vs old C1 .429683 and n18 Rphi .820148 vs n21 .946898 (longer factor efficiency).
Below n9 absolute .429682791149 needs cut **.809431199728 (~65.3%)** from new n27; no theorem/no evidence.

## 2. Gauge/structural probes (full kernel D MITM13+14 / full hit7^9−1=40,353,606 valid cases)

* **rowGL1 sample** (random invertible A∈GL9): full hit pass, D97243,Rphi1.2391139908767412,R2.6637649222973252,Rfull−.49065779007062016,17.12s — exact tie; no lower.
* **sign±1 sample:** full hit pass,D97243,Rphi1.2391139908767395,R2.6637649222973234 — exact tie; no lower.
* **100 random full coordinate permutations:** best Rphi **1.4901626005631927** >base; minR2 .6431046606388744 (<base at Rphi cost); none lower Rphi. Order-only changes Rphi/R2/RJ; target/Ea/Cfull/Rfull/D/Z invariant.
* **6 nonzero scalings a∈2..6:** **0/6 hit-pass** (all invalid); only ±1 preserve hitting generally.
* **single-column replacements in n9 block cols18–26 (6):0 hit-pass/6 fail**.
* **single-column replacements in n18 block cols0–17 (6):1 hit-pass/5 fail**; valid Rphi1.4826311016655804,R2.8609338267778597,D111761 >base.
* **double replacements sample4:0/4 hit-pass**.
* **8 column shears K[:,j]+=cK[:,k]:** **7 hit-pass/1 fail**; valid D range **96559–123731**; best Rphi **1.2463238793022064** (dst2/src16/c1,D? >base; all valid worse); other Rphi1.319207,1.348236,1.408531,1.467097,1.451295,1.486768; min valid R2 .6721823829021814 >base .6637649 (no R2 lower among valid shears). **No shear lower Rphi.**
* No lower Rphi candidate found; all valid structural edits worse; D structural valid range96559–123731.

## 3. Bounds / guidance / propagation

* Rphi≥R2 strict gap .575349068579; b* margin1.169414963505>0; Iq ratio21.663064160712; no Rphi≤0 candidate; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
* Only structural moves outside rowGL/sign/permutation can lower Rphi; hitting harsh (scalings0/6,n9 replace0/6,n18 replace1/6,double0/4,shears7/8); all valid structural candidates worse Rphi; D range96559–123731; rowGL/sign exact ties; random orders worse. Seek structured n18↔n9 shears/multi-entry/anneal/crossover/nonproduct twists; D97243 product natural but alternative cuts positive; new n9 Kopt and n18 best factor improvements propagate.
* **If lower n27 by Δ>0:** new n27 record; **n48=M⊕n27 current2.186011801045 lowers Δ**; **n69=n27+M² current3.132909611212979 lowers Δ**; **n90=n27+M³ current4.079807421381099 lowers Δ**; n111..n237 each lowers Δ; other current records without n27 unaffected. Rank/D/Z/additivity apply when combining.

## 4. Files

* `scripts/01_n27_new_gauge.py` → `outputs/01_n27_new_gauge.json` (+log) — invariants/base; rowGL/sign; perm100; scalings; structural replace/shears full eval; summary; comparisons/propagation.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict

**Verified/computed:** baseline D97243,Z14.101930717569086,Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847485,Rphi1.2391139908767395,R2.6637649222973234,RJ.45875967978467447,Rfull−.49065779007062194,gap.575349068579416,per.0458931107732126,margin1.1694149635049085,Iq26.843005886798455,ratio21.663064160711794; rank9,piv[0,1,2,3,5,9,18,20,22],free18,degrees162;signstab4/orbit33554432;weight hist/digest;MI18|9=0 product only; old n27/new comparison and alternative list. **Probes:** rowGL1/sign1 full hit pass exact ties; perm100 best1.490163 >base; scalings0/6; replace9 0/6; replace18 1/6 valid1.482631>base; replace2 0/4; shears7/8 valid best1.246324>base,no lower; **no lower Rphi**. **Limits:** random samples small; no exhaustive structural search; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
