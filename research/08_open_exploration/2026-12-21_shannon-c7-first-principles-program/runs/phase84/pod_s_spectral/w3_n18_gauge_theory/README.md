# Pod S / W3 Phase 84 — gauge/structural theory + full-kernel probes on CURRENT n18new D2069 (rank6,Rphi .8201487036600299)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase84, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase84/pod_s_spectral/w3_n18_gauge_theory/` only |
| status | phase-84 complete; baseline D2069 reproduced; rowGL4/sign2 exact ties; all153 swaps no lower Rphi (best tie), random30 worse; non± scalings0/6 valid; replace1 1/30 valid worse; replace2 0/15; shears12/30 valid none lower (best Rphi .878482 worse; minR2 .491740 at higher Rphi); no lower Rphi found; b* margin.767503866191; no Rphi≤0; no all-n proof |

## 0. Baseline / structure

K18 rows from Phase79 w2 `factors.n18new.K_rows`; canonical RREF **pivots [0,1,2,3,5,9]**, free columns [4,6,7,8,10,11,12,13,14,15,16,17] (12 free; RREF degrees6×12=**72**); rank6; hitting117648 bad0; **sign stabilizer exact2** (identity/global−1) ⇒ orbit2^18/2=**131072**.
MI cuts k|18−k (rA|rB): k=9 natural rA5,rB6 ⇒ **MI(9|9)=5ln7**; k=3 (3,6)3ln7; k=6(5,6)5ln7; k=12(6,6)6ln7; k=15(6,3)3ln7. **All cuts positive ⇒ nonproduct standalone; no natural direct-sum factor structure.** D2069 is not a product kernel (compared n24 D23163=7721×3, n27 D84931=7721×11).

Full D direct D2069, full trie:
**D=2069**,Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028; **Rphi.8201487036600299**,**R2.5210083565049737**,RJ.3715502260715797,Rfull−.3661345472349429; **gap.2991403471550562**; per-symbol **.045563816870**.
EC=[.50941793,.55917868,.55799959,.53886400,.60147187,.54048608,.89804646,.74066256,.88006735,1×9]: nondeg levels1–9, deterministic10–18; near-det7 .898046,8 .740663,9 .880067. Full EC/Elog/Ephi/EC2/Elog arrays in JSON (Phase71 profile; h negatives7,9–18, positives1–6,8). **b* margin=.767503866191205>0**; **Iq=17.84164000543358**,ratio**21.754152540646263**.

## 1. Gauge classification

* **rowGL6 (K→AK, A∈GL6(F7)): exact gauge.** Same rowspace/hitting/D/weights; 4 random invertible A full MITM+full hitting117648: all D2069, Rphi.8201487036600299 exactly (ties), no lower.
* **Column sign flips ±1: exact gauge** ({3,4}→{3,4};D sign-flipped;metrics invariant). 2 random sign full: D2069,Rphi ties .8201487036600299/.820148703660029; no lower.
* **Column permutations: order-only gauge** — D/rank/hitting/target/Ea/Cfull/Rfull invariant; Rphi/R2/RJ order-dependent. **All153 single transpositions from identity:** best Rphi=.8201487036600299 tied base (swaps[9,10]/[9,11]/[9,12] etc symmetries); **none lower**; min R2 among swaps **.235159817908** at swap[4,10] Rphi.897642000774 (R2 hugely lower at Rphi cost), then swap[4,13] R2.338562685731 at Rphi.885206577717. Random30 full perms min Rphi.938558626473,all worse. Identity is single-swap Rphi local optimum.
* **Nonzero column scalings a∈F7*\{±1}: not hitting gauge.** 6 random single-column non± scalings all invalid: (col14,×5,bad22),(15,×4,bad2),(3,×5,bad48),(14,×5,bad22),(1,×4,bad6),(6,×4,bad4). Only ±1 preserve hitting universally (a=5 here is non±1 i.e. −2; bad).
* **Structural edits** (column replacement/shear) change D/code; hitting filter; none lower Rphi in sample.

## 2. Full-kernel probes (all D MITM9+9, full hitting117648)

* rowGL4/4 valid D2069 exact tie; sign2/2 valid D2069 exact tie.
* order swaps153: no lower Rphi; random30 perms all worse (min.93856).
* non± scalings6:0 valid.
* **single-column random replacements (30):1 valid/29 invalid (3.3%)**: col15,D2339,Rphi.951590472563,R2.626449108095,RJ? >base; D range valid2339; worse Rphi.
* **double-column replacements (15):0 valid/15 invalid.**
* **column shears K[:,j]+=cK[:,k] (30):12 valid/18 invalid (40%)**, valid D range2069–2261; best Rphi **.878482428505** (dst13/src16/c4,D2139,R2.583129273059), then .900093(dst1/src4/c5,D2143), .903895(dst13/src10/c5,D2179), .909625(dst9/src13/c2,D2069,R2.491740487279), .913474..., .932344..., .951..., .966853..., .967706..., .986310...,1.063518...,1.081131. **No valid shear lower Rphi.** Min valid shear R2 **.491740487279** at dst9/src13/c2,D2069,Rphi.909625>base,RJ.352226<base; R2/RJ lower at Rphi cost; shear0 best Rphi .878482 with R2 .583 higher.
* No lower Rphi candidate found across full probes (4+2 gauge,153 swaps,30 perms,6 scales,30 replace1,15 replace2,30 shears).

## 3. Additive propagation thresholds for N=n18new

If N's Rphi improves by Δ (D_N unchanged; any N improvement), products containing N improve additively; N can enter alternative additive products once Δ exceeds thresholds computed by enumeration over factors {N18,M21,B15,A12,C9,F6,L3}:
* **n33 current M+A=1.5059860904577356**; best N-alternative N+B=1.5076336597110167 (one N). Need **Δ>.001647569253** (N Rphi ≤.818501134406749) for N+B to beat current; otherwise N cannot lower n33.
* **n36 current M+B=1.634382766219106**; best N-alternative N+N=1.6402974073200598 (two N). Need **Δ>.002957320550** per N (N≤.817191383109553) for N² to beat current.
* **n39 current N+M=1.767046513828149**; already contains one N; **any Δ>0 lowers n39 by Δ** (threshold0). N-containing best is current N+M.
* **n45 current M²+L=2.0462862832898887**; best N-alternative N+M+F=2.063893918169507 (one N). Need **Δ>.017607634880** (N≤.802541068780412) to enter/beat n45.
* **n48 current M²+F=2.190643024677596**; best N-alternative N+B+B=2.1951186157620035 (one N). Need **Δ>.004475591084** (N≤.815673112575623) for N+B+B to beat current.
* N improvement alone always gives new n18 record for any Δ>0; products not containing N unchanged. Factor per-symbol current: M21 .045090373 best, N .045563817 second, B .045832330, A .046590690, C .047742532, F .049474567, L .050830221. N remains important factor in n39 and additive alternatives.

## 4. Guidance / bounds

* Only structural edits outside rowGL/sign/permutation can lower Rphi; rowGL/sign exact; permutations raise Rphi in random samples, all153 swaps tie at best (identity local).
* Hitting filter harsh: non±0/6, replace1 1/30, replace2 0/15, shears12/30. Structural valid edits D2069–2339; all valid Rphi≥.878482>base; no lower found. Seek structured shears/replacements affecting D distribution/target/Ephi, multi-entry/anneal/row adds/crossover; D2069 nonproduct all MI cuts positive; improving N propagates n18/n39; thresholds for entering n33/n36/n48/n45 as above.
* Rphi≥R2 strict gap.299140347155; b* margin.767503866191>0; Iq ratio21.754152540646; no Rphi≤0 candidate; below n9 .429682791149 needs **.390465912511 (~47.61%)** cut; no theorem/no evidence/no all-n/no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 5. Files

* `scripts/01_n18_gauge.py` → `outputs/01_n18_gauge.json` — baseline full stats; generic rank6 MITM9+9/hitting117648; rowGL/sign/all153 swaps/random30 perms/scalings/replacements/shears; summary; additive thresholds enumeration.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict

**Verified/computed:** baseline D2069,Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,Rphi.8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull−.3661345472349429,gap.2991403471550562,per.045563816870,b* margin.767503866191205,Iq17.84164000543358,ratio21.754152540646263;sign stab2/orbit131072;MI9|9=5ln7,all cuts positive nonproduct. **Gauge:** rowGL4+sign2 exact ties; all153 swaps no lower(best tie [9,10]/[9,11]/[9,12]); random30 min.938559; non± scale0/6. **Structural:** replace1 1/30 valid(col15,D2339,Rphi.951590),replace2 0/15,shears12/30 valid (D2069–2261,bestRphi.878482,minR2.491740 atRphi.909625); **no lower Rphi**. **Limits:** finite random sample; no exhaustive structural search; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged.
