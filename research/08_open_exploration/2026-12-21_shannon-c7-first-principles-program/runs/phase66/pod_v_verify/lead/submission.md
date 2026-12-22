# c7-pod-v — Phase 66 lead submission

**Answer: NEW VALID n18 Rφ RECORD `.854436835857356` own (workers `.85443683585732–.8544368358573444`), D1617, rank6, pivots[0,1,2,4,5,15], hit all117648 nonzero bad0, Z5.83694656835274,HminusL1.764207812222713, R2 `.510422673847397–419` positive, RJ `.399463905340945–965`, Rfull `−.106428676147789`, Ea5.79095590796649,target3.410077385816141,Cfull.03674883664773286.** Beats old n18 `.8559356846309742` by `.00149884877363` (~.175%). Still positive far above n9 `.429682791149` by `.424754044708` and above n12 `.559088`/n15 `.701946` absolute; R2 positive slightly higher old (not negative); no Rφ≤0/no below n9/no negative R2 at record/no counterexample/proof/Θ; corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`; **NO complete proof**. No new n21 record; no new n24 record; **n18new² is length n=36, not n24**.

## New n18 witness K18 (identity order)

```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5,0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0,0,0,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0,0,0,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0,0,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```

Construction n18new=n15new rows padded three zeros + [0^15|1,2,3]; n15new is Phase65 record K5x15 (D539,rank5,Rφ `.7019461729036891`). Own independent: **rank6**, RREF pivots[0,1,2,4,5,15], brute all7^6−1=**117,648 nonzero hitting bad0**, own full MITM box D=**1617**, weight hist `{0:1,3:6,4:2,5:8,6:26,7:20,8:58,9:118,10:110,11:172,12:274,13:224,14:196,15:222,16:136,17:40,18:4}` sum1617, Z5.83694656835274,HminusL1.764207812222713,Ea5.79095590796649,target3.410077385816141,Cfull.03674883664773286, **Rφ `.854436835857356`,R2 `.5104226738474189` positive,RJ `.3994639053409954`,Rfull `−.10642867614778861`**; EC `[.5332012186611758,.5596792489068718,.595346567129861,.8593039569545375,.5462014826407745,.9688964649833931,1,.5629375388128844,1,1,.8287725106518729,1,1,1,1,.5878471827791363,1,1]`. Own additive from own factors `.8544368358573395/.5104226738473907/.399463905340996/−.10642867614778834`. Workers:
- PodV w1 own full MITM/trie `.8544368358573444,R2 .5104226738473878,RJ .39946390534095366,Rfull−.10642867614778861,target3.4100773858161406,Cfull.03674883664773287`;
- PodS w1 candidate table `.8544368358573373,R2 .5104226738473854`; PodS w4 independent `.8544368358573444,R2 .5104226738473847`;
- PodE w1 `.8544368358573329`; PodE w2 full product D-trie `.8544368358573498,R2 .5104226738473869,target3.4100773858161406`; PodE w5 independent `.8544368358573444,R2 .510422673847398`;
- PodV w2 `.85443683585732–.8573444`; w3 `.8544368358573391,R2 .5104226738473843,RJ .39946390534094256,Rfull−.1064286761477895,target3.4100773858161415`; w4 `.854436835857337`;w5 `.85443683585734,R2 .510422673847386,RJ .39946390534094167,HminusL1.7642078122227134`.
Range ~e−14 φ rounding, one record. **Beats old n18 `.8559356846309742` (D1683,rank6=n12D153new⊕K6min) by `.00149884877363` (~.175%); beats old n9C1² `.8593655822982713` by `.004928746441`, D141×K6min `.86610071255` by `.011664`.** R2 at new record positive and slightly **higher** old n18 R2 `.506021156929` by ~`.004402`—not an R2 low or negative. Rfull negative allowed.

## n21 options — no new record

| option | rank | D | Rφ | R2 positive | vs current n21 |
|---|---:|---:|---:|---:|---|
| n15new⊕K6min | 7 | 5929 | `.9987935772450474` own (range .245036–.249860) | `.60112625270829` | above `.98877107143875` by `.0100225058063` |
| n18new⊕line | 7 | 4851 | `1.0069274988110064` own | `.59167388493604–0719` | above current by `.0181564273723` |

- n15new⊕K6min: hit all823,542 nonzero bad0; exact additive .7019461729036891+.29684740434135826; RJ`.4641037137024`,Rfull`−.139508776157895`,Ea6.797099502461168,target4.002557724640699,Cfull.02100386210338967,HminusL2.058242447593165.
- n18new⊕line: hit823,542 bad0; additive .8544368358573395+.1524906629536505; RJ`.48071511642961–648`,Rfull`−.025177465059136`,Ea6.5552038710776905,target3.860114432821858,Cfull.02160270009378044.
- **No new n21 record; current absolute n21 `.98877107143875` (D153new⊕n9C1,D6273,rank7) holds.**

## Actual n24 options — only two new; no new record

| option | rank | D | Rφ | R2 positive | vs current n24 |
|---|---:|---:|---:|---:|---|
| n15new⊕n9C1 | 8 | 22099 | `1.1316289640528188` own (range 1.131628964052813–9025) | `.690622950410214–41022` | above best `1.11817656057923` by `.013452403474` |
| n18new⊕K6min | 8 | 17787 | `1.1512842401987142` own (range 1.15128424019862–876) | `.68237746379690–949` | above best by `.0331076796195` |

- Both rank8, brute all7^8−1=5,764,800 nonzero hitting bad0 by own/workers. n15new⊕n9C1: RJ`.520842267390003–013`,Rfull`−.234824329756998–999`,Ea7.927995803108995,target4.668500267086423,Cfull.01187077315425825,HminusL2.352277082963617. n18new⊕K6min: RJ`.54535492479105–514`,Rfull`−.058257565069242`,Ea7.561347465572369,target4.452594771646417,Cfull.01234706116495908,HminusL2.352277082963618.
- **Current n24 best D153new² `1.118176560579229–2338` (D23409,rank8) remains best tested; no new n24 record.**
- **CRITICAL: n18new² is LENGTH n=36 NOT n24.** Direct sum of two length18 blocks on disjoint coordinates: n=36,rank6+6=12,D=1617²=**2,614,689**,Z34.06994524180484,Ea11.58191181593298,target6.820154771632281,Cfull.001350476994961754, **Rφ1.708873671714712 own**,R2 `1.02084534769477–4838` positive,RJ`.79892781068188–991`,Rfull`−.212857352295577`,HminusL2×1.764207812222713=`3.528415624445426`. Hitting structural via direct-sum theorem (nonzero pair has nonzero n18 block, factor brute-hit verified), **not brute over7^12**; D product structural. Not Kronecker rank36/length324. Brief/PodV w2 earlier/w4/w5 early grouping under n24 wrong; w3 flagged; rootE explicitly correct “n18new² is n36 not n24”; PodE w2 structured `n24_C` key label bug only. w4/w5 patched to n36 separate. Optional w1 products n27=n15new⊕n12new length27 rank9,D82467,Rφ1.26103445319330; n30=n15new² length30 rank10,D290521,Rφ1.40389234580737; no record claims.

## Artifacts/corrections

- **PodS w1 raw `01_n18_products.json` internal `n18_new` block INVALID full-box-line bug:** D_direct_cartesian14553=539×27 (should kernel D3=3),Z40.8586,Rφ2.921744846,R2 2.53997,D_matchFalse,improvement−2.0658. **Ignore that block.** Valid `candidates` table n18 `.8544368358573373,D1617`, summary.json, submission.json and PodV w1 own evaluator are valid using correct D3; rootS cites valid.
- **PodS w2 `alternatives.n15new_plus_n9bestRphi.Rphi_eval2.180909958987293,R2_eval1.7399039453661889` REFUTED artifact:** script hard-codes different D9 kernel rows `[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]`, not verified n9C1. Correct additive n15new⊕n9C1 Rφ`1.13162896405282`,R2`.69062295041022`,D22099 supported own/w1/w4/w5/PodE. Other w2 alternatives match additive ~e−12.
- PodS w2 low-accuracy φ direct values: n18 `.854436835850136` is −7.2e−12 vs exact;n15new fast −6.3e−12;line fast −9.2e−13; rounding only, not lower records. PodE w2 large full-trie values small deviations ~e−10; no record changes.
- PodS w5 early snapshot predicted n18 target3.719847 wrong; correct2.9600403388104226+.4500370470057176=`3.410077385816140`; early missing-outputs status superseded by later worker outputs and independent PodE w5 PASS37.
- PodE root appeared late~23:45:28 audited: accurate new n18 record, n21/n24 no beat, n36 correctly excluded; PodE w3 no outputs/scripts only and root correctly says no w3 outputs—not negative evidence. PodS root present accurate new n18.

**Ledger:** **30 counted candidate entries, 0 solution claims** =5 lead+7 w2+6 w3 candidates(+3 errata notes not counted)+4 w4+8 w5 (patched after n36 split); w1 audits in `P66-W1-REPRO`. Classes `VALID_FRAGMENT=21, OPEN=2, REFUTED=3, CONDITIONAL=1, PRIOR_ART=2, PROVED_FRAGMENT=1`. w1 final255 files manifest `3966db914d7e1ada7e94861f8d90053ff08d6f3aafb909271e1813f642421ab4` (248 hashed files; submission.json54359 bytes);w2 7,w3 6+3errata,w4 corrected4,w5 patched8. All five PodV dirs complete/JSON validated;PodsE/S/V only;no PodV pycache;no npy from us.

**Status:** New n18 record `.854436835857356` D1617 rank6 positive far above n9 `.429682791149` by `.424754044708`; old n18 `.8559356846309742` retired. n21 current `.98877107143875` holds; n24 best D153² `.1.11817656057923` holds; n18new² is n36 not n24. Other records unchanged: newest n12 `.5590882802896151`; new n15 `.7019461729036891` D539 rank5; n9 `.429682791149` lowest absolute. Rφ actual positive all tested sole live positive entropy relaxation unproved uniformly; R2 positivity dead finite; H−L positive. No global n18/n21/n24/n36 optimum proof/no all-n positivity/no Θ proof or counterexample; corridor unchanged; **NO complete proof.**

