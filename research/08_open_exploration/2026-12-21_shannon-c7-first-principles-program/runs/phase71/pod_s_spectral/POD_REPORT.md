# Pod S — POD_REPORT Phase 71

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase71 (w5 task-273) |
| Phase | 71 — independent deep anneal/search on n18 D2069 `.820148703660` |
| Write scope | `runs/phase71/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-71 complete; **w5 semi-audit final pass:true,audit_complete:true** |

## Headline: NO genuine Rphi below CURRENT n18 D2069 `.8201487036600299`; no Rphi≤0
**CURRENT n18 D2069 baseline K18 RREF identity rows, pivots[0,1,2,3,5,9]:**
```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```
**rank6; hitting117648 bad0; D2069; Z5.836946568352741; rankA9=5,last9=6,MI5ln7; free cols[4,6,7,8,10,11,12,13,14,15,16,17] (12 free,72 RREF degrees); zero cols0; column counts[1,1,1,1,1,1,2,1,1,1,1,3,2,2,2,3,1,2]. Rphi `.8201487036600299` (w5 `.0312`; w1 validation `.0317`; w2 `.8201487036631887` diff3.16e−12 rounding; w4 baseline same), R2 `.5210083565049737`, RJ `.3715502260715797`, Rfull−.3661345472349429, Ea6.359843424194515, target3.7450739710074648, Cfull .03408358381113028.** EC [.509417932,.559178685,.557999590,.538863998,.601471869,.540486078,.898046463,.740662561,.880067353,1,1,1,1,1,1,1,1,1]: levels1–9 nondegenerate,10–18 deterministic; near-det7 .898046,9 .880067,8 .740663. Elog sum4.266082327512; Ephi sum4.565222674667; gap .299140347155; positive h1–6,8 offset negatives7,9–18. b* margin .767503866191>0; Iq17.841640005434, ratio21.754152540646 highest known; per-symbol .045563816870 best factor; sign orbit131072/stabilizer2. Still above n12/n9; Rphi positive/no≤0.

## w1 D2069-seeded partial deep SA
Main complete=false chain3/24 proposals650,valid277,unique276,91.58s; best raw `.8201487036600725` > baseline by4.26e−14 rounding,D2069. Validation `03_validate_best_n18.json`: rank6,hitting117648 bad0,D2069,Z5.836946568352742,Rphi `.8201487036600317` baseline rounding,R2 `.5210083565049737`,RJ `.3715502260713266`,Rfull−.36613454723494376,Ea6.359843424194516,target3.7450739710074656,Cfull.03408358381113028. Local order hillclimb all153 swaps+iterations identity local optimum. Process notes: accidental3 identical main copies stopped; corrected b/c frozen before chain0→no b/c state, only main valid; no b/c lower claim. No lower/no Rphi≤0; partial, not global proof; docs present.

## w2 orders/edits D2069
Own MITM baseline `.8201487036631887`,R2 `.5210083565050319`,RJ `.37155022607157306`,Rfull−.3661345472349442,Ea6.3598434241945165 (rounding vs target; not lower). Sign flip invariant. **Orders1922 unique evals47.5s (153 swaps+300 random full18+1500 anneal): best Rphi identity `.8201487036631887`; bestR2 `.21300250132395782` and bestRJ `.1268714183589923` at perm `[0,3,2,1,10,5,6,7,17,13,8,12,15,4,9,14,16,11]`,Rphi `.908883715481986` tradeoff.** All432 single-entry free-column edits:432 rank6,205 hitting MITM26.3s; best [0,8,3] tied baseline (also [2,4,5],[3,7,2]); no improve. Two-entry random58 tried58 rank6,12 hitting2.4s,best `.8362582942142067` (edits[[3,15,5],[5,0,0]],D2027,R2 .5438857076153782) worse. Row replacements30 tried,1 hitting,bestRphi1.0458346053990595(D2121,R2 .7008965065737258) worse. No shears/twists identified (no block decomposition); total76.9s. No lower/no≤0; docs present.

## w3 structure/guidance D2069
rank6,pivots[0,1,2,3,5,9],first9=5,last9=6,MI(9|9)=5ln7; free12 cols/RREF degrees72; zero cols0; counts above; hitting117648 bad0; D2069,Z5.836946568352741; Rphi .8201487036600299,R2 .5210083565049737,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,gap.299140347155; EC/Elog/Ephi/h above; b* margin .767503866191>0; Iq17.841640005434 ratio21.754152540646 highest known. Sign flips2^18=262144 preserve hitting/D/weights/conditionals/Rphi/R2/RJ/Rfull; exact stabilizer2⇒orbit131072; column scaling only±1; rowGL6 invariance; RREF. Identity final record order; arbitrary full18 reorderings change Rphi/R2; order real search variable. **Local60 random single-entry free edits:28/60 hitting-valid,32 invalid,D2033–2323 (many D2069); none lower;2 symmetry/e ties([3,10]3→4,[0,8]4→3);26 strictly worse Rphi .826276–1.134215; best distinct `.826276095287` at[4,11]0→2,D2069,R2 .530369066774,Rfull−.413839882202; next `.833286548` at[4,4]0→5,D2085,R2 .534131224539; next `.839441825` at[0,15]1→3,D2069,R2 .501433793; min local R2 `.480268427` at[2,15]0→1,D2113,Rphi `.914493117` tradeoff.** Immediate single-entry no lower; multi-entry/anneal/order/nonproduct needed. Rphi≥R2 strict; Rphi≤0 no candidate; Rphi≤0⇒R2≤0; n18 below n9 needs .390465912511 (47.61%) cut; per-symbol N .045563817 already below n9 but absolute n larger; no theorem/no evidence; no all-n; docs present.

## w4 independent D2069 evolution/order
Own MITM9+9, seeds D2069 record,D1689 n15final⊕L3,D1617 n15prev⊕L3,D1681 n9phi²,D1551 D141⊕K6,D1331 K6min³;6 seeds×2 restarts×75 attempts: **attempts900,tested506,valid hitting506,unique subspace/orders488,wall165.41s.** Mutations single/two-entry,column swaps,sign flips,row replacement,crossover; only hitting rank6 accepted; final150 swap order polish. **No Rphi below D2069 `.8201487036600299`: best exactly baseline delta0,D2069,rank6,hitting bad0; R2 `.5210083565049728`,RJ `.3715502260713373`,Rfull−.36613454723494376,E6.359843424194516,target3.7450739710074656,Cfull.034083583811130275. Order polish remained identity[0..17]; no Rphi≤0.** BestR2 `.25564422695188815` at D1689,Rphi `.96471442501882` not target/global. Docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: baseline D2069 verified; w2/w3 verified no genuine lower/no≤0; w4 complete no lower (506 valid/488 unique/165.41s); w1 frozen partial main650/277/276/91.58s best baseline rounding validated .8201487036600317,no lower; accidental duplicate main copies stopped,b/c no state,only main valid; no genuine Rphi<.8201487036600299/no Rphi≤0. Semi-audit only values from outputs/summaries, no full independent n18 evaluator/order recompute; partial not global proof.

**Open:** n18 D2069 record `.8201487036600299` holds; no genuine lower/no Rphi≤0; still above n12/n9; global min not proven; w1 partial chain3/24,incomplete; w2 single-entry free cols only (no pivot-column entries), two-entry/rows sampled, no shears/twists; w4 506 tested valid not exhaustive; no global proof; Rphi positivity/all-n proof absent; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE71_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n18_deep/, w2_orders_edits/,
w3_structure_guidance/, w4_independent_deep/, w5_phase71_audit/.
