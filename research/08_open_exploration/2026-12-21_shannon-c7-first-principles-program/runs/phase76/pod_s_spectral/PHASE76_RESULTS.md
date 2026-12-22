# Pod S — PHASE 76 RESULTS (timeline solve-phase76, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + `c7-s-w1..w5`). **Write scope only**
`runs/phase76/pod_s_spectral/`. **Status:** Phase-76 complete. **No corridor
movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954; no finite-only Θ.

**Task:** independent deep search from current n21new D7633 record
`.960679731742`; seek lower/counterexample. **Full-kernel MITM split10+11/11+10
and full hitting check823542 used every Phase76 evaluation; no D-slicing.**

# HEADLINE: NO genuine Rphi below CURRENT n21new(D7633) `.9606797317418057`
# and NO Rphi≤0 found in Phase76. Current record holds against w1 D7633-seeded
# partial deep SA (total1493 proposals,759 valid,sum unique767; states frozen
# at120/126s), w2 order/local edits (211 single-swap evals local optimum;
# 375 random/anneal evals no improve;385 single free-col edits/202 hitting best
# tied baseline), w3 local60/thermal structure probe, w4 independent75-full-MITM
# order/mutation search. No new record/no counterexample; still above n9
# `.429682791149`; no Rphi≤0.

**CURRENT n21new D7633 K21 rows,pivots[0,1,2,3,4,5,13]:** [[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]. **rank7; hitting all823542 nonzero bad0; D7633; Z7.832192218161072; Rphi `.9606797317418057` (w5 .7418199;w1 validation .7418145;w4 .7420623 rounding),R2 `.6198393001165323` (w5 .5217;w4 .1169116 rounding),RJ `.43623425454101294`,Rfull−.4941434901343822,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179.** Still above n9 `.429682791149`; Rphi positive,R2 positive,no Rphi≤0.

## 1. w1 D7633-seeded partial deep SA (states/validation/docs present)
Three distinct SA workers seeded current n21new D7633 + previous D7633 .964476 + ordered D7317 .967705 + D6207 + D6193 + D6273. **Main:357 proposals,163 valid,165 unique,59.38s. b final:568 proposals,297 valid,300 unique,120.14s. c final:568 proposals,299 valid,302 unique,126.07s. Total proposals1493,valid759,sum unique767 (per-worker sum). All best raw `.9606797317420623` (>assignment .9606797317418057 by2.6e−13 rounding),D7633; chain0 complete no IMPROVED lines.** Validation `03_validate_best_n21.json`: rank7,hitting823542bad0,D MITM10+11=7633,11+10=7633,D_match true,Z7.832192218161072,Rphi `.9606797317418145`,R2 `.6198393001165234`,RJ `.4362342545393334`,Rfull−.4941434901343835,Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971798. Local order hillclimb current identity best/tied; no lower/no≤0; states complete=false partial/incomplete not global proof; docs present.

## 2. w2 deeper order/local edits (complete outputs/README/submission)
Full MITM baseline rank7,hitting823542bad0,D7633,Rphi `.9606797317417337` rounding,R2 `.6198393001169062`,RJ `.43623425454108755`. **Order: exhaustive210 single swaps round0=211 unique evals11.8s; best swap equals current identity delta0⇒current order local optimum under ANY single swap.** 50 random full21 perms+120-swap annealing375 unique evals22.0s no improvement. BestR2 order `.3948703110761622` perm[0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,15,16,17,18,19,6],Rphi1.01799547380958;bestRJ `.2642614773017602` same perm. **Local single-entry free-col edits:385 tried,385 rank7,202 hitting via full MITM/hitting78.0s; best edit[2,17,2] D7633 Rphi.9606797317417337 tied baseline.** Top ties [3,9,4],[4,6,5],[0,10,3],[3,16,5] (~tied rounding). No lower. Remaining203 singles,two-entry,row/GL,shears/twists not run; total100.2s; docs present.

## 3. w3 structure/guidance/local probe (complete docs)
CURRENT D7633 rank7,pivots[0,1,2,3,4,5,13],free cols[6,7,8,9,10,11,12,14,15,16,17,18,19,20] (14 free,RREF degrees98); rank first9=6,last12=7⇒**MI(9|12)=6ln7**; zero cols0; hitting823542bad0; sign stabilizer2/orbit1048576. D7633,Z7.832192218161073,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179; Rphi `.9606797317418057`,R2 `.6198393001165323`,RJ `.43623425454101294`,Rfull−.4941434901343822; **gap `.340840431625273`; per-symbol `.045746653892`; b* margin `.902830752884`>0; Iq20.744778276529, ratio21.593854425259.** EC nondeg levels1–11, deterministic12–21; near-det8 .899314,11 .895032,9 .740778,10 .862446; Elog sum5.059560662769,Ephi sum5.400401094394,gap sum.340840431625; h=[.49288158,.46688239,.48119430,.48520863,.46729734,.48687283,.37026236,−.05335845,.09656228,−.04315048,−.09828651,−.24169719,−.27643581,−.15001235,−.15001235,−.19976661,−.27361778,−.29257844,−.15001235,−.22737814,−.23017551],negatives8,10–21,positives1–7,9. **vs ordered D7317 `.967705039632162`: current Rphi−.007025307890,R2+.008790168434,gap−.015815476324,target+.078724209390,Ea+.133688586472,Rfull more negative−.075060890844,D7633vs7317; Ephi sum current5.400401094394 vs ordered5.328702192894 (+.0716989015)<target gain .0787242094⇒Rphi lower; Elog sum current5.059560662769 vs ordered4.972046284944(+.0875143778)>target gain⇒R2 higher; new is different nonproduct subspace, not order-only.** per-symbol .045746654 beats orderedD7317 .046081192,above N .045563817,belowB .045832330. **Local60 random single-entry free-col changes:30/60 hitting-valid,30 invalid,D6185–8539; none lowers;1 symmetry/equal trial22[3,9]3→4(D7633,same); remaining29 strictly worse Rphi .960993003397–1.260752190223; best distinct trial31[3,18]6→3,D7633,Rphi `.9609930033974079`,R2 .619849892751,Rfull−.494145858661; trial33[2,12]5→2 `.9609930033974088` tied; next trial6[2,18]0→5,D7573,.977984481442,R2 .635201027652; trial44[3,15]0→5,D7655,.980777611111; trial52[0,18]0→2,D7633,.985184827858,R2 .605346614355; min local R2 `.443062139290` at trial32[4,18]2→0,D6185,Rphi1.036466758218.** All210 swaps from current:best swap[11,12] gives Rphi/R2 equal current,no lower;current strict single-swap local optimum,greedy stops step0;random10 full orders minRphi1.271560246506. Rphi≥R2 strict;no Rphi≤0;below n9 needs `.530996940593`(~55.27%) cut;no theorem/no evidence;no all-n; docs present. Current n21new is factor of new n24=1.1131703946954552; any M improvement propagates n24 and M+F/M+C/M².

## 4. w4 independent full-MITM order/mutation search (complete docs)
Current validated D7633,rank7,hittingbad0,Rphi `.9606797317420623` rounding,R2 `.6198393001169116`. **All20 adjacent swaps none lower;30 random-swap hillclimb steps none lower(identity best);80 hitting-filtered subspace mutation attempts(single/two-entry,row replacement,crossover):25 valid hitting full MITM none lower. Total75 full MITM evals beyond seeds,wall26.8s;best identity current record.** Extra seeds independently checked full MITM: orderedD7317 `.9677050396323876`,D6207 `.9726393666139064`,D6193 `.984332360392516`,D6273 `.988771071438947`,all higher/hitbad0. Multi-seed deep SA beyond baseline seed evaluation cut to order/mutation polish—partial coverage;no lower/no Rphi≤0; docs present.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: current n21new D7633 baseline verified (full-kernel Phase75/Phase76); **baseline remains best; no genuine Rphi<.9606797317418057 and no Rphi≤0.** w1 final frozen states b568/297/300/120.14s,c568/299/302/126.07s,main357/163/165/59.38s,validation baseline rounding,no lower; w2 final order local optimum,385 edits202 hitting best tied baseline,no lower; w3/w4 complete no lower; all docs present. Semi-audit caveat: w1/w2 final values from summaries,no full independent deep-search recompute; w1 partial chain0 frozen,not global proof.

**Open:** current n21new D7633 record `.9606797317418057` holds; no genuine lower/no Rphi≤0; still above n9 `.429682791149`; w1 partial frozen states no lower; w2 exhaustive single-swap order local optimum,385 free-col single edits202 hitting best tied,remaining203/two-entry/row/GL/shears not run; w3 local60 none lower; w4 75 evals partial no lower; global min not proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

## 6. Files
`PHASE76_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n21_deep/`,
`w2_order_edits/`, `w3_structure_guidance/`, `w4_independent_deep/`,
`w5_phase76_audit/`.
