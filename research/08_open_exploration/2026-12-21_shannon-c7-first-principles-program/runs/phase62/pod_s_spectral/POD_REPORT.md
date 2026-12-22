# Pod S — POD_REPORT (Phase 62)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-246` |
| Phase | 62 — deep anneal/evolution/order/edits from D153 .559088 record |
| Write scope | `runs/phase62/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-62 complete; w5 semi-audit **pass:true,audit_complete:true** updated w2/w3/w4; w1 pending |

## Headline: NO genuine Rphi lower; NEW D153 record .5590882802896164 holds; no Rphi≤0
Baseline/new record identity K12 rows over F7:
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
**rank4; hitting all2400 nonzero bad0; D=153**, Z3.2418318034649185. **Rphi `.5590882802896164`,R2 `.3340663669789663`,RJ `.25179456745262874`,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937.** EC=[.5418187041866394,.5568211828526175,.5921258261958288,.5506063177165665,.7801609648632553,.9749345865338888,1,.9688964649833951,1,1,1,1]. Above n9 `.429682791149129` by .129405489140; Rphi positive, no Rphi≤0. No Phase62 candidate beat it.

## w2 independent exact order DP + local edits
Own DP4096 subsets×12,3.14s: **minΣEφ Rphi `.5590882802865407` at identity; alternate order [0,1,2,3,4,7,5,6,8,9,10,11] ties Rphi/R2 within1e−15 (swap5↔6,RJ .252620 differs); no order lower.** DP output min_sumEphi value2.9316374381860992 vs identity2.9316374381884285 diff2.3e−12 rounding. minΣEneg order[0,9,3,4,1,11,2,5,6,7,8,10],R2 .0637359215686839,Rphi .6807799100733,RJ .0206862736049; minRJ same. Sign flip col0 invariant.
- Exhaustive66 single swaps best Rphi identity; bestR2 .13442345045716 at [0,1,9,3,4,5,6,7,8,2,10,11],Rphi .6248793; bestRJ .0748744101376 at [0,9,2,3,4,5,6,7,8,1,10,11],Rphi .6500221.
- 1200 random perms best identity;2500-swap anneal no improve (total3766 order evals).
- **288 single-entry edits rank4 checked,123 hitting evaluated0.39s: best edit [1,11,3] Rphi .5590882802865402 —5e−13 float tie, NOT real improvement; top edits [0,0,6],[0,4,5],[0,5,5],[1,1,6] tie1e−15; exact order DP top5 edits no beat; greedy multi-edit empty;250 random row replacements 11 hitting bestRphi .6169583029103,D149,R2 .3846084203493 worse.**
w2 base evaluator .5590882802865407 vs w1 .5590882802896164 diff3e−12 rounding. No lower/no≤0. Docs present.

## w4 independent deep evolution
8 seeds(NEW_D153,OLD_D153,D141,D149,D171,K6r²,Kstar²,identity)×2 restarts×80 steps: **573 evals,573 valid hitting,552 unique subspace/order states,30.1s.** Mutations single-entry52%,two-entry16%,column swaps16%,sign flips5%,row replacement5%,crossover6%; RREF canonical; rank4+hitting only. **No genuine Rphi below .5590882802896164:** best `.5590882802896151` same NEW_D153 record −1.33e−15 roundoff; D153,rank4,hitting2400 bad0,R2 .33406636697896586,RJ .2517945674526274,Rfull−.14440468029020392,E4.029036883450889,target2.372549157898807,Cfull.10772813676838937; no Rphi≤0. BestR2 in this w4 run D171 .013283064285295687,Rphi .6382588223950361; no new negative R2 here. Docs present.

## w3 D153v2 structure
D153,Z3.2418318034649185,hist{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2};Ea4.029036883450887,target2.372549157898806,Cfull.107728136768389,Rfull−.144404680290203. Rphi .559088280289616,R2 .334066366978966,RJ .251794567453,gap .225021913311; rank4,first9=4,last3=3,MI3ln7; zero columns0; column nonzero counts[1,1,1,1,1,2,3,2,3,1,1,1]. EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1]; levels1–6,8 nondegenerate;7,9–12 deterministic; **two near-deterministic levels6 .9749346 and8 .9688965.** Elog sum2.706615524878; Ephi sum2.931637438188; gap sum .225021913311. h=[.477686246,.469826130,.446872748,.482059988,.046571195,−.188853132,−.150012349,−.183226634,−.150012349,−.224778999,−.267277956,−.199766608]; levels6–12 negative offset positive1–5. **Mechanism vs old D153:** Ephi sum−.009267817,target−.003339554→Rphi−.005928263; Elog sum−.012570336>target→R2−.009230782; two near-det levels6/8 small φ(.036573,.044152)+5 exact deterministic; gap+.003303; vs D141perm Rphi−.010165028. Identity DP optimal;300 random perms bestRphi .589432069,minrandomR2 .193736287 at Rphi .628604731; lineage K6r²→oldD153→new. Bounds Rphi≥R2 strict gap .225021913; b* margin .458254768>0; no universal/all-n; Rphi≤0 needs avg h≤0 positive levels dominate; no≤0. n12 below n9 needs cut .129405489140(23.15%) from .559088; per-symbol below .035806899 vs new .046590690; no theorem forbids; no n12 below n9. Docs present.

## w1 deep anneal (running at wrap)
State: valid_evaluated2061,unique_valid2039,seconds46.03,complete=false,best same NEW D153 K Rphi .5590882802896218,R2 .3340663669789743,RJ .2517945674526487,Rfull−.14440468029020392,hit_bad0. No final README/submission/complete archive; no beat baseline; fallback docs; not used for headline.

## Audit/open
w5 semi-audit **pass:true,audit_complete:true** updated w2/w3/w4 outputs (w1 pending flagged): baseline validated; w2 order DP tie rounding/no genuine lower, edits best [1,11,3] ties base5e−13,no beat; w4 no genuine lower same record roundoff; w3 structure qualitative; no Rphi<.5590882802896164/no Rphi≤0; semi-audit only no full independent search recompute. w2/w3/w4 docs present; w1 partial fallback.

**Open:** new D153 record .5590882802896164 holds; no genuine lower/no Rphi≤0; still above n9 .429682791149129; global minimum not proven; w1 deep anneal incomplete no archive; exact order DP identity/alternate tie2.3e−12; edits only rounding; no new negative R2; Rphi positivity/all-n proof absent; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE62_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_deep_anneal/ (partial fallback),
w2_order_edits/, w3_D153v2_structure/, w4_independent_deep/, w5_phase62_audit/.
