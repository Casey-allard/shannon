# w5_phase76_audit — Phase 76 n21new D7633 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-288** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase76/pod_s_spectral/w5_phase76_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n21new D7633 baseline recorded from Phase75 full-kernel verification; no Phase76 worker outputs at audit time.

## CURRENT n21new D7633 baseline (Phase75 w5 full-kernel verified)
K21 rows in `phase76_baselines.json`; pivots[0,1,2,3,4,5,13].
- **rank7, nonzero823542, hitting bad0, D7633, Z7.832192218161072**; **Rφ=.9606797317418199 (lead .7418057), R2=.6198393001165217 (lead .5323), RJ=.4362342545392659, Rfull=−.4941434901343831**, Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971794.
- Phase75 w1 also independently verified factor n21new D7633,Z7.832192218161072,Rφ=.9606797317418145,hitting823542 bad0.

Targets: genuine n21 Rφ<.9606797317418057 or ≤0; distinguish rounding noise; **full-kernel MITM/brute always** (Phase72 lesson).

## Pending
No Phase76 w1/w2/w4 n21new D7633 candidate outputs or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w3/w4 complete; w2/w1 partial)
- **w4 complete:** baseline Rφ=.9606797317420623 rounding,D7633,rank7,hittingbad0; all20 adjacent swaps none lower;30 random-swap hillclimb none lower identity best;80 hitting-filtered mutations25 valid full MITM none lower; total75 evals beyond seeds,26.8s; extra seeds D7317 .967705,D6207 .972639,D6193 .984332,D6273 .988771 all higher; partial multi-seed SA not run;no lower/no≤0.
- **w3 complete:** D7633 nonproduct MI6ln7,pivots/free14/RREF98,sign orbit1048576,EC/Elog/Ephi/h,gap.340840431625273,b* margin.902830752884,Iq20.744778276529 ratio21.593854425259;local60:30 valid,1 symmetry-equal,29 worse none lower,best distinct .960993003397 at[3,18]6→3 D7633,next tied[2,12]5→2,minlocalR2.443062139290 atRφ1.036466758218;all210 swaps best[11,12] tied equal,current strict single-swap local optimum;random10 minRφ1.271560246506;no≤0.
- **w2 partial:** swap hillclimb211 unique evals11.8s identity local optimum delta0;50 random perms+120 anneal375 evals22s no improve;bestR2 .3948703110761622 perm[0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,15,16,17,18,19,6],Rφ1.01799547380958; edits pending/running.
- **w1 partial:** main357/163/165/59.38s;b287/158/162/51.42s;c287/146/151/55.38s;all best baseline rounding,no lower yet;chain0 complete no IMPROVED.
- No genuine Rφ<.9606797317418057 and no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w1 frozen + w2 edits complete (no lower)
- **w1 final frozen states:** b final568 proposals,b297 valid/300 unique/120.14s; c299 valid/302 unique/126.07s; main357/163/165/59.38s; all best baseline rounding. `03_validate_best_n21.json`: rank7,hitting823542 bad0,D MITM10+11=7633,11+10=7633,D_match true,Z7.832192218161072,Rφ=.9606797317418145,R2=.6198393001165234,RJ=.4362342545393334,Rfull−.4941434901343835,Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971798; no lower. Docs supposedly finalizing.
- **w2 final:** order211 evals11.8s local optimum identity; random50+anneal120=375 evals22s no improve,bestR2=.3948703110761622 perm[0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,15,16,17,18,19,6],Rφ1.01799547380958. single_edits_free_scan tried385 rankok385,hitting202,78s; best_Rφ edit[2,17,2] D7633,Rφ=.9606797317417337 tied baseline; top ties[3,9,4],[4,6,5],[0,10,3],[3,16,5]; no lower;total100.2s.
- No genuine Rφ<.9606797317418057/no Rφ≤0; w3/w4 complete; semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — final details
main chain0 props357 valid163 uniq165 sec59.38; b chain1 568/297/300/120.14; c chain1 568/299/302/126.07; **total proposals1493 valid759 sum unique767**. Best current D7633 baseline .9606797317418057 (raw .9606797317418145; validation .9606797317418145,D7633,hitting823542 bad0 both MITM10+11 and11+10,Z7.832192218161072,R2 .6198393001165234,RJ .436234254541,Rfull−.494143490134); no lower/no Rφ≤0. Local order hillclimb all210 swaps identity local optimum. Semi-audit; no finite-only Θ claim.
