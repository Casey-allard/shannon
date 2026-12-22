# w5_phase77_audit — Phase 77 n21 ordered D7633 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-291** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase77/pod_s_spectral/w5_phase77_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n21 ordered D7633 baseline independently full-kernel verified; no Phase77 worker outputs at audit time.

## CURRENT baseline — w5 independently full-kernel verified
K21 ordered rows in `phase77_baselines.json`; pivots[0,1,2,3,4,5,16].
- **w5 full-kernel MITM split10/11 + full hitting:** **rank7; all823542 nonzero hitting bad0; D7633, Z7.832192218161073.**
- **Rφ=.9594114929005872 (expected ~.9594114929005704; diff1.7e−14), R2=.6098371161027663, RJ=.4351791882619658, Rfull=−.4941434901343822**, Ea7.539485984017252,target4.43972136265206,Cfull.01934003706397179. Matches expected rounding. EC in verification JSON.

Targets: genuine n21 Rφ<.9594114929005704 or ≤0; distinguish rounding noise; **full-kernel MITM/brute always** (Phase72 lesson).

## Pending
No Phase77 w1/w2/w4 n21 ordered D7633 deep/order/edit candidate outputs or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4/w3 complete; w2/w1 pending)
- **w4 complete:** baseline Rφ .9594114929008253 rounding,R2 .6098371161031508,D7633,rank7,hittingbad0;all20 adjacent swaps none lower;30 random-swap hillclimb none lower identity;100 hitting-filtered mutations37 valid full MITM none lower;total87 full MITM evals beyond seeds,29.6s;extra seeds D7317 .967705,D7633old .9606797,D6207 .972639,D6193 .984332,D6273 .988771 higher;no lower/no≤0.
- **w3 complete:** ordered D7633 base Rφ .9594114929005713,R2 .6098371161027787,RJ .435179188263981,D7633,Z7.832192218161072;sign stab2 orbit1048576;local60 attempted valid_count29 (1 sym-equal likely) none lower;swap_hillclimb step0 best swap[8,17] Rφ .9594114929005704 vs current .5713 no_improve true,final identity current;random10 pending;no≤0.
- **w2 partial:** swap hillclimb211 evals10.9s identity local optimum delta0;random50+anneal120=375 evals18.1s no improve;bestR2 .4611258937269245 perm[0,1,2,3,9,5,6,7,8,4,10,11,12,13,14,15,16,17,18,19,20],Rφ1.0467293244542972;bestRJ .315556909592722 same perm;local edits running after RREF pivots[0,1,2,3,4,5,12],free cols[6,7,8,9,10,11,13,14,15,16,17,18,19,20].
- **w1:** 3 chains running INIT archive7 sec2.8; no lower yet/pending. No genuine Rφ<.9594114929005704/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w1 frozen + w2 edits complete
- **w1 frozen states:** main358 proposals,180 valid,186 unique,69.14s; b288/142/147/53.79s; c288/133/138/49.86s; **total934 proposals,455 valid,sum unique471**. All best raw .9594114929008253 rounding assignment .9594114929005944,D7633; validation exists baseline rounding; no lower; docs finalizing.
- **w2 final:** single_edits_free_scan tried511,rankok511,hitting278,82s; best_Rφ edit[3,15,5] D7633,Rφ .9594114929005562 tied baseline; top ties[2,8,2],[3,9,4],[4,13,5],[0,14,3] rounding; no lower; total100.2s; earlier swap211/random+anneal375 no improve,bestR2 .461125894. Docs finalizing.
- w3/w4 complete. No genuine Rφ<.9594114929005704/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen final docs saved
README/submission/scripts/outputs/logs saved; main358/180/186/69.14s;b288/142/147/53.79s;c288/133/138/49.86s;total proposals934,valid455,sum unique471. Best current ordered D7633 baseline .9594114929005944(raw .9594114929008253;validation .959411492900581),D7633,rank7,full hitting823542 bad0 via both MITM10+11 and11+10,Z7.832192218161073,R2 .6098371161027742;no lower/no Rφ≤0. Local order all210 swaps identity local optimum. All states complete=false; no IMPROVED lines. Semi-audit; no finite-only Θ claim.
