# w5_phase78_audit — Phase 78 n21 D7721 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-294** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase78/pod_s_spectral/w5_phase78_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n21 D7721 baseline independently full-kernel verified; no Phase78 worker outputs at audit time.

## CURRENT n21 D7721 baseline — w5 independently full-kernel verified
K21 rows in `phase78_baselines.json`; pivots[0,1,2,3,4,7,11] (validation_final current; cand_D7721 differs ignored).
- **w5 full-kernel MITM split10/11 + full hitting:** **rank7; all823542 nonzero hitting bad0; D7721, Z7.832192218161073.**
- **Rφ=.9468978101681396 (expected range .1681191–.1683643), R2=.6035790071966858, RJ=.4161688672903434, Rfull=−.4681753191386657**, Ea7.495250506851113,target4.413672744300896,Cfull.01934159298139173. Matches expected rounding. EC in verification JSON.

Targets: genuine n21 Rφ<.9468978101681209 or ≤0; distinguish rounding noise; **full-kernel MITM/brute always** (Phase72 lesson).

## Pending
No Phase78 w1/w2/w4 n21 D7721 deep/order/edit candidate outputs or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4/w3 complete; w2 edits/w1 INIT pending)
- **w2 order perm candidate independently verified:** perm [0,1,2,3,4,5,6,7,8,11,10,9,12,...,20], K=Kbase[:,perm]; rank7,D7721,Z7.832192218161073; **Rφ=.9468978101681342 vs base .9468978101681396 diff−5.4e−15 → ROUNDING TIE, NOT genuine Rφ lower**; **R2=.6032225582098052 vs base .6035790071966858 lower by .000356448987 → GENUINE secondary R2 improvement**; RJ=.4177572119245161 vs base .4161688672903434 worse/higher by .0015883; Rfull=−.4681753191386657 same;Ea7.495250506851113,target4.413672744300896,Cfull.019341592981391733 invariant. Rφ positive/no≤0.
- **w4 complete:**79 full MITM evals beyond seeds,34.3s; all20 adjacent swaps+30 hillclimb+120 filtered29 valid none lower; extra seeds higher; no≤0.
- **w3 complete:** D7721 sign stab2 orbit1048576; local60 valid_count27 includes sym-equal [2,20]2→5 same Rφ/R2, none lower; swap[9,10] ties current no_improve,identity final.
- **w2 partial:** order result above; edits running after rref pivots[0,1,2,3,4,7,11],free[5,6,8,9,10,12,13,14,15,16,17,18,19,20]. **w1:**3 chains running INIT8 sec4.1 no lower yet.
- No genuine Rφ<.9468978101681209/no Rφ≤0; R2 secondary improvement genuine; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w2 edits complete; w1 b/c partial/main running
- **w2 edits:**347 tried,347 rank7,152 hitting,70.6s; best_Rφ edit[0,18,3] D7721,Rφ=.9468978101682337 tied baseline; top5 [0,20,2],[2,10,2],[2,20,5],[3,5,5] tied rounding; no lower;total101.1s.
- **w2 order:** independently verified Rφ rounding tie .9468978101681342 vs baseline .9468978101681396 (NOT lower); **R2 genuine secondary improvement** .6032225582098052 vs .6035790071966858 by .0003564489869; RJ worse .4177572119245161; Rfull/Ea/target/Cfull invariant.
- **w1:** b final289/156/161/70.65s; c289/145/152/78.42s; main running/no state yet; freeze/save docs pending. No lower yet.
- w3/w4 complete; no genuine Rφ<.9468978101681209/no Rφ≤0; R2 secondary improvement genuine; semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — final
b chain0 props289 valid156 uniq161 sec70.65; c chain0 props289 valid145 uniq152 sec78.42; total proposals578 valid301 sum unique313; main frozen before chain0 checkpoint/no state. Best D7721 baseline .9468978101681191 (raw .9468978101684291; validation .9468978101681351),D7721,rank7,full hitting823542 bad0 both MITM10+11/11+10,Z7.832192218161073,R2 .6035790071966884,target4.4136727443008965;no lower/no Rφ≤0. Local order all210 swaps identity local optimum; no IMPROVED; all complete=false. Semi-audit; no finite-only Θ claim.

## w1 final saved validation details confirmed
Saved validation source b chain0: rank7,hitting823542 bad0,D MITM10+11=7721,11+10=7721,D_match true,Z7.832192218161073,Rφ=.9468978101681351,R2=.6035790071966884,RJ=.4161688672899029,Rfull=−.4681753191386666,Ea7.495250506851114,target4.4136727443008965,Cfull.01934159298139173. Main frozen before chain0/no state file; b/c only, total partial578 proposals/301 valid/sum unique313; docs saved; no lower. Semi-audit; no finite-only Θ claim.

## w1 final saved validation details confirmed
Saved validation b chain0: rank7,hitting823542 bad0,D MITM10+11=7721,11+10=7721,D_match true,Z7.832192218161073,Rφ=.9468978101681351,R2=.6035790071966884,RJ=.4161688672899029,Rfull=−.4681753191386666,Ea7.495250506851114,target4.4136727443008965,Cfull.01934159298139173. Main frozen before chain0/no state; b/c only; total partial578 proposals/301 valid/sum unique313; docs saved; no lower. Semi-audit; no finite-only Θ claim.
