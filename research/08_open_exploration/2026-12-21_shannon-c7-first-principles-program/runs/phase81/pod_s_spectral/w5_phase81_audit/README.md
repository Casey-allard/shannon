# w5_phase81_audit — Phase 81 order-optimization audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-303** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase81/pod_s_spectral/w5_phase81_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** n27 baseline independently full-D verified; no Phase81 worker outputs at audit time.

## n27 baseline — w5 independently verified by full D rebuild
K rows = Phase79 w1 `01_n27_n33_build.json` n27_new K_rows.
- **Full D rebuild:** D21=7721 (full-kernel MITM) × D6=11 ⇒ **D84931; rank9; hitting product theorem all nonzero bad0; Z14.101930717569086.**
- **Rφ=1.243745214509409 (w1 target .5094772; diff6.9e−14), R2=.7755337971460818, RJ=.5620598867437261, Rfull=−.42000420806011896**, Ea9.26564206445699,target5.456190130131172,Cfull.00649848684621476. Matches w1 ~1e−13. EC in verification JSON.
- n33 baseline Rφ=1.5059860904577344,D1181313; n36 Rφ=1.6343827662191055,D4346923. Order-only changes D/rank/hitting invariant; full-kernel evaluations required.

Targets: genuine n27 Rφ<1.2437452145094772 or ≤0; distinguish rounding noise; verify n33/n36 interleaving candidates.

## Pending
No Phase81 w1/w2/w4 order candidates or w3 guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT — outputs present; w4 flag artifact corrected
- **w4 flag correction:** best_Rφ=1.2437452145097874 with **perm=identity** and baseline raw1.2437452145074195; `genuine_below_baseline:true` is **rounding artifact from identity perm — NOT a genuine lower order**. w4 tested626/distinct567,n6 all720 precomputed,34.4s; best stats baseline; interleaving independent factors does not change Rφ/R2/RJ.
- **w1:** all351 single swaps; best_Rφ swap[9,10] order[0..8,10,9,11..26] Rφ=.1.2437452145074177 vs baseline safe1.2437452145074186 — rounding tie; R2 same. Hillclimb iter0 identity local opt. Best R2/RJ at swap5↔12 order[0,1,2,3,4,12,6,7,8,9,10,11,5,13..26], R2=.5165361907777566,RJ=.33752006026737025,Rφ=1.3384265647393576 tradeoff; no lower.
- **w2:** n6 all720 identity/tie; n21 internal410 evals best Rφ .9468978101682062 block9↔11 rounding tie. Block9↔11 n6last Rφ1.2437452145139174 rounding tie, **R2 .775177348157035 lower by .0003564489869 secondary, RJ .5636482313751916 worse**; random interleave R2 .7755337971439067 not lower;15 product-preserving interleavings identical;80 random full27 best Rφ1.4016763 worse. w2 docs complete.
- **w3:** n33 base matches; interleave0/1 tie; block9_11 R2 .937288925189 lower secondary; randperm0 Rφ2.198; n36 running/check pending; docs maybe pending.
- No genuine Rφ<1.2437452145094772/no Rφ≤0; secondary R2 tradeoffs noted; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4 corrected flag; w3 n33 done; n36 partial
- **w4 corrected JSON:** `genuine_below_baseline:false,rounding_artifact_only:true`, best perm identity;626 permutations/567 distinct projected n21 orders; all26 adjacent swaps+100 random full perms+500 SA/hillclimb moves; n6 all720 min identity; baseline Rφ1.2437452145074195,R2=.7755337971431162,RJ=.5620598867407889;34.4s; no lower.
- **w2 complete docs:** no genuine lower; block9↔11 n6last direct D27 Rφ1.2437452145139174 rounding tie,R2=.775177348157035 lower by .0003564489869 secondary,RJ=.5636482313751916 worse; preserving interleavings invariant;80 random full27 best Rφ1.4016763 worse; all720 n6 identity.
- **w1:** all351 swaps done; best[9,10] rounding tie; hillclimb iter0 identity; secondary bestR2=.5165361907777566,bestRJ=.33752006026737025 at swap5↔12 Rφ1.3384265647393576 tradeoff; docs being saved.
- **w3:** n33 DONE29 evals57.43s,best=base Rφ1.5059860904577365,R2=.9376453741756592,RJ=.6679634347445322; all interleavings ties/worse,no n33 lower. **n36 baseline matches expected1.6343827662191055; sampling wrapping partial/freeze requested — n36 order sampling incomplete caveat.**
- No genuine Rφ<1.2437452145094772/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4 corrected flag; w3 n33 done; n36 partial
- **w4 corrected JSON:** `genuine_below_baseline:false,rounding_artifact_only:true`, best perm identity;626 permutations/567 distinct projected n21 orders; all26 adjacent swaps+100 random full perms+500 SA/hillclimb moves; n6 all720 min identity; baseline Rφ1.2437452145074195,R2=.7755337971431162,RJ=.5620598867407889;34.4s; no lower.
- **w2 complete docs:** no genuine lower; block9↔11 n6last direct D27 Rφ1.2437452145139174 rounding tie,R2=.775177348157035 lower by .0003564489869 secondary,RJ=.5636482313751916 worse; preserving interleavings invariant;80 random full27 best Rφ1.4016763 worse; all720 n6 identity.
- **w1:** all351 swaps done; best[9,10] rounding tie; hillclimb iter0 identity; secondary bestR2=.5165361907777566,bestRJ=.33752006026737025 at swap5↔12 Rφ1.3384265647393576 tradeoff; docs being saved.
- **w3:** n33 DONE29 evals57.43s,best=base Rφ1.5059860904577365,R2=.9376453741756592,RJ=.6679634347445322; all interleavings ties/worse,no n33 lower. **n36 baseline matches expected1.6343827662191055; sampling wrapping partial/freeze requested — n36 order sampling incomplete caveat.**
- No genuine Rφ<1.2437452145094772/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 deliverables SAVED/frozen — final confirmation
README/submission/scripts/outputs/log present; D84931,Z14.101930717569086,rank9; all351 single swaps56.6s,min Rφ1.2437452145074177 vs baseline safe1.2437452145074186 diff−9e−16 rounding tie (baseline p36 .5094783),NO lower; steepest-swap hillclimb local optimum iter0 identity; SA partial200/400 iterations frozen no gains; distinct547 orders; secondary best swap(5,12) R2 .5165361907777566,RJ .33752006026737025,Rφ1.3384265647393576>baseline. Full D/no slicing; hitting theorem total7⁹ nonzero40353606 bad0. No Rφ≤0; no finite-only Θ claim.
