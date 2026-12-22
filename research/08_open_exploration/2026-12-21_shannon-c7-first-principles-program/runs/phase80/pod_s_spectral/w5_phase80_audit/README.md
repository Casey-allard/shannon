# w5_phase80_audit — Phase 80 n24 D23163 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-300** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase80/pod_s_spectral/w5_phase80_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n24 D23163 baseline independently verified via full D rebuild; no Phase80 worker outputs at audit time.

## CURRENT n24 D23163 baseline — w5 independently verified
K24 = K21 current D7721 rows padded3 zeros + row [0²¹|1,2,3]; rank8; pivots[0,1,2,3,4,7,11,21].
- **w5 full D rebuild:** D21=7721 via full-kernel MITM × D3=3 ⇒ **D=23163, Z=10.509473441956604**; rank8; **all5764800 nonzero hitting bad0 by direct-sum theorem** (w4 direct verified).
- **Rφ=1.09938847312179 (expected range 1.0993884731214152–1.099388473121775), R2=.6848302182853718, RJ=.4974200783795055, Rfull=−.386924108050013**, Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571845. Matches workers ~1e−14. EC in verification JSON.

Targets: genuine n24 Rφ<1.0993884731214152 or ≤0; distinguish rounding; **full-kernel MITM/direct D rebuild always; beware shear D undercount** (Phase72 lesson).

## Pending
No Phase80 w1/w2/w4 n24 candidate outputs or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4/w3 complete; w2 order verified; w2 edits/w1 pending)
- **w2 order perm [0..8,11,10,9,12..23] independently verified:** rank8,D23163,Z10.509473441956604; **Rφ=1.0993884731217918 vs base .12179 diff1.8e−15 ROUNDING TIE, NOT lower**; **R2=.6844737692984904 vs base .6848302182853718 lower by .000356448986881 → GENUINE secondary R2 improvement**; RJ=.4990084230136409 worse/higher by .0015883; Rfull=−.386924108050013 same; Ea/target/Cfull invariant. Rφ positive/no≤0.
- **w2 structural:** single_free D24k,upper_right D30–37k,lower_left line shear D~29.8k all Rφ≥1.17 no lower; edits wrapping.
- **w4 complete:** baseline Rφ≈1.0993884731213397 rounding;54 order candidates none lower;15 nonzero lower-left twists K24[:7,21:]=phi full MITM all raised Rφ;71 full-kernel evals47.6s;best identity; coverage partial arbitrary edits not completed;no≤0.
- **w3 probe:** D23163,Z10.509473441956604,Rφ1.0993884731217713,R2 .6848302182853461,RJ .4974200783805376,Rfull−.3869241080500121;sign stab4 orbit4194304,pivots/free/degrees128,b* margin1.0472665328937918;local60 valid44 none lower;swap[9,10] tie current;all276 swaps pending/docs saving.
- **w1:** order running/pending save.
- No genuine Rφ<1.0993884731214152/no Rφ≤0; R2 secondary improvement genuine; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w1/w2 outputs complete; explicit Rφ verdict
- **w2 order perm independently full-kernel verified:** w5 Rφ=1.0993884731217918 vs w5 baseline1.09938847312179 diff+1.8e−15; w2 internal1.09938847312067 vs baseline1.0993884731213397 diff−6.7e−13 is **rounding noise → ROUNDING TIE, NOT genuine Rφ lower**. R2=.6844737692984904 vs baseline .6848302182853718 lower by .000356448986881 → **GENUINE secondary R2 improvement**. RJ=.4990084230136409 worse;Rfull/Ea/target/Cfull invariant;rank8,D23163,Z10.509473441956604.
- **w2 complete:** order337 unique evals276 swaps+20 random+40 anneal41.9s; best same perm; bestR2 order swap5↔12 .4258326119194731 atRφ1.194069823; structural edits32 tested/32 rank8/20 hitting full ok,25.7s; best single_free D23691 Rφ1.151550844; lower_left_line_shear D29745 Rφ1.173193; top5 worse; no lower; total68.5s.
- **w1 outputs:** D23163 both MITM; single swaps all276 baseline best; hillclimb steps=[] identity optimum; reversals276 10.1s best tie baseline, best reversal R2 .549796482 atRφ1.119250639; insertion sample250 best Rφ rounding tie, best insertion R2 .537090953 atRφ1.141797578; docs being saved.
- **w3:** README only currently? baseline data recorded; local60 valid44; swap[9,10] tie current; outputs/docs being saved. **w4 complete.**
- No genuine Rφ<1.0993884731214152/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen docs saved — final details
README/submission/scripts/outputs/logs present; full MITM split12+12 and independent13+11 both D23163,Z10.509473441956603; **direct hitting all7^8=5764801 good5764800 bad_all1 bad_nonzero0**; p36 seed Rφ=1.0993884731217918,R2=.6848302182853816,RJ=.497420078379311; safe Rφ1.0993884731213397. Completed276 single swaps(min baseline/identity local opt),276 reversals(min baseline),250 of529 sampled insertions(min .121338 diff−1.7e−15 noise, NOT validated lower),total803 raw evals; no meaningful lower. Secondary best R2=.42583261191938515 and bestRJ=.2728802519069857 from order[0,1,2,3,4,12,6,7,8,9,10,11,5,13..23] swap(5,12),Rφ1.1940698233532805>baseline. Random full perms/SA running when frozen,no saved result;gauge/sign/structural not completed. No Rφ≤0; semi-audit; no finite-only Θ claim.
