# w5_phase90_audit — Phase 90 n9 Kopt audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-331** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase90/pod_s_spectral/w5_phase90_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n9 Kopt A baseline recorded from Phase89 full-kernel verification; no Phase90 worker outputs at audit time.

## CURRENT n9 Kopt A baseline (Phase89 w5 full-kernel verified)
Kopt A=[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]].
- **rank3,piv[0,2,4],D47,hitting342 bad0,Z2.4159773526158603; Rφ=.4189652872167102 (lead .71098), R2=.1427565657923504, RJ=.08720945371309496, Rfull=−.12452324283567884**, Ea3.0431395869292017,target1.791991106855651,Cfull.18872433680952672. EC in `phase90_baselines.json`.
- **Known inequivalent tie B** same metrics/D47 (distinct coordinate class); **identity C worse Rφ=.4246734368029623**. Source Phase88/Phase89 docs saved.
- Exact all9! order optimum for A/B pending independent check/w2.

Propagation if lower n9 by Δ>0: **n30=n21(D7721)⊕n9** current1.3658630973848302 lowersΔ; **n48=n21⊕n18⊕n9** current2.186011801045 lowersΔ; **n51=n21²⊕n9** current2.312760907553 lowersΔ; ranks/D/Z/products accordingly. Conditional only.

## Pending
No Phase90 w1/w2/w3/w4 candidate outputs; exact all9! order optimum for A/B pending. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT (w2 complete exact order DP; w4 partial; w1/w3 pending)
- **w2 complete real JSON:** exact order DP A and B both identity order minRφ=.41896528721804116(float), **identity exact order optimum for both**; structural counts A/B single-entry162→46 hitting each,col_shear432→130 each,col_replace_allF7³ 3087→286 each,all512 signs→512 each,orders swaps36/random100/SA100; evaluated_total2240,D range[37,51],lower_count0; best Rφ=.4189652872180405 A_all512_signs — **rounding tie**; bestR2=.032853768705292774 at order perm[0,1,5,3,4,2,6,7,8],Rφ=.44260426789791363; bestRJ=.04536844255082273 at order perm[0,1,3,5,6,7,4,2,8],Rφ=.4593759791518808;3.1s; no lower/no propagation.
- **w4 partial true:** counts order56,gauge12,single_edits92,sa2100,sa_attempts7700,sa_accepted2100,wall15.44,best baseline A/B .41896528721671067,archive ties only; asked finalize/save.
- **w1 states/logs pending docs; w3 dir missing/outputs pending** — flagged.
- No genuine Rφ<.41896528721671098/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — neighborhood/order/SA partial details
README/submission/submission.json/scripts/outputs/logs saved. A/B Kopt verified D47,rank3,piv[0,2,4],hit342 bad0,Z2.4159773526158603,Rφ safe=.41896528721671067 (given .41896528721671098),R2=.1427565657923504,RJ=.08720945371309363,Rfull=−.1245232428356784,Ea3.0431395869292013,target1.7919911068556507,Cfull.18872433680952672; C identity .4246734368029619. **Neighborhoods COMPLETE:**31524 proposals,rank_reject29016,rank3/hitpass2508,best Rφ baseline; secondary R2=.029878347132337613 at A_two_04_2_07_5 Rφ=.487086416; RJ=−.020218574225479458 at A_two_02_1_04_4 Rφ=.458356427. **Order COMPLETE:** A/B36 swaps min .4189652872167102 tie−5e−16,hill0,3000 random+3000 SA each,no lower; secondary R2/RJ negative/lower at higherRφ saved. **Structural SA frozen partial:** main chain75 step600 props45600,rank_reject30650,rank3/hitpass14950,Drebuilds14950,31.73s; b chain76 step199 props45800,rank_reject30671,rank3/hitpass15129,Drebuilds15129,31.71s; totals91400 proposals,61321 rank_reject,30079 rank3-hitpass,Drebuilds30079; no IMPROVED history;best baseline. Full hit342+MITM4+5 D every rank3;D may change;no D-slicing;NO lower/no Rφ≤0/no propagation. **w4 partial true pending final; w3 missing/pending** flagged. Semi-audit; no finite-only Θ claim.
