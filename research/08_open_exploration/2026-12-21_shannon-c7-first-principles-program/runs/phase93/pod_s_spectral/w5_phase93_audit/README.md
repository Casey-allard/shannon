# w5_phase93_audit — Phase 93 n27 current blockdiag audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-340** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase93/pod_s_spectral/w5_phase93_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n27new baseline recorded from Phase90/91 direct full-D/full-hitting verification; no Phase93 worker outputs at audit time.

## CURRENT n27new baseline (blockdiag K18 D2069 ⊕ K9 Kopt D47)
K27 blockdiag rows in `phase93_baselines.json`: rows0–5 K18 cols0–17; rows6–8 K9 cols18–26.
- **rank9,pivots[0,1,2,3,5,9,18,20,22],D97243,Z14.101930717569086,hitting all40,353,606 nonzero bad0.**
- **Rφ=1.2391139908767391443,R2=.663764922297323,RJ=.458759679784678,Rfull=−.490657790070622,Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847484.**
- Prior direct verification: Phase90/91 w1 direct full D97243 array p36 stats15.61s + exact full bitmask hitting all7⁹=40,353,607 bad_nonzero0; factors n18/n9 w5 full-kernel verified. Old n27=n21D7721⊕n6D11 rank9,D84931,Rφ1.243745214509477 superseded.

## Propagation if n27 lower by Δ>0
n48=n21⊕n27 lowers from2.186011801045 byΔ; n69=n27⊕M² from3.132909611212979; n90=n27⊕M³ from4.079807421381099; n111,n132,...,n237 each lowersΔ; n30,n51,n57,n60,n54 unaffected unless partners improve.

## Targets / pending
Verify baseline full-kernel/D/stats/EC/hits; audit w1/w2/w3/w4 candidates rank9,full hitting40,353,606 bad0,D may change,full stats/EC/order; flag genuine Rφ<1.2391139908767391443 or ≤0 vs rounding/gauge/order ties/secondary R2/RJ; no D-slicing. No Phase93 worker outputs present. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT (w2 baseline wrong flagged; w3 correct; w4 partial; w1 running)
- **CRITICAL FLAG w2:** run.log baseline WRONG D138039,Rφ2.327196 — loaded K18 from phase79 old n27 instead of current n18 D2069. Told w2 kill/correct from Phase91 w1 n18new rows & verify D97243 Rφ1.23911399 before search. **REJECT any w2 results unless baseline fixed/validated.**
- **w3 baseline correct:** D97243,rank9,Rφ1.23911399,signstab4,orbit33554432,hist saved. **w4 output partial gauge1,mutation_attempts0.** **w1 SA states running.**
- Semi-audit; no lower candidate reported yet; no finite-only Θ claim.

## w1 frozen docs SAVED — partial structural results
README/submission/submission.json/scripts/outputs/logs saved. Seed current n27=n18D2069⊕n9KoptD47 full MITM13+14 D97243,Z14.101930717569086,rank9,piv[0,1,2,3,5,9,18,20,22],full bitmask hitting all7⁹=40353607 good40353606 bad_all1 bad_nonzero0; safe Rφ=1.239113990873956 (p36 direct1.2391139908766657; expected1.23911399087673914 rounding). Frozen partial: main props9,rank_reject1,rank9=8,fullchecks8,hit_reject1,hitpass7,Drebuilds7,stats7,83.69s; b props15,rank9=15,fullchecks15,hit_reject8,hitpass7,Drebuilds7,stats7,86.01s; **totals proposals24,rank_reject1,rank9=23,fullchecks23,hit_reject9,hit_pass14,Drebuilds14,stats14.** Structural candidates D changed(95457..130471) all Rφ higher; **NO lower/no Rφ≤0; baseline best; no IMPROVED; propagation not triggered.** Full bitmask hitting exact every screen-pass candidate;full MITM D every hit-valid;no D-slicing;partial chains only. **w2 baseline wrong flag remains until corrected; w3 correct; w4 partial.** Semi-audit; no finite-only Θ claim.

## FINAL SEMI-AUDIT — w2 corrected rerun; w3 real; w4 slow partial
- **w2 corrected rerun real output `01_exhaustive.json`:** base **D97243,rank9,Rϕ1.2391139908855306 correct**; single_entry tried14,rank9=14,screened14,screenreject0,full_hit_pass9,full_hit_reject5,evaluated9,Dmin93013,Dmax103541; **best_Rϕ1.2391139908855298 — tie rounding; lower_count0**; bestR2=.6559284129694065 atD93013,Rϕ=1.2578320695280887>base tradeoff; bestRJ baseline; budget_hitTrue,34.6s. **Initial wrong seed D138039 rejected.** Docs being saved; limited coverage14 tried.
- **w3 real output:** baseD97243,rank9,Rϕ=1.2391139908767395; probes rowGL1/sign1 ties; perm_random100 bestRϕ1.4901626005631927,minR2=.6431046606388744 lower0; scale_all6 hitfail6; replace9 6 hitfail6; replace18 6 hitpass1/hitfail5,Rϕ1.4826311016655804,D111761; replace2sample4 hitfail4; shears8 hitpass7/hitfail1,bestRϕ1.2463238793022064,minR2=.6721823829021814,D96559–123731; lower0.
- **w4 still running slow:** partial gauge12,mutation_attempts2,mutation_hitting_full1,wall153.8,bestbaseline; told stop/wrap. **No lower.**
- **w1 frozen partial:**24 proposals,rankreject1,rank9checks23,hitreject9,hitpass14,fullD/stats14,best baseline,no lower.
- **No lower anywhere/no Rϕ≤0; propagation not triggered. Coverage limited/partial honest; w2/w3 docs being saved; w4 partial.** Semi-audit; no finite-only Θ claim.
