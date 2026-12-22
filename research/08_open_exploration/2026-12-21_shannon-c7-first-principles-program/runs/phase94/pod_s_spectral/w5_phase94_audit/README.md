# w5_phase94_audit — Phase 94 n30 structural audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-343** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase94/pod_s_spectral/w5_phase94_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n30 blockdiag baseline recorded; no Phase94 worker outputs at audit time.

## CURRENT n30 baseline = n21 D7721 ⊕ n9 Kopt D47
K30 rows in `phase94_baselines.json`: rows0–6 K21 current cols0..20; rows7–9 K9KoptA cols21..29.
- **rank10,piv[0,1,2,3,4,7,11,21,23,25],D362887,Z18.922399020411333,hitting282,475,248 bad0.**
- **Rφ=1.365863097384830186889,R2=.7463355729890439,RJ=.5033783210049767,Rfull=−.5926985619743447,Ea10.538390093780314,target6.205663851156547,Cfull.00365022930825295.**
- Factors n21/n9 w5 full-kernel verified; Phase89 w2 direct n21+n9 D362887 direct Rφ=1.3658630973895125 diff~4.7e−12 rounding. Old n30=n15² Rφ1.3749699121019736 superseded.

## Propagation if n30 lower by Δ>0
new n30 record; n51=n21²⊕n9 from2.312760907553 lowersΔ; periodic n=30+21k (30,51,72,93,114,135,156,177,198,219) each lowersΔ; n72 current3.259658717721068,n93 4.206556527889187 etc; n57=n30+n27 candidate2.6049770882615118 beats2.581280576387225 only if Δ>.0236965118743; other records unaffected.

## Targets / pending
Verify baseline full-kernel/D/stats/EC/hits; audit w1/w2/w3/w4 candidates rank10,full hitting282,475,248 bad0,D may change,full stats/EC/order; flag genuine Rφ<1.365863097384830186889 or ≤0 vs rounding/gauge/order ties/secondary R2/RJ; no D-slicing. No Phase94 worker outputs present. Pass false; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — w2/w3 real outputs; w4 order only; w1 running
- **w2 real output done:** base **D362887,rank10,Rφ=1.3658630973862758 correct,TOTALBAD0**; evaluated_total262(single_n21block),D range[290977,407443]; bestRφ=1.3658630973862749 baseline tie; D362887,R2=.7463355729893884,RJ=.5033783210050433; bestR2=.6230408115140917 atD294831,Rφ=1.422988614692471>base tradeoff; lower_count0; save docs.
- **w3 real output:** piv[0,1,2,3,4,7,11,21,23,25],free20,signstab4/orbit268435456,digest e4847370e4ac2a1c80e7f74c6fefd22b,margin1.296692503907593,Iq29.77219277624519,ratio21.797347650177343,gap.61952752439; **rowGL/sign exact ties**, baseline1.3658630973848291; random30 perms best1.7885004799807218>base; replace9 60 attempts7valid bestRφ1.4225463958749471,D362887–393771; replace18 10 attempts0valid; replace2_9 30 attempts1valid D270235,Rφ1.5477628776959047; shears9 60 attempts21valid bestRφ1.384122096110261,D316561–393771; shears21 8 attempts5valid best1.389000346665041,D343899–391651; **all lower0**.
- **w4 partial:** order20,mutation_attempts0,accepted_hitting0,wall61.8,bestbaseline only. **w1 running partial.**
- **No lower anywhere; limited coverage honest; w2/w3 docs pending save; w4 order only; w1 running partial.** Semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — final details
README/submission/submission.json/scripts/outputs/logs saved. States at kill: main props22,rank_reject0,rank10=22,fullchecks22,hit_reject16,hitpass6,Drebuilds6,stats6,86.27s; b props23,rank_reject1,rank10=22,fullchecks22,hit_reject15,hitpass7,Drebuilds7,stats7,90.10s; **totals proposals45,rank_reject1,rank10=44,fullchecks44,hit_reject31,hit_pass13,Drebuilds13,stats13.** Seed n30 direct full D362887,Z18.92239902041133,rank10,piv[0,1,2,3,4,7,11,21,23,25],**exact full bitmask hitting all7¹⁰=282475249 → good282475248,bad_all1,bad_nonzero0**; safe baseline Rφ=1.3658630973940715 (expected1.3658630973848302, safe offset9.2e−12),R2=.7463355730030798,RJ=.503378321009424,Rfull=−.5926985619743457. NO IMPROVED history; best baseline D362887; gauge ties baseline; perturbed D (343899..393771 etc) all Rφ higher. **Block-preserving K21/K9/both edits only; full D rebuilt exact Cartesian from full MITM blocks; cross-block joint edits not performed; propagation not triggered; no lower/no Rφ≤0; partial only.** Semi-audit; no finite-only Θ claim.
