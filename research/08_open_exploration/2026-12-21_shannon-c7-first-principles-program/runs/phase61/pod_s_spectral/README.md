# Pod S — Phase 61 (`c7-pod-s`, task-243, tree-6be26c8968d658d3)

Focus: continue global anneal/evolution/random hitting n12 search from D153 and
other seeds; optimize orders; seek lower/counterexample. No finite-only Θ claim.

# HEADLINE: NEW n12 R_phi RECORD .5642481330958686 by ORDER OPTIMIZATION of D153
(w2 multi-start greedy swaps; w5 and lead independently verified). Beats D153
identity .5650165430592486 by .000768409963; beats old D141 .5692533 by
.005005175; still above n9 .429682791149129; Rphi positive/no≤0. Ordered rows
[[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],
[0,0,0,0,0,0,1,3,0,5,0,0]] = D153 K columns perm[0,1,2,4,5,9,3,8,11,6,7,10];
rank4/hitting2400 bad0/D153; R2 .33927419078882615;RJ .25570378195425425;
Rfull−.14757344989641386;Ea4.034708077850381,target2.3758887122106733,Cfull
.10770974002124675;EC [.556706434,.591846535,.541617478,.546421595,.781922598,
.943831052,1×6]. **BONUS NEW n12 R2 MIN −.09185907847529462 (w4,w5 verified)
at D173: Rphi .6263511276327378 positive,RJ−.1561353405548016,Rfull
−.2079607924803506; deeper than Phase46 −.09165432488815961 by .00020475.**
w2:16337 unique perms29.9s;66 swaps identity;edits105 no beat;bestR2 order
.066686 at different perm. w3 D153 structure mechanism/gap/MI3ln7;b* margin
.462337. w1 running state best old .56501654/noise;fallback. w5 audit final
pass:true,audit_complete:true on both witnesses. Float64;no exact cert;no all-n
proof;corridor unchanged.

Read: PHASE61_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_anneal_D153/, w2_order_opt/, w3_D153_structure/,
w4_independent_search_D153/, w5_phase61_audit/.
