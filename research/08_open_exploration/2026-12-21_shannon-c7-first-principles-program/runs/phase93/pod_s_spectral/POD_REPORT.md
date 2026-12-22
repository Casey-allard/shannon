# Pod S — POD_REPORT Phase 93

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase93 |
| Phase | 93 — independent deep structural search around current n27=n18 D2069⊕n9 Kopt D47 Rphi1.2391139908767391443,rank9,D97243; seek lower; propagate if improved |
| Write scope | `runs/phase93/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-93 complete with **frozen partial/very limited search coverage**: no genuine lower/no Rphi≤0 found; baseline holds; no propagation. w5 semi-audit pass:true,audit_complete:true with coverage caveat; all w1–w5 real docs present. |

## Headline: NO genuine Rphi lower than current n27 `1.2391139908767391443`; NO Rphi≤0; baseline D97243,rank9 holds; no n48/n69/n90 propagation. Coverage limited/partial due exact full7^9=40,353,606 hitting per candidate.

## 1. Current n27 baseline full-kernel verified
Blockdiag K27: rows0–5 current n18 D2069 rows in cols0–17; rows6–8 K9 Kopt D47 in cols18–26; zeros else. **rank9,piv[0,1,2,3,5,9,18,20,22],free[4,6,7,8,10,11,12,13,14,15,16,17,19,21,23,24,25,26],degrees162,signstab4/orbit33554432,D97243,Z14.101930717569086; full hitting all40,353,606 nonzero bad0 (direct-sum factors full117648/342 bad0 + full bitmask).** **Rphi1.2391139908767391443** (w1/w4 safe1.239113990873956;w2 corrected1.2391139908855306;w3 1.2391139908767395;rounding),**R2.663764922297323,RJ.458759679784678,Rfull−.490657790070622,Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847484.** w3 gap.575349068579416,per.0458931107732126,b*margin1.1694149635049085>0,Iq26.843005886798455,ratio21.663064160711794;hist/digest saved;MI(18|9)=0 product,other cuts k3 3ln7,k6/k9 5ln7,k12 6ln7,k15 3ln7,k21 2ln7,k24 3ln7. Beats old n27=M+F1.2437452145094783 by.004631223632739.

## 2. w1 deep structural SA — FROZEN PARTIAL, no lower (real docs)
Main proposals9,rankreject1,rank9=8,fullchecks8,hitreject1,hitpass7,Drebuilds7,stats7,83.69s;b proposals15,rankreject0,rank9=15,fullchecks15,hitreject8,hitpass7,Drebuilds7,stats7,86.01s. **Totals proposals24,rankreject1,rank9/fullchecks23,hitreject9,hitpass14,D rebuilds/stats14;completefalse;histories empty;best baseline;no lower/no≤0.** Mix rowGL9,single/two/multi-entry,shears/replacements,block/coupled,rowcross,twists,coord moves. D changed95457,96939,97243,98277,99011,99391,103023,103323,107763,121981,130471 all Rphi higher1.25–1.84. Full bitmask+MITM every accepted;no D slicing.

## 3. w2 exhaustive single-entry probe — corrected PARTIAL, no lower (real docs)
**Initial wrong old-seed run** loaded Phase79 old n27 rows →D138039,Rphi2.327196764; killed/rejected/not used. Corrected current n18 rows+KoptA: **base D97243,rank9,Rphi1.2391139908855306,R2.6637649222938,RJ.4587596797834932,Z14.101930717569086.** **Only14/1458 single-entry edits tried:**14 rank9,14 screen pass,9 full40,353,606 hitting pass,5 reject,9 full MITM13+14 D/stats;D range[93013,103541],lower_count0,budget_hitTrue,34.6s. **Best Rphi1.2391139908855298 atD97243 vs base−8e−16 pure rounding tie,NOT genuine;full hitbad0,R2.6637649222938,RJ.4587596797834932.** BestR2.6559284129694065 atD93013,Rphi1.2578320695280887>base,RJ.45884916883526916 tradeoff only;bestRJ baseline. Not reached:scales162,insertions702,swaps351,shears4212,sign/gauges,two-entry,block edits,order.

## 4. w3 gauge theory/structural probes — real docs, no lower
RowGL1 full hit tieD97243,Rphi1.2391139908767412,17.12s;sign1 tie;100 random full permutations bestRphi1.4901626005631927>base,minR2.6431046606388744 at Rphi cost;6 scalings 0/6 hitpass;replace n9-block0/6;replace n18-block1/6 hitpass,D111761,Rphi1.4826311016655804,R2.8609338267778597 worse;double sample4 0/4;8 shears hitpass7/fail1,D96559–123731,bestRphi1.2463238793022064>base,others1.3192–1.4868,minR2.6721823829021814>base. No lower Rphi/R2.

## 5. w4 independent fresh search — FROZEN PARTIAL tiny coverage, no lower (real docs)
Correct baseline MITM13+14 D97243,r9,Z same,Rphi safe1.239113990873956 rounding,R2.6637649222933453,RJ.45875967978371346,Rfull−.49065779007062194,Ea9.402983011123716,target5.537065077863116,Cfull.006432401750847484;full bitmask bad_nonzero0. **partialTrue: gauge12 full candidates,mutation_attempts2,mutation_hitting_full1,wall153.81s;best baseline;1 accepted mutation full hitting all40,353,606 bad0,fullMITM Rphi1.2885992740455166>baseline,D changed;gauges higher1.5200–1.8382;no lower/no≤0.** Very limited coverage;Phase92 invalid exact_dp NOT used;no D slicing.

## 6. Propagation conditional only
Baseline holds Δ=0 ⇒ n48=n21⊕n27 `2.186011801045`,n69=n27⊕M² `3.132909611212979`,n90=n27⊕M³ `4.079807421381099`,n111,n132,n153,n174,n195,n216,n237 unchanged;n30,n51,n57,n60,n54,n45,n42 etc unaffected. If future verified n27 dropΔ>0:n27new record;n48 lowersΔ(D7721×Dnew,r16,Z7.832192×Znew);n69 lowersΔ;n90 lowersΔ;n111..n237 each lowersΔ. No verified lower⇒all unchanged;no Rphi≤0.

## 7. Audit/open
w5 semi-audit final **pass:true,audit_complete:true**:baseline full verified;w1 frozen partial24 proposals/23 checks/14 eval;w2 initial wrong seed rejected,corrected baseD97243/Rphi1.2391139908855306,14tried/9eval,lower0,tie rounding,bestR2 tradeoff;w3 probes no lower;w4 partial gauge12/mutations2/1 accepted no lower;no Rphi≤0;no propagation;coverage limited/partial;no global proof;no finite-only Θ. All w1–w5 real docs present.

**Open:** n27 D97243,rank9,Rphi1.2391139908767391443 holds;no genuine lower/no Rphi≤0 found;w1 partial24 proposals/14 full eval;w2 corrected partial14/1458 single-entry tried/9 full eval (initial wrong seed rejected);w3 small probes;w4 partial gauge12/mutations2;full exhaustive single-entry,scales/shears/replacements,two-entry,deep SA/ILS/large neighborhoods not completed;global min not proven;no all-n proof;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

Files: PHASE93_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, README.md, lead/, w1_n27_structural_sa/, w2_n27_exhaustive/, w3_n27_theory/, w4_independent_n27_search/, w5_phase93_audit/.
