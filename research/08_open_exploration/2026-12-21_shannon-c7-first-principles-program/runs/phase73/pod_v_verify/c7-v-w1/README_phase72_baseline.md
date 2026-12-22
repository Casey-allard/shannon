# c7-v-w1 — Phase-72 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 72 (goal round 71), timeline solve-phase72, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase72/pod_v_verify/c7-v-w1/; phase0–71 read-only. Pinned env as assigned. Baseline docs README_phase71_baseline.md, submission_phase71_baseline.md; phase71 hash baseline outputs/phase71_hashes_baseline.json.

## Answer — NO valid new lower n21/n24; PodS w2/w5 `.25097/.300947` massive-record claim is a FALSE ALARM

**Pod S w2’s reported lower-left-shear “records” are invalid artifacts of a truncated kernel D.** Printed K rows are valid hitting codes (n21 rank7,pivots[0,1,2,3,4,5,9],hitbad0/823542; n24 rank8,pivots[0,1,2,3,4,5,6,9],hitbad0/5764800), but their actual full-kernel metrics are much worse than reported and worse than baselines:

| candidate | reported (subset D) | ACTUAL full-kernel own exact |
|---|---|---|
| n21 K21_rows | D873,Rphi .2509719250,R2 −.3212359,Rfull −.91721 | **D7985,Rphi `1.0536207548918837`,R2 `.7027565535646474` POSITIVE,RJ .48971753918764005,Rfull `−.6304466544747749`** |
| n24 K24_rows | D341,Rphi .3009471031,R2 .1209209,Rfull −.025756 | **D30869,Rphi `1.2846325063392632`,R2 `.8742440173323036` POSITIVE,RJ .604095425961706,Rfull `−.9138483667317008`** |

- **Bug in PodS w2 `scripts/03_ll_search_save.py`:** it set `Dsub={d∈D18: t·d=0}` (n21) and `{d∈D18: t5·d=t6·d=0}` (n24), then multiplied only by kernel `Dline=ker(L)` (3) or `D6=ker(K6)` (11). But the true kernel of K21=[K18; (t|L)] includes **all** d_first∈D18 together with last coords q∈{-1,0,1}³ solving `L·q = −t·d_first mod7` (typically 6/9/… solutions when t·d≠0); similarly K24 includes q solving both K6 row equations. The reported D873/D341 and EC/Rphi/R2/RJ/Rfull are metrics of a proper subset kernel, **not the printed code**.
- **Pod S w5 `phase72_ll_records_verification.json` repeats D873/D341/.25097/.300947 — invalid, NOT an independent verification.** PodS root PHASE72_RESULTS.md currently misstates these as verified records and must retract.
- **Independent full-kernel agreement:** own full RREF/independent MITM/complete trie/brute all hitting agrees **Pod V w4 `audit_phase72_lowerleft_clean.json`** (n21 D7985,Rphi1.0536207548918899,R2 .7027565535646492; n24 D30869,Rphi1.284632506339…,R2 .874244017331…) and **Pod V w5 `independent_phase72_lowerleft.json`** (D7985/D30869); parent lead’s own independent full MITM confirmed own D7985/D30869 and actual values. PodV w4 interim n24 D30855/Rphi1.2959367565 was off14 and is superseded by own/w4 final/w5 D30869.
- **No new lower n21/n24 record; no Rphi≤0.** Actual candidate R2 values are POSITIVE, so these do NOT refute R2 positivity; R2 positivity was already dead finite from earlier verified D149 witnesses. Both actual Rphi > baselines; candidates not records.
- Receipts own full K/actual metrics: `outputs/own_w2_lowerleft_n21.json`, `outputs/own_w2_lowerleft_n24.json`.

## Baselines stand
- **n21 current record n18 D2069⊕line:** own Phase70 exact Rphi `.9726393666136914`,R2 .602259567593622,RJ .45280143715974486,Rfull−.2848833361462906,D6207,rank7,piv[0,1,2,3,5,9,18],hitbad0/823542,Z7.832192218161072,Ea7.1240913873057155,target4.195111018013183,Cfull.02003593872238951.
- **n24 current record n18 D2069⊕K6min:** own exact Rphi `1.1169961080013708`,R2 .6929631464544892,RJ .5174412455222273,Rfull−.317963436156397,D22759,rank8,piv[0,1,2,3,5,9,18,19],hitbad0/5764800,Z10.509473441956603,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486569.
- Both positive above n9 `.429682791149`; no Rphi≤0.

## Other worker audit
- **PodS w1:** n21 D6207-seeded partial; state best `.9726393666139064` high rounding, validation `.9726393666137119` vs own `.9726393666136914` (+2e−13), not lower; lower_found False.
- **PodS w2 other results:** baseline fast high `.9726393666160051`/`1.1169961080094595` (φ drift high e−12, not lower); orders identity high; no valid lower beyond false LL records.
- **PodS w3/w4:** product/order probes baseline tie high rounding; no lower. **PodS w5:** final LL verification invalid as above.
- **PodE at audit snapshot:** only baseline verifications/best_known (n24 baseline1.1169961080014525 D22759; n21 baseline expected) and baseline audits/peer collection present; no genuine full-kernel search candidate captured. PodE w5 outputs claiming `.25097/.300947` from PodS peers are invalid and must be rejected.
- No raw-key/order/pivot/int64 issue in baselines; D products exact; false LL values explained by omitted kernel elements, not rounding.

## Verdict/carried
Finite tests; **not global proof/no all-n positivity/no Θ**; no Rphi≤0; R2 positivity already dead finite (not by these false candidates); Rphi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`,n15 `.6874849560509926`,n18 `.8201487036600299`,n21 `.9726393666136914`,n24 `1.1169961080013708`.

## Receipts
outputs/selftest_phase72.json,outputs/phase72_claim_audit.json,outputs/deepsearch_phase72_audit.json,outputs/own_w2_lowerleft_n21.json,outputs/own_w2_lowerleft_n24.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
