# c7-v-w1 — Phase-59 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 59 (goal round 58), shared task-238, tree tree-6be26c8968d658d3. Write scope only runs/phase59/pod_v_verify/c7-v-w1/; phase0–58 read-only. Pinned env as assigned. Baseline docs README_phase58_baseline.md, submission_phase58_baseline.md; phase58 hash baseline outputs/phase58_hashes_baseline.json.

## Answer — COMPLETE n21 Base1 F7^6 shear scan verified

**E w1 C++ full scan status `complete_full_scan`: 58825 unique canonical rows = all 117649 shears via exact s↔−s symmetry.** 8 persisted CSV chunks 7353×7+7354=58825; unique58825; zero row exactly1; 58824 nonzero canonical; zero negative partners present (one per pair); all s∈F7^6. D range4723–9873, 268 distinct.

**Min R_phi `1.0118562452516464` at s0,D5043,R2 `.604154186391364`,R_J `.48651035736396064`,R_full `−.01303767395266231`.** Own independent evaluator (D21=X0×0+Xs×(−V)+X−s×V via K9 cube syndrome groups, own φ) recomputes `1.0118562452519355`, R2 `.6041541863916655`, D5043 — diff≤3e−13. Next minimum s(3,5,1,0,0,0),D6027,R_phi `1.0597842130472657`; own `1.0597842130476858` diff4.2e−13. Further bottom rows s(0,0,0,2,0,0) `1.0655737916566115`, s(2,0,0,0,0,0) same, s(3,5,1,5,0,0)/(3,5,1,2,0,0) `1.0871587971598222`; own recomputes match ~e−13.

**Counts: below s0 0; below n18 record .859365582298 0; below n9 .429682791149 0; R_phi≤0 0; R2≤0 0.** Best R2 **`.5397811456906769`** at s[1,2,5,0,0,0],D5945,R_phi `1.0980035482345922` (own R2 `.5397811456911166`,R_phi `1.0980035482350239`) positive; lower than prior .539781145691 but not R_phi target.

**No new lower n21 record: global n21 best remains additive D141opt⊕n9C1 `.99893609935825`, below all shear R_phi values.** No lower than n18 .8593655822982713, no counterexample, no proof, no Θ bound. E w5 PTC PASS7 checks (coverage/dumps/hash/stats/best recompute/best R2/symmetry/audit); Pod V w4 complete audit agrees. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114).

## Basis warning / other workers
- Brief/E w1/E w2 use K9=`[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`.
- Pod S w1/w3/w4 use K1=`[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]` = M·K9 with M=[[6,4,3],[6,6,0],[0,0,1]], M⁻¹=[[4,2,2],[3,4,5],[0,0,1]]. Same row space/C1 code; invertible block syndrome map s_K1=M·s_K9 permutes the full F7^6 family, so global min/max/counts invariant, individual s labels differ. Pod S K1 top s(1,1,6,0,0,0) maps K9(4,2,6,0,0,0), whose negative is E w1 canonical s(3,5,1,0,0,0); both R_phi `1.059784213047`. Pod S K1 best-R2 s(0,0,0,1,4,5) maps K9(0,0,0,1,2,5), negative E w1 s(1,2,5,0,0,0). Mandatory no contradiction.
- Pod S w1 only partial3063/117649 low-D-first at wrap (complete false); w2 other bases171 evals; w3 complete D distribution all117649 invariant; w4 sampled2138 K1-basis candidates overlap1071 w1 diff0, no lower; w5 semi-audit. E w2 checkpoint has full58825 rows minRphi1.0118562452519053,minR2.5397811456910526; final JSON not yet written at lead close; independent full coverage agrees.

## Receipts
outputs/selftest_phase59.json, outputs/phase59_claim_audit.json, outputs/n21scan_phase59_audit.json, outputs/fullscan_checks.txt, outputs/own_candidate_rechecks.json, outputs/own_final_rechecks.json, outputs/weak_trmi_conditional_audit.json, outputs/weak_trmi_linear_K_audit.json, outputs/hashes.json, outputs/check_hashes.txt; submission.json mirrors hashes.
