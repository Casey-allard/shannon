# c7-v-w3 — Phase-36 independent adversarial audit: four n21 7D hitting direct sums verified P21, all R2/R_phi positive (min R2 .050201623218, min Rphi 1.067434641 > n9 minima); no drop/negative; w2 log only, w4 outputs absent, w5 early incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-178`.
**Write scope:** `runs/phase36/pod_v_verify/c7-v-w3/` only (phase0–35 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase36 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE36_RESULTS absent close—worker outputs only. Pod E not audited.

## n21 direct sums verified exact P21
All cuatro w1 bases verify size823543, nonzero823542, hitting_bad0,K∩B21={0} ⇒ uniform Kperp exact P21 (|Kperp|=7^14). Values:
- AB n9bestR2²+line D4563: R2 .093832728623,Rphi1.185353812532,RJ.039606070889,Rfull.087602780826; additive R2=2×.006290758767+.081251211089,Rphi=2×.516431574789+.152490662954 matches w5 diff7e−15.
- C n12bestR2+n9bestR2 D4719: R2 .050201623218,Rphi1.171275675179,RJ−.015467806188,Rfull.099518007026.
- D n15best+n6bestR2 D4719: R2 .050201623218,Rphi1.171275675179,RJ−.029714103487,Rfull.099518007026.
- E seven_lines D2187: R2 .568758477621,Rphi1.067434640676 matches7×line additive.
ALL R2/Rphi positive; min R2 .050201623218 >>n9 .006290758767; min Rphi1.067434641>n9 global .429682791; RJ negative C/D only,positive AB/E; Rfull positive all; no R2/Rphi≤0/no drop below n9. w5 direct n9best²+line D4563 additivity diffs R2−8e−15,Rphi7e−15,RJ−2.7e−13; H−L21 2.058242447593166.

## w3 theory valid
H−L21 2.058242447593166; extension K21={(k,phi(k)+tL)} hitting for all linear phi; distinct shears7^12=13841287201; D3∩Lperp={0,±v},v=(1,1,6); D21 depends only s(k)=v·phi(k)∈K18*(dim6) ⇒7^6=117649 effective shears. Direct sums as above; n15best+n6best R2 .050201623225; seven lines .568758477621/Rphi1.067434640676; n18best+line same AB. Phase34 n15+n3 shear .040017 quoted not recomputed. No all-n/global proof.

## Search outputs no final results
w2_n21_shears only outputs/search.log no summary JSON/candidate/cert: KEY n9bestR2_x2 baseline R2 .09383272862306091,Rphi1.185353812535793,D4563; sparse1 37 evals bestR2 baseline .09383272862306091,bestPhi1.162844131890754 (Rphi lower than AB baseline but >n9 Rphi .429682791). No R2 drop below n9/no R2/Rphi≤0; no final minima/cert. w4_n21_search outputs EMPTY only scripts; w1 order scan no output; processes running. No n21 candidate beating n9 or negative verified.

## w5 early incomplete
verify pass FALSE,audit_complete FALSE,core_checks_pass TRUE: independent direct-sum n9best²+line D4563/additivity validated; reason early at audit time no w2/w4 candidate outputs; discrepancies no w2/w4 outputs/candidates unaudited. w2 baseline log later appeared but no final JSON; w4 still absent; w5 not updated. No final PASS/cert.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p36_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p36_receipts.{json,out}, phase36_pods_poll.log.

**Bottom line:** Four n21 direct sums exact P21 verified; R2/Rphi all positive, min R2 .050201623218≫n9 .006290758767,min Rphi1.067434641>n9 .429682791; RJ negative C/D only; Rfull positive all; no drop/negative. w3 H−L21 2.058242447593, triangular shears hitting, distinct7^12/effective7^6. w2 only search.log baseline+sparse37 evals bestR2 baseline,bestPhi1.162844132 positive>n9 Rphi; w4 outputs empty; no final n21 minima/cert. w5 early false/incomplete/core true. Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
