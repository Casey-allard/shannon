# c7-v-w3 — Phase-34 independent adversarial audit: n18 n9best² direct sum verified P18 (R2 .012581517534, Rphi 1.032863149578 positive; RJ −.04164514 negative); w3 theory/rate/hitting valid; w1/w4 search outputs absent, w2 log only positive >n9 min; w5 early incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-172`.
**Write scope:** `runs/phase34/pod_v_verify/c7-v-w3/` only (phase0–33 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase34 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE34_RESULTS absent close—worker outputs only. Pod E not audited.

## n18 direct sum n9bestR2⊕n9bestR2 verified exact P18
Six blocking rows [r1,0],[r2,0],[r3,0],[0,r1],[0,r2],[0,r3]; r1=[4,5,0,2,5,1,1,0,0],r2=[5,3,4,5,5,6,6,1,1],r3=[0,0,0,0,0,0,1,2,3]. My independent: |K|=117649, all117648 nonzero hit{3,4},K∩D18={0}; D=D9×D9 size1521,Z=Z9²=5.83694656835274; Z/7^12=4.21705473168e−10=θ^−18 residual−1.03e−24; W18p=θ^−18 1; uniform Kperp exact P18. Independent D-trie: Ea5.602487911091,target3.299095630074,Cfull.036682803625,Rfull.006351569738; R_J−.041645140200 NEGATIVE; R2.012581517534 POSITIVE(2×.006290758767); R_phi1.032863149578 POSITIVE(2×.516431574789); H−L1.764207812223. Matches w5 additive to1e−11.

## w3 theory valid
dim6=n/3 tight rate1/3; H−L18 1.764207812223; direct sums n9best×2 R2.012581517534,Rphi1.032863149578,Rfull.00635157,RJ−.04164514; n6bestR2×3 R2.065866297; n12bestR2+n6bestR2 .065866296; n15best+line .109497402; six lines R2.487507267,Rphi.914943978. 10 random block-triangular 3×5 phi checks each117648 nonzero zero violations: hitting preserved for any linear phi; dim6 tight. Theory/direct sums only no all-n proof.

## n18 search outputs — NO FINAL RESULTS at close
w1_n18_direct/outputs and w4_n18_search/outputs EMPTY only scripts. w2_n18_shears/outputs only search.log (no summary JSON/candidate/cert): baseline n6bestR2+n9bestR2 R2 .1094974020812,Rphi .99634428793,D1287; sparse390 evals bestR2 .0400169629121061; random600 evals total972 bestR2 .0400169629121061,bestPhi .9684142661368806; all positive and >n9 min .006290758767; no n18 drop below n9 or R2/Rphi≤0 in logged runs; no final minima/cert; processes running.

## w5 early incomplete
verify pass FALSE,audit_complete FALSE,core_checks_pass TRUE: direct-sum D-trie/additivity validated n18 D1521/R2.012581517534/Rphi1.032863149578/RJ−.04164514/Rfull.00635157/H−L1.764207812223; reason no w1/w2/w4 candidate outputs at audit time; discrepancies no candidate outputs/other direct sums unaudited. w2 log later no final outputs; w5 not updated.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p34_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p34_receipts.{json,out}, phase34_pods_poll.log.

**Bottom line:** n18 n9best² direct sum exact P18 verified: RJ−.04164514<0,R2.012581517534>0,Rphi1.032863149578>0,Rfull.00635157>0,H−L1.764207812223; additive. w3 rate1/3 tight +10 block-triangular φ hitting checks zero violations. w1/w4 outputs empty; w2 only search.log baseline .1094974+972 evals bestR2.0400169629,bestPhi.9684142661 positive/no drop≤.006290758767; no final summary/cert. w5 early false/incomplete/core true. No R2/Rphi≤0; Pod S root/Pod L absent; no complete Θ(C7) proof; corridor unchanged.
