# c7-v-w3 — Phase-28 independent adversarial audit: n9 hitting-plane P9 point verified with R_J−.02082257<0 while R2 .0062907588>0 near zero and R_phi .51643157>0; no R2/R_phi counterexample; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-154`.
**Write scope:** `runs/phase28/pod_v_verify/c7-v-w3/` only (phase0–27 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase28 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE28_RESULTS absent close—worker outputs only; w5 final pass true/audit_complete true/discrepancies[]. Pod E n9 not separately audited.

## n9 best-R2 K crystal — validated in P9
K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; |K|343,342 nonzero hit{3,4}; K∩D9={0}; D=Kperp∩D9 size39,Z=2.41597735261586; Z/7^6=2.0535468662e−5=theta^-9 residual−2.4e−20 ⇒ W9p=theta^-9 1, uniform Kperp exact P9 u1 minimizer.
Independent D-trie: Ea2.801243955546,target1.649547815037,Cfull.191527553174,Rfull+.003175784869>0; EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1]; R_J=−.020822570100 NEGATIVE; R2=.006290758767 POSITIVE very near zero (below n6 min .02195543); R_phi=.516431574789 POSITIVE; H−L=.882103906111>Rphi. Matches w4 best_R2 to1e−12. R_J positivity false on genuine P9 too; R2/Rphi positive here; no R2≤0/Rphi≤0.

## w2/w1 scans all positive
w2 K=K6+span{(u,L)},L=(1,2,3),u all2401 cosets modK6 for8 K6 reps→19208 shears fixed order; global mins RJ.1602655203,R2.2437536333,Rphi.4574719889 positive. Direct u0 lead K6+K3 R2.271504684,Rphi.481310714,RJ.186899978,Rfull.015904210; Kstar+L3 R2.111998319,Rphi.480685241; three lines R2.243753633,Rphi.457471989. w1 lead K9 593 orders min RJ.1033829897,R2.1409762766,Rphi.4876309600 positive; H−L9 .8821039061. w5 pass true complete; finite/fixed order.

## w4 search
3125 n9 evaluations+local3000; best R2 .006290758767 positive at K above (RJ−.02082257,Rphi.51643157,Rfull+.00317578); best R_phi .429682791149 positive at K[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],R2.2614514877,RJ.2026295731,Rfull−.0471444425; local no improvement. negative_metrics_count1874 any nonpositive metric mostly RJ/Rfull; R2/Rphi positive every tested plane. Random general3x9 r3 0/3000; r2 not constructed; no global proof/certificate.

## Deliverables
- `submission.json` —4 candidates,4 errata.
- `submission.md` — full report.
- `scripts/` — audit_p28_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p28_receipts.{json,out}, phase28_pods_poll.log.

**Bottom line:** n9 best-R2 K verified exact P9: R_J−.02082257<0,R2+.0062907588>0 near zero,Rphi+.51643157>0,Rfull+.00317578>0,H−L.882103906. 19208 fixed-order shears and593 orders positive RJ/R2/Rphi; w4 bestR2.0062907588/bestRphi.4296828 both positive; no R2/Rphi counterexample; no positivity proof/cert. Pod S root absent; Pod L absent; no Θ(C7) proof; corridor unchanged.
