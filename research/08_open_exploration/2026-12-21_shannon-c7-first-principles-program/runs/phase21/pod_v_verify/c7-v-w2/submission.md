# c7-v-w2 — Phase 21 submission: degree≤3 586-orbit Handelman orbit-sum LP numerically infeasible; no exact certificate/Q<0/Θ proof

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-133; tree-6be26c8968d658d3). **Target:** Pod E/A absent; Pod S `runs/phase21/pod_s_spectral/` audited (only active). **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Full degree≤3 586-orbit orbit-sum Handelman evaluation LP is numerically infeasible on 140 sampled P3 points (saved A140×586,q; rank137); Farkas verified independently (receipt260): raw q·y=−.0013078848842,minAᵀy=−8.67e−19; rounded y/1000 q·y=−.0012239837043,minAᵀy=+1.184395e−9>0. Conditional on float sample values this obstructs a global nonnegative degree≤3 orbit-sum identity; **not exact rational/interval proof, not SOS/PSD/Gram, not degree4+/other multipliers, not Q<0**. No Q<0 counterexample; min known Q +.00222476 at H/p_outer; H first-order local only; SLSQP partial. No proof Q≥0/R_full≥0; no Θ proof.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P21-HANDELMAN586-FULL-EVAL-LP-NUMERICALLY-INFEASIBLE | 140×586 Ac=q,c≥0 infeasible, Farkas verified, rank137; numeric obstruction nonnegative degree≤3 orbit-sum cert; not exact/Q<0/SOS | **VALID_FRAGMENT** numeric |
| P21-FARKAS-ERROR-TOLERANCES-ROBUST-NOT-EXACT | rounded y strict margins; eps_q<1.1305e−5,eps_A<1.0940e−11 sufficient if error bounds existed; none rigorous; float samples | **CONDITIONAL** |
| P21-ORBIT-COUNTS-RANK137-AND-LS-NOTCERT | 586 orbits [1,1,20,564], raw sums; rank137/449 deps; LS mixed-sign not certificate | **VALID_FRAGMENT** |
| P21-NO-Q-NEGATIVE-COUNTEREXAMPLE-LOCAL-SEARCH | min Q +.00222476 H/p_outer; H tangent +2.5146, rank support49; SLSQP3 starts no Q<0 | **VALID_FRAGMENT** partial |
| P21-NO-EXACT-CERT-SOS-HIGHERDEG-OPEN | no exact rational/interval proof; no SOS/PSD/Gram/degree4; no Q<0; conditional only | **CONDITIONAL/OPEN** |
| P21-ROOT-DOCS-AUDIT | roots honest numeric/no exact/no Q<0/no Θ; wording "does not exist/refuted" too strong; w2 README q range/basis typos; C0 differ | **VALID_FRAGMENT** |
| P21-PRIOR-NO-SOLUTION-THETA | phase20 Bellman equivalence/cH stands after ccap retraction; prior statuses unchanged | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt260 independent: A(140,586), q range [1.2514463017588375,1.2658222974420497] all positive; rank137; raw y∈[−1,1] q·y=−.001307884884198529, minAᵀy=−8.673617379884035e−19, maxATy .0059368, count<−1e−12=0; rounded y/1000 q·y=−.0012239837042946622, minAᵀy=+1.1843951790732696e−9. w2 02/03/w5 match. w1 M_train180 rank137 infeasible b·y−.0028355548,minAᵀy−1.73e−18 (matrix absent, not rechecked); lead M300 status4 unknown not proof; w1 restricted41 infeasible subansatz; degree2 22vars infeasible sample only. Orbits counts[1,1,20,564], raw[1,343,58996,6784540], size sums equal raw, rank137 (600 tol1e−10;121 tol1e−7), w4 LS residual7.3e−14 mixed296neg/290pos not cert.
- Tolerance: ||y||1=108.266; eps_q<|q·y|/||y||1=1.13053378e−5; eps_A<min(Aᵀy)/||y||1=1.09396780e−11; expected double error ~1e−12 but not rigorously bounded; sign(y) fails minAᵀy=−4. No exact rational/interval cert.
- Q search: C0*=w3 .4048817698891116 vs w1/w2 .404881748688; q_H .002224761133 vs .002224737484 diff2.4e−8; known min positive. H tangent min∇Q·d=+2.514626657775>0; I verified W3[:,H]/ones rank49 so no tangent only on H support; first-order local only. SLSQP3 starts H .002224761,uniform .856718,randomvertex1 .270833; remaining not done; n6 HxH .150591719,p_outer tie; no Q<0/separating p.
- Root Pod S PHASE21_RESULTS/LEDGER/BLOCKER/POD_REPORT/README: numerical infeasible, rank137, raw/rounded Farkas, tolerances, no exact proof, no Q<0, H first-order, SLSQP partial, no SOS/PSD/degree4, w5 pass true/audit_complete true, no R_full≥0 proof, no finite-only Θ; honest. Residual wording "does not exist"/"refuted" too strong without exact cert; w2 README q range [.0022,~.85] wrong actual [1.2514,1.2658]; basis text17 vs19; C0 differences; w5 early false superseded. Pod E/A absent. Prior phase20 Bellman equivalence/cH stands after ccap retraction (corrected mixture Rfull .403201620267,Rrep .502365052926>cH,H/HxH tightest per-coordinate .02708374 root1); phase19 V=1 false; phase18 Rfull valid/RJ valid positive tested; phase16 identity false actual Rrep positive; phase15 support refuted; phase14; CE/FW; finite alpha closures; α(C7⁴)=108 never upper. Conditional only uniform R_full/Rrep≥cH n⇒TRMI(cH/lnθ)>0⇒conditional Θ<θ; β≈.02258; all unproved; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open; corridor unchanged.

Deliverables: README.md, submission.json, submission.md, scripts/270+carried, outputs/260 receipt,poll log,pod_s snapshot. All runs pinned.
