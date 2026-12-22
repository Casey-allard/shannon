# c7-v-w2 — Phase 42 submission: w4 P4 Rφ below n9 REFUTED evaluator bug; corrected values high; w1 30 vertices min R2 .906211/Rφ1.119468; P5 zero; no verified drop/no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-196). **Machine-readable:** `submission.json` (9 entries; 5 doc issues). Pod E phase42.

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** **No verified R2/Rφ drop below n9 `.006290758767/.429682791149` or n3 H `.081251211/.152490662`; no R2/Rφ≤0; no counterexample.** w4's claimed P4 Rφ `.412254` below n9 is REFUTED (missing u1 factor in E[a]/target); corrected sample0 R2 `.988736496178`, Rφ `1.185802176709`, R_J `.845944037937`; all six corrected high. w1 30 valid P4 vertices min R2 `.906211034978`, Rφ `1.119468084008`. P5 zero vertices (timeouts).

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P42-P4-P5-LP-SETUP-KNOWN-FEASIBLE | P4 A625×2401 nnz50625 rank625 dim1776; P5 A3125×16807 nnz759375 rank3125 dim13682; known p1^4/Hp1/line feasible residual≤1e−17/2.6e−18; sum1 implied; w1 evaluator validated | **VALID** |
| P42-W1-30-P4-VERTICES-NO-DROP-VALID | 30/30 optimal P4 random vertices support623–625; min R2 .906211034978/Rφ1.119468084008/RJ.732580565/Rfull.580119/R−L1.246968; independent seed4201 k0 exact; far above n9/n3; no ≤0/no drop | **VALID_FRAGMENT** |
| P42-W4-P4-RPHI-BELOW-N9-REFUTED-EVALUATOR-TARGET-BUG | w4 claim Rφ .412254 below n9 REFUTED: E[a] missing u1=.554958; true Ea1.638070,target.964598 vs w4 E2.951700,target1.738146; corrected sample0 R2 .988736496178/Rφ1.185802176709/RJ.845944037937; Δ=.773547744; all6 high; Eneg/Ephi/EC correct; lead/w5 reproduced | **REFUTED** |
| P42-W2-P5-SETUP-ONLY-TIMEOUT-ZERO-VERTICES | P5 setup/known line feasible residual2.6e−18; Gaussian seed4242 timeout180s exit124 zero vertices/support/R2/Rφ; no P5 values/drop; solver-time not infeasibility | **VALID_FRAGMENT** |
| P42-W3-THEORY-PRODUCT-VERTICES-P1-LABEL-ERROR | p1^4/p1^5 nondegenerate vertices valid via all5 Wsub eigen>0/det>0; README lists only2 endpoints; known p1 R2=RJ=Rfull label wrong for R2 (R_J/Rfull .81999961; R2 1.055852104831; p1 R2 .263963026208); no LP/no drop proof | **VALID_FRAGMENT** |
| P42-NO-VERIFIED-DROP-NO-COUNTEREXAMPLE-CONDITIONAL | verified values high/no ≤0/no counterexample; w4 below-n9 refuted; P5 zero; finite P4 samples; no vertex-min/all-n proof; conditional only; no Θ | **CONDITIONAL** |
| P42-ROOT-W4-CLAIM-MUST-RETRACT-AND-DOCS-AUDIT | retract w4 below-n9 Rφ; corrected w4 high; w1 valid; P5 zero; w3 p1 labels/README incomplete; no verified drop/no counterexample/no Θ | **VALID_FRAGMENT** |
| P42-PRIOR-NO-SOLUTION-THETA | phase41 P6 zero LP vertices; phase40 G local far above minima; phase39 general G positive; phase38 M3 partial; phase37 pair edges; phase36 n21 direct no drop; phase35 Grassmann/Pod S tautology; phase34 n18; phase33 barG/G3; phase32 valid barG R2>0 n9/all13; etc; no Θ | **PRIOR_ART** |

## 2. Exact receipts
- w4 sample0 exact reproduction (`outputs/1601_p4_probe_w4seed.txt`): seed20270805 fun−1.1319590006659306,status0,support625,resid1.2e−14; Eneg1.953334755458781,Ephi2.150400435989231,EC[.46477659906795943,.5450928470416894,.7280106034461502,.8868272499882076]; true Ea1.6380701539588307,target.9645982592806327,R2.9887364961781483,Rphi1.1858021767085982,RJ.845944037936677. w4 reported E2.9517004243140574,target1.7381460032894311,R2.21518875216934985,Rphi.41225443269979967,RJ.07239629392787861 — E_wrong=E_true/u1; corrected=reported+target_wrong*(1−u1)=reported+.773547744. All six corrected high consistent w1.
- w1 30 P4: summary n_solves30,n_success30,minR2 .9062110349778972(k22),minRphi1.119468084007547(k22),minRJ.7325805652749114(k22),support623–625; wall100.51s. Independent seed4201 k0 (`outputs/1600_p4_probe.txt`): fun−1.1330471411188354,support625,resid5.8e−16,Ea1.656894396349854,target.9756831517065001,Eneg1.9846159917826844,Ephi2.180714803497027,R2 1.0089328400761843,Rphi1.205031651790527,RJ.8597442246771445 = w1 k0 exact.
- P5: w2 A=R^⊗5 3125×16807,nnz759375,rank3125,dim13682; known line(1,2,3,0,0) uniform H size2401 max|Ap−b|=2.602e−18,sum1; Gaussian seed4242 timeout180s exit124,0 vertices. w4 P5 two Gaussian timeouts25s,0 vertices. No P5 R2/Rφ values.
- w3: Wsub eigen JSON all5 [.102058879949,.657017012037,1,1.342982987963,1.897941120051],det.170915188827; p1^4 support625,p1^5 support3125 nondegenerate vertices valid. Known p1^4 R_J=Rfull .8199996136; R2 1.055852104831; Rphi1.311827728785; p1 R_J .2049999034; p1 R2 .263963026208. README endpoints only incomplete; known R2=RJ=Rfull equality wrong for R2.
- No verified R2/Rφ drop below n9 `.006290758767/.429682791149` or n3 H `.081251211/.152490662`; no R2/Rφ≤0/counterexample. w4 below-n9 Rφ REFUTED; corrected high. No all-n proof/no interval/no vertex-min theorem; R_J/Rfull positivity dead P6/n9; H−L positive; only R2/Rφ live; conditional only; no unconditional Θ; α(C7⁴)=108 never upper; prior phases unchanged.

Deliverables: README.md, submission.json, submission.md, scripts/1600/1601+make_submission, outputs/1600/1601 probe receipts,phase42_poll.log,pod_e_snapshot_final.json. All runs pinned.
