# c7-v-w2 — Phase 27 submission: lead n6 hitting crystal verified R_full<0; K* REFUTES R_J positivity on P6; R2/Rφ positive tested; H−L positive

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-151; tree-6be26c8968d658d3). **Target:** `runs/phase27/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Lead n6 hitting crystal verified: R_full **−.065347000819<0**, R_J .1056487669,R2 .1902534730,Rφ .3288200506>0; H−L=.5880692707>0. **R_J positivity REFUTED on u1 face P6 by K***: direct receipt410 Ea1.7703915576,Cfull .33598508936,Rfull+.0481711111, **R_J=−.02039811996<0**, R2=.03074710797,Rφ=.32819457847,H−L=.5880692707>0; R_J≤R2. R_J and R_full positivity relaxations dead on P6; **not H−L/TRMI**. R2/Rφ positive tested only; no uniform proof/no H−L counterexample; any all-n proof must target R2/Rφ/true gap; conditional only β≈.02258. w2 scan647:96 Rfull<0,13 R_J<0,no R2/Rφ≤0. n9 limited products positive; R_J/R2/Rφ derived additivity, no full3D sweep. w5 report bottom stale says no R_J counterexample; root correct.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P27-LEAD-K-VERIFIED-RFULL-NEGATIVE | K/P6 exact; Rfull−.065347; RJ .1056488,R2 .1902535,Rφ .3288201; H−L .58806927; brief4.47989 typo | **VALID** |
| P27-KSTAR-RJ-POSITIVITY-REFUTED-ON-P6 | K* P6 exact; R_J−.02039812<0,R2 .0307471>0,Rφ .3281946>0,H−L .58806927; refutes R_J positivity relaxation on P6, not H−L | **REFUTED** R_J positivity |
| P27-N6-SCAN-647-PLANES | 647 planes:96 Rfull<0,minRfull lead;13 R_J<0,min K*;minR2 .021955,minRφ .296847; no R2/Rφ≤0; finite | **VALID_FRAGMENT** |
| P27-N9-LIMITED-PRODUCT-SCAN | w4 n9 line+K6 Rfull .01590421; line-only .24375363; R_J/R2/Rφ derived additivity .1869/.24375; no full3D sweep; no negative | **VALID_FRAGMENT** |
| P27-THEORY-HIERARCHY-TARGETS | hitting⇒P6; R_J≤R2≤Rφ≤H−L, Rfull≤H−L; R_J/Rfull negative allowed; R2/Rφ tested positive; target R2/Rφ; K⊥ not independent crystal | **VALID_FRAGMENT** |
| P27-ROOT-DOCS-AUDIT-W5-STALE | root honest; w5 report stale R_J no-counterexample line; w3/w4 not w5-audited; n9 derived; crystal/global wording; brief typo corrected | **VALID_FRAGMENT** |
| P27-PRIOR-NO-SOLUTION-THETA | phase26/25/24/23/22/21/20 etc prior unchanged; R_J/Rfull positivity now refuted P6; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt400 lead: K size49, nonzero not hitting0, box intersections0, Kperp2401, m .0007498995262=θ^-6,max|Wp−m|2.17e−19,Ea2.01228718898936,target1.18496067764912,Cfull .326405868418332,Rfull−.06534700081814,H−L .588069270740905; w2 lead R_J .10564876689941,R2 .19025347302617,Rφ .32882005055929,EC [.49414423597,.82658490313,.72829746697,.92479492465,1,1]; w5 matches; brief4.47989=6ln(1+2u), root corrected.
- Receipt410 K*: v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2); hit34 true,Kperp2401,Wp residual2.17e−19,Ea1.7703915576059,target1.0425173858303,Cfull .33598508935985,Rfull+.04817111107855,EC [.73469706410,.73768488743,.69284283313,.95826433186,1,1],R_J−.0203981199598,R2+.03074710797497,Rφ+.32819457847280,H−L+.5880692707; w2/w5 agree.
- w2 scan647:96 Rfull<0,minRfull lead−.065347 no further;13 R_J<0,min K*−.020398;minR2+.02195543223,minRφ+.29684740434; anyR2<=0 False, anyRφ<=0 False; RREF GL2 reps not signed-perm quotient. w4 n9: Rfull .0159042102705/.243753633266; R_J/R2/Rφ derived tensor additivity .186899978/.243753633; no direct chain n9; full3D sweep not done.
- Hierarchy: R_J≤R2≤Rφ≤H−L, Rfull≤H−L; Rfull not ordered with R_J/R2; R_J negative K*,Rfull negative lead allowed,H−L positive; R2/Rφ positive all tested; no uniform proof/counterexample H−L; K⊥ has12 short D6 nonzero,Ea2.012>0; not independent crystal; P6 KKT equality all states not global min of R_J/R2/Rφ. Conditional only uniform R2≥cn or Rφ≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; no unconditional Θ; K1 .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root honest; w5 report bottom stale says no R_J counterexample; w5 README correct; w5 says w3/w4 absent at run; w4 n9 derived; wording nuance; brief typo corrected. Prior phase26 universal superadditivity false, arbitrary off-face RJ negative,w2 invalid; phase25 slicing etc; phase24 B1 etc; phase23 exact p2; phase22 B2/K2; phase21 Handelman numeric; phase20 cH; alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/400/410/420+carried, outputs/400,410 receipts,poll log,pod_e snapshot. All runs pinned.
