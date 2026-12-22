# Pod S — Phase 46 LEDGER (task-207, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BG1 | **R2<0 n12 counterexample** | CONFIRMED w2,w1,lead,w5 | K rows headline; swap6↔11 of D171 record; rank4,hitting2400 bad0,D171,Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438,EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.814984285,.814480015,1,1,1,1],Elog2.339236165694,R2=−.09165432488814851/R2−.0916543248881605 (direct3^12),Rphi.63118416676578,RJ−.15422032613440972,Rfull−.20070418698672654. R2≤0; Rphi>0; H−L12=1.17613854148181>0. Float64 only. |
| BG2 | w1 exhaustive local moves | NUMERIC + confirmation | 288 edits82 valid; best R2 edit[3,7]=5 → −.01231490227476506,Rphi.658238108061,RJ−.053207557049,Rfull−.096185111771,D149,Ea3.931516899692,target2.315123286149; w4 confirms−.012314902274765505; negative witness02_verify_negative_R2 matches−.09165432488815961; other moves in01_exhaustive_edits; docs present. |
| BG3 | w2 negative witness/local | CONFIRMED | swap6↔11 negative; direct enumeration3^12 matches; best Rphi swap search .5957880380859777 at R2.08227631644,D171; D171 baseline R2.0132830642853; 288 edits no beat negative; docs present. |
| BG4 | w4 independent | NUMERIC | random3000 perms+2500 swap hillclimb best R2 −.025739337031672527 at perm[0,1,3,4,9,11,6,7,8,5,10,2],Rphi.6134937233564277,RJ−.09247457572033069,D171, dense revalidation; negative edit matches w1; best Rphi perm .592597002804>target; shear all343 bestR2.019390791170; docs present. |
| BG5 | w3 structure | NUMERIC/fallback docs | D171 base/pure shear EC/Elog/Ephi saved; single/double/rankMI/hist JSON; order sensitivity; docs present. |
| BG6 | w5 audit | SEMI-AUDIT pass:true | Independently rebuilt D171/rank4/hitting2400, recomputed EC/R2−.09165432488815961,Rphi.6311841667604474,RJ−.15422032613443948,Rfull−.20070418698672654; Rphi positive,H−L12 positive; CONFIRMED numerical counterexample R2 positivity; other candidates semi-audited from outputs. |
| BG7 | Open | OPEN | Numerical R2<0 at n12 confirmed; no Rphi≤0; Rphi target .573899 not reached (best .592597 w4); no exact/high-precision/rational cert; coverage other K9 mutations/all343 incomplete; float64 only; no all-n proof; no finite-only Θ; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line outcome
**NUMERICAL COUNTEREXAMPLE R2<0 at n12 CONFIRMED** by w2,w1,lead,w5: K=D171 record swap cols6↔11, rank4/hitting2400 bad0,D171,R2=−.09165432488816,Rphi=.631184166766,RJ−.154220326134,Rfull−.200704186987. Other negative points w1 edit[3,7]=5 R2−.012314902275; w4 perm R2−.025739337032. Rphi remains positive; no Rphi≤0; no exact cert; float64 only; no all-n proof;no finite-only Θ; corridor unchanged.
