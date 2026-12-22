# c7-v-w2 — Phase 47 submission: best Rφ .587187059249 (D171 local opt) still above n9 .429682791149; NO Rφ≤0/no below n9/no Rφ counterexample; R2 negatives extended; Rφ positive; no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-211). **Machine-readable:** `submission.json` (10 entries; 6 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** No Rφ≤0 and no Rφ below n9 `.429682791149`; no counterexample to Rφ positivity; best Rφ `.587187059249` above n9 1.367× and above prior n12 `.573899`. R2 positivity already refuted; R2 negatives extended; Rφ remains positive everywhere; true H−L positive; Rφ sole live positive relaxation, positivity not proved uniformly.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P47-WITNESSES-A-B-VERIFIED | A rank4,D171,R2−.091654324888,Rφ+.631184166760,RJ−.154220326134,Rfull−.200704186987;B rank4,D149,R2−.012314902275,Rφ+.658238108061,RJ−.053207557049,Rfull−.096185111771;H−L1.176>0;w4 φ-grid offset~3e−9 | **VALID** |
| P47-BEST-RPHI-587187059249-D171-LOCAL-OPTIMUM-ABOVE-N9 | best Rφ .587187059249 (w1/w2/w5;w4 φ-grid low1.5e−9) at D171 local opt K rows;R2 .096356606308,RJ .006419260028,Rfull−.200704186987;above n9 1.367×/prior n12 .573899;no Rφ≤0/no below n9;local only | **VALID_FRAGMENT** |
| P47-SWAPS-EDITS-RPHI-NO-BELOW-R2-NEGATIVES-EXTENDED | swaps A .595788/B .608158; B bestswapR2 −.080707 at5,10; edits A82 feasible/no improve,B81/bestRφ .626008880362 D151/bestR2 −.019005533 D149 third negative; no Rφ≤0/no below n9 | **VALID_FRAGMENT** |
| P47-SEARCH-COVERAGE-SA-HILL-LOCAL-ONLY | w1 9.42s/w2 386+198 orders14.6s/w4 SA/hill local; no multi-entry/shears/full global; no Rφ≤0/below n9/no global proof | **VALID_FRAGMENT** |
| P47-W3-PHI-THEORY-NO-POSITIVITY-PROOF | φ=min entropy≤7 outcomes;φ≥−lnC,0≤φ≤ln7;not globally concave/convex;Rφ≥R2≥RJ;negative-R2 witnesses Rφ positive;no uniform positivity/lower proof/no obstruction | **VALID_FRAGMENT** |
| P47-W5-PASS5-REPORT-INDEPENDENT-WITNESSES-SEARCH-RPHI | w5 PASS5 report exists21:28:44 independent witnesses/swaps/edits/overall best .5871870592492598;no Rφ≤0/below n9; root falsely says MISSING/no output; README/submission pending | **VALID_FRAGMENT** |
| P47-NO-RPHI-LE0-NO-BELOW-N9-NO-THETA-COUNTEREXAMPLE-CONDITIONAL | no Rφ≤0/no below n9/no Rφ counterexample;Rφ positive everywhere tested;R2 negatives don't bound Rφ;Rφ positivity unproved/local finite;no Θ counterexample/no complete Θ proof/no all-n;conditional only | **CONDITIONAL** |
| P47-ROOT-DOCS-AUDIT | root honest Rφ results/no Rφ≤0/no below n9; residual false w5 MISSING/no output (report exists PASS5); w5 docs pending; w4 φ-grid low1e−8; no Θ | **VALID_FRAGMENT** |
| P47-PRIOR-NO-SOLUTION-THETA | phase46 R2 positivity refuted/positive sub-n9 R2 .001893861;phase45 witness .040429<2a/order .01939/Rφ.59701;phase44 semigroup/products valid;phase43 zero P5;phase42 w4 below-n9 Rφ refuted bug;phase41 P6 zero LP;phase40 G local far above;phase39 general G positive;phase38 M3 partial;phase37 pairs;phase36 n21 direct no drop;phase35 Grassmann/Pod S tautology;phase34 n18;phase33 barG/G3;phase32 valid barG R2>0 n9/all13;etc;no Θ | **PRIOR_ART** |

## 2. Exact receipts
- A: K [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] rank4,hitting2400 bad0,D171,Ea4.128111492897207,target2.430890490582187,Cfull.107508399068634,R2−.091654324888160,Rφ+.631184166760444,RJ−.154220326134438,Rfull−.200704186986727.
- B: K [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]] rank4,hitting2400 bad0,D149,Ea3.931516899691751,target2.315123286148564,Cfull.108724494008195,R2−.012314902274765,Rφ+.658238108060677,RJ−.053207557049,Rfull−.096185111771239.
- Best Rφ: w1 .5871870592492541,w2 .5871870592492545,w5 .5871870592492598,w4 φ-grid .5871870577846 low1.5e−9; K [[4,5,5,0,4,1,0,3,2,4,0,1],[5,3,5,4,1,6,0,3,5,2,0,5],[0,0,0,0,3,0,0,2,0,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],R2 .096356606308,RJ .006419260028,Rfull−.200704186987,H−L1.176138541482,D171; w2 A order[0,1,3,2,8,5,6,7,4,9,10,11] same.
- Swaps/edits: A swap bestRφ .595788038085 at4,8 order[0,1,2,3,8,5,6,7,4,9,10,11],R2 .082276316423; B swap bestRφ .608158046014 at4,6 order[0,1,2,3,6,5,4,7,8,9,10,11],R2 .082925689466; B swap(5,10) R2−.080707198637,Rφ+.654710855201; edits A: rankfail0,hitfail206,feasible82,no Rφ improve,best .631184166760; edits B: rankfail0,hitfail207,feasible81,bestRφ .626008880362 row1col10 0→6 D151,R2 .000929010348; bestR2 −.0190055331404473 row1col10 0→3 D149,Rφ+.648368687778.
- w1 total9.42s; w2 386 unique subspaces+198 orders14.6s; w4 hill2iters,SA A .602677921/B .6065248586; w5 PASS5 report exists21:28:44 but root says MISSING/no output—fix; w4 φ-grid values low~1e−8 (A base .631184163588 vs .631184166760;B .658238102603 vs .658238108061; best .5871870577846 vs .5871870592493; etc); prefer w1/w2/w5 analytic.
- φ(C)=min entropy≤7 outcomes; φ≥−lnC,0≤φ≤ln7; not globally concave/convex; Rφ≥R2≥RJ; R2 negatives do not bound Rφ; no Rφ≤0/no below n9/no Rφ counterexample/no Θ proof/no Θ counterexample; Rφ positivity unproved; true H−L positive; Rφ sole live positive relaxation; conditional only; no unconditional Θ; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, make_submission_p47.py+carried, phase47_poll.log,pod_e_snapshot_final.json. All runs pinned.


## Lead-reported newer results (post-snapshot)
Lead reports newer Phase47 w5 results after this snapshot: NEW n12 Rphi best `.5692533082091198` at D141, positive and still ABOVE n9 `.429682791149` (below prior `.573899143626`); NEW negative R2 `−.098152577` at D149. Not independently re-audited in this snapshot; no Rphi≤0, no Rphi below n9, no Θ counterexample; R2 negativity already refuted; Rphi remains positive/sole live positive relaxation; no complete Θ proof/no all-n.
