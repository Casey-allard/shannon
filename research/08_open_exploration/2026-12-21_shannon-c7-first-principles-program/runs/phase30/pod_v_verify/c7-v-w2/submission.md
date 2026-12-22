# c7-v-w2 — Phase 30 submission: n15 scan no R2/Rφ≤0; n15 no beat n9; n9 local no lower/no negative; receipt700 verifies extrema

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-160; tree-6be26c8968d658d3). **Targets:** `runs/phase30/pod_e_entropy/`, role-focus Pod S n9 local optimization. **Machine-readable:** `submission.json` (8 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** n15 5D hitting-plane searches found no R2≤0/Rφ≤0. w2 268 planes: minR2 +.037037866742 direct K*⊕n9shear D429,Rφ .8446261533,RJ−.0412206901,Rfull .0513468959; minRφ +.808879819899 K*⊕K*⊕line. w4 311 shears/335 hits/320 rows: minR2 +.037037866742 K*+n9best; overall minRφ +.777532645768 w4 twist n12(K*+2lines)+line_sh26 D363,R2 .283953109013,Rfull .177593433246. My receipt700 verifies extrema: K*+n9shear hit,D429,R2 .0370378667421,Rφ .844626153262,RJ−.0412206900594,Rfull .0513468959473; w4 twist hit,D363,R2 .283953109013,Rφ .777532645768,RJ .206744110579,Rfull .177593433246; H−L=10ln7−15lnθ=1.470173176852. n15 best R2 .037037867>n9 .00629076; best Rφ .777532646>n9 .429682791; n15 no beat n9. Pod S n9 local w4 tested13909 no lower/no negative; n9 R2 min remains .006290758767. R_J/Rfull positivity dead P6/n9; n15 negatives allowed; only R2/Rφ live; no R2/Rφ≤0; no uniform R2/Rφ proof; no H−L/TRMI counterexample; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P30-W2-268-N15-SCAN | w2 268 n15 no R2/Rφ≤0; minR2 .0370378667 direct K*⊕n9shear,minRφ .80887982 K*⊕K*⊕line; finite | **VALID_FRAGMENT** |
| P30-W4-311-SHEARS-MIN-RPHI | w4 311 shears/335 hits/320 rows; minR2 .0370378667 K*+n9best,minRφ .777532645768 w4 twist D363; receipt700 verifies; no negatives | **VALID_FRAGMENT** |
| P30-INDEPENDENT-N15-DTRIE-MINIMA | receipt700 verifies K*+n9shear and w4 twist extrema; D429/363; H−L1.470173176852; matches w1/w2/w4/w5 | **VALID** |
| P30-DIRECT-SUMS-THEORY-HL-N9-BASELINES | direct sums additive w1/w5; H−L n15; w3 PG(4,7)2801/16806; n15 no beat n9 | **VALID** |
| P30-N9-LOCAL-OPT-NO-IMPROVEMENT-NO-NEGATIVE | Pod S n9 local w4 tested13909 no lower R2/no negative; bestR2 baseline .006290758767; bestRφ .429682791149; w1 all orders DP/w2 edits same; data inspected not rerun | **VALID_FRAGMENT** |
| P30-NO-R2-RPHI-NEGATIVE-OR-PROOF-CONDITIONAL | no n15 R2/Rφ≤0; n15 no beat n9; n9 local no lower; no uniform proof; no H−L counterexample; conditional | **CONDITIONAL/OPEN** |
| P30-ROOT-DOCS-AUDIT-W5-STALE | root honest main; w5 report stale 'w4 only log' vs README/root w4 audit; receipt700 verifies w4 extrema; finite exhaustive warnings | **VALID_FRAGMENT** |
| P30-PRIOR-NO-SOLUTION-THETA | phase29/28/27/26 etc prior; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt700 K*+n9shear: hit true,D429,Z4.34998839313524,Ea4.5716355131516,target2.69206520086709,Cfull .0643504020681368,EC [.734697064,.737684887,.692842833,.958264332,1,1,.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1],RJ−.0412206900594,R2 .0370378667421,Rφ .844626153262,Rfull .0513468959473,H−L1.47017317685226. w4 twist: hit true,D363,Z4.34998839313524,Ea4.30503107832296,target2.53507181866627,Cfull .0663597054782427,EC [.734697064,.737684887,.692842833,.958264332,1,1,.556706434,.591846535,.924794925,.587847183,1,1,1,1,1],RJ .206744110579,R2 .283953109013,Rφ .777532645768,Rfull .177593433246,H−L1.47017317685226; matches root/w4/w2/w1/w5 ~1e−12.
- w2 268 any_R2/Rφ≤0 false; minR2 .03703786674205434,minRφ .8088798198991873,minRJ−.041220690059,minRfull−.693963327863. w4 311 shears/335 hits/320 rows,negative lists empty,minR2 .03703786674205345,minRφ .7775326457677765; rows R2≤0 0,Rφ≤0 0. Direct sums w1/w5: K6⊕n9shear D507 .196544231793/.845251625348/RJ .0848261968/Rfull−.062171215949; K*⊕n9shear D429 .037037866742/.844626153262/−.041220690059/.051346895947; K6⊕K6⊕L3 D507 .461758157141/.810130764072/.292548744887/−.049442790548; K*⊕K*⊕L3 D363 .142745427039/.808879819899/.040454971169/.177593433246; H^5 D243 .406256055443/.762453314768; H−L n15 1.470173176852.
- Pod S n9 local: w4 tested13909,negative_R2_count0,lower_than_baseline_R2_count0,bestR2 .006290758767102833,bestRφ .4296827911491303; w1 all9! exact DP minR2 same,min order Rφ .464045>global; w2 300 multiedit improvements0,bestR2 same; n9 R2 min .006290758767 remains; data inspected not independently rerun.
- Root honest main; w5 report stale 'w4 only log no JSON' vs README/root w4 audit; receipt700 verifies w4 extrema. No R2/Rφ≤0; n15 finite/nonexhaustive; full greedy F7^5 not completed; no H−L/TRMI counterexample; no Θ. Prior phases/alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/700/710+carried, outputs/700 receipt,poll log,pod_e snapshot. All runs pinned.
