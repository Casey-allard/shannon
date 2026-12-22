# c7-v-w2 — Phase 44 submission: semigroup verified; n15/n18/n21 literal products; n12best nonliteral fixed order but coordinate-permuted product/explicit literal block same2a; no below-semigroup/no KKT proof/no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-202). **Machine-readable:** `submission.json` (9 entries; 5 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** Semigroup values verified exactly for known minima: a `.0219554322254205`, b `.0062907587671028`; 2a `.04391086445084`, a+b `.028246190992524`, 2b `.012581517534207`, 2a+b `.05020162321795`. Known n15/n18/n21 literal products at appropriate splits; n12best nonliteral only fixed contiguous6+6 but coordinate-permuted product under noncontiguous partition, explicit literal n12 block same2a. No state beats prediction, no genuinely non-product equal/lower counterexample, no R2/Rφ≤0; no KKT/block-forcing proof.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P44-SEMIGROUP-VALUES-KNOWN-MINIMA-VALID | a .021955432225/Rφ.327422050195/RJ.002677382/Rfull.048171111,D11; b .006290758767/Rφ.516431574789/RJ−.02082257/Rfull.003175785,D39; 2a/a+b/2b/2a+b matched n12/n15/n18/n21 residuals≤6e−15; n12 brief Rφ.573899 not product.654844 (flag) | **VALID** |
| P44-FLATTENING-FORMULA-DENSE-N6-VALID | rank_R=7^{rA+rB−rk}, MI=ln rank_R, product iff exponent0; sigma/product residual formula; dense n6 split3+3 rank49 σ.00291545 MIln49 resid.000407993 matches; all splits match | **VALID** |
| P44-N15-N18-N21-LITERAL-PRODUCTS-N11-N12-NONLITERAL-SPLITS | n15 contiguous6+9 product; n18 9+9 product; n21 A/B/C/D product at appropriate splits; other splits nonliteral due order (rank49/343/2401); w5 independent direct products rank1/MI0/resid0 | **VALID_FRAGMENT** |
| P44-N12BEST-NONLITERAL-CONTIGUOUS-BUT-PRODUCT-NONCONTIGUOUS-NO-GENUINE-VIOLATION | n12best contiguous6+6 rank2401/MILn2401/resid1.7e−7 nonliteral; coordinate-permuted product noncontiguous partition; explicit literal block n6a² same2a; no genuine non-product violation; README/ROSTER partition sets disagree JSON; K* .030747 vs additive2a label ambiguity | **VALID_FRAGMENT** |
| P44-W3-KKT-BLOCK-THEORY-NO-RIGIDITY | direct-sum product, one cut≠full product, tensor additivity, order-dependence; KKT nonlinear no decoupling; no rigidity/KKT forcing proof; n9best shear nonproduct lowest; nonproduct equal/lower not excluded | **VALID_FRAGMENT** |
| P44-W4-ABSENT-EMPTY-LOG | w4 only empty flattening_semigroup.log0 bytes; no README/submission/JSON/claims; honest gap not negative evidence | **VALID_FRAGMENT** |
| P44-NO-BELOW-SEMIGROUP-NO-NONPRODUCT-VIOLATION-NO-ALLN-CONDITIONAL | known semigroup verified; no below/no genuinely non-product equal/lower found; search limited known minimizers/w4 absent/no exhaustive nonproduct search; no KKT/rigidity/global/all-n proof; conditional only; no Θ | **CONDITIONAL** |
| P44-ROOT-DOCS-AUDIT | root honest main; stale w1-w4 docs missing text; w2 README/ROSTER partition sets disagree JSON; n12 label ambiguity; n12 nonliteral only fixed order; n12 brief Rφ flag; no KKT/no Θ | **VALID_FRAGMENT** |
| P44-PRIOR-NO-SOLUTION-THETA | phase43 zero P5 vertices/no n5 LP values; phase42 P4 w4 below-n9 Rφ refuted bug; phase41 P6 zero LP vertices; phase40 G local far above minima; phase39 general G positive; phase38 M3 partial; phase37 pair edges; phase36 n21 direct no drop; phase35 Grassmann/Pod S tautology; phase34 n18; phase33 barG/G3; phase32 valid barG R2>0 n9/all13; etc; no Θ | **PRIOR_ART** |

## 2. Exact receipts
- a=n6 R2-min rows [[1,0,5,6,4,2],[0,1,6,2,4,0]] D11: R2 .02195543222542029,Rφ.327422050195,RJ.002677381956,Rfull.048171111079,H−L.588069270741. b=n9best R2 .006290758767102833,Rφ.5164315747890063,RJ−.020822570099732,Rfull.003175784869,D39. Semigroup 2a .04391086445084058,a+b .0282461909925233,2b .0125815175342057,2a+b .050201623217944; residuals ≤6e−15.
- w1 evals: n12best & n12 block n6a² R2 .04391086445084058,Rφ .6548441003899672,RJ.005354763912,Rfull.096342222157,D121; n15best R2 .0282461909925233,Rφ.843853624983988,D429; n18best .0125815175342057,Rφ1.032863149578008,D1521; n21 A/B/C/D .050201623218/1.171275675179,D4719. w5 independent direct products match to <5e−13.
- Flattening: rank_R=7^{rA+rB−rk}; MI=(rA+rB−rk)ln7; dense n6 split3+3 rank49,49 nonzero σ~.002915451895,MI3.891820298,resid.000407993268; all n6 splits rank7/49 match. n15 product[6,9],n18[9,9],n21[9,12],[15,6].
- n12best contiguous6+6 rank2401,MI7.783640596,resid1.73394e−7; w2 noncontiguous product partition JSON block0={3,5,6,7,8,11},block1={0,1,2,4,9,10}; README/ROSTER list different sets {0,3,5,8,9,10}|{1,2,4,6,7,11}; fix docs. Explicit literal n12 block n6a² rank1,MI0,resid0 exact same2a metrics. w2/root "K* R2 .030747 not a⊕a" vs n12best additive2a metrics ambiguity; reconcile. n12 brief Rφ .573899143626 not product .654844100390 (different orbit).
- w3 theory no KKT decoupling/rigidity; w4 only empty log; w5 PASS3/3 docs present; root stale w1-w4 missing docs text; no below-semigroup/no genuinely nonproduct violation/no R2/Rφ≤0/counterexample; no all-n proof/no interval; R_J/Rfull dead; H−L positive/additive; only R2/Rφ live; conditional only; no unconditional Θ; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, make_submission_p44.py+carried, phase44_poll.log,pod_e_snapshot_final.json. All runs pinned.
