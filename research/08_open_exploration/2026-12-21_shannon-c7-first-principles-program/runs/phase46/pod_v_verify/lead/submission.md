# c7-pod-v — Phase 46 lead submission

**Answer: NO complete proof of Theta(C7) and NO Theta/H−L/asymptotic counterexample; corridor unchanged `3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954`.** **MAJOR GENUINE FINITE-n12 R2≤0 COUNTEREXAMPLES; R2 positivity refuted. Rphi remains positive; H−L positive; NOT a Theta/H−L counterexample.**

Ledger **35 entries, 0 solution claims** = 6 lead-curated + w2 10 + w3 6 + w4 6 + w5 7 (w1 final audits in P46-W1-REPRO); classes VALID_FRAGMENT=16, OPEN=3, REFUTED=9, PROVED_FRAGMENT=1, CONDITIONAL=1, PRIOR_ART=2, OTHER=2, OVERCLAIM=1. All five Pod V submissions present/integrated. Evidence: ../README.md, ../PHASE46_VERIFICATION.md, ../POD_REPORT.md/json, ../CLAIM_LEDGER.md/json, own receipts outputs/n12_d171_swap6_11_p46_reaudit.json, outputs/n12_d171_edit4_7_p46_reaudit.json, outputs/n12_d171_swap5_11_p46_reaudit.json.

## 1. Genuine R2≤0 counterexamples at n12 (R2 positivity refuted)

### Witness A — D171 swap columns6↔11; R2 −.09165432488815961
K = `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`, order `[0,1,2,3,4,5,11,7,8,9,10,6]`.
- Own independent brute audit: rank_F7=4; all2400 nonzero coefficients hit bad0; D171 (permutation-invariant), weight hist `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`; Z `3.241831803464918`; E[a] `4.128111492897207`; target `2.4308904905821866`; Cfull `.10750839906863437`; Eneg `2.339236165694027`; Ephi `3.062074657342631`; EC `[.6101086594012309,.7361833503450355,.5564825088015991,.8770687792153737,.8582328309714785,.8217535128653654,.8149842845996265,.814480015127643,1.0000000000000044×4]`.
- **R2 = −.09165432488815961, Rphi = +.6311841667604443, RJ = −.15422032613443637, Rfull = −.20070418698672698.**
- Matches Pod S w1 `−.09165432488816005/.631184166760447/−.15422032613443992`; Pod S w2 `.14851/.63118416676578`; Pod E w1/w4; Pod V w1/w2/w3/w4/w5 all ≤~1e−13.
- Mechanism: coordinate permutation preserves D multiset/weights/Ea/target/Cfull/Rfull but reorders prefixes; EC levels7,8 drop from1,1 to`.814984/.814480`; Eneg2.339236 < target2.430890 ⇒ R2 negative. Valid uniform K⊥ crystal; not invalid edit/roundoff/timeout.

### Witness B — D171 edit FOURTH (0-based row3) row col7 0→5; R2 −.012314902274764616, D149
K = `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`.
- Own brute: rank4, all2400 nonzero hit bad0, **D149**, hist `{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2}`; Z `3.241831803464918`, E[a] `3.9315168996917507`, target `2.315123286148564`, Cfull `.10872449400819507`, Eneg `2.3028083838737996`, Ephi `2.9733613942092405`, EC `[.6190995911175659,.755359142063279,.5685254426465128,.8966021624707002,.8077908702292053,.7459630712612405,.7250743093399139,1.0000000000000036×5]`.
- **R2 = −.012314902274764616, Rphi = +.6582381080606763, RJ = −.05320755704880842, Rfull = −.09618511177123912.** Matches Pod S w1/w4, Pod V w1/w3/w5, Pod E w1/w4/w5 ≤~e−14. Distinct from Phase45 edit col6=5 positive witness. Mechanism edit changes D/Ea/target (D171→D149); Eneg2.302808 < target2.315123.

**Implications:** universal finite-n **R2≥0/nonnegativity relaxation REFUTED at n12**; R2 cannot serve as positive lower bound to H−L/Theta; n9 positive R2 `.006290758767` is no longer lowest raw R2 nor a valid positive bound. **But Rphi remains positive** `.631184166760/.658238108060`, above n9 `.429682791149` and prior n12 Rphi best `.573899143626`; no Rphi≤0. R_J/Rfull negative already allowed. **True H−L12≈1.176138541482 positive unchanged; NOT a Theta/H−L/asymptotic counterexample; no Theta proof/bound.** Third reported negative from Pod S w1 K-hillclimb after two edits R2 `−.019005533140447284`,Rphi+.648368687778,Rfull−.104823465763,D149 (source w1 03_local_hillclimb; not needed for conclusion; two witnesses own-audited).

## 2. Genuine positive R2 below n9 and n18 2b — .001893861361025

K = D171 start with columns5↔11 (Pod E w4 swaps[50]): `[[4,5,0,5,2,0,1,3,4,4,0,1],[5,3,4,5,5,0,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,3,5,0,0,1,2,0]]`.
- Own brute: rank4, all2400 hit bad0, D171, same weights/Z/Ea/target/Cfull as D171; Eneg `2.4327843519432117`, Ephi `3.055779882512262`.
- **R2 +.0018938613610250954** (Pod E w4 reported `.0018938613610259836`), **Rphi +.6248893919300755** (w4 φ-grid `.6248893888850571` diff3e−9), RJ −.07660553628425726, Rfull −.20070418698672698.
- Positive R2 is **below n9 `.006290758767` and below n18 2b `.012581517534`**, and below n6 a `.021955432225`; found by Pod E w2 tabu 80 steps / Pod S/Pod E swap5↔11. Pod V w1 equivalent RREF K gives R2 `.0018938613610255395`,Rphi `.6248893919300795`. **But raw R2 negative witnesses are even lower and R2 positivity is dead; positive sub-n9 value alone does not restore R2 positivity.** Rphi `.624889` still > prior n12 Rphi best `.573899143626` and n9 `.429682791149`; no Rphi drop.

## 3. Other searches / Rphi — no Rphi≤0, no new Rphi record

- Pod S w1 all66 swaps from D171: best negative swap6↔11; best Rphi swap(4,6) K `[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,5,0,0,0,0,1,2,3]]`, Rphi `.5957880380849163`, R2 `.0822763164233`,D171. Single-entry edits288: rankfail0,hittingfail206,valid82; best R2 Witness B negative,D149; best Rphi baseline-equivalent `.638258822395` no improvement; 12 sign flips invariant maxdiff0; GL4 invariance. K-hillclimb after B then second edit row1col10→3 reported R2 `−.019005533140447284`,Rphi+.648368687778,Rfull−.104823465763,D149 (source w1 only).
- Pod S w2:66 swaps+132 swap-step evals; best R2 negative swap6↔11; edits288 rankok288,hitting82; best R2 `.091654...` negative on related swapped/edit D171; best Rphi swap4,6 `.5957880380859777`,R2 `.0822763164232687`,RJ−.0030733814497159,Rfull−.20070418698672654. Other K9 mutations×343 shears not scanned.
- Pod S w4 independent: baseline .013283; shears343 best R2 `.0193907911701`,bestRphi `.61679863125`; random3000 perms best R2 **−.025739337031672083** at perm `[0,1,3,4,9,11,6,7,8,5,10,2]`, K `[[4,5,5,2,4,0,1,3,4,1,0,0],[5,3,5,5,2,0,5,3,1,6,0,4],[0,0,0,0,2,0,1,2,3,0,0,0],[0,0,0,0,1,3,5,0,0,0,2,0]]`, rank4,bad0,D171; independent verify R2 `−.025739337031672527`,Rphi `.6134937233564`,RJ−.09247457572033,Rfull−.20070418698672698; less negative than−.091654. Single edits288 valid82 bestR2−.0123149022747655 (Witness B),bestRphi `.5925970028043377`,R2 `.16954816822085`,D171; wall22.98s.
- Pod E w1/w4 confirm all66 swaps/edits and negative R2; Pod E w2 tabu positive `.0018938613610268717`, tabu Rphi best K `[[1,0,4,1,0,1,0,0,3,3,2,4],[0,1,2,2,0,5,0,0,2,2,3,0],[0,0,0,0,1,0,0,0,3,2,0,2],[0,0,0,0,0,0,1,5,3,2,0,6]]` R2 `.09635660630769793`,Rphi `.587187059249255`,RJ `.006419260027657`,Rfull−.20070418698672698 verified Pod V w1. Pod E w4 hill Rphi `.5871870577846119` at R2 `.096356606308`, still >prior.
- **All Rphi candidates `.587187059249/.595788038085/.592597002804/.62488939193` POSITIVE and ABOVE prior n12 Rphi best `.573899143626` and n9 `.429682791149`; NO Rphi≤0/no new Rphi record/no below-n9 Rphi.** Prior n12 Rphi best `.573899143626` unchanged.
- Best negative R2 across tests remains `−.09165432488816` swap6↔11.

## 4. Artifacts/errors flagged

- **Pod E w2 summary BUG:** `summary.min_R2` positive `.00189386` and `any_R2_le_0:False` contradict its own `all_swaps.min_R2 −.09165432488816005` negative; summary omits negative swap, positivity flags stale/wrong. Raw all_swaps/E w1/PodS/lead/PTC/own establish negative R2. Its edits census reports85 feasible and best edit +.013078, inconsistent with independent82 feasible/206 hitting failures/negative Witness B; accepted82 and negative B.
- **Pod S w5 edits conclusion text “All positive; no negative” contradicts its own negative best_R2**—stale/template error; values negative; Pod S root final headline correctly confirms negative R2.
- Pod E w4 D171_search.json initially0 bytes/log valid later JSON present; roots E/S present final; Pod V w3/w5 early snapshots superseded.
- **Phase45 synthesis wording typo:** says `.0132830642853` below n18 2b `.012581517534`—FALSE; it is ABOVE by `+.000701546751`. Phase46 brief repeated; corrected. Phase45 positive .013283 start superseded as raw R2 by negative witnesses; positive subn9 .001893861 exists.

## 5. Status/carried

Pod V w1 final193 files manifest `cccfa86eb4672f4493c373bce20789764ea53b71fb3c7e8561c1e41f41ccb301`188 files; w2 10,w3 6,w4 6,w5 7; all JSON validated; all Pod V dirs complete. Pods E/S/V only,no A/L/T; no Pod V pycache; no npy from us. Earlier phases carried except **R2 positivity now refuted finite n12**. Rphi remains sole live positive relaxation unproved; H−L positive; n9 R2+ `.006290758767`/Rphi `.429682791149`; n12 raw R2 best now negative −.09165432488816 (lowest positive .001893861); n12 Rphi prior best .573899143626 unchanged; n18 2b .012581517534 beaten by positive subn9 but negative witnesses lower; n6a .021955432225;n15 .028246190993;n21 etc. No global/all-n/Θ proof; no R2/Rphi counterexample to H−L/Θ; **NO complete proof; corridor unchanged.**
