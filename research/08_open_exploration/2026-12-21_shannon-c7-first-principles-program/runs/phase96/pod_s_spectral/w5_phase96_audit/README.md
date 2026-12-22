# w5_phase96_audit — Phase 96 multi-column U F2 search audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-349** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase96/pod_s_spectral/w5_phase96_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Baselines recorded incl refreshed additive products; no Phase96 worker outputs at audit time.

## Baselines (latest Phase94/95)
- n24≈1.0993884731214152; **n33 NEW Phase95 record Rφ=1.5042213188829896,D1,158,705,r11**; n36≈1.6343827662191052; n39≈1.7670465138281481; n42≈1.8937956203362383; n45≈2.046286283289888; n48 old≈2.186011801045; n51 old≈2.312760907553; **n30 Phase94 new Rφ=1.365633219567450054,D355543,r10**; n54 candidate2.4511191290511087.

## Independent refresh check — new n30 also lowers n48 and n69 (and n51)
New n30 = F2 coset-mixed n21+n9 with Rφ=1.365633219567450054 (vs old additive n21+n9 1.3658630973848302, Δ=.00022987781738). Replacing an n21+n9 pair by new n30 in other products gives additive candidate records:
- **n51 candidate = n30new ⊕ n21:** Rφ≈2.31253102973557 (old2.312760907553; improves ~.000229877817); rank17,D=355543×7721=2,745,147,503. Explicitly propagated in Phase94 text.
- **n48 candidate = n30new ⊕ n18:** Rφ≈2.18578192322748 (old2.186011801045; improves ~.000229877817); rank16,D=355543×2069=735,618,467; R2≈1.2778724553339766 (higher than old n48 1.2673439; secondary tradeoff), RJ≈.8780426082106776,Rfull≈−1.0569329616238972,Ea≈16.89823351797483,target≈9.950737822164013,Cfull≈.00012441289655768355. **Phase94 propagation said other records unchanged — likely overlooked; flag candidate pending full witness validation.**
- **n69 candidate = n30new ⊕ n21 ⊕ n18:** Rφ≈3.13267973339562 (old3.132909611212979; improves ~.000229877817); rank23,D=355543×7721×2069. Same-substitution overlooked candidate.
These are additive products of valid F2/blockdiag factors; hitting direct-sum theorem factors bad0; full D/MITM/EC witnesses still need confirmation. Do not record until validated.

## Targets / pending
Audit w1/w2/w3/w4 multi-column U F2 search beyond single-column for n24,n33,n36,n39,n42,n45,n48,n51; formula/coset spectra, rank,D,hitting, full stats/EC/Decimal; flag strict lower vs current/refreshed records vs rounding/ties/secondary R2/RJ; no D slicing. No Phase96 worker outputs present. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT — w2 formula-only lower candidates pending full validation
- **w2 real JSON formula-only lower candidates (single-column U, NOT multi-column; general_best=singlecol):**
  - **n36:** Rφ=1.6340958666409497 vs current1.6343827662191052, Δ−.0002868995781555; U7×15 only row2 col8=3,row5 col8=6; candidate rank12.
  - **n39:** Rφ=1.766750718930112 vs current1.7670465138281481, Δ−.0002957948980362; U only row2 col16=3,row5 col16=6; candidate rank13.
  - **n42:** Rφ=1.8934998254351576 vs current1.8937956203362383, Δ−.00029579490108067; U only row2 col10=3,row5 col10=6; candidate rank14.
  - **FORMULA ONLY; full D/stats/EC/Decimal validation pending w2; triangular hitting note; do NOT record yet.**
- **Refreshed additive baselines n48≈2.18578192322748,n51≈2.31253102973557,n69≈3.13267973339562** are current-ref candidates pending witness validation; n48/n69 may have been overlooked in Phase94 propagation. n48 secondary R2/RJ/Rfull tradeoff higher.
- **w1 states maybe n33 multi-col; w3/w4 scripts pending.** Semi-audit; no finite-only Θ claim.

## Current SEMI-AUDIT — w3 formula candidates pending validation; w4 n33 no lower
- **w3 real `01_rank1_search.json` formula candidates pending full validation (NOT records yet):**
  - **n24:** Rφ=1.0992368116137643 vs current1.0993884731217713, gain .000151661508.
  - **n45:** Rφ=2.0459904883886715 vs current2.0462862832898905, gain .0002957949012.
  - **n48:** Rφ=2.185716006143754 vs old2.1860118010448586 gain .0002957949011; also below refreshed n30new+n18 candidate2.18578192322748 by .000065917.
  - **Formula only; full validation w3 requested now; do NOT record yet.**
- **w4 n33 multi-col:** 3000 random+6000 SA no lower; current n33 1.5042213188829896 holds; full validate.
- w2 n36/n39/n42 formula only pending full validation; w1 SA bug fixed maybe running.
- Refreshed n48/n51/n69 candidates pending witness validation. Semi-audit; no finite-only Θ claim.

## w2 FULL VALIDATIONS — CONFIRMED STRICT LOWER n36/n39/n42 (new records)
- **n36:** rank12,**D4,262,875,Z34.06994524180484**,**Rφ=1.6340958666409497** vs current1.6343827662191052, **Δ−.00028689957815528**; R2=1.04175460757886,RJ=.7346399736576712,Rfull=−.8575533580852017,Ea12.975374019304637,target7.6407125557401265,Cfull.0011326908456718995,EC len36; D coset groups y0=151,±206 each; sizes7721,7517,7517; hitting triangular theorem K21/K15 full bad0.
- **n39:** rank13,**D15,665,893,Z45.71608749047431**,**Rφ=1.7667507189301117** vs current1.7670465138281481, **Δ−.000295794898036433**; R2=1.13813492690874,RJ=.798552136271622,Rfull=−.9499149020741324,Ea14.11437329001483,target8.311426634251184,Cfull.0006352374244530851,EC len39; groups y0=555,±757 each; hitting K21/K18 full bad0.
- **n42:** rank14,**D58,460,833,Z61.343234942222864**,**Rφ=1.8934998254351576** vs current1.8937956203362383, **Δ−.000295794901080733**; R2=1.2207055776007465,RJ=.8431707774919972,Rfull=−1.0553020214802276,Ea15.249780372671426,target8.980025407544613,Cfull.00036168988445651416,EC len42; groups y0=2069,±2826 each; hitting K21/K21 full bad0.
- **Confirmed via exact coset-breakdown D/Decimal80/triangular theorem; coset direct checks spec vs direct diff≤2.26e−12; full exact breakdown.** These are **CONFIRMED NEW RECORDS** n36/n39/n42.
- **w3 n24/n45/n48 STILL formula-only pending full validation; w1 SA logs pending; w4 n33 no lower current holds.** Refreshed n48/n51/n69 candidates pending witness. Semi-audit; no Rφ≤0; no finite-only Θ claim.

## w1 FROZEN docs SAVED — multi-column U search no lower n33
README/submission/submission.json/scripts/outputs/logs saved. **Rank1/dense-functional search12,121 evals** (21 unit seeds+100 random dense a+8 SA×1500): best a=e10,v=[0,0,0,2],avg=.5573235087191744 vs single .7191935 (rounding, no genuine improvement); **no rank1 lower.** **General multi-column U SA/ILS 3 workers main/b/c each36,080 evals ×80 chains×450 =108,240 total, all completed~20.8s; NO IMPROVED history; archive top20 baseline each; best remains Phase95 single col j10=[0,0,0,2],avg=.5573235087191935,Rφ=1.5042213188829896. No lower multi-column candidate.** Coordinate descent script failed pre-eval (missing math import; fixed not rerun before wrap); no coordinate-descent result; greedy/structured incomplete. Lower bound R21base+R12min=1.5024341952047324, **room=.001787123678257; no global no-lower.** No new n33 record/propagation; Phase95 record1.5042213188829896 unchanged. Semi-audit; no Rφ≤0; no finite-only Θ claim.

## LATE UPDATE — w3 validation INVALID; w2 additive propagation candidates
- **CRITICAL FLAG: w3 `outputs/02_validation.json` INVALID/internally inconsistent:** n24 Rφ=1.148553 vs decimal_Rφ=.496709 vs current_Rφ=.496860 (should1.099237); n45 Rφ=2.142175 vs decimal1.443463 vs current1.443759 (should2.045990); direct_D_check_diff=.12539. Only n48 decimal2.185716006143668 vs current_old2.185781923 matches. **w3 validation INVALID/unconfirmed; do NOT record n24/n45/n48 formula candidates as validated.**
- **w2 propagation `03_propagation.json` additive DP new candidate records from validated new n42/n39 factors (pending independent witness audit but additive theorem):** **n45=2.0459904883888079 [42,3], n48=2.1857160061468227 [39,9], n51=2.3124651126518686 [42,9]** (also n54,n57,n60,etc 89 lengths). n51 candidate beats previously refreshed n30new+n21 candidate2.31253102973557 by~.000065917 and old2.312760907553 by~.000295795.
- **w1 no lower n33 120,361 evals (12,121 rank1+108,240 multi-col SA/ILS); w4 no lower n33 current holds.**
- **Confirmed records remain only w2 n36/n39/n42.** Semi-audit; no Rφ≤0; no finite-only Θ claim.

## LATE UPDATE — w3 validation INVALID; w2 additive propagation candidates
- **CRITICAL FLAG: w3 `outputs/02_validation.json` INVALID/internally inconsistent:** n24 Rφ=1.148553 vs decimal_Rφ=.496709 vs current_Rφ=.496860 (should1.099237); n45 Rφ=2.142175 vs decimal1.443463 vs current1.443759 (should2.045990); direct_D_check_diff=.12539. Only n48 decimal2.185716006143668 vs current_old2.185781923 matches. **w3 validation INVALID/unconfirmed; do NOT record n24/n45/n48 formula candidates as validated.**
- **w2 propagation `03_propagation.json` additive DP new candidate records from validated new n42/n39 factors (pending independent witness audit but additive theorem):** **n45=2.0459904883888079 [42,3], n48=2.1857160061468227 [39,9], n51=2.3124651126518686 [42,9]** (also n54,n57,n60,etc 89 lengths). n51 candidate beats previously refreshed n30new+n21 candidate2.31253102973557 by~.000065917 and old2.312760907553 by~.000295795.
- **w1 no lower n33 120,361 evals; w4 no lower n33 current holds.**
- **Confirmed records remain only w2 n36/n39/n42.** Semi-audit; no Rφ≤0; no finite-only Θ claim.
