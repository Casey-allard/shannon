# w5_phase89_audit — Phase 89 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-328** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. NEW n9 Kopt independently verified; additive products expected; no Phase89 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase89_baselines.json`, `outputs/phase89_n9Kopt_verification.json`, `outputs/phase89_additive_expected.json`, `outputs/verify_phase89_audit.json` (valid JSON).

## Verified n9
Kopt D47,rank3,piv[0,2,4],hitting342 bad0,Z2.4159773526158603,Rφ.4189652872167102,R2.1427565657923504,RJ.08720945371309496,Rfull−.12452324283567884,Ea3.0431395869292017,target1.791991106855651,Cfull.18872433680952672. Source discrepancy: w1 identity_K variant gives .4246734, not Kopt.

## Expected products
n48 Rφ≈2.186011801044881,D750813203,rank16;n51≈2.312760907552989,D2801850527,rank17;n54≈2.4528839006258956,D9120917673,rank18.

## Pending
No Phase89 w1/w2/w3/w4 outputs present. Pass false; no finite-only Θ claim.

## FINAL SEMI-AUDIT current
n9 Kopt verified D47 hit342 bad0 .4189652872167102; source discrepancy resolved (order-optimized K reps equivalent; bad .4246734 was nonordered identity). n48 new record Rφ2.1860118010494647,D750813203,rank16,Z110.44903202719118,improves old by.00463122363238;direct small products diff~1e−12;equiv n39⊕n9=n30new⊕n18 same. n51 Rφ2.312760907553569,D2801850527,rank17 improves prior DP min2.3218677222700927 by.0091068147165 NEW. n54 Rφ2.45288390062648,D9120917673,rank18 matches prior DP min2.4528839006258547 within~6e−13 rounding NOT new. w2/w4 saved;w1/w3 pending; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w1 coordinate classes; w3 metrics
w1: n9 A/B distinct coordinate-equivalence classes same D47/stats, C transforms toB/.4246734 worse; use Kopt A .4189652872167102; earlier discrepancy resolved as C. w3 real: n51 Rφ2.3127609075529483,D2801850527,rank17,Z148.20386635660435,gap.962846367,Iq50.543020,ratio21.853975,margin2.191474 improves prior DP min2.3218677222700927 by.0091068147165 NEW; n54 Rφ2.452883900625854,D9120917673,rank18,Z198.86444996311855,gap.911660519,Iq53.560247,ratio21.835623,margin2.328322 ties prior DP min2.4528839006258547 within~7e−16 NOT new. n48 new record verified w2/w4. w2/w4 docs saved;w1/w3 docs pending/being saved; semi-audit; no finite-only Θ claim.

## w1 docs SAVED — labeling caveat
PHASE88 top-level identity metrics .4246734 describe C=K_rref (coordinate-equiv B by cols1,2 swap), while w1 order_optimized_K B gives .418965; A and B distinct coordinate classes (all9! perms B→A false) with identical advertised metrics/EC; field/labeling caveat noted; headline A valid; factors rounding agree; full rows/EC in w1 01_factor_audit. w1/w2/w4 docs saved; w3 docs pending. No Rφ≤0; semi-audit; no finite-only Θ claim.
