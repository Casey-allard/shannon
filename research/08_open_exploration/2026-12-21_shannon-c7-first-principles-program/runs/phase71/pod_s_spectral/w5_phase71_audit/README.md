# w5_phase71_audit — Phase 71 n18 D2069 deep candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-273** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase71/pod_s_spectral/w5_phase71_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n18 D2069 baseline recorded; no Phase71 worker outputs at audit time.

## CURRENT n18 D2069 baseline (w5 independently MITM verified Phase70)
K18 RREF rows [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]:
- **rank6, pivots[0,1,2,3,5,9], nonzero117648, hitting bad0, D2069, Z5.83694656835274.**
- **Rφ=.8201487036600312 (target .6600299),R2=.5210083565049715 (target R2 .5049737),RJ=.3715502260713084,Rfull=−.3661345472349442**, Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028. Matches targets ~1e−13.

Targets: genuine n18 Rφ<.8201487036600299 or ≤0; distinguish rounding noise; n9 .429682791149129 remains lower.

## Pending
No Phase71 w1/w2/w4 deep anneal/evolution/order/edit candidate outputs (rank6/hitting117648 bad0,D,stats/EC/order) or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT current (w2/w3 present; w1 partial/w4 pending)
- **w2 final 01_deep:** baseline n18 D2069 rank6,hitting bad0; sign flip invariant. Order1922 unique evals (153 swaps+300 random+1500 anneal,47.5s): bestRφ identity .8201487036631887 — **above baseline .8201487036600299 by3.16e−12 rounding, not lower**; bestR2 .21300250132395782 perm[0,3,2,1,10,5,6,7,17,13,8,12,15,4,9,14,16,11],Rφ .908883715481986. Single free edits432 tried432 rankok205 hitting,26.3s,best[0,8,3] tie baseline; two-entry58 rank58 hit12,bestRφ .8362582942142067 D2027,R2 .5438857076 worse; row replacements30 hit1 best1.0458346 worse; total76.9s. No lower/no Rφ≤0.
- **w3 complete structure:** D2069 structure,EC/Elog/Ephi/gap/h,b* margin N .767503866191,Iq ratio21.754152540646,sign orbit131072/stab2,free12 cols72 degrees; local60 mutations:28 valid,2 symmetry equal,26 worseRφ,none lower,best distinct .826276095287 at[4,11]0→2,D2069,R2 .530369066774;min local R2 .480268427 atRφ .914493117 tradeoff. No Rφ≤0/all-n proof.
- **w1 partial:** main complete=false proposals501,valid214,unique213,70.61s,best .8201487036600725 >baseline by4.26e−14 rounding,not lower;3 processes running; no lower yet. **w4 pending** at wrap.
- No genuine Rφ<.8201487036600299/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL w4 completed + w1 partial/validation
- **w4 completed:** attempts900,tested506,valid hitting506,unique488,wall165.41s; best Rφ=.8201487036600299 same baseline delta0,below false,Rφ≤0 false; order polish best same baseline identity; bestR2=.25564422695188815 at D1689,Rφ=.96471442501882 not lower.
- **w1 partial final:** only 01_n18_state_main.json (duplicate 01_n18_state.json same; b/c raced same path),complete=false proposals650,valid277,unique276,91.58s,best raw .8201487036600725 >baseline by4.26e−14 rounding; validation 03_validate_best_n18.json Rφ=.8201487036600317 baseline rounding,rank6,hitting117648 bad0,D2069; no lower.
- **No genuine Rφ<.8201487036600299/no Rφ≤0**; semi-audit; no finite-only Θ claim.

## w1 frozen partial final details
Main D2069-seeded n18 SA/repair reached chain3/24:650 proposals,277 valid,276 unique,91.58s; best baseline .8201487036600299 (validated .8201487036600317,D2069,rank6,hitting117648 bad0,Z5.836946568352741,R2 .5210083565049737,RJ .3715502260713266,Rfull−.3661345472349438,Ea6.359843424194516,target3.7450739710074656,Cfull.03408358381113028); no lower/no Rφ≤0. **Local order all153 swaps: identity local optimum.** First launch accidentally ran3 identical main copies; stopped. b/c scripts seeded distinct but killed before chain0 checkpoint → no b/c state; only main state valid 01_n18_state_main.json (duplicate 01_n18_state.json same copy); b/c logs only INIT. No finite-only Θ claim.
