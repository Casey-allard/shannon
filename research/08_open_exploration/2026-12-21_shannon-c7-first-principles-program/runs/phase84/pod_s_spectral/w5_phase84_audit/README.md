# w5_phase84_audit — Phase 84 n18new D2069 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-313** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase84/pod_s_spectral/w5_phase84_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n18new D2069 baseline independently full-kernel verified; no Phase84 worker outputs at audit time.

## CURRENT n18new D2069 baseline — w5 independently verified
K rows = Phase79 w2 `01_lifts.json` factors.n18new.K_rows.
- **w5 full-kernel MITM split9/9 + full hitting:** **rank6; all117648 nonzero hitting bad0; D2069, Z5.83694656835274.**
- **Rφ=.8201487036600312 (lead .6600299), R2=.5210083565049715, RJ=.3715502260713084, Rfull=−.3661345472349442**, Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028. Matches lead ~1e−13. EC in verification JSON.

Conditional propagation: **n39=n21⊕n18 improves current1.7670465138314233 iff new R18<.8201487036600299**; no other current additive record uses n18 (n33 n12,n36 n15,n45 line,n48 n6). Targets: genuine n18 Rφ<.8201487036600299 or ≤0; distinguish rounding/gauge/order ties/secondary R2/RJ; **full-kernel MITM/direct D rebuild always**.

## Pending
No Phase84 w1/w2/w3/w4 candidate outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w1/w2/w4 partial; w3 output exists docs asked)
- **w1 partial states:** main622 proposals,rank_reject342,rank6=280,hit_reject0,hit_pass280,Drebuilds280,stats280,22.29s; b591 proposals,rank_reject304,rank6=287,hitpass287,Drebuilds287,stats287,22.27s; best baseline K,D2069 both; `02_order_all720` done; states finalizing/docs asked.
- **w2 partial log:** all720 perms for last6_12_17 tested720,10.9s; first6_0_5 tested720,10.5s; identity best Rφ baseline; secondary first6 bestR2=.5155842533348691 at [1,2,4,5,0,3,6..17] Rφ=.8751201914941849 tradeoff; bestRJ=.3653217026745912 at [2,4,1,0,3,5,6..17] Rφ=.8783696508008152; swaps unique1562 best baseline; save requested.
- **w4 partial:** order_evals900,wall24.30,best baseline identity .8201487036600725,D2069;partialtrue; structural later maybe running/save asked. **w3 output exists docs asked; not yet audited.**
- No genuine Rφ<.8201487036600299/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w2/w3 complete docs/JSON; w1/w4 gaps flagged
- **w2 complete real docs/JSON:** all720 last6 identity best Rφ=.8201487036631887,R2=.5210083565050319; all720 first6 identity best; search unique1806 evals (153 swaps+100 random full18+150 SA+blocks),26.5s; best Rφ identity; validated D2069,rank6,hit117648 bad0; **secondary bestR2=.23515981790812468, bestRJ=.13951903089899753 at swap4↔10 perm[0,1,2,3,10,5,6,7,8,9,4,11..17], Rφ=.8976420007754093>base tradeoff**; no lower/no≤0.
- **w3 complete real docs/JSON:** pivots[0,1,2,3,5,9],free12,degrees72,signstab2,orbit131072,MI all positive nonproduct; baseline D2069,Z5.836946568352741,Rφ .8201487036600299,R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429,gap.2991403471550562,per.045563816870,b* margin.767503866191205,Iq17.84164000543358,ratio21.754152540646263. RowGL4/sign2 ties; all153 swaps no lower/best ties; random30 min.93856 higher; scalings0/6; single col replace30 1 valid D2339,Rφ.95159,R2.626449 worse; double replace15 0/15; shears30 12 valid D2069–2261,best Rφ.878482428505 dst13/src16/c4 D2139,R2.583129 worse; min shears R2 .491740487279 at dst9/src13/c2 D2069,Rφ.909625>base,RJ.352226<base tradeoff.
- **w1 states output02 all720 present; docs missing** (root fallback-doc). **w4 order_evals2160,wall57.83,partialtrue,baseline best; structural still running/docs missing** (root fallback-doc/flag partial). No lower reported.
- **No genuine Rφ<.8201487036600299 and no Rφ≤0.** Semi-audit caveat; w1/w4 gaps flagged; no finite-only Θ claim.

## w1 frozen docs SAVED — final details
README/submission/scripts/outputs/logs saved. Seed n18 rank6 full hitting117648 bad0,D2069,Z5.836946568352741,safe Rφ=.8201487036600725 (given .8201487036600299),R2=.5210083565050341,RJ=.37155022607158417. Order checkpoint1140 distinct18-coordinate perms full evaluated (includes all720 perms of last6 coords): best Rφ baseline .8201487036600725,D2069; bestR2/RJ also baseline. Structural/gauge SA main chain17 step64 props1783,rank_reject968,rank6/hitpass815,Drebuilds815,62.13s; b props1723,rank_reject902,rank6/hitpass821,Drebuilds821,61.78s. **Totals proposals3506,rank_reject1870,rank6/hitpass1636,Drebuilds1636.** NO improvements; NO lower/no Rφ≤0. Full hit117648 + full-kernel MITM9+9 D rebuilt every rank6 candidate; no D-slicing; partial chains only. **w4 partial2160 evals baseline best,structural running/docs missing flagged.** Semi-audit; no finite-only Θ claim.
