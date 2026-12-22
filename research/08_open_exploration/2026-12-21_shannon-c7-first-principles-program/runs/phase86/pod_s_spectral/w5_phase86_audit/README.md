# w5_phase86_audit — Phase 86 n12 D153 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-319** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase86/pod_s_spectral/w5_phase86_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n12 D153 baseline independently full-kernel verified; no Phase86 worker outputs at audit time.

## CURRENT n12 D153 baseline — w5 independently verified
K rows = Phase79 w4 `factors.n12_current.K` (same in baselines).
- **w5 full-kernel MITM split6/6 + full hitting:** **rank4; all2400 nonzero hitting bad0; D153, Z3.241831803464918.**
- **Rφ=.5590882802896164 (lead .2896151), R2=.3340663669789663, RJ=.2517945674526225, Rfull=−.14440468029020392**, Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838938. Matches lead ~1e−15. EC in verification JSON.

Propagation if lower by Δ: **n33=n21(D7721)⊕n12** has Rφ−Δ from current1.5059860904577516; rank11,D=7721×Dnew; Z product; additive metrics add; Cfull product; no lower ⇒ no change. Targets: genuine n12 Rφ<.5590882802896151 or ≤0; distinguish rounding/gauge/order ties/secondary R2/RJ; **full-kernel MITM/direct D rebuild always**.

## Pending
No Phase86 w1/w2/w3/w4 candidate outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — worker outputs and count discrepancy
- **w2 exhaustive real JSON:** base Rφ=.5590882802865407; trials single_entry288/rank4 288/hitting123; col_shear792/792/357; col_replace_2combo_pm1 2640/2640/34; col_replace_unit48/48/4; col_scale60/60/12; order_swap66 all66; order_4block24 72; order_random100 100; order_SA150 150. **Counts sum4216 trials but output reports evaluated_total918,D_range121–183 — COUNT SUMMARY DISCREPANCY flagged.** best_Rφ single_entry .5590882802865402 vs base .2865407 — rounding smaller (not genuine lower); lower_count0. **bestR2 order_swap66=.13442345045715998 at perm[0,1,9,3,4,5,6,7,8,2,10,11],Rφ=.6248792615059315 tradeoff; bestRJ order_swap66=.0748744101376424 at perm[0,9,2,3,4,5,6,7,8,1,10,11],Rφ=.6500220815977924 tradeoff**; validated D153,rank4,hit2400 bad0; no genuine lower/no propagation;1.5s; docs asked.
- **w4 COMPLETE real docs:** baseline Rφ=.5590882802896218,R2=.3340663669789743,RJ=.2517945674526487,Rfull−.14440468029020392,E4.029036883450888,target2.3725491578988067,Cfull.10772813676838938; evalcounts order41,gauge10,single_edits123,sa1452; sa_attempts4000,sa_accepted1452; **genuine_below_baseline false,delta+6.66e−15,Rφ_le0 false**; archive top baseline;wall11.05s,partialfalse;combined1626 full evals;no lower.
- **w1 states saved, docs asked:** main proposals11162,rank_reject6595,rank4=4567,hitreject0,hitpass4567,D rebuilds4567,stats4567,15.42s; b11022,6467,4555,4555,4555,4555,15.33s; **totals22184 proposals,13062 rank_reject,9122 rank4/hitpass/D rebuilds/stats**; best baseline D153,Rφ=.5590882802896218,R2=.3340663669789743,RJ=.2517945674526487,completefalse.
- **w3 JSON:** pivots[0,1,2,3],free[4..11],degrees32,signstab2,orbit2048;MI positive(3:3,4:4,6:4,8:4,9:3 ln7),margin .5387593617989981,Iq12.018593493061891,ratio21.496772364529072; rowGL8/8 ties D153,sign4/4 ties,swaps66 tie/minR2 .13442345045714976,random50 bestRφ .59907 higher,scalings10 0/10,replace1 100 13valid bestRφ .6038948,D127–193,R2 .38631 worse; docs asked.
- **No genuine Rφ<.5590882802896151/no Rφ≤0; no propagation.** Semi-audit caveat; w1/w2/w3 docs gaps flagged; no finite-only Θ claim.

## URGENT FINAL clarification — w2/w3/w4 docs present; count resolved
- **w2:** tried4216 vs fully evaluated918; count discrepancy RESOLVED as tried-vs-evaluated distinction; lower_count0; D121–183; best tie−5e−16, no genuine lower, no Rφ≤0, no n33 propagation (n33 unchanged1.5059860904577516).
- **w4 complete docs+JSON:**1626 full evals,11.05s,genuine_below false,delta+6.66e−15,partialfalse.
- **w3 real docs/JSON present.** **w1 outputs/states present; README/submission pending/fallback caveat** (totals22184 proposals,13062 rank_reject,9122 rank4/hitpass/D rebuilds/stats;best baseline;completefalse;no lower).
- verify_phase86_audit.json pass:true,audit_complete:true; semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED — final confirmation
README/submission/submission.json/scripts/outputs/logs saved. Seed rank4 full hit2400 bad0,D153,Z3.241831803464918,Rφ safe=.5590882802896218 (given .5590882802896151),R2=.3340663669789743,RJ=.2517945674526487. Order partial:66 swaps min=.5590882802896213 tie−5e−16; hillclimb iter0;8000 random perms best baseline; perm SA checkpoint3000/8000 no improvements. Secondary swaps bestR2=.13442345045715864 order[0,1,9,3,4,5,6,7,8,2,10,11] Rφ=.6248792615; bestRJ=.0748744101376424 order[0,9,2,3,4,5,6,7,8,1,10,11] Rφ=.6500220816. **Structural SA both COMPLETE 40 chains×350 steps:** main props14040,rank_reject8293,rank4/hitpass5747,Drebuilds5747; b14040/8255/5785/5785; **totals proposals28080,rank_reject16548,rank4/hitpass11532,Drebuilds11532.** No IMPROVED history; best baseline. Full hit2400+full-kernel MITM6+6 D every rank4; no D-slicing; NO lower/no Rφ≤0; n33 propagation not triggered. **All w1/w2/w3/w4 docs+JSON present.** Semi-audit; no finite-only Θ claim.
