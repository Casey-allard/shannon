# w5_phase101_audit — Phase 101 exact P1max(B)/full-gain-bound audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-364** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase101/pod_s_spectral/w5_phase101_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Baseline recorded; no Phase101 worker outputs at audit time (empty worker dirs only). **Recurrence-only; no Θ overclaim.**

## Baseline recorded
- **p*=.5260475418008436**; gamma=.04507545880914533 rounded/exact .045075458809145327895….
- **n21:** Z=7.832192218161073,D7721,span13; Phase100 P1 best .4968534945908336.
- **n24new:** Z=10.509473441956604,D22755,span14; Phase100 P1 best .49845663482408276.
- **n30new:** Z=18.92239902041133,D355543,span19; Phase100 P1 best .5101904411334426.

## Audit focus / pending
Audit any proof of **P1max(B)=max_{ℓ∈W*}Pr(ℓ(y)=±1)≤p* or upper bounds** for logical validity over all ℓ∈W*, all scalars, exact weights. Any **counterexample candidate** requires exact probability and full cost Σπ_c R21(c t*) vs gamma; require rank1/F2 structure validation, **not just P1>p***. Flag overclaims/roundoff/stale Z. No Phase101 w1/w2/w3/w4 outputs present. Pass false; **recurrence-only; no finite-only Θ claim**.

## Current SEMI-AUDIT — search/exhaustive sparse supports only; no proof; no counterexample
- **w1 n21 best P1=.4968534945908336** (coord e10; exhaustive coords21+weight2 1260+random/SA; second forced enumeration pending); docs pending.
- **w2/w4 corrected full Z:** n24new best P1=.49845663482408276 (support2 pattern index2=6?,index13=1),n30new best=.5101904411334426 (coord e22); w2 exhaustive supports≤2 n30+600 triples,support≤3 n24 all2024+dense SA; w4 independent SA matches; **no P1>p*=.5260475418.** w2 initial log Z14M was wrong diagnostic p[0]; corrected full Z correct/not used/docs corrected.
- **w3:** n21/n24 match; **n30 SA .49916469578 UNDERPERFORMS known .5101904411334426 (RREF seeds issue) — not counterexample.**
- **Full gain costs:** n30 best π .510190441133<p*; n24 π has ±2 mass .0633, cost>R0 negative; n21 cost .946602>target. w4 inequality O<Bmax=.00499565,Q>p*+93.87O. **No candidate/counterexample.**
- **No exact rational/ILP/BnB proof closed; search/exhaustive sparse supports only; coverage limited.** w1 docs pending. **Recurrence-only; no finite-only Θ claim.**

## w1 COMPLETE docs SAVED — rigorous rank1 full-gain no-go (A=n21,B=n21)
README/submission/submission.json/scripts/outputs saved. **P1 best found coordinate e10 exact .49685349459083358648 < p* .5260475418008436 by .029194**; exhaustive coords21,weight2 1260(best .4920156),random300+SA7200 no counterexample; **exact global P1max NOT proven / no rigorous global P1 upper bound claimed.**
- **RIGOROUS rank1 full-gain no-go:** penalty_min R2−R0=.0789523452564 ⇒ **Pbad_max=.003573815102277495 necessary**. All41 rows wt≤6 forced values{0,±1} (wt6 individual .0037297>Pbad_max); basis first11 wt≤6 values177147→16389 survivors; all16389×49=803061 extensions weight7-pruned→765 pass; 39 total bad≤Pbad_max; all evaluated: maxP1=.4968534945908336, **min cost .9466020152669121 > Effstar .9465846349920455 by +1.73802748666e−5**; exact Decimal coordinate cost .946602015266929349 vs Effstar .946584634992051886 diff .000017380274877463.
- **Thus NO rank1 linear map outer A=n21,B=n21 beats gamma; combined with Phase100 rank≥2 rigorous hyperplane no-go ⇒ NO linear F2 map any rank with outer A=n21,B=n21 improves gamma.** Coverage caveat: only A=n21,B=n21; other outer A/B not excluded by this certificate; global P1max unproven.
- w2/w4 sparse searches n24new .49845663482408276,n30new .5101904411334426 all<p*, no counterexample; w3 underperforms n30 .4991647 (RREF seeds issue) not counterexample; w2 initial Z14M wrong diagnostic corrected/not used. **No new record; recurrence-only; no finite-only Θ claim.**
