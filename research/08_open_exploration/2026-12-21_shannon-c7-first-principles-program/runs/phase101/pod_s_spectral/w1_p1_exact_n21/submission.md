# Phase 101 submission — `c7-s-w1`: P1max(B=n21) search best .496853 + rigorous rank1 full-gain no-go

**Scope:** Phase 101, Pod S. Write scope only this directory.
**Verdict:** B=n21 D7721,Z7.832192218161073,spanrank13. Best P1 found coordinate e10 .4968534945908336 <p* .5260475418008436 by .029194; exhaustive coords21+weight2 1260(best .4920156)+random300+SA7200 no counterexample; exact global P1max NOT proven/no rigorous global P1 upper bound claimed. Rigorous rank1 full-gain no-go: line cosets R(c t*) penalties; penalty_min .0789523452564 gives Pbad_max=.003573815102277495 necessary. All41 rows wt≤6 must be {0,±1}; enumeration first11 wt≤6 basis values177147→16389 survivors; all16389*49=803061 extensions; weight7 prune→765; total bad≤Pbad_max→39; all evaluated: maxP1 .4968534945908336, min cost .9466020152669121 > Effstar .9465846349920455 by +1.73802748666e−5; exact Decimal cost .946602015266929349 vs Effstar .946584634992051886 diff .000017380274877463. No rank1 map beats gamma; combined Phase100 rank≥2 rigorous no-go ⇒ no linear F2 map any rank outer A=n21,B=n21 improves gamma. No new record; recurrence-only; no Θ overclaim.

## 1. Files

`scripts/{01_search_P1.py,02_forced_rank1_enum.py,03_exact_candidate.py}`; outputs `{01_search_P1.json,02_forced_rank1_enum.json,03_exact_candidate.json,summary.json}`; README/submission. No files outside scope; no __pycache__.
