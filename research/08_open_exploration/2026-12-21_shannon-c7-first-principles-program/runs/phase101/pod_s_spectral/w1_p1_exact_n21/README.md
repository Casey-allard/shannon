# Phase 101 / Pod S / worker `c7-s-w1` — P1max(B=n21) search + rigorous rank1 full-gain no-go

**Write scope:** only `runs/phase101/pod_s_spectral/w1_p1_exact_n21/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Exact/rational/Decimal audit; recurrence-only; no Θ overclaim.

## Bottom line

- B=n21 exact zero-coset D=7721,L=21,Z=7.832192218161073, weights p_y=u^wt/Z, W=span(D) rank13.
- **P1 best found:** coordinate **e10**, exact **P1=.49685349459083358648…**, below p*=.5260475418008436 by **.029194047210**. Exhaustive/coverage: all21 coordinates; all **1,260** weight-2 functionals (best weight2 P1=.492015581008857 < e10); 300 random dense +6×1200 SA/ILS max-P1 runs; no counterexample P1>p*. **Exact global P1max over all7^13 functionals is NOT proven; no rigorous global upper bound <p* claimed.** Search-space reductions: coordinate symmetry, sparse hierarchy; global proof remains open.
- **Rigorous rank1 full-gain NO-GO achieved** (stronger than P1 alone): for line direction t*, line coset costs R(c t*) = [R0 .9468978101681138, Rmin .946302473908208, R2 1.0258501554, R3 1.0709741718, R4 1.0709741718, R5 1.0258501554, Rmin]. Full cost = R0−delta·P1+Σ_{c=2..5}(R_c−R0)π_c. Minimum penalty **penalty_min=R2−R0=.0789523452564**; any improvement requires bad mass **Pbad=π2+π3+π4+π5 ≤ Pbad_max=delta(1−p*)/penalty_min = .003573815102277495** (since P1≤1). Enumerated **ALL** functionals with bad mass≤Pbad_max exactly:
  * Individual row mass at wt≤6: wt0 .127678, wt3 .021822, wt4 .012110, wt5 .00672075, wt6 .003729735 **>Pbad_max** ⇒ every functional with bad≤Pbad_max must map all **41 rows wt≤6** into allowed {0,±1}. Chose W basis of 11 independent rows wt≤6 (weights3,4,4,4,5,5,5,6,6,6,6) plus 2 wt7 rows; values on first11 basis rows must be in {0,±1}: **177,147** assignments enumerated; **16,389** survive all 41 wt≤6 constraints (checked C6·V mod7∈{0,±1}).
  * Extend over all49 values of two wt7 basis coords: all **16,389×49=803,061** extensions; cheap weight7 prune (wt7 individual mass .002264; at most1 bad wt7 row) leaves **765** passing weight7; **39** have total bad mass≤Pbad_max after full-row evaluation; all39 fully evaluated.
  * Among all qualified functionals: **max P1=.4968534945908336** (coordinate e10, bad=0); **min full cost=.9466020152669121** > Eff*=R0−delta·p*=.9465846349920455 by **+1.73802748666e−5**. Exact Decimal: coordinate P1=.49685349459083358648…, cost=.946602015266929349…, Eff*=.946584634992051886…, cost−Eff*=.000017380274877463. → **rigorous no rank1 linear F2 map outer A=n21, B=n21 beats single-column gamma=.04507545880914533.**
- Combined with Phase100 rigorous **rank≥2 hyperplane outside>Bmax certificate** for B=n21: **no linear F2 map of any rank with outer A=n21 and B=n21 improves gamma**. Caveat: this is recurrence-only no-lower for this B/A family; no global Θ; P1 exact global still open (but full gain closed).

## 1. Full gain details

- For rank1 U=t_A⊗v, distribution π_c=Pr(v·Y=c); cost Σπ_c R_A(c t_A). Coordinate e10: π=(.5031465054091664, .2484267472954168,0,0,0,0,.2484267472954168); P1=π1+π6=.4968534945908336; cost=R0−δP1=.946602015266929349. Effstar=R0−δp*= .946584634992051886; gamma=Effstar/21=.04507545880914533.
- Pbad_max uses penalty_min over c=2..5 of R(c t*)−R0; exact penalty c=±2 .0789523452564, c=±3 .1240763617; using min is valid necessary bound. Enumeration script computes full costs using exact lineR array; best qualified cost confirmed.
- Bugs/fixes: initial basis-rank assignment bug fixed; unpruned full enumeration too slow killed; optimized weight7-budget-pruned version completed in10.23s; all counts saved. Exact global P1 not claimed; no full D/Decimal candidate new record triggered; no new K/n record.

## Files/reproduce

- `scripts/01_search_P1.py`, `02_forced_rank1_enum.py`, `03_exact_candidate.py`.
- `outputs/01_search_P1.json`, `02_forced_rank1_enum.json`, `03_exact_candidate.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
