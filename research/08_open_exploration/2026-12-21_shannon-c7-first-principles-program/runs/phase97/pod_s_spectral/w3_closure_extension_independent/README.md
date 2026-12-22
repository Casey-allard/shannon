# Pod S / W3 Phase 97 — independent recursive F2+additive Pareto closure reconstruction & extension to N=900

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase97, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| scope | `runs/phase97/pod_s_spectral/w3_closure_extension_independent/` only |
| status | **complete**: atoms/pmax/q independently recomputed and matched; independent closure N=300 matches Phase96 w1 best R/pmax/frontiers exactly (max diff0); extended to **N=900** in 0.37s extra (4.71s total incl atoms), max frontier **13** (attained ≤300), >300 frontier all 1; **200 new extended lengths n303..900 all exact Decimal replay**; minimal pmax fixed point **.5260475418008436** at n21 coord13 and n12 coord10; no exact replay failures; **77 lengths ≤300 have current Phase96 propagated `new_DP_records` stale/higher than recursive closure** |

## 0. Independent reconstruction / checks

Scripts:
* `scripts/01_independent_closure.py`: rebuilt atoms n3..n21 from D/wt directly with np weights, independently computed max-coordinate pnz and q_{A,0},q_{A,t} for A=n21,n12 cosets from MITM/enumeration; independent Pareto DP over (Rphi,pmax) with additive `(R1+R2,max p)` and nested F2 `R'=R_B+R_A0−delta_A p_B`, `p'=H_A(p_B)=max(p_B,max_k[(1−p)q0[k]+p q_t[k]])`; Pareto prune sorted R ascending keep strictly increasing p; same recurrence implementation as Phase96 but separate code.
* Atoms R/pmax match Phase96 w1 log values (n3 R.1524906629536505 p.2547493210370669; n6 .2968474043413578 p.38613105376323537; n9 .4189652872167111 p.38613105376323537; n12 .559088280289616 p.45388848535858317; n15 .6874849560509877 p.481911802090259; n18 .8201487036600246 p.4968534945908336; n21 .9468978101681316 p.4968534945908336); exact q vectors saved in JSON.
* **N=300 verification:** independent best R and pmax vs Phase96 w1 `05_nested_closure.json` → **max abs dR=0.0, max abs dpmax=0.0, frontier mismatches=0**; composition mismatch count79 only because our compact tuple omits w1's argmax-coordinate j; same A,B,F2/add. Frontier distribution matches w1 max13.

## 1. Extension beyond N=300

* NMAX=900 (env NMAX); closure after N300 took0.37s; total4.71s. DP grew no explosion; **max frontier13 over all ≤900**; for every n=303..900 frontier_size=1 (dominant single state).
* **200 new extended records** n=303,306,...,900; all are new best values for these lengths (Phase96 current propagation `new_DP_records` only has lengths ≤300; improved_beyond300_count0 means no pre-existing >300 baseline to beat, not absence of extension). First: **n303 Rphi=13.671244121418129**, pmax .5260475418008355, comp f2 A=n21,B=n282; last: **n900 Rphi=40.57672297512375**, pmax .5260475418008436, comp f2 A=n21,B=n876. Exact Decimal first `13.671244121418216718163855128708935267465659169301...`; last `40.576722975123971582200230564707558507621687521677...`.
* Composition counts >300: **181 F2(A=n21) + 19 additive(9 + n−9)**. No n12 F2 selected >300; asymptotic optimal block appears n21-F2 tower; occasional additive n9 resets residue/handles multiples issue.
* Full per-length table/compositions in `outputs/01_independent_closure.json`; exact per-length Rphi/pmax strings in `outputs/02_decimal_replay.json`.

## 2. Exact Decimal replay / validation

* `scripts/02_decimal_replay.py` uses official Phase95 exact atom coset tokens, fresh exact Decimal n6 stats, exact u^wt category pmax atoms, exact Decimal q vectors; replays composition trees with precision210.
* **Validated formula against full exact nested candidate n45:** replay `2.045838826880699631948027401740906350402915893137552200442849100272...`; equals Phase96 w1 exact (diff0E−209) and matches w5 audited candidate prefix (w5match True). This confirms recurrence formula/orientation against full exact audited nested candidate.
* **Exact replay all 200 new lengths303..900:** no errors; max |Decimal−DP float R| = **2.20268e−13**; max |p exact−float| = **1.11e−16**. Exact Rphi/pmax strings saved for all200.
* No closure record in our replay failed exact validation. Earlier first validation run invalid was corrected before Phase97; here atoms/cosets verified official Z/R values and n45 full check.

## 3. pmax fixed point / convergence / asymptotic rate

* H_A(p)=max(p, max_k linear); at p near p*, active n21 coord **k=13**: q0=.4664292012952374, q1=.5797618105524005; solve p=q0/(1−(q1−q0)) → **p*= .5260475418008436** (exact float root; Decimal pmax replay agrees).
* n12 active coord **k=10**: q0=.45388848535858334, q1=.5910606051925336 → same minimal root **.5260475418008436**. For both maps any p≥p* is also fixed (because max includes identity p), so fixed set [p*,1]; **p* is the least/attracting fixed point from below**; Atom pmax values all <.526; sequence beyond300: .5260475418008355 at n303 → .5260475418008416 → … → **.5260475418008436** at n879..900; converged to float precision by n~450.
* At p*, n21 F2 increment = R21(0)−delta21 p* ≈.94658463450; per-symbol asymptotic rate **.04507545880914537** for n21 tower. n12 rate at p* **.046434984543586** > n21 rate, so n21 is asymptotically preferred; Rphi(n)/n: n300 .045149112825237, n600 .0451032039521215, n900 .045085247750138, decreasing toward **.045075458809145** predicted recurrence slope (finite-length converges from above; occasional additive9 composition accounts for residue). This is recurrence asymptotic estimate, not a global proof.

## 4. Stale baseline / current record flags

* Our independent closure N300 best matches Phase96 w1 `05_nested_closure.json` exactly; w1 exact replay reports all84 improved vs Phase95 with exact improves.
* Comparing against Phase96 w5 `ptc_phase96_propagation_audit.json` `new_DP_records` (current96): only **23 of 100 lengths match**; **77 lengths n66..300 are stale/higher** in current96 propagated records than the recursive closure best; max stale delta **.001337661470659** at n66 (current96 2.992577093132652 vs closure2.992425431624634). Example n75 current96 3.3976292020589245 vs closure3.397307576578102; n300 current96 13.546477140968706 vs closure13.544733847571091. **Flag:** current96 propagated new_DP_records apparently used only first-layer nested candidates, not full recursive closure; use recursive closure values / w1 exact values for ≤300; lengths66,75,...300 (77 list in fixed-point JSON) need refresh. Phase96 PHASE96_RESULTS eight new_nested_records only≤72 also stale for later recursive lengths. No current records >300 exist in Phase96 files; our303..900 extension is new frontier.
* n30/n51 etc unaffected by closure beyond additive recurrence; no finite-only Θ claim.

## 5. Bounds / limits / propagation

* No Rphi≤0; no theorem/no evidence/no all-n proof; no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`. Recurrence Pareto DP is over the F2+additive operation closure only; not a global no-go for arbitrary codes/U. Frontier >300 singleton means within this recurrence no Pareto tradeoff appears beyond300; pmax convergence near p*. New exact extended records n303..900 can propagate additively: each n contributes additive products R sum/pmax max; larger lengths not computed beyond900.
* Files: README,submission.md/json; scripts/01_independent_closure.py,02_decimal_replay.py; outputs/01_independent_closure.json/log,02_decimal_replay.json/log,03_fixed_point_summary.json.

## Verdict

**Independent reconstruction PASS:** N300 max R diff0, pmax diff0, frontier exact; extension N900 completed with max frontier13, 200 new lengths303..900, all exact Decimal replayed (max float diff2.2e−13), n45 formula full-exact match; minimal pmax fixed point .5260475418008436; n21 asymptotic rate .04507545880914537; n12 rate .046434984543586; stale current96 records for77 lengths flagged.
