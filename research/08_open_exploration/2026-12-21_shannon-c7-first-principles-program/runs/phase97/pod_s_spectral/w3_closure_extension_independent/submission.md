# W3 Phase-97 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (timeline solve-phase97). **Scope:** only `runs/phase97/pod_s_spectral/w3_closure_extension_independent/`. Pinned Python; no git/installs/pycache/outside writes.

## Independent reconstruction PASS
Recomputed atoms n3..n21 R/pmax and q_{A,0},q_{A,t} for A=n21,n12 from D/wt/cosets. Independent Pareto DP over (Rphi,pmax): additive R1+R2,pmax max; F2 R_B+R_A0−delta_A pmax_B, H_A(p)=max(p,max_k[(1−p)q0[k]+p qt[k]]). **N=300 vs Phase96 w1 05_nested_closure: max abs dR0.0, max abs dpmax0.0, frontier mismatch0; comps same A,B,F2/add (our tuple omits argk j); max frontier13.** Atoms/q values saved.

## Extension N=900
NMAX900; extra DP after300 took0.37s; total4.71s; **max frontier13 overall; all n303..900 frontier size1**. **200 new extended lengths303..900** (Phase96 current `new_DP_records` has only lengths≤300; improved_beyond300_count0 means no preexisting >300 baseline; all200 are new frontier records). First **n303 R13.671244121418129,pmax.5260475418008355,comp f2(A=n21,B=n282)**; last **n900 R40.57672297512375,pmax.5260475418008436,comp f2(A=n21,B=n876)**. Exact first `13.671244121418216718163855128708...`; last `40.576722975123971582200230564707...`. Composition >300: **181 F2 n21 +19 additive(9,n−9)**; no n12 F2 selected >300.

## Exact Decimal replay
Precision210 using official exact atom/coset tokens, fresh n6 exact stats, exact category pmax, exact q vectors. **n45 full recurrence replay =2.045838826880699631948027401740906350402915893137552200442849100272...**, equals Phase96 w1 exact diff0E−209 and w5 audited candidate prefix (w5match True): formula validated against full exact nested candidate. **All200 lengths303..900 replayed successfully**; max |Decimal−DP float R|=**2.20268e−13**, max pmax diff1.11e−16; exact Rphi/pmax string for every >300 length saved. No replay failures.

## pmax fixed point / asymptotics
H maps minimal fixed point active n21 coord13: q0=.4664292012952374,q1=.5797618105524005 ⇒ **p*=q0/(1−(q1−q0))=.5260475418008436**; n12 coord10 q0=.45388848535858334,q1=.5910606051925336 also root .5260475418008436. Any p≥p* fixed too (max includes p) so fixed set [p*,1]; p* least/attracting from below. Sequence >300: .5260475418008355(n303)→.5260475418008416→…→**.5260475418008436** (n879..900), float-converged by~450. n21 increment at p*=R21(0)−delta21 p*≈.9465846345; **asymptotic per-symbol Rphi rate .04507545880914537**; n12 rate .046434984543586>n21 so n21 asymptotically preferred; R/n: n300 .045149112825237,n600 .0451032039521215,n900 .045085247750138, decreasing toward .045075458809145 (recurrence estimate, not global proof).

## Stale baseline flags
Independent closure N300=w1 exact best. Vs Phase96 w5 `ptc_phase96_propagation_audit.json` current `new_DP_records`: only **23/100 match; 77 lengths n66,75,...300 are stale/higher**, max delta **.001337661470659** at n66 (current96 2.992577093132652 vs closure2.992425431624634); n75 3.3976292020589245 vs3.397307576578102; n300 13.546477140968706 vs13.544733847571091. Current96 propagation apparently used only first-layer nested candidates, not full recursive closure. **Use recursive closure/w1 exact ≤300 and refresh those77 lengths.** No current records >300 in Phase96 files; our303..900 new frontier.

## Bounds / limits / propagation
No Rphi≤0; no theorem/no evidence/no all-n/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged. DP only over F2+additive operation closure, not global no-go; frontier singleton >300, pmax→p*. New n303..900 additive records extend via R add/pmax max; larger not computed beyond900. Files README.md,submission.md/json; scripts/01_independent_closure.py,02_decimal_replay.py; outputs/01_independent_closure.json/log,02_decimal_replay.json/log,03_fixed_point_summary.json.
