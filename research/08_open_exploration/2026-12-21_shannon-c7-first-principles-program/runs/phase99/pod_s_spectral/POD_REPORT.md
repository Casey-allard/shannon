# Pod S — POD_REPORT Phase 99

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase99 |
| Phase | 99 — attack open general rank≥2/multi-coset question and n63 outer-A near miss independently; seek verified effective rate below gamma21=.04507545880914533; exact structure/rate proof. **Recurrence-only; no Θ overclaim.** |
| Write scope | `runs/phase99/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-99 complete: **no verified effective recurrence rate below gamma21**; **n63 outer-A near miss resolved NO LOWER** (actual structured minima/effective rates >gamma, required p>p*); general rank≥2 gain-budget/Bmax<.005, w1 hyperplane/rank2 best F negative (certificate incomplete), w3 corrected structured rank2 worse, w4 exact inequality; w3 old fake .026 withdrawn. w5 final **pass:true,audit_complete:true**; all real docs/JSON present. |

## 1. Baseline and gain/penalty structure
gamma21 `.04507545880914533` rounded; exact baseline `.045075458809145327895062104727…`;p*=.5260475418008436; n21 R0=.9468978101681138/.1192,Rmin=.946302473908208 at±t*,delta=.0005953362599038,Rhigh_min1.0027838771917956,c=Rhigh−R0=.05588606702368182,ratio c/delta=93.8731113615. Only ±t* belowR0; other cosets higher. Beat gamma Eff*=R0−delta p* needs delta*A−cB>delta*p*,A=Pr(±t*),B=Pr(other nonzero),A≤1−B ⇒ **bad mass B<Bmax=.00499564577779**. Arbitrary nonlinear distribution A=1,B=0 gives ideal Rmin/21=.0450620225670575, not valid linear F2 construction. w4 exact inequality E[R_A]≥R0−delta Q+mu O; beat gamma Q−(mu/delta)O>p*,mu/delta=93.873111;n12 ratio13.6679758 already above gamma.

## 2. n63 outer-A near miss RESOLVED NO LOWER
w2 `01_n63_structured.json` valid fixed JSON; ranks K63=21,Kbd=21; direct K21 cosets0 size7721 Rphi.9468978101682337,±t* size7517 Rphi.9463024739104684;K42 cosets a0,b0 R1.89349982543634,b± R1.8929044891785722.
- **Blockdiag Kbd=K42new⊕K21:** R0=2.8403976356045737; exact achievable Rmin=2.8392069630890404 at combined coset (witness syndrome verified);delta.00119067251553;effective atp*=2.8397712852546877;rate `.045075734686582346`>gamma by2.759e−7;required p `.5406445685273791`>p*. **No record.**
- **Current nested K63=A21 onB42:** R0=2.840086430180287 (matches record2.8400864301790016 to1.3e−12);structured coset min over b∈{0,±t42*},a∈F7^7 =`2.8394910939225193` at(a=0,b=±t42*);delta.00059533625777 (only delta21);effective atp* rate `.04507576595247` >gamma by3.07e−7;required p `.5585502307184542`>p*. **No record.** Only one delta achieved, not simultaneous sum-min; other cosets not exhaustive;floatsO1e−12.
- **w3 corrected pure-kernel bound:** outer A=n42,B=n21 base B is R21(0)=.9468978101682337 not coset min;c≥minR42coset=1.8929044891785722 ⇒R≥R21(0)+minR42=2.839802299346806>target2.8397539049761558 by.00004839437. Phase98 minR42+minR21 bound double-optimistic for nested;blockdiag sum achievable but req p.5406;current nested requires p.55855. **n63 no feasible rate<gamma.**
- **w4 independent thresholds:** baseline R42_0+R21_0=2.840397635603156,targetR63=2.8397539049761558,required total gain.000643730627,delta21/single outer delta42 max.0005953362599 each; requires p>p*;current nested R2.84008643>target; A42 outer singlecol2.84010184>target; no candidate.

## 3. General rank≥2/multi-coset
**w1 gain-budget/rank2 search:** F=delta*A−c*B target Ftarget=delta*p*=.0003131751760683652. B=n24new D22755 rank_span14,pmaxB.4968534945908336,jbest13,singlecol rate.045076286441282046>gamma;max hyperplane zero mass.9090810199735249,outside.09091898002647514,type wt2;Bmax_allowed .004995645777792601;rank2 pair search best_lower_F=−.004917260592778863 (A=.27521189240721455,B=.09091898002650733),evals7156,6.89s,beats false;coordinate pairs worse. B=n21 D7721 rank_span13,pmaxB.4968534945908336,jbest10,same singlecol;max hyperplane zero mass.9090810199735249;rank2 bestF=−.006294400536821422 (A=.28149053125164125,B=.11562778347163705),evals7772,2.07s,beats false. Coverage h coordinate+weight2 exhaustive+200 random dense+4×500 SA;rank2 pairs coordinate exhaustive+seeds/SA;rank≥3 same A/B bound argued if no rank2 pair beats. **Rigorous hyperplane certificate incomplete:** weights0,3,4,5,6 forced zero (n24new span rank12/14;n21 rank11/13),but weight-7 robustness fails;no rigorous all-β bound—search-only evidence.
**w3 corrected structured rank2:** initial invalid .026 due digit filter missing signed−1 withdrawn. Fixed signed categories sum1. B=n21 all210 pairs: single bestj10 rate.04507628644;rank2 collinear bestcost.9467461486601142 rate.045083149936195915>gamma(pair11,16,c1=1,c2=2);noncollinear bestcost.9884446176155532 rate.047068791315026344>gamma(pair4,11,c1=6,vi0). B=n30new D355543 sampled70 pairs: singlej22 rate.045075908347573794;collinear samecost.9467461486601142 rate.045083149936195915>gamma(pair20,26);noncollinear.9884487721490696 rate.04706898914995569>gamma. All below_target false;finite vector list;B=n24new not separately rebuilt;not exhaustive all U.
**w4:** inequality; explicit exhaustive rank≥2/n63 map construction not completed; no candidate. **No verified effective rate<gamma; arbitrary U no global no-go proof.**

## 4. Audit/open
w5 final **pass:true,audit_complete:true**: w2 n63 resolved no lower; w3 old fake .026 invalid withdrawn,corrected valid; w1 rank2 real docs/JSON with incomplete certificate caveat; w4 inequality docs; no verified effective rate<gamma; coverage limits; recurrence-only; no Θ overclaim; no finite-only Θ; corridor unchanged. All w1–w5 real docs/JSON present.

**Open:** gamma21 exact baseline `.045075458809145327895…` holds; no verified lower. n63 actual structured minima cannot beat at p*; blockdiag p≥.54064,current nested p≥.55855>p*. General rank≥2 no candidate; bad mass must<.005; arbitrary U beyond structured/finite searches open; w1 weight-7 hyperplane certificate incomplete. Recurrence-only not Θ(C7);no global/all-n/exact cert;corridor unchanged.

Files: PHASE99_RESULTS.md,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,README.md,lead/,w1_general_rank2/,w2_n63_outerA/,w3_multicoset_rate/,w4_independent_general/,w5_phase99_audit/.
