# w5_phase100_audit — Phase 100 exact hyperplane bounds / rank≥2 F2 no-go audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-361** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase100/pod_s_spectral/w5_phase100_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Phase99 baseline recorded; no Phase100 worker outputs at audit time (empty worker dirs). **Recurrence-only; no Θ overclaim.**

## Phase99 baseline recorded
- gamma21=.04507545880914533 rounded; **exact baseline .0450754588091453278950621047…**; **p*=.5260475418008436**.
- n21 bad mass budget **Bmax=.00499564577779**; n12 ratio13.668.
- observed max hyperplane zero mass **.9090810199735**, max outside **.0909189800265**; **weight7 certificate INCOMPLETE** from Phase99; B data artifacts/annihilator bug fixed/excluded.
- Target question: outer A=n21/n12 over B=n21,n24new,n30new; exact hyperplane-mass bounds and general rank≥2 F2 no-go/counterexample.

## Audit focus / pending
- Is hyperplane bound **exact/rigorous or heuristic**?
- Does rank≥2 no-go **follow logically** from bound?
- Any claimed map raising effective p>p* or rate<gamma needs exact K/rank/hitting/D/Decimal, self-consistent pmax, genuine lower vs exact baseline.
- Flag overclaims/invalid/stale outputs. No Phase100 w1/w2/w3/w4 outputs present. Pass false; **recurrence-only; no finite-only Θ claim**.

## Current SEMI-AUDIT — rigorous hyperplane bounds B=n21/n24new; B=n30new open
- **w1/w4 exact rigorous bounds B=n21,n24new:** forced weights0,3,4,5,6; residual subspace dim2; **all48 functionals enumerated**, `residual_enum_complete:true`; **min outside mass=.09091898002647508 (n21)/.09091898002647505 (n24new) ≫ Bmax=.00499564577779**; `rigorous_min_outside_gt_Bmax:true`, `rigorous_max_zero_upper_bound=.9950043542222073`.
- **Logic audit (from summary):** forced argument fixes zero weights on5 coordinates; residual dim2 ⇒ all nonzero residual β are 48 functionals enumerated; minimum outside mass over all residual β >Bmax ⇒ any map in class has bad mass B≥min outside>Bmax and cannot beat target; max zero mass upper bound .9950043542. Matches independently n21/n24new. Proof rigorous **for n21/n24new assuming definition/forced argument as reported; no independent re-enumeration by w5 at wrap**.
- **B=n30new INCOMPLETE:** forced weights0,3,4,5; residual dim10; **sampled2000 min outside .39146598; residual_enum_complete false; rigorous_min_outside_gt_Bmax false; NO rigorous bound — open.**
- **w2 still running; w3 no output yet** flagged. No claimed lower rate/counterexample verified. **Recurrence-only; no finite-only Θ claim.**

## FINAL UPDATE — ALL B rigorous; rank≥2 no-go consequence
- **w1 `02_n30_certificate.json` NOW closes n30new rigorously:** weight6 branch k=3 branch_count146,total_functionals_evaluated348342,candidates_after_weight7_budget48,min_outside_found=.09091898002647508,`rigorous_min_outside_gt_Bmax:true`,max_zero_upper=.9950043542222073,4.28s. **ALL B=n21,n24new,n30new have rigorous every-nonzero-functional outside mass≥.09091898≫Bmax=.00499564578.**
- **General linear rank≥2 F2 no-go consequence (audited from reported rigorous bounds):** For A=n21, if U image contains t*, preimage of line span(t*) is contained in hyperplane H=ker(ℓ) for nonzero functional ℓ on B; outside mass of H>Bmax ⇒ O=Pr(Uy outside{0,±t*})>Bmax ⇒ gain δQ−cO≤δ(1−O)−cO<δp* ⇒ cannot beat gamma; if image misses line, Q=0. **A=n12 impossible since Rmin/12=.0462947>gamma.**
- **w2 P1max searches:** n21 .49685349,n24new .49845663,n30new .51019044 all<p*=.5260475418; explicit rank2 random search all negative; docs real.
- **w1 docs pending; w3 no output.** **w5 did NOT independently re-enumerate certificates or rerun bounds**; proof consequence audited from reported bounds/definitions. **Recurrence-only; no finite-only Θ claim.**

## w1 COMPLETE docs SAVED — rigorous all three B
README/submission/submission.json/scripts/outputs saved. **RIGOROUS all three B:** every nonzero linear functional on span(D_B) outside mass>Bmax=.004995645777792601. n24new/n21 forced weights0,3,4,5,6(rank12/14,11/13;wt6 k1 subsets27/21 robust),residual S6perp dim2 all48 nonzero enumerated,min outside .09091898002647505/.47508>Bmax;weight≤5 outside by forced induction (individual mass≥.005008644/.00672075). **n30new:** forced0,3,4,5(rank9);weight6 group30 m=.00154378 k3 branch support T≤3 lowering rank:146 branches(empty dim3 342+5 size2+140 size3 dim4 2400 each=348342 functionals);weight7 budget filter leaves48 survivors;full eval min outside=.09091898002647508>Bmax;rigorous True,4.28s. Max zero rigorous upper bound<.9950043542222073 (observed/residual .9090810199735; **exact global min not claimed**).
- **Consequence:** no rank≥2 linear F2 U with outer A=n21 beats single-column gamma .04507545880914533: if image lacks ±t*, A=0,E≥R0; if contains t*, nonzero β on image vanishing t* gives β∘U nonzero; H^c mass>Bmax maps to bad cosets B>Bmax; E≥R0−δ+(δ+c)B>R0−δp*=Eff* strictly. **Covers rank2/rank≥3.**
- **Outer A=n12 caveat:** Bmax12=.032312056174085 (delta .003551895,Rhigh .607635499,ratio13.668) **NOT excluded by this bound**; ideal-min rate Rmin/12=.0462947>gamma is separate. Rank1 separate. No new candidate/rate/record. w1 docs saved; w2 random negative/docs real; **w3 no output**; **w5 did not independently re-enumerate**. Recurrence-only; no finite-only Θ claim.
