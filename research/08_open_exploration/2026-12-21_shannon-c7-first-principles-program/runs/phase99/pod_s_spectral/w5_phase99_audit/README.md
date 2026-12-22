# w5_phase99_audit — Phase 99 rank≥2/multi-coset and n63 outer-A audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-358** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase99/pod_s_spectral/w5_phase99_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Baseline recorded; no Phase99 worker outputs at audit time (empty worker dirs). **Recurrence-only; no Θ overclaim.**

## Exact recurrence baseline recorded
- **gamma21 exact = .0450754588091453278950621047…** (rounded .04507545880914533); **p*=.5260475418008436**.
- n21 R0=.9468978101681192,Rmin=.946302473908208; **only n21 ±t* cosets below R0**; penalty coset table to audit.
- **n42 structured:** ideal-only; rate ideal<gamma but effective at p* worse; requires effective p≥.5552415911466>p*.
- **n63 bound-only:** Rmin lower bound=2.839206963085572 vs current n63 record2.8400864301790016,rank21; **bound-only unconfirmed**; Phase98 n63 ideal/effective rates≈.045066777/.045073393. Check structured coset achievability and required p.

## Audit requirements / pending
Any claimed rank≥2 multi-coset proof/bound must be logically valid and not overclaim; any verified rate below gamma must have exact K/rank/hitting/D/coset-weighted Decimal,self-consistent pmax,genuine improvement vs exact baseline beyond roundoff. No Phase99 w1/w2/w3/w4 outputs present. Pass false; **recurrence-only; no finite-only Θ claim**.

## FINAL SEMI-AUDIT — w2 n63 no lower; w3 rank2 costs INVALID
- **CRITICAL w3 INVALID:** `01_rank2_n63.json` rank2 costs .552995/.582977,rate .026 — **bug: Wc categories only{0,±1}, missing values2..5 so mass<1; told w3 fix/mark invalid; do NOT accept.** Corrected n63 A42 outer pure-kernel bound R21(0)+minR42=2.839802299>target.
- **w2 n63 solved no lower:** blockdiag R0=2.8403976356045737,Rmin achievable=2.8392069630890404,delta=.00119067251553,effective at p*=2.8397712852546877, **rate=.04507573468658 > gamma by2.76e−7, required p=.5406445685>p*=.52604754.** Current nested K63 R0=2.840086430180287, structured coset min=2.8394910939225193 at(a0,b=±t42*),delta=.00059533625777,effective rate=.04507576595247>gamma by3.07e−7, **required p=.5585502307>p***; only one delta achieved, not simultaneous summin.
- **w4 gain/penalty inequality:** E≥R0−δQ+μO, Q−(μ/δ)O>p*, μ/δ=93.873; n63 A42 outer pure-kernel bound R21(0)+minR42=2.839802299>target; docs real.
- **w1 rank2 bounds JSON real, docs pending:** n24new/n21 rank2 best_lower_F negative −.006294/−.004917 vs Ftarget +.000313; max hyperplane zero mass=.909081; Bmax_allowed_A=1.0049956; claims rank≥3 same A/B lower bound.
- **No verified recurrence rate below gamma.** w2/w4 docs real; w1 docs pending; w3 invalid flagged. **Recurrence-only; no finite-only Θ claim.**

## LATE RECONCILIATION — w3 corrected output VALID; old .026 withdrawn
- **w3 old fake rank2 .026 costs withdrawn/replaced; current `01_rank2_n63.json` VALID:** B=n21 single .04507628644; rank2 collinear bestcost .9467461486601142 **rate .045083149936195915>gamma**; noncollinear .988444617619/.04706879>; B=n30new single .04507590835; collinear .946746 rate .04508315; noncollinear .98844877; **all below_target false.** n63 pure-kernel outer A42,B21 bound R21(0)+minR42=2.839802299>target useful.
- **w2 n63 solved no lower**; **w4 inequality/docs real**; **w1 rank2 bounds real/docs fallback root**. **No verified lower recurrence rate; n63 resolved no lower; recurrence-only; no finite-only Θ claim.**

## w1 SAVED — complete gain-budget and certificate caveat
README/submission/submission.json/scripts/outputs saved. Exact gain-budget R0=.9468978101681138/Rmin=.946302473908208,delta=.0005953362599,Rhigh=1.0027838771917956,c=.0558860670,ratio93.87,Ftarget=.0003131751761, **Bmax=.00499564577779 (any beat requires bad mass B<Bmax).** Rank≥2 search exact B=n24new D22755(span rank14),n21 D7721(span rank13): max hyperplane zero mass=.9090810199735 ⇒ max outside=.0909189800265≫Bmax (coordinate+weight2 exhaustive+200 random dense+4×500 SA; annihilator bug fixed/excluded). Rank2 pair objective F=δA−cB target Ftarget+.000313: n24new best F=−.0049172605928(A.275212,B.090919),7156 evals; n21 best F=−.0062944005368(A.281491,B.115628),7772 evals; coordinate pairs F−.014; no rank2 candidate/rate lower; rank≥3 same rank2 quotient bound (if t* in image; else A=0). Arbitrary nonlinear distribution can hit ideal Rmin/21=.0450620225670579 (task .0450610701859 off9.5238e−7). **Partial rigorous hyperplane certificate forces weights≤6 zero (spanrank12/14 n24new,11/13 n21) but weight7 robustness FAILS ⇒ certificate INCOMPLETE; no rigorous all-beta proof exhaustive; search-only hyperplane bound.** No new record/Decimal candidate; no verified lower; recurrence-only; no finite-only Θ claim.
