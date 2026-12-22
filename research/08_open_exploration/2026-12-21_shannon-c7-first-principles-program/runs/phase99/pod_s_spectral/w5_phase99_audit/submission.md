# w5_phase99_audit — Phase 99 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-358** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baseline recorded; no Phase99 worker outputs at audit time. Recurrence-only; no Θ overclaim.

## Deliverables
`README.md`, `submission.md`, `outputs/phase99_baselines.json`, `outputs/verify_phase99_audit.json` (valid JSON).

## Baseline
gamma21 exact .0450754588091453278950621047…(rounded .04507545880914533);p*=.5260475418008436;n21 Rmin .946302473908208;n63 bound-only Rmin lower bound2.839206963085572 vs current2.8400864301790016;n42 ideal-only.

## Pending
No Phase99 w1/w2/w3/w4 outputs present; rank≥2 bounds/n63 candidate unaudited. Recurrence-only; no finite-only Θ claim.

## FINAL SEMI-AUDIT
w3 01_rank2_n63 INVALID bug Wc categories only{0,±1} missing2..5 mass<1; reject/fix/mark invalid; corrected outer pure-kernel bound R21(0)+minR42=2.839802299>target. w2 n63 solved no lower: blockdiag R0=2.8403976356045737,Rmin2.8392069630890404,delta.00119067251553,effective rate.04507573468658>gamma,required p.5406445685>p*;nested K63 R0=2.840086430180287,structured min2.8394910939225193(a0,b±t42*),delta.00059533625777,effective rate.04507576595247>gamma,required p.5585502307>p*;only one delta not simultaneous summin. w4 E≥R0−δQ+μO,Q−(μ/δ)O>p*,mu/delta93.873. w1 rank2 bounds n24new/n21 best_lower_F negative−.006294/−.004917 vs Ftarget+.000313,max hyperplane zero mass.909081,BmaxA1.0049956,rank≥3 same bound;docs pending. No verified lower; recurrence-only; no finite-only Θ claim.

## LATE RECONCILIATION
w3 old fake .026 costs withdrawn/replaced; corrected 01_rank2_n63 VALID: B=n21 single .04507628644,rank2 collinear bestcost .9467461486601142 rate .045083149936195915>gamma,noncollinear .9884446/.0470688>;B=n30new single .04507590835,collinear .946746 rate .04508315,noncollinear .98844877,all below_target false. n63 outer bound R21(0)+minR42=2.839802299>target. w2 n63 no lower;w4 inequality;w1 bounds/docs fallback. No verified lower; recurrence-only; no finite-only Θ claim.

## w1 SAVED — gain budget/certificate caveat
gain-budget R0.9468978101681138/Rmin.946302473908208,delta.0005953362599,Rhigh1.0027838771917956,c.0558860670,ratio93.87,Ftarget.0003131751761,Bmax.00499564577779;rank>=2 search n24new/n21 max hyperplane zero mass.909081=>outside.090919>>Bmax;rank2 bestF negative−.0049172606/−.0062944005 vs target+.000313;rank>=3 same quotient bound;hyperplane certificate weight<=6 zero but weight7 robustness FAILS=>INCOMPLETE;no rigorous all-beta proof exhaustive;search-only bound. Arbitrary nonlinear can hit ideal .0450620225670579(task .0450610701859 off9.5238e−7). No verified lower;w2 n63 no lower;w3 valid;w4 real; recurrence-only; no finite-only Θ claim.
