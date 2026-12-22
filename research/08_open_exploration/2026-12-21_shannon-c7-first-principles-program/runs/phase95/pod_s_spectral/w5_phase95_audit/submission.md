# w5_phase95_audit — Phase 95 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-346** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines incl NEW n30 record recorded; coset spectra/F2 pending; no Phase95 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase95_baselines.json`, `outputs/verify_phase95_audit.json` (valid JSON).

## Baselines
n15 .6874849560509868; n12 .5590882802896151; n9 .41896528721671098; n21 .9468978101681191; n24 1.099388473121; n27 1.2391139908767391443; **n30 Phase94 record 1.365633219567450054,D355543,rank10**, construction U/t* support coords2,5. Supersedes old n30 1.3658630973848302.

## Pending
No Phase95 w1/w2/w3/w4 outputs; coset spectra n15 16807/n12 2401/F2 checks pending. Pass false; no finite-only Θ claim.

## FINAL SEMI-AUDIT current
w1 n15 full16807 cosets baseline unique min .6874849560509864,below baseline0,max1.427584 code4314,mean1.261006,std.100663;F2 n15+n9 no lower n24 bound_beats_current false. w2 n12 full2401 cosets baseline .5590882802865407,min .5555363850365973 at t±e3 size149,mean1.001644,std.094201;F2 n12+n9 best .9766820704488646>current n21. w4 n21 mix best .9766820704486339,D7047,rank7,hitting823542bad0,R2 .486085,RJ .346615;genuine_below false. w3 missing/docs pending flagged;w1/w2/w4 docs saving. No genuine lower n24/n21/n27/n30; semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED
n15 full16807 FFT0.11s baseline t0 UNIQUE global min .6874849560509864 multiplicity1; zero below; next nontrivial ±[00005]/±[00002] .6925543012321791;max1.4275840527125538 code4314;Z constant;arrays npz. F2 n15+n9 ANY U Rφ≥1.106450243267697>current n24 1.0993884731214152 margin−.007061770146282 → NO F2 candidate beats n24;U=0 D26461 hit5764800bad0 Rφ1.106450243267263,R2 .5677920138551871;nontrivial D26341 Rφ1.1078735688113763;random1000 min1.36218766. w2/w4 real;w3 missing/pending flagged. No genuine lower n24/n21/n27/n30; semi-audit; no finite-only Θ claim.

## IMPORTANT PRELIMINARY — n33 pending validation
w2 optional F2 n12+n21 n33 candidate: formula Rφ1.5042213188874203 / prelim K33 rank11 formula1.5043293827902673 <current1.5059860904577516 by~.0016567. **PRELIMINARY ONLY, full D33/MITM/stats/EC NOT done; w1 asked validation; NOT record yet.** w3 real n18 spectrum/F2 n27 bounds all tested pairs≥target,no strict lower n27;n24/n6 costs unavailable. w2/w3 READMEs saved real. No confirmed lower n24/n21/n27/n30; semi-audit; no finite-only Θ claim.

## FOLLOW-ON VALIDATED — GENUINE LOWER n33
Best U only col10=[0,0,0,2],K33=[[U,K12],[K21,0]],rank11,D1158705,Z25.39064982368501,full direct D residual0,full stats Rφ1.5042213188829896(formula1.5042213188874203 diff−4.43e−12),R2 .9495632645230083,RJ .6797316305371233,Rfull−.7444920496566771,Ea11.805426540549668,target6.951774234796168,Cfull.002014705626869371; vs current1.5059860904577516 genuine Δ.001764771574762. Prelim U row3 col13=5 also lower1.5043293827860715;best single beats prelim .0001080639. Hitting all7¹¹−1=1977326742 bad0 triangular theorem (K12/K21 bad0 verified),direct bitmask not run. n54 candidate n21+new n33 Rφ2.4511191290511087,rank32,D8946361305,Z198.86444996311857 vs old2.4528839006258534 lower.001764771574745 conditional ledger. No lower n24/n21/n27/n30; semi-audit; no finite-only Θ claim.
