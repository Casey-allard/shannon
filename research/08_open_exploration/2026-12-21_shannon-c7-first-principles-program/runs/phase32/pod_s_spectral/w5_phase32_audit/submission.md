# w5_phase32_audit — Phase 32 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-165** · **tree-6be26c8968d658d3**
**Status:** complete; **pass:true, audit_complete:true**; discrepancies are numerical-overestimate and w1 field flags only. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase32_audit.py`, outputs `phase32_audit.json`, `phase32_audit.log`, `verify_phase32_audit.json`.

## Baseline moments (independent)
μ=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; var=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]; m2=[.185286692200,.045206064762,.290139535937,.041740756806,0,.110927798169,0,0,0]; m3=[.079756546829,.011497062500,.165604549805,.008975028470,0,.039946488059,0,0,0]; κ3=[0,.000480695426,−.012927569734,.000012313454,0,−.002744899079,0,0,0]; support sizes [1,2,3,3,1,3,1,1,1]; **minC=.530629348821>1/3; maxY=.633691526291<ln3=1.098612288668 ⇒ Y∈[0,ln3]**.

## Sharp 3-moment G3 on [0,ln3]
G3(μ,m2,m3)=μ+ln(min E[e^{−Y}]) subject moments1,μ,m2,m3; dual cubic q≤e^{−y}. Raw LP slightly over actual gaps (~1e−9); conservative dual-adjusted G3_adj valid:
- G3_adj=[0,.002319426185,.017264753809,.000726511930,0,.006774360450,0,0,0].
- **ΣG3_adj=.02708505237420658**; **−R_J=.02082257009973043**; ΣG3_adj−(−R_J)=**.00626248227448>0 ⇒ ΣG3≥−R_J PASSES.**
- **R_J+ΣG3_adj=.00626248227448>0; c_env3=.0006958313638>0.** All G3_adj≤actual gaps; actual gap sum .027113328867. c_env3 slightly below c0=.000698973196 but positive.

## Worker audits / flags
- **w2 raw G3 overestimates:** sum .0270853788867; levels1,3 raw G3 exceed actual gaps by8.7e−8/7.8e−8 with dual dense slack ~−1e−7; numerical discretization/dual-tolerance violation; raw w2 must be corrected downward (our G3_adj does). w2 m2/m3/Cmin/Ymax match ours ~1e−14.
- **w4 is not 3-moment G3:** support/2-moment G(μ,v;L_i), n9 baseline G_L3_sum=.019878463 < −R_J=.020822570, shortfall=−R_J−G=.000944107>0 (cannot certify baseline); 13 crystal/direct-sum rows; no exact/rational/interval proof; negative shortfalls on some crystals only reflect −RJ sign.
- **w1 corrected moments/crystals now match** baseline EC/μ/var/κ3 (all_match true,maxdiff≤5.3e−13); minC=.530629 baseline, global minC .455594 at n9_bestRphi, Ymax .786152<ln3, violation lists empty; n12 skipped. Residual field bug: n9_baseline H_minus_L reports −4.9556265 vs actual .882103906111; ignore field.
- No exact/rational/interval per-level proof; all float64 LP/grid; no finite-only Θ claim.
