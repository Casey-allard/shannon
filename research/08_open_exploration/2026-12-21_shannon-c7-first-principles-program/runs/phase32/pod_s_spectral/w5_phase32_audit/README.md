# w5_phase32_audit — Phase 32 sharp 3-moment envelope G3 audit

**Worker:** `c7-s-w5` · **task-165** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase32/pod_s_spectral/w5_phase32_audit/`.
**Status:** complete; **pass:true, audit_complete:true**; discrepancies are numerical-overestimate/worker-scope flags only.

## Files
- `scripts/phase32_audit.py` — independent baseline moments + G3 primal/dual LP; `outputs/phase32_audit.json`.
- `outputs/phase32_audit.log`, `outputs/verify_phase32_audit.json`.

## Baseline moments (independent from phase31 Cdist, not w1 Phase31 bad output)
D39 baseline. μ=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; var=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]; raw m2=[.185286692200,.045206064762,.290139535937,.041740756806,0,.110927798169,0,0,0]; m3=[.079756546829,.011497062500,.165604549805,.008975028470,0,.039946488059,0,0,0]. κ3=[0,.000480695426,−.012927569734,.000012313454,0,−.002744899079,0,0,0]. C support sizes [1,2,3,3,1,3,1,1,1]. **min C=.530629348821 >1/3; max Y=.633691526291 < ln3=1.098612288668 ⇒ Y∈[0,ln3] verified.**

## Sharp 3-moment envelope G3 on [0,L3=ln3]
Definition: G3(μ,m2,m3)=μ+ln(min E[e^{−Y}]) subject to moments 1,μ,m2,m3, Y∈[0,L3]; dual cubic q≤e^{−y}. Solved by linprog dense grid + actual atoms; dual coefficients/slacks checked. Raw G3 slightly exceeds actual gaps by ~1e−9 due dual tolerance; **conservative dual-adjusted G3_adj** (subtract negative slack) valid:
- G3_adj=[0,.002319426185,.017264753809,.000726511930,0,.006774360450,0,0,0] (deterministic levels small numerical zeros).
- **ΣG3_adj=.02708505237420658**; **−R_J=.02082257009973043**; ΣG3_adj−(−R_J)=**.00626248227448>0 ⇒ ΣG3≥−R_J PASSES.**
- **R_J+ΣG3_adj=.00626248227448>0; c_env3=.0006958313638>0 (positive).**
- G3_adj≤actual gap all levels; actual gaps [.002319436706,.017281463891,.000726528389,.006785899881]; sum actual gaps .027113328867.
- Note c_env3=.000695831364 is slightly below c0=.000698973196 but positive; task test only ΣG3≥−RJ passes.

## Worker audit / flags
- **w2 raw G3 overestimates:** sum .0270853788867; levels1,3 raw G3 exceed actual gaps by8.7e−8/7.8e−8 with dual dense slack ~−1e−7. Numerical discretization/dual-tolerance violation; raw w2 cannot be used as valid G3≤gap without subtracting slacks. Our conservative values correct this. w2 baseline moments m2/m3/Cmin/Ymax match ours ~1e−14.
- **w4 is not 3-moment G3:** computes support/2-moment envelope G(μ,v;L_i). For n9 baseline G_L3_sum=.019878463 < −R_J=.020822570; shortfall=−R_J−G=.000944107>0 -> cannot certify baseline. 13 crystal/direct-sum rows; no exact/rational/interval proof. Negative shortfalls for some crystals only mean G>−RJ (often −RJ negative), not R2 proof.
- **w1 corrected moments/crystals output now matches** our baseline moments/EC/var/κ3 (all_match true, maxdiff≤5.3e−13; minC=.530629 baseline, global minC .455594 at n9_bestRphi; Ymax=.786152<ln3; violation lists empty; n12 skipped). Only residual issue: w1 n9_baseline H_minus_L field reports −4.9556265 vs actual .882103906111; ignore that field.
- All values float64 LP/grid computations; no exact interval/rational certificate; no finite-only Θ claim.
