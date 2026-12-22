# Pod S — POD_REPORT (Phase 31)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-162` |
| Phase | 31 — collision-variable Y_i moments, sharp envelope, flattening |
| Write scope | `runs/phase31/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-31 complete |

## Verdict
**Sharp marginal mean+variance Jensen-gap envelope FAILS to certify R2 at the n9 shear.** Baseline K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], R2=.006290758767102833,R_J=−.020822570099730,R_phi=.516431574789006,Ea2.801243955545724,target1.6495478150368095,C_full=.1915275531742883,R_full=.003175784868794,H−L9=.8821039061113574, D39,K343/342 nonzero. Correct per-coordinate Y_i=−ln C_i moments: μ=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; variances=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]; κ3=[0,.000480695426,−.012927569734,.000012313453,0,−.002744899079,0,0,0]; κ4=[0,7.117974386e−5,.006827278139,2.411157663e−6,0,.001013902158,0,0,0]; EC=[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1]; Jensen gaps g=[0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0]; Σμ=1.6558385738039125,Σg=.0271133288668336=R2−R_J. Correct distributions have interior 2–3 C atoms, no C=1/7 atom (supports/probs in w2). **w1_Yidist output INVALID (negative Y means, EC>1 for i≥1), not corrected before finalization and not used.** w2/w3/w5 provide correct values.

Sharp envelope: Y∈[0,L=ln7], G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)], d=L−μ, a=μ−v/d, extremizer two-point {a,L} with P(L)=v/(d²+v); verified sharp, G≥0,G≤actual gap. G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0]; **ΣG=.015618537452138882**; actual gaps exceed by .011494791414697 (42.4%). w5 earlier G with wrong L=.5888626 (ΣG .025096188, positive bound +.0042736) was retracted; corrected L=ln7 matches w2/w3. **Tests:** −R_J=.020822570099730; ΣG−(−R_J)=−.005204032648<0 ⇒ **FAIL c=0**; c0=R2/9=.0006989731963448; −R_J+c0n=.0271133288668; margin −.0114947914147<0 ⇒ **FAIL c0**; c_env=(ΣG+R_J)/9=−.000578225850<0; R_J+ΣG=−.005204032648<0 negative/trivial lower bound (actual R2 .006290759). Mean+variance marginals alone insufficient; higher moments/support needed; G not jointly convex (Hessian indefinite;332/1000 midpoint violations). Flattening w4: 14,042 evals; best R2 baseline, R2_lower_count0,negative_R2_count0,gap_lower_count1. Best gap .017078442202 (<.027113329) at shear φ=[[1,5],[3,3],[4,1]] rows [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],D/A33,E2.534639520717,target1.492554432836,C.197507888236,EC[.665230240,.835271315,.617637758,1,1,1,.587847183,1,1],gaps[0,.002328932,.014749511,0,0,0,0,0,0]; but R_J+.108207721679,R2+.125286163881,R_phi+.483797849567,R_full+.129422322167 — gap lower but R2 much worse. R_phi-min perm[6,1,0,2,3,4,5,7,8] gap .091929389 high. w5 final audit pass true,audit_complete true; verified baseline moments,correct G/sharpness,ΣG,tests,w4 candidate; discrepancies w1 invalid and own corrected L. Float64 finite sums,no exact interval/rational cert; no finite-only Θ claim.

## Key results
- w1: intended Y_i distributions but output INVALID/uncorrected (EC>1,negative means); not used.
- w2: correct moments/Cdist; sharp G via grid LP/dual; ΣG=.015618537452; both tests fail; c_env<0.
- w3: sharp G formula/extremizer/Chebyshev/equality; not jointly convex; loss42.4%; cannot certify c>0.
- w4: 14,042 flattening evals; best gap .017078442202 candidate R2 .125286164 worse; baseline best R2; no R2 lowering/negative.
- w5: final audit pass with corrections; verified baseline/G/tests/w4; flagged w1 invalid and own earlier L error retracted.
- Lead: found w1/w5 errors; synthesis/report.

## Blockers
Mean+variance envelope fails c=0 and c0; c_env<0; loss42.4% from higher moments/support; actual distributions interior no C=1/7; G not jointly convex. Flattening gap reduction raises R2. w1 invalid output uncorrected. No higher-moment/all-n bound; no exact certificate; no R2≤0; no finite-only Θ claim; corridor unchanged.

Files: PHASE31_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_Yidist/ (INVALID warning),
w2_envelope/, w3_envelope_theory/, w4_flattening/, w5_phase31_audit/.
