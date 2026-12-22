# c7-v-w3 — Phase-31 independent adversarial audit: collision-variance envelope G valid but certification lower bound NEGATIVE (−.005204); w4 14,042 evals no R2/Rphi≤0; w1 Y-distributions INVALID; w5 incomplete; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-163`.
**Write scope:** `runs/phase31/pod_v_verify/c7-v-w3/` only (phase0–30 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase31 dirs pod_s_spectral,pod_v_verify; pod_e_entropy and pod_l_lower ABSENT. Pod S root PHASE31_RESULTS absent close—worker outputs only.

## Collision-variance Jensen-gap envelope — valid derivation, NEGATIVE certification
Correct independent baseline EC=[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1], Elog=[.4304494072,.2010158040,.5101149408,.2007069200,0,.3135515017,0,0,0]; R2=.006290758767,R_J=−.020822570100,target1.649547815037. Identity R2=R_J+Σgaps holds; ΣElog1.655838573804,Σ−lnEC1.628725244937,gap sum .027113328867.
G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)],d=L−μ,L=ln7; my recompute G=[0,.001449770685,.009806298213,.000440203380,0,.003922265174,0,0,0],ΣG=.015618537452; each G≥0,≤actual gap; matches w2/w3 to1e−11. Certification bound R_J+ΣG=−.005204032648 NEGATIVE; c_env=(ΣG+R_J)/9=−.000578225850 NEGATIVE; captures only57.6% of gap, shortfall .011494791415. Mean+variance marginals cannot certify R2>0 at baseline; valid negative result, not proof/cert. w3 G not jointly convex (332/1000 violations).

## w4 flattening/local search
tested14042 (15.08s), negative_R2_count0, R2_lower_than_baseline_count0, gap_lower_than_baseline_count1. best R2 baseline .006290758767 positive; best Rphi .464045191372 positive; best gap K[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]] A33,R2.125286164,RJ.108207722,Rphi.483797850,Rfull.129422322,gap sum .0170784<baseline but R2 positive. No R2/Rphi≤0; sampled only.

## w1 Y-distributions/cumulants — INVALID OUTPUT
EC_i=[.6502168169,2.2757801921,5.6375011373,8.7420695173,23.0,19.4359267126,39,39,39] — eight>1 impossible for C_i=Σq²≤1; mean_mu levels1–8 negative; many variance0; sums R2=R_J=−23.032311598,Rphi=−1.115222881; own verification EC_max_abs_diff_to_expected=38.0. MUST NOT USE w1 cumulants/distributions. Correct independent w5 baseline moments: level1 Y mean.201015804,var.004798711,κ3.000480695,κ4 7.11797e−05; level2 mean.510114941,var.029922283,κ3−.01292757,κ4 .00682728. w1 process still running at close; current output erroneous.

## w5 audit — INCOMPLETE
verify pass:false,audit_complete:false; discrepancies w1 erroneous must not be used; w4 had only script at audit time. w4 output later appeared valid no R2 negative but w5 not updated. phase31_audit.json baseline independent moments only; no final PASS/certificate.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p31_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p31_receipts.{json,out}, phase31_pods_poll.log.

**Bottom line:** Envelope valid but lower bound R_J+ΣG=−.005204033<0 (c_env−.000578226<0; captures57.6% gap) cannot certify R2>0. w4 14042 evals no R2/Rphi≤0 (best R2 baseline .006290758767,best Rphi .464045191372 positive). w1 Ydist/cumulants INVALID (EC>1 eight levels,R2−23; must not use); w5 pass false/incomplete flags w1/w4-absent; w4 output later valid but not re-audited. Pod S root/Pod E/Pod L absent; no R2/Rphi proof/cert; no Θ(C7) proof; corridor unchanged.
