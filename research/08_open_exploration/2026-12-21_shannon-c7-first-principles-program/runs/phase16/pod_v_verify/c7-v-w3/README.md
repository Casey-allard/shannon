# c7-v-w3 — Phase-16 independent adversarial audit: R_rep identity REFUTED; actual Jensen collapse positive empirically; Rphi/R2 search no lower than H; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-119`.
**Write scope:** `runs/phase16/pod_v_verify/c7-v-w3/` only (phase0–15 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase16 dirs: pod_e_entropy,pod_s_spectral,pod_v_verify; **pod_l_lower ABSENT**. Pod E root present; Pod S root PHASE16_RESULTS absent at close (worker outputs only).

## R_rep identity REFUTED at p2
- Proposed `E_q[Z]=m^{-2}Σp_xp_y²W_xy²`, `Z=∏C_i`: **FALSE**. p2 n2 u1 actual **.6174995000400596** vs candidate **.6129735245949441**, diff **.004525975445115** (~.74%, actual>candidate). w2 fails43/51 (holds8: p1,p1²,p1³,uniform n1–3,H u1,Hdef); w4 corrected fails11/22 (p2,p1⊗p2,S62,S65,p*,S20,p2²,p1²⊗p2,S20²,K⊥); w5 confirms.
- Candidate is expected **full-row collision** `Σ_x p_xΣ_yK_x(y)²=E_q[∏_i q_i(Y_i)]`, not product of conditional collisions. w3 n2 covariance diff `−Cov(c2,q1)`. Actual>candidate at failures ⇒ `−ln(candidate)−target` overestimates R_rep; not valid substitute. Equality n1,H,uniform,p1 powers,product-symmetric only.
- w4 transient draft briefly showed impossible EZ>1 (p1 3.094,H×H829.7,negative R_rep); overwritten corrected; ignore draft.

## Actual sequential R_rep/R2 — positive tested, uniform proof open
- `R_rep=−ln E[Z]−target ≤ R2=E[−lnZ]−target`; hierarchy R_rep≤R2≤Rphi≤H−L valid. Jensen gap0 at H/Hdef/H×H/uniform/p1 powers; p2 .05791058,p1 .05896312,p* .11557578,p2² .11582117,p1²⊗p2 .17583683,max p1⁴ .23585249.
- All tested positive; **min R_rep=.08125121108865 at H n3 u1=EZ .5878471827791362=R2**; H×H .16250242217731=2H; Hdef .16662106;n2 S20 .20374654;p1 .2049999034;p2 .25355816187218;S62 .23303594;S65 .25151389;p* .22822529;uniform n1/2/3 .70359941/1.40719882/2.11079823. w2 51/w4 22/w1 29; w5 PASS.
- No R_rep≤0; **no uniform proof R_rep/R2/Rphi≥cn; no certified counterexample**. Uniform R_rep would imply R2,H−L gap, conditional Θ<θ via TRMI; negative R_rep kills only stronger Jensen relaxation.
- **Tensor valid:** Z multiplicative independent ⇒ E Z multiplicative; R_rep,R2,Rphi,Jensen additive. Verified H×H .162502422=2H; H³ .24375363,H⁴ .32500484,p1⁴ .81999961,p1⁵ 1.02499952,p1⁶ 1.22999942,p2² .50711632,p2³ .76067449,p1²⊗p2 .66355797,p1²⊗p2² .91711613,H⊗p1 .28625111,H⊗p2 .33480937,S20² .40749308,uniform linear.

## Pod S Rphi/R2 optimization — H lowest observed, no global proof
- w2 80 random vertices+mixtures: best_Rphi=best_R2=H, **Rphi .1524906629538,R2 .08125121108865**,target .4500370470057; product n6 .3049813259076. All8 hyperplanes same H; mix8 Rphi1.23–1.68>H. w1 25 random vertices Rphi .777–.888; mixture min .316116>H. w3 random n3≥.8116, mixtures higher.
- w5 independent audit H EH .7440716823762,Rphi .1524906629537,R2 .0812512110887,H−L .2940346353705,chainres −1.7e−16; matches; feasible local mixes increase both (+.007835 uniform t.001; +.006392 sparse t.001); PASS. w4 raw tangent Hessian negative/zero modes not feasible counterexample (raw d outside H support p<0); local min along tested directions only; no global certification.
- No Rphi≤0/below-H counterexample; no uniform proof; no certified-global minimizer; Pod S root absent at close.

## Deliverables
- `submission.json` — 5 candidates, 6 errata.
- `submission.md` — full report.
- `scripts/` — audit_p16_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p16_receipts.{json,out}, phase16_pods_poll.log.

**Bottom line:** Pod E R_rep identity false at p2 (.6174995 vs .6129735 actual>cand); candidate overestimates R_rep. Actual sequential R_rep positive all tested min H .081251211=R2; Jensen verified; tensor additive; no uniform proof. Pod S Rphi/R2 searches/all hyperplane dirs/mixtures stay above H .152490663/.081251211; no counterexample/global proof; raw Hessian not feasible. Pod L absent. No Θ(C7) proof; corridor unchanged.
