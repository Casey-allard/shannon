# c7-v-w3 — Phase-21 independent adversarial audit: full586 Handelman sampled-infeasible with robust numerical Farkas; no SOS/primal certificate; no Q<0; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-133`.
**Write scope:** `runs/phase21/pod_v_verify/c7-v-w3/` only (phase0–20 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase21 dirs only pod_s_spectral,pod_v_verify; pod_e_entropy,pod_l_lower ABSENT. Pod S root PHASE21_RESULTS/README absent at close—worker outputs only (w1–w5).

## Orbit counts verified
Group F7³⋊(C2³⋊S3) order16464; orbit counts degree≤3 [1,1,20,564] total586; orbit size sums [1,343,58996,6784540]; raw degree3 monomials6,784,540; cumulative≤3=6,843,880=C(346,3). w1/w2/w4 agree.

## Full586 Handelman LP — INFEAISIBLE on samples; robust numerical Farkas (not exact/global proof)
- w1 full586 (180 train+40 test): HiGHS M_train c=q,c≥0 INFEASIBLE status2/model8; rank137; Farkas min bTy=-.002835554827,min ATy=-1.73e-18,||y||11.8259;42.38s.
- w2 full586 independent (140 random P3): A140x586 rank137,svmax16.806,svmin1.40e-16; primal INFEASIBLE status2; raw Farkas q.y=-.0013078848842,min ATy=-8.67e-19.
- Rounded rational y_num/1000 (max|y|1,l1=108.266): q.y=-.001223983704295<0,min ATy=+1.184395179073e-9>0. My independent recompute from saved handel586_A140.npy/q140.npy/y_num matches exactly; q actual range1.2514463–1.2658223 all positive.
- Scope: error bounds epsq<1.13e−5,epsA<1.09e−11; if floats accurate within margins same y certifies exact sampled infeasibility => NO global degree3 586-orbit Handelman representation with c≥0. NOT exact rational/interval proof (samples/q floats), NOT Q<0 counterexample, degree3 orbit-sum ansatz only; degree4/SOS open. w2 README calls robust numerical obstruction not rigorous global proof.
- Doc mismatch: w2 README q range [.0022,~.85] vs actual saved range1.2514–1.2658; use saved A/q; Farkas holds on actual. w1 full586 test40 not used; train infeasibility sufficient.

## Other attempts — NO certificate
- w1 restricted41 (const+20 pair orbits+1 p_i³+19 offdiag ordered) train300 INFEASIBLE but dual_error matmul bug => no Farkas restricted.
- w2 degree2 (22 orbit vars,39 samples) INFEASIBLE; Farkas q.y=-.869526957562,min M^Ty≈−3.9e-18; finite sampled degree2 only.
- lead_full586_lp status4 Unknown/primal Infeasible; failed solve.
- w4 rank eval600 points rank137(tol1e−10)/121(tol1e−7), nullspace449; least-squares coeff min−209.3,max+195.2,nneg296,npos290,resid7.3e−14 — not certificate; 'unique least-squares' invalid rank-deficient.
- NO PSD/Gram/SOS SDP run; NO primal c≥0; NO degree4; NO rigorous global objective/dual gap; w5 stale pass:false no cert. Degree3 route numerically obstructed.

## Q_C0* counterexample/local
- w3 SLSQP: H stays .002224761133,minp0,Rfull .08125121; uniform .856718363; random_vertex_1 min .270833254>0,minp0,Rfull .276956; any_Q_negative False.
- Known Q_C0*: H/p_outer .002224761133; p1 .0133502148;p2 .1616844832;p1³ .6075706914;p1xp2 .4632692108;uniform .856718363;HxH .1505917187.
- H first-order tangent LP min grad·d=+2.5146266578>0; no separating direction/Q<0/global interval B&B. Local/no counterexample only; global Q≥0 open.

## Deliverables
- `submission.json` —4 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p21_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p21_receipts.{json,out}, phase21_pods_poll.log.

**Bottom line:** Full586 degree3 Handelman orbit-sum LP sampled-infeasible in independent w1(180)/w2(140); rounded y/1000 verified q.y=−.0012239837<0,min A^Ty=+1.1844e−9>0,rank137 => robust numerical obstruction to degree3 orbit-sum certificate if float samples accurate; not exact/global proof, not Q<0. No PSD/Gram/SOS/primal/degree4 certificate; w1 restricted dual_error; w2 degree2 finite only; w4 rank137 nonunique. Q local H .002224761, random .270833>0, H first-order positive; no counterexample. Pod E/L absent; Pod S root absent close; no Θ(C7) proof; corridor unchanged.
