# c7-v-w3 — Phase-26 independent adversarial audit: universal X-slice superadditivity REFUTED (negative D and R_J arbitrary p); equality partial; Pn positive empirically; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-148`.
**Write scope:** `runs/phase26/pod_v_verify/c7-v-w3/` only (phase0–25 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase26 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE26_RESULTS/README absent close—worker outputs/READMEs only. Pod E slicing not audited separately.

## Universal superadditivity REFUTED for arbitrary p
D=R_J(p)-Σw_a R_J(p_a).
- Lead witness n2 p len49,sum1.0000000000000002,min8.58e−37/nonnegative,nz49(support>1e−14=41): R_J=.1917530157302,weighted slice .2404295734039,D=-.0486765576737<0,EC[.9853517585,.7100181376]. w5 independent evaluator matches R_J/EC/weighted/D; pass:true,audit_complete:true,discrepancies[]. My audit checks p probability and signs.
- w1 n2 search959:52 negative,minD=-.0909493223558 (R_J .256886831573,slice sum .347836153929,EC[1.0,.6190514850],support5); n3 search494:38 negative,minD=-.06873338255945 (R_J .194271037838,slice sum .263004420398,EC[.9502849361,.7314737026,.9721987189],support5); maxD .7035994;90 violations saved;n4 not attempted.
- w4 arbitrary p: R_J=-.0002761576276<0,weighted slice1.503e−6,D=-.0002776608935<0,EC[.9982062728,.9999911784],E=.0035327718. R_J itself not universally nonnegative arbitrary p.
- Consequence: arbitrary-p inequality and all-n slicing induction using it INVALID; witnesses not constrained P_n.

## Equality partial; crystals excluded P_n
- Independent-support crystals (delta/max independent sets C7^n arbitrary weights): rows deterministic C1,E0,target0,R_J0,slices independent => D0. w2 sizes n1=3,n2=9,n3=27; random weights R_J/D≈0.
- Single-slice δ_a⊗q: only one nonzero first coord => w_a1,p_a=q,D0 exactly,R_J=R_J(q)>0 (n2 δ_a⊗p1 RJ.2049999034,D0;n3 δ_a⊗p2 RJ.2346965315,D≈5e−16). Equality not only crystals.
- Crystals excluded P_n: independent support would make Wp zero outside S contradict Wp=theta^-n1>0. w3 support residual LBs n2 .0091480277,n3 .0029187369; mixtures D→0 only as residual→crystal residual (.060054 n2,.012872 n3). No P_n equality found; classification not exhaustive.
- P_n known strict surplus empirical: H .081251211,p1² .205,p1³ .205,uniform2 .703599,HxH .08125121,S62 .067947. w3 tradeoff p2 D .1142147→0 at crystal; H .081251→0 at crystal; no D≤0 inside P_n found.

## Other
No Phase26 Pod S P2/higher-degree cert/optimization outputs; carried Q/R_J known positive; no Q<0; Pod E not audited.

## Deliverables
- `submission.json` —4 candidates,4 errata.
- `submission.md` — full report.
- `scripts/` — audit_p26_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p26_receipts.{json,out}, phase26_pods_poll.log.

**Bottom line:** Universal X-slice superadditivity refuted arbitrary p: lead D-.04867656 (w5 verified), w1 n2 minD-.09094932(52/959 neg),n3 minD-.06873338(38/494 neg),90 witnesses; w4 arbitrary p RJ-.00027616<0. Equality D0 for crystals (excluded Pn) and single-slice δ_a⊗q(RJ(q)>0); Pn known strict positive surplus empirically, no Pn equality/counterexample; tradeoffs only toward crystals. Universal slicing induction invalid; no P2/higher cert phase26; Pod S root/Pod L absent; no Theta proof; corridor unchanged.
