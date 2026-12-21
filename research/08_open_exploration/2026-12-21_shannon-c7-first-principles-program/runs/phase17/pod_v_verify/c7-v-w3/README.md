# c7-v-w3 — Phase-17 independent adversarial audit: n6 nonproduct R_phi/R2 all above H×H; R_J valid but unproved; R_full not valid; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-122`.
**Write scope:** `runs/phase17/pod_v_verify/c7-v-w3/` only (phase0–16 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase17 dirs: pod_s_spectral,pod_e_entropy,pod_v_verify; **pod_l_lower ABSENT**. Pod E root present; Pod S root PHASE17_RESULTS/README absent at close (worker outputs only).

## Pod S n6 nonproduct evaluations — all above H×H, no counterexample
- Baseline H×H support2401: **Rphi=.3049813259076,R2=.1625024221773**,target .9000740940114.
- w1 coset mixes support4753/4802: t=.5 Rphi1.086573/R2.916790; t=.9/.1 .622491/.398152; all > baseline.
- w2 QxH direction(1,2,4) support4459: t=.1 .570842/.353864; t=.5 .955650/.781306; QxQ t=.5 1.086573/.916790.
- w3 exact mixes t=.5 Rphi1.086573–1.201246,R2.916790–1.029190.
- Outer p_outer uniform H6=ker(1,2,3,1,2,3),support16807,nonproduct feasible P6: t.001 **Rphi.312993/R2.165283**; t.01 .365360/.190331; t.1 .710510/.442205; t.5 1.776282/1.511383; t1 2.460887/2.301911; strictly increase/positive; slopes t.001→0 Rphi≈8.0118,R2≈2.7807 positive. w5 evaluator HxH/p1⊗6/random small supports independent match; PASS; no below baseline/negative found. Samples only; no global lower bound beyond H×H; no counterexample.

## Structure/barrier/Hessian — valid theory, no global proof
- P6 rank W6=15625, affine dim102024, support HxH2401, outside115248, HxH vertex; product tangent dim436, nonproduct complement101588. p_outer in P6 verified coset weights equal m=theta^-6=.0007498995262.
- HxH deterministic levels i=1,2,4,5 C_i=1. Near C=1, φ(C) derivative −∞ wrt C; one-large+six-small minimizer: φ(1−ε)=(ε/2)(1+ln(12/ε))+O(ε²lnε) (w4 ln(2/ε) subleading constant; leading (ε/2)ln(1/ε) positive divergence same). Generic outside mass ε_i(t)=a_i t+...,a_i>0 ⇒ **Rphi right derivative +∞ positive barrier**, not descent; Rphi not C² at HxH, no finite Hessian.
- R2 deterministic levels derivative −C_i'(0)≥0; nondeterministic i=0,3 open in w4; w1 outer R2 slopes finite positive (~2.78 t.001), all t increase. Interior .99H+.01uniform Hessian indefinite (Phase16); raw tangent steps p<0 invalid; naive convexity/positive-Hessian proof fails. HxH local tested directions only; no global certification.

## Pod E R_J valid Jensen intermediate — positive tested, uniform open
- Per-level Jensen E[−ln C_i]≥−ln E C_i ⇒ **R_J:=Σ−ln(E C_i)−target ≤ R2**. Hierarchy R_rep≤R2≤Rphi≤H−L plus RJ≤R2; **RJ not comparable R_rep**: p2 RJ.234697<Rrep.253558; p* RJ.252734>Rrep.228225; H/p1/uniform equal.
- All four positive all tested; **min RJ=.08125121108865 at H n3 u1=R2=R_rep**; p1 .20499990,p2 .23469653,p1² .40999981,p1³ .61499971,p1⊗p2 .43969643,Hs=.6 .16662106,S62 .21074534,S65 .23244166,p* .25273419,S20 .19338871,BranchA .20850467,uniform n1/2/3 .70359941/1.40719882/2.11079823. w2 53/w1 32/w4 22/w5 19 positive; my audit recomputes from E C levels.
- **No uniform/induction proof**; per-level deltas negative some rows (H late −.150012 each; S62 last −.00838; S65 last −.01279; etc), prefix sums positive empirical only; grouped H late −.300024.

## R_full unproved/not valid; induction open
- R_full:=−ln C_full−target with C_full=m^-2Σp p²W² positive tested and aggregate R_full≤R2 held32 rows, but **per-x inequality fails at p2 for11/21 x** (x4 .9101<.9889; x17 .9986<1.0234; x44 .7876<.8483; x48 1.4846<1.5259); w3 arbitrary-joint counterexample q1(.9,.05,.05),c2(.9,.5,.5),C1=.815 gives E lnZ−ln C_full=−.056048 (fails). Unproved candidate only; do not cite as bound.
- No slicing/chain/per-coordinate/prefix potential/KKT(~1e−16)/tensor induction proof; KKT no lower bound collision; nonlinear vertices p2/S62/S65; no certified global counterexample to RJ/R2/Rphi.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p17_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p17_receipts.{json,out}, phase17_pods_poll.log.

**Bottom line:** n6 nonproduct Rphi/R2 all above H×H .304981326/.162502422 (outer p_outer t.001 .312993/.165283,t1 2.460887/2.301911); no descent/counterexample; +∞ Rphi barrier positive, R2 finite positive slopes, Hessian nonexistent/indefinite; no global proof. RJ valid Jensen positive min H .081251211, not comparable R_rep, no uniform proof; R_full invalid per-x/arbitrary-joint; no induction proof. Pod L absent; no Θ(C7) proof; corridor unchanged.
