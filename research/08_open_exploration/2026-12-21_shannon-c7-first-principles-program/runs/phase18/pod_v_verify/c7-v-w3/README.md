# c7-v-w3 — Phase-18 independent adversarial audit: R_full IS valid (Phase-17 error corrected); R_J/R_full searches stay ≥H/H×H; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-125`.
**Write scope:** `runs/phase18/pod_v_verify/c7-v-w3/` only (phase0–17 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase18 dirs pod_s_spectral,pod_e_entropy,pod_v_verify; **pod_l_lower ABSENT**. Pod S/E root PHASE18_RESULTS/README absent at close (worker outputs/READMEs only).

## CRITICAL CORRECTION — R_full IS valid lower bound; my Phase17 verdict retracted
- C_full=Σ_x p_x C_x=E_q[Σ_y K_x(y)²]=m^-2Σp_xp_y²W²; R_full:=−ln C_full−target.
- Fixed x: H(K_x)≥−ln C_x (Rényi-2≤Shannon); average H(Y|X)=Σp_x H(K_x)≥E[−ln C_x]≥−ln E C_x (Jensen)=−ln C_full ⇒ **R_full≤H−L valid**.
- R_J=Σ−ln(E C_i)−target≤R2 valid per-level Jensen. R_full/R2 NOT universally ordered: Pod E w5 abstract witness R_full=4.4394116019>R2=.0172964913; w3 joint q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−ln C_full=−.056048 ⇒ R_full−R2<0 (R_full<R2). Both valid; earlier w3 "counterexample to R_full≤R2" sign reversed. **My Phase17 audit wrongly called R_full not valid; retract.** Window points all tested R_full≤R2 but not universal.

## Known values — min both H .0812512111; H×H double
- H n3 u1 R_J=R_full=.08125121108865,target .4500370470057,H×H .1625024221773=2H.
- R_J/R_full: p1 .2049999034/.2049999034; p2 .2346965315/.2609146756; p1⊗p2 .4396964349/.4659145790; p2² .4693930629/.5218293512; p1⁴ .8199996136/.8199996136; Hs=.6 .16662106 both; uniform .70359941/1.40719882/2.11079823 both; S62 .21074461/.24157123; S65 .23244166/.25948500; p* .25273391/.23834819; S20 .19338871/.21028498; BranchA .20850467 both. All positive; p2 Rfull>RJ,p* Rfull<RJ,H/p1/uniform equal. Tensor additive; w5 verifies.

## Optimization — no feasible below-H/negative
- Pod S w1 P3 face dim218: SLSQP R_J fun .081251211036 (~5e−11 below H) has p_min=−2.01e−13 negative = infeasible numerical slack, NOT counterexample; Rfull H_eps1e−3 .08243865>H. 12 random vertices min RJ .48490059/Rfull .41243504; H-to-vertex slopes min RJ1.64067/Rfull1.04471; H-to-uniform slopes RJ2.19117/Rfull1.18632 positive.
- Pod S w3: 12 n3 vertices min RJ .50921057/Rfull .47428273; 60 mixtures min .57579958/.49898016; coset lines min H endpoints; n6 saved RJ baseline .1625024,mix .944454>baseline. Pod E w4 192 rows (60 n2+25 n3 LP vertices/mixtures/products/n6): min both H .0812512111; any_RJ_le_zero=[],any_Rfull_le_zero=[]; n2 vertices min .29334439/.26174244; n3 min .4875928/.454166.
- n6/products/rays: H×H .1625024; p1^4 .81999961; p2² .46939306/.52182935; p1²⊗p2 .64469634/.67091448; S20² .38677742/.42056996; additive positive. p_outer Rfull2.1847505; ray slopes Rφ9.808188,R2 2.560748,RJ2.191171,Rfull1.186316 positive finite (φ barrier absent). Pod E w4 n6 Rfull coset mixes .163888/.176515/.235915/.586117/.865219≥base; uniform mixes .163222/.169894/.203830/.489126/1.192521/4.221596≥base. Dense n6 outer RJ not computed. No feasible below H/H×H or R_J≤0/R_full≤0 found; samples only/no global proof.

## Uniform/Theat status
No uniform R_J/R_full/R2/Rphi≥cn; tensor only products; per-coordinate fails H deterministic levels; no KKT/potential/induction bound; no certified global counterexample; Pod L absent; roots absent at close; no Θ(C7) proof/theta-tightness; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## Deliverables
- `submission.json` —4 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p18_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p18_receipts.{json,out}, phase18_pods_poll.log.

**Bottom line:** R_full valid via full-row Rényi-2+Jensen (my Phase17 error retracted); R_J valid; not ordered vs R2 (abstract Rfull>R2; w3 example Rfull<R2). Known min both H .0812512111; H×H double. Pod S/E optimization/searches all ≥H/H×H positive; only infeasible SLSQP slack 5e−11 below H; no R_J≤0/R_full≤0; no global proof. Pod L absent; no Θ(C7) proof; corridor unchanged.
