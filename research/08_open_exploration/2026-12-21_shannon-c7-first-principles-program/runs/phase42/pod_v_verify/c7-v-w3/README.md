# c7-v-w3 — Phase-42 independent adversarial audit: actual P4 random LP vertices saved/verified feasible support625 full-rank (R2 .904–1.042,Rphi1.118–1.225 far above targets); w1 status−1 evaluator bug not solver failure; P5 random vertices absent; w3 P4/P5 crystals NONvertices; no drop/negative; w4 empty; w5 early; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-196`.
**Write scope:** `runs/phase42/pod_v_verify/c7-v-w3/` only (phase0–41 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase42 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE42_RESULTS absent close—worker outputs only. Pod E not audited.

## w1 saved P4 vertices valid; status−1 evaluator bug
w1 records status−1 divide-by-zero NOT solver failure: two vertex npy saved. Root cause pn_lib eval_pn digits_n mutates supp in place (w2 fixed supp.copy()); EC zero→np.log(EC) warning under -W error overwrote rec losing LP status/objective. My independent corrected eval: gaussian support625,min0,sum1.00000000000006,A_resid2.45e−15,A_supp_rank625 full,maxrowres5.2e−12,Ea1.5529754434,target.9144891663,Cfull.1951611431,EC[.5006194709,.5786073256,.7044820808,.8904151108],RJ.7909109566,R2.9480951143,Rphi1.1609740943,Rfull.7194405206. sparse support625,A_resid6.90e−16,A_supp_rank625,maxrowres9.63e−13,Ea1.4647500960,target.8625365583,Cfull.2360412577,EC[.5162445806,.592756,.75234,.875185],RJ.7394967575,R2.9043275736,Rphi1.1181615383,Rfull.5812121102. Both feasible vertices; H−L4=2.986593046; all high positive far above n9 .006290758767/.429682791149,n3H .081251211/.152490662,n6 minima; no drop/counterexample.

## w2 P4 vertices current24; P5 not sampled
w2 fixed evaluator n4 current24 attempts ALL status0 success support625; R2 min .9066738747201755,max1.042005556131186; Rphi min1.1167810152488906,max1.225357495389916; A_resid≤3.74e−13; attempts_seconds≈44.9; saved first2 match my independent to1e−12. All high positive far above targets; no drop/no R2/Rphi≤0. n5 attempts EMPTY (0 vertices); only known line L1230 support2401 R2 1.4884500327,Rphi1.6323564451,RJ1.4884500327,Rfull1.4884500327,A_resid2.6e−18,sum1; P5 random vertex sampling NOT completed.

## w3 theory valid; P4/P5 crystals NONvertices (unlike P6)
P4 N2401,rank625,kernel1776; P5 N16807,rank3125,kernel13682; sum implied. Uniform crystals support343(n4)/2401(n5) NOT full vertices: dim1 hitting lines128(n4)/1360(n5); cosets disjoint from B^n exist n4 cosets_hit min245/343/disjoint max98,k=[1,0,2,3]; n5 min1225/2401/disjoint1176,k=[1,0,0,2,3]; W_n|H not injective,kernel q supported H Wq=0 exists ⇒ interior feasible points higher-dim faces. Generic vertices support625(n4)/3125(n5); random objectives likely larger D/R2/Rphi; no crystal normal cone. Known prior n4/n5 products only: H×p1 n4 R2 .3452142373/Rphi.4804475951; H×p2 n5 .3927199572/.5841760139; p1^4 R2 .82,p1^5 1.025. No global proof.

## w4/w5
w4_mixtures_opt outputs EMPTY only scripts/process running; no independent vertices/mixtures/minima/drops. w5 early pass FALSE,audit_complete FALSE,core_checks_pass TRUE: known P4/P5 targets recorded; reason no Phase42 w1/w2/w4 matrix A/LP/mixture/w3 outputs at audit time; discrepancies no worker outputs. Later w1/w2/w3 appeared; w4 absent; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p42_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p42_receipts.{json,out}, phase42_pods_poll.log.

**Bottom line:** Actual P4 random LP vertices obtained! w1 two vertices feasible/support625/A_supp rank625 full, independent R2 .948095114/.904327574,Rphi1.160974094/1.118161538,Rfull.719440521/.581212110 high far above n9/n3H/n6 targets. w1 status−1 evaluator bug (digits_n mutates supp), w2 fixed current24 attempts all status0/support625,R2.906674–1.042006,Rphi1.116781–1.225357,A_resid≤3.74e−13,no drop/negative. P5 random vertices NOT sampled (attempts0 only known line R2 1.488450033/Rphi1.632356445). w3 P4/P5 theory valid crystals support343/2401 NONvertices via dim1 disjoint cosets/kernel q; generic vertices support625/3125. w4 outputs empty; w5 early pass false/incomplete/core true. No R2/Rphi≤0/drop verified; Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
