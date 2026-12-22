# c7-v-w3 — Phase-48 independent adversarial audit: NO Rphi≤0 / NO genuine Rphi below n9 .429682791149 over tested n9 coset-simplex searches. w2 9 planes sparse best all δ0 vertices,C1 .42968279113892316/R2 .26145148765148; w4 six planes3168 evals all342 δ0 ray slopes positive (local only); w4 JSON below_n9 true is 4.2e−15 ROUNDING ARTIFACT (weights deviation≤1e−14),not a drop. w3 KKT/nonconvex/Rphi≥R2/chord valid but no uniform lower bound/global proof. w1 absent; w5 early. No Θ counterexample/proof; corridor unchanged.

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-214`.
**Write scope:** `runs/phase48/pod_v_verify/c7-v-w3/` only (phase0–47 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase48 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE48_RESULTS absent audit close. Pod E not audited.

## Independent C1 vertex check
C1 K rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]: rank3(n9 K dim3),hitting all342 nonzero F7^3 bad0,direct D9 enumeration D41,Z2.4159773526158603,Ea2.901287858253707,target1.708459928276,Cfull.18988901942754208,R2=.2614514876514813,Rphi=.429682791149131,RJ=.2026295731376715,Rfull−.047144442520557606; matches w2 .429682791138923/w3 .42968279113892316 within1.02e−11 float tolerance.

## w2 9-plane simplex search valid sampled; no below/no global
9 planes C0–C4+4 lowest-Rphi common-base shears. Per plane~347–359 evals,total~3180 eval~15s:14 random pair-difference continuous t golden/grid,sparse Dirichlet supports k2,3,5,10,20,50,local coset swaps,SLSQP k5 support maxiter8(success nit2–5,objective≥vertex). Every best q={0:1} vertex; no interior improved any vertex. Vertex Rphi/R2: C1 .429682791139/.261451487651; common_s1_2,s6_5 .477095115040/.194811174010; C3 .480685241416/.111998319064; C2 .481310713521/.271504684115; common_s2_5,s5_2 .482648522204/.134593782962; C4 .483797849572/.125286163881; C0 .516431574791/.006290758767. best_global C1 vertex .42968279113892316. Flags no_Rphi_below_target True,no_Rphi_nonpositive True. Coverage sparse only NO dense343 SLSQP,only14 random pair dirs/plane not all342;SLSQP success nit2–5 local only;no global cert.

## w4 independent simplex search; below flag ROUNDING ARTIFACT
6 planes C1,C0,shear(1,2),(2,5),(0,0),(1,3); baselines C1 Rphi .429682791149131,R2 .261451487651482; C0 .516431574789007/.006290758767103; shears .477095115039/.194811174010,.482648522204/.134593782962,.483797849567/.125286163881,.498438180266/.077958686464. All342 δ0 directional derivatives ε1e−4 strictly positive per plane; min slope8.9063/4.8549/7.2004/5.1344/4.9819/6.2638;negative_count0 all⇒strict first-order local min along every ray. Random sparse Dirichlet k2–8×30+Nelder-Mead k2,3,4 no lower Rphi;3168 evals,wall37.9s;dense k343 not run/no global proof. JSON best_Rphi .4296827911491268 support[0,231],weights[0.9999999999999943,5.6863858855403986e−15] essentially δ0; JSON below_n9_Rphi TRUE is 4.2e−15 ROUNDING/FP ARTIFACT vs baseline .429682791149131,weights deviation≤1e−14—NOT genuine drop; README says no Rphi below .429682791149,no Rphi≤0,no R2≤0. Do not cite flag as drop.

## w3 theory valid local/inequality; no uniform lower bound
q∈Δ343,p_q(y)=q_{Ky}/|H|; vertices q=δ_c translations of δ0,metrics identical for fixed K. KKT δ0 tangent e_g−e0 sampled slopes positive;all342 pair midpoints minima at vertices prior grid;C0 direction t1e−6 R2 .00629332671,Rphi .51644416987;t.01 .03197866/.56407546 positive;C1 positive slopes. Nonconvex q→R2/Rphi:pair midpoints/interior humps far above tied vertices;interior dips not excluded by convexity,scans found none. Rphi≥R2 pointwise(phi≥−lnC),equality uniform conditionals;gap doesn't prevent Rphi min;negative-R2 n12 still Rphi positive. Chord lower bounds support≤3 but expectations depend q-dependent EC;no uniform lower bound over all q;no all-n/global proof/cert.

## w1/w5/root/Θ
w1 outputs ABSENT/no w1 dir—no w1 candidates. w5 early pass FALSE,audit_complete FALSE,core true: known n9 coset-simplex vertex baselines C0–C4 only; reason no Phase48 w1/w2/w4 low-Rphi q candidates or w3 KKT/convexity/structural outputs at audit time; discrepancies no Phase48 low-Rphi q candidates/continuous claims/w3 structural claims audited;w2/w3/w4 later appeared;w5 not updated;no final PASS/cert. PodS root absent audit close;PodL absent;PodE not audited; NO Rphi≤0/no genuine below n9/no global lower bound/no Θ counterexample/proof;no asymptotic/all-n proof;corridor unchanged;α(C7^4)=108 never upper (108≤α≤112,Lean114).

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p48_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p48_receipts.{json,out}, phase48_pods_poll.log.

**Bottom line:** Phase48 Pod S: No Rphi≤0 and no genuine Rphi below n9 .429682791149. w2 9 planes sparse (~3180 evals/15s; SLSQP k5 maxiter8 nit2–5;14 random pair dirs/plane) all best q=δ0 vertex;best_global C1 vertex Rphi .42968279113892316,R2 .26145148765148. w4 six planes3168 evals/37.9s: all342 δ0 directional slopes positive per plane,sparse/NM no lower,best .4296827911491268 near δ0 weights[.9999999999999943,5.69e−15];JSON below flag is4.2e−15 FP artifact,not drop;dense343 not run. w3 vertex-translation/KKT/nonconvex/Rphi≥R2/chord-local theory valid but no uniform lower bound/global proof. Independent C1 vertex rank3,hit342 bad0,D41,R2 .2614514876514813,Rphi .429682791149131. w1 absent;w5 early. No Rphi≤0/below-n9/global proof/Θ counterexample;no Θ proof;corridor unchanged.
