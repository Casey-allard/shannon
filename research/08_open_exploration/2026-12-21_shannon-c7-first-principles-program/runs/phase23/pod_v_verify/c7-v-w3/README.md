# c7-v-w3 — Phase-23 independent adversarial audit: P2 low vertex Q .1599967>0 below p2; no n2 Handelman/SOS cert; SDP unsolved; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-139`.
**Write scope:** `runs/phase23/pod_v_verify/c7-v-w3/` only (phase0–22 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase23 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE23_RESULTS/README absent at close—worker outputs/READMEs only. Pod E n2 R_J/B2 not audited here.

## P2 geometry/low vertex independently verified — below p2 but positive
- W2 rank25, affine dim24; raw monomials deg0..3 [1,49,1225,20825]; w4 orbits [1,1,10,73]; group order392; w1 orbit_meta d3 10/1225,73/20825; d4 adds808/270725.
- Saved w4 min vertex support23 (w5 outputs/w4_min_vertex_p.npy): sum1,minp0,W2p residual1.25e−16. My independent recompute: C_full=.5709172725608,T=.3340795624992,R_full=.2264313990033,Q_w4=.1599966783539,Q_w3=.1599966998275. Below p2 Q .1616844563117/.1616844832245 by .0016878; >0; Rfull>0. w5 independently reproduced and corrected lead p2-min assumption false. No Q<0/Rfull<=0.
- Known p2 Q .161684483225,RJ .234696531457; p1sq Q .384305592146,RJ .4099998068; uniform Q=RJ=1.40719882157.
- w3 300 LP vertices Qmin .181451642>p2 (missed w4 vertex), mixtures min .195562616; SLSQP returns starts/local; p2 first-order cone min grad·d=1.697155891>0; Hessian boundary all24 negative min−59.90636 max−5.94039. Local only; no global min proof.

## n2 Handelman d3/d4 — sampled numerical obstruction only
- d3:85 cols (1+1+10+73),train300/test120,rank12,svmax24.6845,svmin3.09e−18; HiGHS INFEASIBLE status2; reported Farkas min_bTy−.1651191082893,min_ATy−3.64e−17,||y||₂17.153,y_len300.
- d4:893 cols (85+808, deg4 raw270725),train300/test120,rank81,svmax24.6845,svmin4.77e−19; INFEASIBLE status2; reported Farkas min_bTy−.00137177524748,min_ATy−1.08e−18,||y||₂15.920,y_len300.
- A/q matrices NOT saved → Farkas signs cannot be independently recomputed; y alone insufficient. Floats samples only; M_test120 unused; no exact/rational/interval cert/primal. Trusted => numerical obstruction to deg<=3/4 orbit Handelman on samples; not global proof or Q<0 counterexample.

## w2 P2 SOS/PSD SDP — assembled but NO certificate
- Ansatz L=σ0+Σp_iσ_i, σ_i quadratic SOS in z (basin25 [1,z]); 50 PSD blocks25×25,16250 Gram vars,2925 constraints; A_sos2925×16250 nnz391950; Lcoeff range−59.691..65.949; poly direct check~1e−15.
- Numeric sample L positive: uniform1.23490206048,p1² .50701296607,n2min .26338491584,random100 .3481208707–.6184742739.
- 01_sos_p2.json: CLARABEL/SCS still running at wrap/stopped; NO solver status/objective/gap/min_eig/residual; certificate False; no PSD Grams saved. No SOS certificate.

## R_J/B2 Pod S
Known P2 R_J p2 .2346965314568,p1sq .4099998068,uniform2 1.40719882157 positive; no B2 Pod S output/negative; Pod E n2 analytic/B2 not audited.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p23_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p23_receipts.{json,out}, phase23_pods_poll.log.

**Bottom line:** P2 W2 rank25/dim24 verified; low vertex support23 Q .159996678(w4)/.159996699(w3)>0 below p2 .161684456/.161684483 by .0016878; no Q<0; p2 local only. w1 n2 Handelman d3/d4 sampled infeasible reported Farkas but matrices unsaved/floats/no exact cert. w2 SOS SDP assembled but unsolved/no PSD/cert. R_J known positive only; Pod E out of scope. Pod S root absent close; Pod L absent; no Θ(C7) proof; corridor unchanged.
