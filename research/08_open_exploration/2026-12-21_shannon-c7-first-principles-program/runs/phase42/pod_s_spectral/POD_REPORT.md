# Pod S — POD_REPORT (Phase 42)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-195` |
| Phase | 42 — P4/P5 face LP vertices and mixtures |
| Write scope | `runs/phase42/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-42 complete; P4 LP vertices obtained; P5 LP vertices absent; w4 mixtures unfinished; w5 semi-audit pass:true |

## Verdict
**NO drop below known n4/n5 product minima and NO counterexample; NO P5 LP vertex obtained.** P4 random LP vertices obtained/optimal but all far above known crystals/products. P4/P5 setup verified: A4=B5^{⊗4} shape625×2401,nnz50625,rank625; A5=B5^{⊗5} shape3125×16807,nnz759375,rank3125; RHS θ^-n1; normalization implied. Known feasible crystals: n4 lines L1230=(1,2,3,0),L1240=(1,2,4,0) support343 residual5.2e−18, R2=.7848506218736,Rphi=.8924235540346,RJ=Rfull=.7848506218736; n5 line (1,2,3,0,0) support2401 residual2.6e−18, R2=1.4884500326586,Rphi=1.6323564451157,RJ=Rfull=1.4884500326585. Prior product baselines: H×p1 n4 R2 .345214237296,Rphi .480447595150; H×p2 n5 R2 .392719957157,Rphi .584176013899; p1^4≈.8199996,p1^5≈1.0249995. No full n4/n5 nonlinear minima known prior; products best tested, not proven global.

## P4 LP vertices (w1 two + w2 22; all status0 optimal, support625=rank)
w1: Gaussian solve0.88s,Ea1.552975443377,target.914489166271,Cfull.195161143096,RJ.790910956591,R2 **.948095114326**,Rphi **1.160974094287**,Rfull.719440520557; sparse200 solve1.41s,Ea1.464750095958,target.862536558295,Cfull.236041257693,RJ.739496757501,R2 **.904327573585**,Rphi **1.118161538302**,Rfull.581212110204. Support-mutation bug fixed (supp.copy()); lead/w5 loaded saved npy matching.
w2: 22 attempts all status0,support625,minp0,sum≈1,Ares~1e−15,0.97–3.75s each,total58.1s; R2 range **.906673874720–1.042005556**, Rphi range **1.116781015249–1.225357495**. Min R2 trial19 sparse_max .9066738747201755 (Rphi1.127883738); min Rphi trial18 sparse_min1.116781015249 (R2 .907425569469). **All ≥.9067/1.1168, far above n4 line .78485/.89242 and product .345214/.480448.** No drop/counterexample. w2 README/submission/02_summary present.

## P5: no LP vertex
w1 Gaussian did not return before SIGTERM at wrap status−9 (time_limit60 not honored); sparse not started. w2 P5 one Gaussian-min attempt time_limit25 status1 Time limit reached,28.11s,nit3150,no vertex; JSON n5 only known_line baseline1.488450032659/1.632356445116. **No P5 LP vertex R2/Rphi from Pod S.** P5 feasible (line/uniform) but LP heavier (3125×16807,759375 nnz); needs longer/structured solves.

## w4 local/mixture optimization: unfinished
Only scripts/01_p45_vertices.py at wrap; process running/no output JSON; no mixture values claimed; w5 flags unaudited. P4 vertex/crystal mixtures and P5 mixtures not completed.

## w3 theory
P4 rank625,N2401,kernel1776; P5 rank3125,N16807,kernel13682; generic vertex support≤625/3125. **All n4/n5 hitting-line crystals are NON-vertices of full P4/P5:** dim ker(W_n|_H)=#K-cosets disjoint from B^n≥12(n4)/336(n5); exhaustive all128 hitting lines n4 (hit245–331 of343,disjoint12–98), all1360 lines n5 (hit1225–2065 of2401,disjoint336–1176); p±εq feasible; contrast P6 crystals vertices. Generic random objective selects support625/3125 vertex not crystal; crystals not uniquely selectable by linear c; no full n4/n5 nonlinear minima known; mixtures/perturbations may improve/worsen; no convexity theorem; no all-n proof.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** (explicitly semi-audit): audited A shapes/rank theorem/nnz, known feasibility/baselines, w1/w2 P4 vertices above baselines, P5 none, w4 scripts-only unaudited, w3 theory. Did not rebuild matrices/independently recompute all R2/Rphi. Open: P5 vertices absent; P4 random vertices worse than product/line; P4/P5 local/mixture optimization unfinished; w4 pending; no full nonlinear minima proof; float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below prior product minima; no finite-only Θ claim; corridor unchanged.

Files: PHASE42_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_P4P5_setup/, w2_vertex_sampling/,
w3_P4P5_theory/, w4_mixtures_opt/ (INCOMPLETE), w5_phase42_audit/.
