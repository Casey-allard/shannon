# Pod S — PHASE 42 RESULTS (task-195, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase42/pod_s_spectral/`. **Status:** Phase-42 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** generate/optimize P4 and P5 face vertices (random LP objectives) and
mixtures; evaluate R2/Rphi; seek lower/counterexample.

**VERDICT: NO drop below known n4/n5 product minima and NO counterexample; NO
P5 LP vertex was obtained.** P4 LP vertices obtained and optimal: w1 two (Gaussian/sparse200) and w2 **24 own** (Gaussian/sparse min/max, varied seeds) = **26 P4 vertices total**, all status0, **support625=rank**, sum≈1, minp0, face residual ≤5e−12, solve 0.88–4.61s each (w2 total65.8s). **All P4 random LP vertices have R2 .9067–1.042
and Rphi 1.1168–1.2254 — far ABOVE hitting-line crystal baseline .784850621874/
.892423554035 and prior product H×p1 R2 .345214237296/Rphi .480447595150.**
w1 two: Gaussian R2 .948095114326,Rphi1.160974094287,RJ.790910956591,Rfull
.719440520557,Ea1.552975443377,target.914489166271,Cfull.195161143096; sparse
R2 .904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204,
Ea1.464750095958,target.862536558295,Cfull.236041257693. w2 24 own min R2 **.9066738747201755** (trial19 sparse_max), min Rphi **1.116781015249** (trial18 sparse_min,R2 .907425569469); **combined 26 P4 vertices min R2 .904327573585 (w1 sparse vertex), min Rphi1.116781015249 (w2 trial18); all above line/product.** **P5: no LP vertex returned**—w1
Gaussian did not return before SIGTERM/time_limit60 (status−9); w2 P5 one Gaussian-min attempt time_limit25 returned **status1 Time limit reached**,28.11s,nit3150,no vertex;0 P5 vertices evaluated. n5 known hitting-line baseline R2
**1.488450032659**,Rphi**1.632356445116**,RJ=Rfull=1.488450032659; prior
product H×p2 R2 **.392719957157**,Rphi **.584176013899** is much lower.
w4 local/mixture optimization unfinished (scripts only/no output at wrap).
w3 theory: all n4/n5 hitting-line crystals are NON-vertices of full P4/P5
(kernel dim≥12 n4,≥336 n5); random LP selects generic support625/3125
vertices, not crystals; no full n4/n5 nonlinear minima known; no all-n.
w5 semi-audit final pass:true,audit_complete:true (semi-audit; w4 unaudited).
All float64; no exact/interval cert; no all-n proof.

---

## 1. P4/P5 setup and known baselines (w1,w2,w3,w5)
A_n=B5^{⊗n}: P4 shape**625×2401**,nnz50625,rank625; P5 shape**3125×16807**,
nnz759375,rank3125; B5 rank5 tensor theorem; RHS θ^-n 1; normalization implied.
Uniform residual P4 3.47e−18,P5 2.60e−18. Known hitting-line crystals:
n4 L1230=(1,2,3,0),L1240=(1,2,4,0) uniform K⊥ support343, face residual
5.2e−18; n5 line L=(1,2,3,0,0) support2401,residual2.6e−18.
| crystal | R2 | Rphi | RJ | Rfull |
|---|---:|---:|---:|---:|
| n4 line L1230 | .7848506218736 | .8924235540346 | .7848506218736 | .7848506218736 |
| n5 line L=(1,2,3,0,0) | 1.4884500326586 | 1.6323564451157 | 1.4884500326585 | 1.4884500326586 |
Prior product baselines (w3 from prior phases): H×p1 n4 R2 **.345214237296**,Rphi**.480447595150**; H×p2 n5 R2**.392719957157**,Rphi**.584176013899**; p1^4 R2≈.8199996;p1^5≈1.0249995. No full n4/n5 nonlinear minima/exhaustive vertex search located prior; product values are best known tested, not proven global minima.

## 2. P4 LP vertices (w1 two + w2 24 own =26 total; all optimal, support625)
w1 `01_P4P5_lp.json`: Gaussian solve0.88s,support625,Ea1.552975443377,target
.914489166271,Cfull.195161143096,RJ.790910956591,R2**.948095114326**,Rphi
**1.160974094287**,Rfull.719440520557; sparse200 solve1.41s,support625,Ea
1.464750095958,target.862536558295,Cfull.236041257693,RJ.739496757501,R2
**.904327573585**,Rphi**1.118161538302**,Rfull.581212110204. (Evaluator
digits_n support-mutation bug fixed via supp.copy(); lead independently
recomputed both from saved npy matching.) npy saved `vertex_n4_0_gaussian.npy`,
`vertex_n4_1_sparse.npy`.
w2 `01_lp_vertices.json`: **24 P4 attempts** all status0 success,support625,minp0,sum≈1,Ares≤3.7e−13,0.97–4.61s each,total65.8s (plus P5 one status1 time limit28.11s/nit3150); final `02_summary.json` present. Combined with w1 two=26 P4 vertices; combined min R2 .904327573585 (w1 sparse), min Rphi1.116781015249 (w2 trial18). R2/Rphi pairs:
trial0 gaussian_min .958588736/1.162395073;1 gaussian_max .998410885/1.200183510;
2 sparse_min .945932089/1.152207176;3 sparse_max .936159406/1.144593316;
4 gaussian_min .956376477/1.162362304;5 gaussian_max .950206894/1.155302693;
6 sparse_min .934301325/1.137901830;7 sparse_max .928348429/1.139087744;
8 gaussian_min1.011201750/1.206857765;9 gaussian_max1.042005556/1.225357495;
10 sparse_min .920784399/1.127723720;11 sparse_max .917125516/1.133561831;
12 gaussian_min .999454345/1.198416669;13 gaussian_max .961040671/1.157581154;
14 sparse_min .946930714/1.152558096;15 sparse_max .932840167/1.137983920;
16 gaussian_min .968333613/1.167615899;17 gaussian_max .991677279/1.184874816;
18 sparse_min **.907425569**/**1.116781015**;19 sparse_max **.906673875**/1.127883738;
20 gaussian_min .960355148/1.165233135;21 gaussian_max .971902/1.177020.
**Min P4 LP vertex R2=.9066738747201755 (trial19), min Rphi=1.116781015249
(trial18). All R2≥.9067,Rphi≥1.1168 — far above n4 hitting-line .78485/.89242
and product .345214/.480448; no drop/counterexample.** w2 README/submission/02_summary now present; run.log updated.

## 3. P5 LP vertices: NONE returned
w1 Gaussian HiGHS P5 solve did not return before tool SIGTERM at wrap
(status−9; time_limit60 not honored before termination); sparse P5 not started.
w2 P5 one Gaussian-min attempt time_limit25 returned status1 Time limit reached,28.11s,nit3150,no vertex; JSON n5 only known_line baseline1.488450032659/1.632356445116,no vertex. **No P5 LP vertex R2/Rphi
values exist from Pod S.** P5 face is feasible (line L=(1,2,3,0,0) and
uniform feasible); LP heavier (3125×16807,759375 nnz) than P4; needs longer/
structured solves.

## 4. w4 local/mixture optimization: unfinished
Only `scripts/01_p45_vertices.py` at wrap; process still running/no output JSON;
no mixture values claimed. w5 flags w4 unaudited. Local/random mixtures of P4
vertices/crystals and P5 vertices/mixtures NOT completed.

## 5. w3 P4/P5 theory (complete)
Pn rank5^n,N7^n; P4 N2401,rank625,kernel1776;P5 N16807,rank3125,kernel13682;
sum implied; generic vertex support≤625/3125. Vertex criterion support≤rank
and W_n|_S injective / characters B^n independent on support. **All n4/n5
hitting-line crystals are NON-vertices of full P4/P5:** dim ker(W_n|_H)=
#K-cosets disjoint from B^n≥12(n4)/336(n5); exhaustive all128 hitting lines
n4 (cosets hit245–331 of343;disjoint12–98),all1360 lines n5 (hit1225–2065 of2401;
disjoint336–1176). Thus p±εq feasible q supported H,Wq=0; crystals lie in
higher-dimensional faces, not extreme. Contrast P6 where crystals ARE vertices.
Random generic objective selects support625/3125 vertex, not343/2401 crystal;
crystals not uniquely selectable by linear c. Known product baselines above;
no full n4/n5 nonlinear minima known; mixtures/perturbations may improve/worsen
(no convexity theorem); no all-n proof; finite-state/KKT barriers.

## 6. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true** (semi-audit): audited
P4/P5 matrix shapes/rank theorem/nnz, known crystal feasibility/baselines,
w1 two P4 vertices (loaded saved npy; values above baselines), w2 P4 attempts
above baseline, P5 none, w4 scripts-only unaudited; w3 theory consistent.
w5 did not rebuild matrices/independently recompute all R2/Rphi (semi-audit).
Open: P5 LP vertices absent; only P4 random vertices tested (all worse than
hitting-line/product baselines); P4/P5 local/mixture optimization unfinished;
w4 pending; no full nonlinear minima proof for n4/n5; float64 only; no exact/
interval cert; no all-n proof; no R2/Rphi≤0; no drop below prior product minima;
no finite-only Θ claim; corridor unchanged.

## 7. Files
`PHASE42_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_P4P5_setup/`,
`w2_vertex_sampling/`, `w3_P4P5_theory/`, `w4_mixtures_opt/` (INCOMPLETE),
`w5_phase42_audit/`.
