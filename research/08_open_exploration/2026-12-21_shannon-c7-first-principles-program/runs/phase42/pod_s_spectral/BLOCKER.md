# Pod S — Phase 42 BLOCKER (task-195, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: generate/optimize P4/P5 face vertices (random LP
objectives) and mixtures; evaluate R2/Rphi; seek lower/counterexample.

## VERIFIED RESULTS (w5 semi-audit final pass:true,audit_complete:true; semi-audit only)

1. **P4/P5 setup:** A_n=B5^{⊗n}: P4 shape625×2401,nnz50625,rank625; P5
   shape3125×16807,nnz759375,rank3125; RHS θ^-n1; normalization implied.
   Known feasible crystals: n4 L1230=(1,2,3,0),L1240=(1,2,4,0) support343
   residual5.2e−18: R2=.7848506218736,Rphi=.8924235540346,RJ=Rfull=.7848506218736;
   n5 L=(1,2,3,0,0) support2401 residual2.6e−18: R2=1.4884500326586,
   Rphi=1.6323564451157,RJ=Rfull=1.4884500326585.
   Prior product baselines: H×p1 n4 R2 .345214237296,Rphi .480447595150;
   H×p2 n5 R2 .392719957157,Rphi .584176013899; p1^4 R2≈.8199996,p1^5≈1.0249995.
   No full n4/n5 nonlinear minima/exhaustive vertex search known prior;
   products best tested, not proven global.
2. **P4 LP vertices obtained/optimal:** w1 two: Gaussian R2 .948095114326,
   Rphi1.160974094287,RJ.790910956591,Rfull.719440520557,Ea1.552975443377,
   target.914489166271,Cfull.195161143096; sparse200 R2 .904327573585,
   Rphi1.118161538302,RJ.739496757501,Rfull.581212110204,Ea1.464750095958,
   target.862536558295,Cfull.236041257693. w2 **24 own** Gaussian/sparse min/max vertices all status0,support625=rank,minp0,sum≈1,Ares≤3.7e−13,0.97–4.61s each,total65.8s; plus w1 two=26 total. w2 own R2 range .906673874720–1.042005556,Rphi1.116781015249–1.225357495; combined min R2 .904327573585 (w1 sparse), min Rphi1.116781015249 (w2 trial18). **Min P4 LP vertex R2=.9066738747201755
   (trial19 sparse_max); min Rphi=1.116781015249 (trial18 sparse_min,R2
   .907425569469). All vertices far ABOVE hitting-line .78485/.89242 and
   product .345214/.480448; no drop/counterexample.** w1 saved npy; lead and
   w5 loaded/verified support/sum/min; evaluator support-mutation bug fixed.
3. **P5 LP vertices NONE:** w1 Gaussian did not return before SIGTERM at wrap
   status−9/time_limit60 not honored; sparse not started. w2 P5 one Gaussian-min time_limit25 status1 Time limit reached,28.11s,nit3150,no vertex; JSON n5 only known_line baseline.
   **No P5 LP vertex R2/Rphi exists from Pod S.** P5 feasible (line/uniform)
   but LP heavier; needs longer/structured solves.
4. **w4 local/mixture optimization unfinished:** scripts/01_p45_vertices.py
   only, process running/no output JSON; no mixture values claimed; w5 flags
   unaudited. P4 vertex/crystal mixtures and P5 mixtures not completed.
5. **w3 theory:** P4 rank625,N2401,kernel1776; P5 rank3125,N16807,kernel13682;
   generic vertex support≤625/3125. **All n4/n5 hitting-line crystals are
   NON-vertices of full P4/P5:** dim ker(W_n|_H)=disjoint K-cosets≥12(n4)/
   336(n5); exhaustive all128 hitting lines n4 (hit245–331 of343,disjoint
   12–98),all1360 n5 (hit1225–2065 of2401,disjoint336–1176); p±εq feasible;
   crystals lie in higher-dimensional faces. Contrast P6 crystals vertices.
   Random generic objective selects generic625/3125-support vertex not crystal;
   no full n4/n5 nonlinear minima; mixtures may improve/worsen; no convexity
   theorem; no all-n proof.
6. **w5 semi-audit final pass:true,audit_complete:true:** audited A shapes/
   rank theorem/nnz, known crystal feasibility/baselines, w1/w2 P4 vertices
   values above baselines, P5 none, w4 scripts-only unaudited; w3 consistent;
   semi-audit only (did not rebuild matrices/recompute all R2/Rphi).

## REMAINING BLOCKERS

### B1. P5 vertices absent; P4 vertices worse than product/line
No P5 LP vertex obtained (w1 status−9/w2 pending); P4 all 24 sampled vertices
R2≥.9067,Rphi≥1.1168, far above best known product H×p1 .345214/.480448 and
line .78485/.89242. No drop/counterexample; no lower values.

### B2. Local/mixture optimization unfinished; nonlinear minima unknown
w4 scripts only/no output; no P4/P5 vertex/crystal mixtures evaluated; no
SLSQP/local search on nonvertex crystals or generic vertices; products may or
may not be global n4/n5 minima; no proof.

### B3. Audit/numeric
w5 semi-audit only; w4 unaudited; P5 pending; all float64; no exact/interval
cert; no all-n proof; no finite-only Θ claim; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **P4 random LP vertices all worse than known crystals/products: 24 optimal
> support625 vertices R2 .9067–1.042/Rphi1.1168–1.2254 vs n4 line .78485/.89242
> and product H×p1 .345214/.480448. P5: NO LP vertex returned (w1 time-limited
> status−9; w2 pending); n5 line baseline1.48845/1.63236, product H×p2
> .392720/.584176 much lower. w4 local/mixture optimization unfinished/w5
> semi-audit; no drop/counterexample; numeric only; no all-n proof; no finite-
> only Θ.**
