# Pod S — Phase 42 LEDGER (task-195, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BA1 | P4/P5 setup | VERIFIED (w1,w5) | A4 625×2401 nnz50625 rank625; A5 3125×16807 nnz759375 rank3125; uniform residual3.5e−18/2.6e−18; line crystals feasible. |
| BA2 | Known baselines | VERIFIED | n4 line L1230 R2 .7848506218736,Rphi .8924235540346,RJ=Rfull.7848506218736,D?; n5 line L=(1,2,3,0,0) R2 1.4884500326586,Rphi1.6323564451157,RJ=Rfull1.4884500326585; prior products H×p1 .345214237296/.480447595150; H×p2 .392719957157/.584176013899. |
| BA3 | w1 P4 LP vertices | NUMERIC optimal | 2 vertices Gaussian/sparse200 status0,support625,solve.88/1.41s; Gaussian R2 .948095114326,Rphi1.160974094287,RJ.790910956591,Rfull.719440520557; sparse R2 .904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204. All >line/product. |
| BA4 | w2 P4 LP vertices | NUMERIC optimal | **24 own attempts** status0,support625,0.97–4.61s,total65.8s; plus w1 two=26 total. w2 R2 range .906673874720–1.042005556,Rphi1.116781015249–1.225357495; min R2 trial19 sparse_max .906673874720,Rphi1.127883738; min Rphi trial18 sparse_min1.116781015,R2.907425569. Combined min R2 .904327573585 (w1 sparse),min Rphi1.116781015249. All above baseline; no drop/≤0. Docs present. |
| BA5 | P5 LP vertices | ABSENT/BLOCKED | w1 Gaussian status−9 timeout at wrap,sparse not started; w2 P5 one Gaussian-min time_limit25 status1 Time limit reached,28.11s,nit3150,no vertex;0 P5 vertices. JSON only known line; no P5 vertex metrics. n5 line baseline1.488450/1.632356; product H×p2 .392720/.584176 lower. |
| BA6 | w4 local/mixtures | INCOMPLETE | scripts/01_p45_vertices.py only,process/no output; no mixture values; w5 unaudited; fallback docs. |
| BA7 | w3 theory | VERIFIED | P4 rank625,kernel1776; P5 rank3125,kernel13682; all hitting-line crystals NONvertices of full P4/P5 (disjoint cosets≥12 n4≥336 n5; all128/1360 lines exhaustive); generic random LP vertices support625/3125 not crystals; no full nonlinear minima; no all-n. Docs present. |
| BA8 | w5 semi-audit | SEMI-AUDIT pass:true | final pass:true,audit_complete:true; verified P4/P5 setup/rank/nnz,crystals,baselines,w1 two saved npy,w2 P4 above baseline,P5 none,w4 unaudited,w3 theory; semi-audit only (no full independent recompute). |
| BA9 | Open/no drop | OPEN | No R2 below prior product minima .345214(n4)/.392720(n5) or Rphi below .480448/.584176; no R2/Rphi≤0; P4 LP vertices worse; P5 absent; w4 pending; w5 semi-audit; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line outcome
P4 random LP vertices 24 optimal support625 all worse (R2 .9067–1.042,Rphi1.1168–1.2254) than line .78485/.89242/product .345214/.480448; P5 NO LP vertex returned (w1 timeout,w2 pending), line1.48845/1.63236, product .392720/.584176 lower. w4 mixtures unfinished; w5 semi-audit pass true; no drop/counterexample; numeric only; no all-n proof; no finite-only Θ.
