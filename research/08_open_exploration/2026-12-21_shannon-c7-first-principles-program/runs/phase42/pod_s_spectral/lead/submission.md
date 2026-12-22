# Pod S lead submission — Phase 42 (task-195)

- Claimed task-195; same five workers under runs/phase42/pod_s_spectral/.
- **No drop below known n4/n5 product minima; no counterexample; no P5 LP
  vertex obtained.**
- P4/P5 setup: A4 625×2401,nnz50625,rank625; A5 3125×16807,nnz759375,rank3125;
  uniform residuals ~1e−18. Known n4 line L1230 support343 R2 .7848506218736,
  Rphi .8924235540346,RJ=Rfull .7848506218736; n5 line (1,2,3,0,0) R2
  1.4884500326586,Rphi1.6323564451157,RJ=Rfull1.4884500326585.
  Prior product baselines H×p1 n4 .345214237296/.480447595150; H×p2 n5
  .392719957157/.584176013899; best tested, not proven global.
- P4 LP vertices: w1 Gaussian optimal support625 R2 .948095114326,Rphi
  1.160974094287,RJ.790910956591,Rfull.719440520557; sparse200 R2
  .904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204.
  w2 24 own optimal support625 attempts total65.8s, R2 .906673874720–1.042005556,
  Rphi1.116781015249–1.225357495; min R2 trial19 .9066738747201755; min Rphi
  trial18 1.116781015249 (R2 .907425569469); combined 26 P4 vertices min R2
  .904327573585 (w1 sparse). All far above line/product; no
  drop. Docs for w1 present; w2 fallback.
- P5: w1 Gaussian did not return before SIGTERM at wrap status−9; sparse not
  started; w2 P5 one Gaussian-min time_limit25 status1 Time limit reached,28.11s,nit3150,no vertex; **no P5 LP vertex metrics**. P5 feasible
  but LP heavier; needs longer/structured solves.
- w4 local/mixture optimization unfinished (scripts only/no output at wrap);
  unaudited; no mixture values claimed.
- w3: P4 kernel1776,P5 kernel13682; ALL n4/n5 hitting-line crystals NONvertices
  of full P4/P5 (disjoint K-cosets≥12 n4/≥336 n5; exhaustive128/1360 lines;
  p±εq feasible); random generic objective returns support625/3125 vertex not
  crystals; no full n4/n5 nonlinear minima known; no all-n proof.
- w5 semi-audit final pass:true,audit_complete:true; verified setup/baselines/
  w1 P4 npy/w2 P4 above baseline/P5 none/w4 unaudited/w3 theory; did not
  rebuild matrices/recompute all R2/Rphi.
- Open: P5 vertices absent; P4 LP vertices worse than known products;
  P4/P5 local/mixture optimization unfinished; no full nonlinear minima;
  float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop
  below product minima; no finite-only Θ claim; corridor unchanged.
