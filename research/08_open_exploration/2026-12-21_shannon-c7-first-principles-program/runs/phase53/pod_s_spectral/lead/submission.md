# Pod S lead submission — Phase 53 (task-228)

- Claimed task-228; same five workers under runs/phase53/pod_s_spectral/.
- **No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0
  counterexample; no n21 point below n18 best .8593655822778619.**
- w3 additive n21: **D141⊕n9bestRphi Rphi .9989360993582488,D5781,R2
  .6030407233324804,Rfull−.094446291859558,per-symbol.047568385684 best**;
  n18best⊕H3 1.0118562452315119,R2.604154186391654,Rfull−.01303767395246,
  D5043,per-symbol.048183630725; D141⊕K6min⊕H3 1.0185913754967721,R2
  .5947952367196532,Rfull.08212047282792719,D4653,per-symbol.048504351214;
  n18split⊕H3 1.0267252970700724,R2.5853428689466532,Rfull.19645178392668639,
  D3807. n21 18+3 K21=[K18_i|φ_i]i1..6+[0¹⁸|L3],s=v·φ∈K18*=F7⁶,117649 shears;
  s0 MI0,nonzero s MI=ln7; n9phi² groups D21=1681+2countA countB,min4723,max
  9873,s0=5043. Per-symbol Rphi n9 .047742532,D141 .047437776,n18best
  .047742532,n18D141 .048116706. Gains to beat n18 best .859365582278:13.97%
  from best additive,.152490662954(15.07%) from n18best⊕H3,.159225793219(15.63%)
  from D141+K6min⊕H3; to beat D141 absolute 43.01–44.11%; observed n18 shear
  gain s5=2 only.008134(0.93%); no theorem impossible; docs present.
- w2 n21 sampled D141-based: D141⊕K6min⊕H3 s0 D4653,Rphi1.0185913755017753,R2
  .5947952367195848,RJ.4954854610518762,Rfull.08212047282792811,Ea
  6.346920952313383,target3.7374644105426595,Cfull.021936905378639963;97 evals
  (12.8s) no Rphi improve,best s0. K6star s0 1.049938549618259,R2
  .4535875547449728,Rfull.08212047282792811,66 evals no improve; K6bestR2 s0
  1.049166021341,R2.444795878995,66 evals no improve. two_lines baseline D3807,
  1.026725297061,R2.585342868947 samples incomplete;n9phi² not started.
  Witness02 full7×21 rank7,hitting823542 nonzero/0bad,D4653. Not exhaustive
  117649; no local order/general twists. docs present.
- w4 independent: evaluator bug after s0 baselines; **zero nonzero n21 shears
  completed.** n9phi²⊕line s0 D5043,Rphi1.011856245251924,R2.6041541863916176,
  RJ.4865103573636671,Rfull−.013037673952462026; D141⊕K6min⊕line s0 D4653,
  Rphi1.0185913755041502,R2.5947952367193841,RJ.49548546105156444,Rfull
  .08212047282792811; match w2/w3 within rounding; bug unpatched; docs present.
- w1 broad parallel n21 scan from n18best n9bestRphi²: D21=1681+2c(sA)c(sB),c39–64; **evaluated3354 unique s∈F7⁶ in114.32s on8 CPUs(s0,30 coord,all729 {0,±1}⁶,block-diag~1372,1100 random+500 sparse; full117649 not completed).** Best sampled s0 D5043,Rphi1.011856245252067,R2.604154186391844,RJ.486510357364016,Rfull−.013037673952462,Ea6.566823679618614,target3.866956903557718,Cfull.021196499484249; matches additive n18best×H3 within~2e−11. BestR2 .539781145691350 at s[0,0,0,1,4,5],D5945,Rphi1.098003548235195 higher. No sampled lower/no Rphi≤0. Best K21 witness s0 product rank7,823543 coeffs823542 nonzero/hitting_bad0. README/submission/outputs present.
- w5 semi-audit final pass:true,audit_complete:true: w2 docs/witness present;
  w4 zero nonzero shears; w3 additive best; w1 flagged; no n21 below n18 best
  .859365582278/no Rphi<.569253/no≤0; semi-audit only no full independent
  D-trie recompute.
- Open: no Rphi below .5692533082091198/no Rphi≤0; no n21 point below n18 best
  .859365582278; best n21 additive .998936099358,D5781; w2 sampled97/66 evals
  only; w4 zero nonzero shears bug; w1 3354/117649 sampled; full117649 untested; no
  local orders/general twists; no structural lower bound; float64 only; no
  exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.
