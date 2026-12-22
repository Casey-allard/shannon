# Pod S lead submission — Phase 59 (task-237)

- Claimed task-237; same five workers under runs/phase59/pod_s_spectral/.
- **FULL117649 n21 Rphi scan NOT completed; partial/structural cross-check only.
  No lower/counterexample; no Rphi≤0.**
- w1 partial3063/117649 low-D-first D range4723–6193, checkpoint rows3063 no
  bad/dup,complete false; best covered s0 D5043,Rphi1.011856245252067,R2
  .604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea
  6.566823679618614,target3.866956903557718,Cfull.02119649948424904;bestR2
  .5397811456913502 s[0,0,0,1,4,5],D5945,Rphi1.0980035482351953 higher;next
  s[1,1,6,0,0,0]1.059784213047859. Union Phase533354=6038 unique(overlap379,
  5.1%); no covered shear below s0 or .998936099358/.859365582278/
  .5692533082091198; docs/checkpoint present.
- w2 partial171 D141⊕K6min n21 evals support≤2 of577,47s; s0 D4653,Rphi
  1.0185913755017753,R2.5947952367195848,Rfull.08212047282792811 reproduced;no
  sampled Rphi improve;bestR2 .5441249472285095 s[0,0,0,0,4,6,0] Rphi not
  logged≥best;other families H3²/K6star/K6best/D141×n9bestRphi/random not run;
  docs present.
- w3 complete structural: c distribution over343(39–64); complete D
  distribution117649:268 values,minD4723(4),maxD9873(1936),s0D5043(9),sum
  counts117649;Z2×Z2 orbits29584,global sign58825;probes s0 Rphi1.011856245252,
  minD sA[4,1,0],sB[3,6,0]D4723 Rphi1.188393036420,R2.746643468636,Rfull
  −.165757772660 higher;D4879 Rphi1.159846 higher;D alone insufficient;other8
  D5043 untested;full Rphi scan not done; docs present.
- w4 INDEPENDENT CROSS-CHECK COMPLETED: built independent evaluator D21=1681+2c(sA)c(sB),c39–64; validated s0 D5043,Rphi1.011856245252067,R2.604154186391844,RJ.48651035736401615,Rfull−.013037673952461581,Ea6.566823679618614,target3.866956903557718,Cfull.02119649948424904. Sampled2138 independent shears (~124s,8-way): block-diagonal sA=0/sB=0/sA=sB=1029,low-c15 pairs225,random1000,local sweeps72. **Overlap with Phase53 w1=1071 s; max abs difference Rphi0.0,R2 0.0.** No shear beat s0/n18 .859365582278/n21 additive best .998936099358; no Rphi≤0/R2≤0. Best R2 sampled s[0,0,0,1,4,5],D5945,R2.5397811456913502,Rphi1.0980035482351953; minD sampled s[3,6,0,3,6,0],D4723,Rphi1.188393036421,R2.746643468636. Other n18 bases not scanned. Docs present.
- w5 semi-audit pass:true,audit_complete:true updated w3 summary: coverage
  INCOMPLETE flagged; no complete unique-s/holes/completeness proof; no lower
  beyond prior additive; no Rphi≤0; semi-audit only no full recompute.
- Open: full117649 not completed (union6038=5.1%);w2 other families not run;
  w4 independent2138 sampled overlap1071 Phase53 maxdiff0.0;s0 minimum unproven;other8 D5043 untested;D141×n9bestRphi
  .998936099358,D5781 best known n21 additive not sheared here;n18 .859365582278
  and n12 .5692533082091198 lower;no lower/no≤0;float64 only;no exact/interval
  cert;no all-n proof;no finite-only Θ claim;corridor unchanged.
