# Pod S lead submission — Phase 60 (task-240)

- Claimed task-240; same five workers under runs/phase60/pod_s_spectral/.
- **NEW n12 Rphi record .5650165430592486,D153 found by w2 and independently
  verified w5 and lead; beats old D141 .5692533082091198 by .00423676515;
  still above n9 .429682791149129; Rphi positive/no Rphi≤0; R2 positive
  .3432971489908265.**
- Witness RREF 4×12 rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],
  [0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]; rank4,hitting2400 bad0,
  D153,Z3.241831803464918; w2 Rphi.5650165430592486,R2.3432971489908265,RJ
  .25736918678560894,Rfull−.14757344989641386,Ea4.034708077850381,target
  2.3758887122106733,Cfull.10770974002124675; w5 p36.stats .5650165430524439/
  R2.34329714899081676; lead fast_stats .565016543052451; diff~6.8e−12.
  EC=[.5567064338431019,.5918465348337796,.5416174782452955,.9248320761911815,
  .5479046517551005,.7945015207451235,1,1,1,1,1,1].
- w2 search11973 valid hitting evals11973 distinct,52.4s;seeds D141,D149,D171,
  Kstar²,K6r²;3500 random perms;12 random penalty annealing trials→3 random
  hitting;5 seeds×4 reps×900 SA single-entry/column-swap;final from anneal2
  K6r² lineage;interim .565031875670976 superseded;best sampled R2
  .02766333635717766 separate positive;docs/output present.
- w4 independent452 evals/438 unique18.5s;best old .5692533082091193 rounding
  noise genuine_below false;bonus new low positive R2 .0005645459703491618
  D171,Rphi.5987458024108716,RJ−.08322629035091245,Rfull−.20070418698672698,K
  rows in root;rank4/hitting2400 bad0;positive R2 not global min,Rphi not
  target;docs present.
- w3 theory: hitting=24 hyperplanes cover2400/K∩A^12={0},|A|5;GL4 size
  2.781e13;sign flips invariant,D141 orbit2048;coordinate perms order-dependent;
  Gaussian binomial1.3197e27;rank profiles;search design;no universal lower
  bound;Rphi≥R2 rigorous;docs present.
- w1 running at wrap: log/state iters12000,valid6076,unique4096,15.64s,best old
  D141 .5692533082091233;no final README/submission/archive audited;fallback.
- w5 audit final pass:true,audit_complete:true on w2 record:rank4,hitting2400
  bad0,D153,Z3.241831803464918,p36.stats .5650165430524439/.34329714899081676
  within~6.8e−12;beats old by.00423676516;above n9 .429682791149129;no≤0;w4
  summary,w3 qualitative,w1 no archive;semi-audit only evolutionary path not
  independently reproduced.
- Open: new record verified; still>n9 .429682791149129;no Rphi≤0/no new
  negative R2;global minimum not proven;w2 11973 evals/52s not exhaustive;w1
  no final archive;evolutionary path not independently reproduced;Rphi
  positivity/all-n proof absent;float64 only;no exact/interval cert;no
  finite-only Θ claim;corridor unchanged.
