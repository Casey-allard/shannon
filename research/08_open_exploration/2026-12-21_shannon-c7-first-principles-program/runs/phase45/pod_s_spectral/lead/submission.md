# Pod S lead submission — Phase 45 (task-204)

- Claimed task-204; same five workers under runs/phase45/pod_s_spectral/.
- **TWO MORE n12 R2 drops; NEW RECORD R2=.013283064285307233,D171,
  Rphi=.638258822403627,RJ−.059821711058423155,Rfull−.20070418698672698;
  rank4/hitting2400 bad0 independently verified w2, lead, w5.**
- K12 rows [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]];
  derivation Phase44 witness→swap coords3↔4 (R2 .019390791170133426,D149,
  Rphi.6470151951431364)→edit [3,6]=5. D171,Z3.241831803464918,
  Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438.
  R2 .0132830642853 below Phase44 .0404289336/semigroup2a .0439108645
  (69.7% below2a), below n6 a .021955432225; still ABOVE n9 b .006290758767
  by .0069923055 and above n18 2b .012581517534; Rphi .6382588224 above known
  n12 best .573899143626; no R2/Rphi≤0; no drop below n9.
- w4: independent permutation best R2 .0193907911701241,Rphi.647015195134; best
  Rphi .5970109562787651 at perm[0,1,2,5,6,4,7,9,10,11,3,8],R2 .164495308787,
  above Rphi target; local edits/hill no R2 improvement.
- w2: original K288 edits99 hitting no R2 improvement; swapped K66 swaps no
  further R2 improve; best Rphi .6022507336945 at K in02_K12_refine (R2
  .08900749954,D149);99 edits on swapped K best [3,6,5]=new record; witnesses
  and docs present.
- w3: witness D149, K9gap D33,R2.125286163881,Rphi.483797849567; split product
  D99,R2 .206537375,Rphi .636288513; rankK12=4,rank first9=3,last3=2 ⇒ MI=ln7;
  all343 s min s[4,2,2]/−s[3,5,5] R2.040428933615, next .081180668174 (s[2,0,4],
  D147), all26 single-coordinate neighbors R2≥.162232814684; Rphi min over343
  s[2,3,3] .609059909037 (R2 .200699885389,D151);500 random perms no better R2;
  docs present.
- w1 order optimization complete/w5 audited: all66 swaps best swap[3,4] R2 .019390791170123656,Rphi.6470151951342253,RJ−.0209309321667; random120 best R2 .191692017,Rphi.613190414 none beat; greedy swaps identity+4 starts141s no R2 beyond swap; best Rphi .597010956279 at order[0,1,2,5,6,4,3,7,8,9,10,11],R2 .164495308787,RJ.111944386256; sign flips invariant0.0; no K edits; docs present.
- w5 semi-audit final pass:true,audit_complete:true; independently recomputed
  new record D171/rank4/hitting2400/R2/Rphi/RJ/Cfull; other candidates
  semi-audited from outputs only; w1 audited.
- Open: new record only one edit beyond swap, not further refined; additional K9
  bases/343 scans/mutants untested; no n15/n18/n21 follow-up;
  float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop
  below n9; no finite-only Θ claim; corridor unchanged.
