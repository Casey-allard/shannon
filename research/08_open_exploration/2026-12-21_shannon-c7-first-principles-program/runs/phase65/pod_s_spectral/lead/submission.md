# Pod S lead submission — Phase 65 (task-255)

- Claimed task-255; same five workers under runs/phase65/pod_s_spectral/.
- **NO genuine Rphi below n15 n12new⊕L3 record .7115789432432673 and NO Rphi≤0
  found in Phase65; record holds.** Baseline K15 rows [[1,0,0,0,2,2,0,0,0,3,0,0,
  0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
  [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]];rank5,hitting
  16806 bad0,D459,Z4.349988393135243;Rphi .7115789432432673,R2 .41531757806761815,
  RJ .33304577854127304,Rfull−.0631534692015503,Ea4.793284846562089,target
  2.8225862049045243,Cfull.06332768170534316; beats old .7217439711627707 by
  .010165027919; still above n12 .559088/n9 .429682791149; Rphi positive/no≤0.
- w4 independent MITM n15 evaluator:594 evals,594 valid hitting,583 unique
  subspace/order states,20.2s;best .7115789432432718 baseline+4.4e−15 rounding;
  R2 .41531757806762615,Rfull same;no Rphi below baseline,no≤0;bestR2 run
  .09453427537 D171⊕L3,D513,Rphi.790749 not lower;docs present.
- w2 deep:3151 order evals10.1s bestRphi identity;bestR2 .21566451837609613
  perm[1,0,9,3,4,6,12,8,13,11,2,10,7,14,5],Rphi.777370722; all450 single edits
  rank450 hitting270 evaluated2.6s best tie baseline;[0,4,5] etc;60 two-entry
  rank58 hit22 best tie baseline,next D417 .721084;40 row replacements hit2
  best .766117 worse;lower-left shears3 random D589 higher;upper2401 covered
  Phase63 best split s=0;no lower/no≤0;docs/output present.
- w3 structure:D459,Z4.349988393135243,hist;rank5,rankA12=4,rankB3=1,hitting
  16806 bad0,zero cols0,column counts[1,1,1,1,1,2,3,2,3,1,1,1,1,1,1];b* margin
  .610739894345405;Iq15.166342108796,ratio21.313647;old D423 Rphi.721743971,
  R2.422840447,RJ.349594442,Rfull.033949362;new−old Rphi−.0101650279195,R2
  −.007522868702;product additivity;w3 correction: only factor-order-preserving interleavings
  invariant; arbitrary full15 perms reorder n12 factor NOT symmetries;20 random
  full perms Rphi.756958–1.047917 all worse,min random R2 .409057 tradeoff;no
  lower;docs present.
- w1 running at wrap:proposals13258,valid_evaluated235,unique_valid238 reported,
  29.7s,best baseline .7115789432432709 rounding;no final docs/archive;no lower;
  fallback.
- w5 semi-audit final pass:true,audit_complete:true:baseline verified;w4/w2
  differences rounding noise;no Rphi<.7115789432432673/no Rphi≤0;w1 pending
  flagged;w3 structure qualitative;semi-audit only no full independent recompute.
- Open: n15 record .7115789432432673 holds;no genuine lower/no Rphi≤0;still above
  n12 .559088/n9 .429682791149;global minimum not proven;w1 incomplete/no
  archive;w2 lower-left shears only3 random t(not exhaustiveF7^12),two/row
  sampled;w4 594 evals not exhaustive;general nonproduct twists untested beyond
  sparse shears;Rphi positivity/all-n proof absent;float64 only;no exact/interval
  cert;no finite-only Θ claim;corridor unchanged.
