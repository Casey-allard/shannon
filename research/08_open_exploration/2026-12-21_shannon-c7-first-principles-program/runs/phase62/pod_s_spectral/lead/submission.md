# Pod S lead submission — Phase 62 (task-246)

- Claimed task-246; same five workers under runs/phase62/pod_s_spectral/.
- **No genuine Rphi below new D153 record .5590882802896164 and no Rphi≤0 found
  in Phase62; record holds.** Baseline identity K rows [[1,0,0,0,2,2,0,0,0,3,0,0],
  [0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]];
  rank4,hitting2400 bad0,D153,Z3.2418318034649185;Rphi .5590882802896164,R2
  .3340663669789663,RJ .25179456745262874,Rfull−.1444046802902026,Ea
  4.029036883450887,target2.372549157898806,Cfull.10772813676838937. Still above
  n9 .429682791149129; Rphi positive/no≤0.
- w2 independent exact order DP (4096 subsets,3.14s): minΣEφ Rphi.5590882802865407
  at identity; alternate order[0,1,2,3,4,7,5,6,8,9,10,11] ties Rphi/R2 within
  1e−15; dp diff2.3e−12 rounding; no order lower. R2-min order
  [0,9,3,4,1,11,2,5,6,7,8,10],R2.0637359215686839,Rphi.6807799100733. Sign
  invariant. 66 swaps best Rphi identity;bestR2 .13442345045716;1200 random perms
  identity best;2500-swap anneal no improve(total3766 order evals). **288 edits
  rank4 checked,123 hitting evaluated: best[1,11,3] Rphi.5590882802865402 vs base
  .5590882802865407 diff5e−13 rounding tie NOT real; top edits tie1e−15;edit+order
  DP no beat;greedy multi-edit empty;250 row replacements11 hitting best
  .6169583029103,D149,R2.3846084203493 worse.** docs/output present.
- w4 independent deep evolution:8 seeds×2 restarts×80 steps=573 evals,573 valid
  hitting,552 unique subspace/orders,30.1s;best .5590882802896151 same NEW_D153
  record −1.33e−15 roundoff;D153,rank4,hitting2400 bad0,R2 .33406636697896586,
  Rfull−.14440468029020392;no Rphi≤0;bestR2 in run D171 .013283064285295687;no
  new negative R2;docs present.
- w3 D153v2 structure:D153,Z3.2418318034649185,hist{0:1,3:2,4:4,5:8,6:8,7:20,
  8:30,9:32,10:32,11:14,12:2};rank4,first9=4,last3=3,MI3ln7;EC[.541818704,
  .556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1];
  two near-det levels6 .9749346 &8 .9688965;Elog sum2.706615524878;Ephi sum
  2.931637438188;gap.225021913311;mechanism vs oldD153 Ephi−.009267817,target
  −.003339554→Rphi−.005928263;Elog−.012570336→R2−.009230782;gap+.003303;b*
  margin.458254768;Rphi≥R2 strict;no≤0;docs present.
- w1 deep anneal running at wrap:state valid_evaluated2061,unique2039,46.03s,
  complete=false,best same NEW_D153 .5590882802896218 rounding;no final docs/
  archive;no beat;fallback.
- w5 semi-audit final pass:true,audit_complete:true updated w2/w3/w4:w2 order
  DP tie rounding/no genuine lower,edits best[1,11,3] ties5e−13 not real;w4 no
  genuine lower same record roundoff;w3 structure qualitative;no Rphi<.55908828/
  no≤0;w1 pending;semi-audit only no full independent search recompute.
- Open: new D153 record .5590882802896164 holds;no genuine lower/no Rphi≤0;
  still>n9 .429682791149129;global minimum not proven;w1 deep anneal incomplete
  no archive;DP identity/alternate tie2.3e−12;edits only rounding;no new negative
  R2;Rphi positivity/all-n proof absent;float64 only;no exact/interval cert;no
  finite-only Θ claim;corridor unchanged.
