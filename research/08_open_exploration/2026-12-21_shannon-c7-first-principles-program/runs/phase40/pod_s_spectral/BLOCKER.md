# Pod S — Phase 40 BLOCKER (task-189, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: generate additional general 7D n21 hitting covers
(larger pools/different greedy) and optimize R2/Rphi; seek lower values.

## VERIFIED RESULTS (w5 semi-audit final pass:true,audit_complete:true; early false superseded; semi-audit only)

1. **More general covers generated:** (a) **w4 second cover** seed20261240,
   pool16000 (10000 random+1500 each support1–4), residual0 at14,35.7s;
   G=[I7|C14] in `w4_alt_greedy/outputs/02_verify_eval.json`; w4 exhaustive
   all823543 words → nonzero823542,bad0,rank7; D=**8609**,max_GDt0,
   Z=7.832192218161074; Ea=8.181779370661225,target=4.817943919974724,
   Cfull=.01852297966988521,**R2=1.0352919622439192,Rphi=1.5555065450925474,
   RJ=.7942995074086605,Rfull=−.8292007465719813.** Improves Phase39 G
   (D9533,R2 1.082317860029,Rphi1.594580738673) by .047026/.039074 but far
   above direct .050201623/Rphi min1.053952. (b) w4 trial2 seed20261242
   pool14000 residual0 in24.8s, exact G saved `01_alt_greedy_extra.json`
   unevaluated. (c) **w1 fourth cover** `01_multi_greedy.json`
   trialA_pool20000_max seed20261240,pool20000,topk1,residual counts ending0,
   hit true,14 chosen columns,130.89s; **metrics/D evaluation still running
   at wrap; no R2/Rphi/D claimed.**
2. **w2 order/sign optimization of Phase39 G (D9533 saved):** baseline R2
   1.0823178600289118,Rphi1.5945807386885908,RJ.7866850631950673,Rfull
   −.9278915730253501,Ea8.334282935660704. Sign flip col0 diffR2−8.9e−16,
   diffRphi+8.9e−16 invariant. 210 single swaps +baseline (211 evals,32.3s
   recovered): **best R2=.8406751346764949** at perm
   [0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],Rphi1.4130640373335641,
   RJ.5954721217304897,Rfull−.9278915730253501; **best Rphi=1.3957174116133215**
   at perm [0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20],R2.8582780995533978,
   RJ.611601165629609. Witnesses 03 rank7/hitting verified w2 all823542.
   Earlier30 random/extra evals from timed-out run not saved/included;
   multi-swap/GL7/column replacements/w4 cover not optimized. Best general-
   cover R2 .8406751346764949,Rphi1.3957174116133215 still > direct/n9.
3. **w3 strategy:** increments pairs 31250,6250,1250,250,50,10,2; residual
   pairs shrink×1/5; w1 pool12k succeeded/w4 pool330 stuck222; structured
   sparse/block pool≥12k, exact greedy, tie-break/restarts/beam, local/
   backtracking; order optimization after cover; generic systematic covers
   D~9k,R2~1.08–1.59 vs direct sum D2187/.5688 vs structured shears .006–.094;
   low R2 .05 implausible generic but structured/shear covers route; no all-n.
4. **w5 semi-audit final pass:true,audit_complete:true:** verified baseline/w2
   recovered perms/w4 D8609 metrics from JSON; w1 fourth cover existence but
   metrics pending not audited; w4 hitting823542 reported not independently
   enumerated by w5; w4 trial2 unevaluated; w2 extra unsaved; semi-audit only.
   w2/w3/w4 docs present; w1 README/submission fallback; w1 JSON valid.
   pycache none.

## REMAINING BLOCKERS

### B1. No drop below best known n21/direct or n9
Best raw new general cover w4 D8609 R2 1.035292/Rphi1.555507; best optimized
general cover w2 perm Phase39 G R2 .840675/Rphi1.395717 (for R2) or R2
.858278/Rphi1.395717 (for Rphi). All far above direct .050201623218/n9
.006290758767; no R2/Rphi≤0/counterexample. General covers not competitive on
R2/Rphi; D still8609–9533 vs direct4719.

### B2. Incomplete cover optimization/evaluation
w1 fourth cover metrics/D pending; w4 trial2 unevaluated; w4 D8609 cover not
order/mutation optimized; w2 single swaps only (no multi-swap/GL7/column
replacements); only a handful general covers; no global general Grassmannian
optimization; generic greedy produces high-D covers.

### B3. Audit/numeric
w5 semi-audit only (w4 hitting not independently enumerated; w1 fourth metrics
pending); all float64; no exact/interval cert; no all-n proof; no finite-only
Θ claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
