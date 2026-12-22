# Pod S lead submission — Phase 40 (task-189)

- Claimed task-189; same five workers under runs/phase40/pod_s_spectral/.
- **No global drop/counterexample; more general covers + lower general-cover
  metrics.**
- w4 second general hitting cover G=[I7|C14] seed20261240 pool16000 residual0
  35.7s; w4 verified rank7/all823542 bad0; D=8609,R2=1.035291962244,
  Rphi1.555506545093,RJ.794299507409,Rfull−.829200746572,Ea8.181779370661,
  target4.817943919975,Cfull.018522979670. Improves Phase39 G (D9533,R2
  1.082317860029,Rphi1.594580738673) but far above direct .050201623218/
  Rphi min1.053952245671 and n9 .006290758767.
- w4 extra trial seed20261242 pool14000 residual0 in24.8s saved unevaluated
  `w4_alt_greedy/outputs/01_alt_greedy_extra.json`.
- w1 fourth cover `01_multi_greedy.json` trialA pool20000 seed20261240
  residual0/hit true/14 chosen cols/130.89s; D/R2 evaluation still running at
  wrap; no metrics claimed. w1 README fallback.
- w2 order optimization Phase39 G: 211 evals/210 swaps recovered (first run
  timed out after extra evals unsaved); sign flip invariant; best R2
  .8406751346764949 perm[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],
  Rphi1.4130640373335641,RJ.5954721217304897; best Rphi1.3957174116133215
  perm[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20],R2.8582780995533978,
  RJ.611601165629609; witnesses 03 rank7/hitting823542 verified w2. w4 D8609
  cover not optimized; multi-swap/GL7/column replacement pending.
- w3 strategy: first7 e_i leave78124; increments pairs31250,6250,1250,250,50,
  10,2; residual shrinks×1/5 per pair; structured pool≥12k; generic covers
  high D/R2 vs direct/shear; low .05 implausible generic; no all-n.
- w5 semi-audit final pass:true,audit_complete:true (early false superseded;
  baseline/w2 perms/w4 D8609 JSON audited; w1 fourth metrics pending
  unaudited; w4 hitting not independently enumerated; w4 extra unevaluated;
  semi-audit only).
- Open: best general-cover R2 .8406751346764949/Rphi1.3957174116133215 or raw
  w4 D8609 1.035292/1.555507, all >>direct/n9; w1 metrics/w4 extra/w4 order
  opt/w2 multi-swap pending; global general Grassmannian optimization not
  done; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ
  claim; corridor unchanged.
