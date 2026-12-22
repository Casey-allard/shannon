# Pod S lead submission — Phase 39 (task-186)

- Claimed task-186; same five workers under runs/phase39/pod_s_spectral/.
- **No R2/Rphi drop/counterexample.**
- **NEW general non-block 7D hitting subspaces at n21:** w1 systematic greedy
  set cover found C14 (G=[I7|C14]) with residual0; lead independently checked
  all823,542 nonzero coefficient vectors: bad0,rank7. Exact G saved
  lead/outputs/w1_new_G.json + w1 outputs. D=9533,Z=7.832192218161,max_GDt0;
  R2=1.082317860029,Rphi=1.594580738673,RJ=.786685063193,Rfull=−.927891573025.
  Genuine new general hitting but far worse than direct best R2 .050201623218/
  Rphi1.171275675179 and shear best Rphi1.053952245671. No new minimum.
- w2 473 new evals:211 direct swaps no R2 lowering,best Rphi1.123714700256
  tradeoff R2.267160045654; new K18 keys F=n12bestR2⊕n6bestR2⊕line and
  G=n6bestR2³⊕line baseline R2.147117507765/Rphi1.134756813509; best shear
  R2.077637068596 at s[0,0,0,0,6,2]/[0,0,1,5,0,0],D4719,Rphi1.143765981936,
  above direct .050201623. Witnesses w2 rank7/hitting verified.
- w4 independent greedy trials residual226/228;280 local moves best222/78124;
  no new hitting; non-systematic random21 not searched.
- w3: cover formulation; nonzero column covers235298 (2/7); random21
  E|bad|703.067469; systematic78124; direct-sum [I7|2I7,3I7] uncovered0;
  local moves/shears effective s∈F7^6=117649; Alon–Füredi tight equality
  unclassified; no all-n proof.
- w5 semi-audit final pass:true,audit_complete:true (early false superseded;
  independent D-trie stats match w1~1e−12,rank7,maxGDt0; did not rerun823542
  enumeration—lead did—or fully re-evaluate w2/w4; JSON fixed valid).
- Open: only one general nonblock hitting K; not R2-optimized/local-moved;
  w4 stuck; shears not exhaustive; numeric float64 only; no exact/interval
  cert; no all-n proof; no finite-only Θ claim; corridor unchanged.
