# Pod S lead submission — Phase 26 (task-147)

- Claimed task-147; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase26/pod_s_spectral/.
- Lead found explicit arbitrary-p violation using w1 evaluator: n2
  R_J=.19175301573, weighted slice=.24042957340, D=−.04867655767; saved
  lead/outputs/lead_violation_example.json; w5/w1 independently verified.
- Integrated w1 90 negatives (n2 min D−.09094932236,n3 min−.06873338256);
  w2 equality crystals + positive-RJ w⊗r family; w3 crystal P_n exclusion
  bounds .009148/.002919 and nonzero equality distances .06347 (flagged w3
  p2 tradeoff naive-weighting bug); w4 theory + arbitrary-p R_J negative
  example; w5 final audit pass true.
- Verdict: arbitrary-p slicing inequality false; known P_n positive; equality
  crystals not in P_n rigorously; positive-RJ equality w⊗r far P_n; P_n
  positivity/surplus unproved; no finite-only Θ claim; corridor unchanged.
