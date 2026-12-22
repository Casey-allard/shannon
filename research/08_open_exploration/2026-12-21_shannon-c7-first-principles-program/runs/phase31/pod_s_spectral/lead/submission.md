# Pod S lead submission — Phase 31 (task-162)

- Claimed task-162; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase31/pod_s_spectral/.
- Lead found w1_Yidist output erroneous (EC>1, negative Y means; invalid,
  not corrected/not used) and w5's earlier G used wrong L=.5888626; w5
  retracted/corrected to L=ln7 matching w2/w3.
- Correct per-coordinate Y_i moments/cumulants/distributions from w2/w3/w5;
  sharp G(mu,v) two-point extremizer {a,L}; ΣG=.015618537452 < −R_J
  .020822570100 by .00520403 (FAIL c=0) and < −R_J+c0n=.027113328868 by
  .01149479 (FAIL c0); c_env=−.00057823<0; R_J+ΣG=−.005204<0 trivial.
- Flattening w4: 14,042 evals; best R2 baseline; gap-lowering candidate
  .017078442202 has R2 .125286164 worse; no R2 lowering/negative.
- w5 final audit pass true, audit_complete true; discrepancies w1 invalid and
  own corrected G. Floats finite sums; no exact cert; no higher-moment/all-n
  bound; no finite-only Θ claim; corridor unchanged.
