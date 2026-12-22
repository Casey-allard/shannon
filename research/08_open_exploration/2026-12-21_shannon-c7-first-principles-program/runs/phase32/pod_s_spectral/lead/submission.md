# Pod S lead submission — Phase 32 (task-165)

- Claimed task-165; same five workers c7-pod-s/c7-s-w1..w5 under
  runs/phase32/pod_s_spectral/.
- **Sharp 3-moment/skewness envelope PASSES at n9 baseline.** G3 on
  Y∈[0,ln3] via γ,p,d,a,b two-point formula; Hermite cubic q≤e^{−y} proves
  sharp lower bound; all nodes inside [0,ln3], dense violation0.
  ΣG3=.027085087271928432 (w5 conservative adj .02708505237420658) >−R_J
  .020822570100 by margin +.006262517172>0; certifies R2≥+.006262517>0;
  c3=.000695835 vs c0=.000698973 (99.55%); loss vs actual gap .0000282416.
- G2 L=ln3 Σ=.019878462866 fails by .000944107234; G2 L=ln7 fails by
  .005204033. Third moment closes gap. Baseline/all tested atoms
  C_i≥.455594>1/3; support Y≤ln3 tested n6/n9 (n12 per-atom not w1);
  all tested crystals pass G3 (n9 unique G2(L3) failure); random n6 647
  planes positive_shortfall_count0.
- Per-level proof: conditional Hermite remainder certificate valid given
  computed baseline moments/nodes; not uniform all-crystal/all-n; needs
  uniform moment/node/support proof, boundary Radau/Lobatto, rational
  enclosure; G3 nonconvex; residual slack from 3-atom levels.
- Flags: w2 raw LP G3 overestimates levels1,3 ~8e−8 (raw sum .027085378887
  invalid as printed; corrected by w3/w5); w4 is 2-moment/support G2 not G3;
  w1 Phase32 moments match ≤5.3e−13 but H−L field wrong (−4.9556 vs actual
  .882103906111); w5 final audit pass true, audit_complete true.
- No R2≤0; no finite-only Θ claim; corridor unchanged.
