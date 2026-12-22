# Pod S lead submission — Phase 35 (task-174)

- Claimed task-174; same five workers under runs/phase35/pod_s_spectral/.
- Extracted all185 conditional nodes at n9 shear D39; counts
  [1,3,7,11,23,23,39,39,39]; supports size≤3 subsets of {0,1,6}; four
  normalized types singleton{0}, adjacent pair{0,1}, gap2 pair{−1,1},
  contiguous triple{−1,0,1}; C constant within each20(level,type) groups,
  conditional variance0, same probability pattern.
- Size envelope residual2.6124e−6 → type envelope closes to3.3e−16:
  ΣbarG_type=.027113328866836095 vs actual gap .027113328866836428;
  RJ+Σ=.006290758767103888 vs R2 .006290758767103055; c_type≈c0. This is
  tautological pure-class identity/numerical at finite n9, not new inequality/
  rigorous cert (w5 discrepancy on w2 wording).
- Products n12/n15/n18 six crystals only same four types; no new types;
  distance3 size2 impossible; barG_type=actual gap≤1e−12 all; RJ+barG_type=R2>0.
- Finite-state/KKT assessment: state needs probability vector/sibling
  weight ratios; finite per fixed n but unbounded across n; products
  multiply states; 15+3 shears7^10 states; KKT strata exponential and do not
  fix probabilities/C; barrier not all-n proof.
- w5 final audit pass true,audit_complete true, early superseded; only w2
  "certifies" wording discrepancy. Numeric double precision only; no
  rational/interval cert for type envelope; no counterexample; no all-n
  proof; no finite-only Θ claim; corridor unchanged.
