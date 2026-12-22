# Pod S lead submission — Phase 38 (task-183)

- Claimed task-183; same five workers under runs/phase38/pod_s_spectral/.
- **No R2/Rphi≤0; no drop below n9 .006290758767 in any tested multiweight
  mixture.** All m≥3 mixtures are large positive humps far above vertices.
- w4 best actual mixture: common-base m3 R2 .308651380/Rphi .555618999
  (weights [.000218,.999308,.000473] on s[(1,6),(4,2),(4,0)], near pure).
- w1 general m-evaluator: Family A m3 (C0,C4,C1) equal 1.204213/1.536752,
  Dirichlet .562298/1.015232; (C0,C4,R23) equal1.209457/1.553871, Dirichlet
  .952997/1.344663; C0,C2,C3 equal console 1.307790/1.644195. Family B
  common-base m5 equal1.790483/2.143669, Dirichlet1.202495/1.569836; m10
  equal2.390589/2.739830, Dirichlet1.879775/2.263092; m20 equal2.979582/
  3.331969. Family C same-K k10 equal2.702582/3.024486; k20 3.423000/3.738396;
  k50 4.340794/4.677373; dirichlet lower but still2.36–3.64.
- w2: all49 common-base singles (C0=s(1,6) exact; C4=s(0,0) exact; min single
  Rphi .477095 at s(1,2) > global n9 .429683); m5 equal1.671382/2.025297,
  best of20 random .790998/1.095802; same-K random cosets k10/20/50/100
  R2 2.35/2.91/3.84/4.40.
- w4 independent 70 evals incl 49 pure: best m3 .308651/.555619, m5 .591010/
  .899525, m10 1.544622/1.904051; coset m10 2.00434, m20 2.84566.
- **Full all-five C0..C4 NOT evaluated:** H={0},reps117649, prep infeasible
  >2min killed; recorded obstruction. Only m3 known subsets.
- w3 correction: P9 m=pWp=θ^-9 constant; c_ab=θ^-9 always; Phase37 w3
  variable-m draft wrong; target quadratic via cross p_a^T(W∘A)p_b.
- w5 semi-audit final pass:true,audit_complete:true (early false superseded;
  verified values; no full independent mixture recompute). pycache none.
- Open: no global optimization/KKT; full5/cross-base random/dense q not covered;
  w2 partial; numeric only; no exact cert; no all-n proof; no finite-only Θ;
  corridor unchanged.
