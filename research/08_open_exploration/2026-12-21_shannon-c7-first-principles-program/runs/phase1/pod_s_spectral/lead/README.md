# Phase 1 lead directory — `c7-pod-s`

Lead contributions this phase:

- `scripts/rho2_sdp.py`, `scripts/rho2_fast.py`: independent rho_2 (level-2
  Lasserre) SDP implementations (basis independent subsets |S|<=2; moment
  matrix affine in moments / explicit).
- `scripts/h2_small.py`, `outputs/h2_small.json`, `outputs/h2_n6.json`,
  `outputs/h2_n6_rho.json`: exhaustive rho_2 on all 208 unlabeled graphs n<=6
  (rho_2=alpha to <1.4e-7), H2 cohom pairs (lead used injective-only hom
  search -> 13,556 pairs; w1 full non-injective -> 28,594 pairs; no genuine
  violations; the single flagged pair was solver noise Kbar5->star alpha=5).
- `scripts/product_moments_check.py`, `outputs/products_supermult.json`:
  numerical verification of product pseudo-distribution PSD for
  supermultiplicativity.
- `outputs/h3_small.json`: H3 ratios over small products (all ~1; all graphs
  <=4 vertices are perfect => rho_2=alpha=theta).
- `SUPERMULTIPLICATIVITY.md`: lead proof that rho_2(G boxtimes H) >= rho_2(G)
  rho_2(H), consequences for F_2.
- `submission.md`: lead summary.

Top-level deliverables (`../PHASE1_RESULTS.md`, `../BLOCKER.md`,
`../LEDGER.md`, `../ROSTER.json`, `../POD_REPORT.md/json`, `../README.md`)
synthesize all six members. See `../PHASE1_RESULTS.md`.
