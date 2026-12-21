# qd-pod1 — Pod 1 lead (quantum upper, task-35)

**Status: complete — honest negative.** No `alpha*(C7⊠2) <= 10` certificate was obtained;
`alpha*(C7⊠2) in {10,11}` remains open.

## What the lead produced

- `scripts/clean_build.py` — reloads prior w06 m11 export, removes 479,623 explicit zeros,
  reorders cones, computes exact modular ranks (eq 27, ineq 21).
- `scripts/zeros_and_elim.py` — recomputes 552 structurally-zero parameter columns
  (X 392,393,396; E 177; T 372), eliminates them + 27 exact equality pivots:
  4,957 -> 4,378 free variables (`outputs/Ared.npz`, `outputs/reduction_map.npz`).
- `scripts/build_augmented.py` — regenerates the 778 candidate augmented equalities
  (53 old + 552 zero + 173 sum-rule) and selects the 746-row independent basis
  (`outputs/A_aug_rows.npz`), free dim 4,211 (4,208 with 3 cross rules from w04/w07).
- `scripts/scs_probe.py`, `scripts/scs_aug_probe.py`, `scripts/homog_feas_probe.py` —
  SCS **diagnostics only** on the cleaned reduced / tightened / homogeneous-cone models:
  p ~ 0.0204054 (cleaned) and ~0.0204078 (tightened), duals matching, PSD min eig
  -5.3e-5 / -6.0e-5. These strongly suggest the m=11 K-lift is FEASIBLE near p=1/49
  (the d=1 normalization cap), so there is NO Farkas dual D<=0 certificate for this model.
- `scripts/clarabel_bench.py` — direct CLARABEL on the cleaned 4,378-var model:
  setup 15.5 s, no iteration completed in 75-90 s (chordal decomposition 22->40 PSD cones;
  prior unreduced full-K run took 577 s/iteration). Not usable for a certificate here.
- `scripts/test_vq_block.py` + `scripts/build_vq_blocks.py` — tests the valid but omitted
  optional V_Q Gram localizer `K_V=[[L_H2,L_HVQ],[L_HVQ*,L_VQ2]]` (V_Q=sum_i B_i(Q0)).
  At the SCS candidate K_0 is PSD (~0) while K_V has min eig -0.0426: a concrete stronger
  valid constraint for Round 2 (not yet solved).

## Honest bottom line

- Fixes delivered: explicit-zero bloat removed (749,500 -> 269,877 true nnz); 552 zero
  columns identified and eliminated; rank-21 inequality claim corrected (19 essential
  rows, 25 implied modulo equalities with exact rational witnesses); max-p replaced by
  the homogeneous-cone m=11 feasibility/Farkas formulation (t=tau(1) free, exclusion iff
  C cap {p=1} = empty).
- Exact rational Farkas certificate: **none**. No valid dual Y>=0 exists for the K-lift
  at hand (no npa_degree4 manifest; w09/w15/w10 pipelines are selftested tooling only).
- Remaining gap: relaxation strength. The degree-4 clique-localizer K-lift does not
  exclude m=11; candidates for Round 2: add V_Q Gram / L_{(H-V_Q)^2} / L_{V_Q^2} valid
  localizers, or use the full degree-4 moment matrix M4, or prove the Gap strip inequality.

## Addendum — V_Q Gram localizer SCS result (diagnostic only)

Adding the 10 symmetry-reduced valid V_Q Gram localizer blocks
(`K_V=[[L_H2,L_HVQ],[L_HVQ*,L_VQ2]]`, 13,552 svec rows, `outputs/vq_blocks.npz`;
full-space validated: union min eig -0.042622 matches the direct 1080x1080 matrix)
to the tightened 746-equality m=11 K-lift gives, in a single bounded SCS run
(3,875 iters / 158 s, time limit reached, NOT converged):

- primal p = 0.00016974 (was 0.02040780 without V_Q; ~120x lower, still decreasing)
- dual bound = +8.49e-5 (min-form dobj -8.49e-5)
- augmented eq max residual 5.0e-8; ineq violation 1.6e-8; min PSD eig -1.28e-5.

This is strong numerical evidence that the strengthened degree-4 model is
(near-)infeasible at m=11 and that the omitted V_Q Gram localizer is the missing
valid constraint. It is NOT yet a certificate (SCS diagnostic only, not
converged, no verified dual Y>=0 / rational Farkas object). Round 2 should
continue this SCS run to convergence and then use a high-precision conic solver
(COLUMN-major svec for CLARABEL) plus the w09/w15 exact rationalization pipeline
to extract a rational Farkas witness.
