# qd-p1-w14 — exact/structural reduction of the m=11 degree-4 K lift

**Pod 1 (quantum upper), Round 1, tree `tree-a7e8c2de89848c9d`, task `task-35`.**
**Status: computer-assisted exact structural results + numerical facial-reduction
kernels + exact rational diagonal dual; NO `alpha*(C7⊠²) ≤ 10` certificate.**
Full details and the honest ledger are in [FACIAL_REPORT.md](FACIAL_REPORT.md).

## Results at a glance

| item | result | status |
|---|---|---|
| augmented equalities | 53 old (rank 27) + 552 zero rows + 173 sum-rule rows (rank 167) → **778 rows, rank 746, nullspace 4,211** | exact (Fraction RREF, 3 primes) |
| exact nullspace `T_aug` | 4957×4211 rational, 16,962 nnz (denoms in {1,2,4,8}); `A_aug T = 0` | exact (num/den saved, mod-3-prime verified) |
| reduced SDP (equality elimination) | `A_red = A T_aug`: 19,593×4,211, 458,082 nnz; `q_red = -e_0`; old eq rows vanish | exact reformulation |
| facial reduction (common kernels) | 771 → 718 real block dims; 19,496 → 17,449 svec rows; 14/22 blocks nonzero kernel over all vars, 15/22 over affine hull | numerical (eigh, residual ≤ 3.8e-11) |
| diagonal / invariant dual LP | optimum **exactly 1/49** (both 53-eq and 746-eq models); optimal dual = only `λ_{Np<=1} = 1/49`, all PSD duals 0 | exact rational certificate verified over Q |
| m=11 exclusion | **not obtained**; diagonal dual cannot beat `p ≤ 1/49`; max-p K lift appears saturated at m=11 (lead SCS p≈0.0204078 ≈ 1/49) | open |

**Key structural conclusion.** The objective `max p = τ(A_a)` of this K lift is
bounded by the trivial normalization inequality `49p ≤ 1` (`Np<=1`); the exact
optimal diagonal dual is that bound alone. The lead's tightened SCS primal reaches
`p ≈ 0.0204078` (within 3.6e-7 of 1/49), so the relaxation admits positive `p` at
m=11 and does not decide `alpha*(C7⊠²)`; a Farkas `D ≤ 0` certificate for this
relaxation does not exist if the primal is genuinely feasible. Any dual with
`D < 1/49` must use non-diagonal PSD dual blocks. This matches the w04/w09 warning
that `max p` is not `alpha*`.

## Files

Scripts (`scripts/`):
- `aug_eq.py` — generator of the 778 augmented rows (old 53, 552 zeros, SX/SE/ST/ST2).
- `01_augmented_rank.py` — incremental modular ranks / nullspace dims.
- `02_common_kernel.py` — common kernels over all variable directions.
- `03_kernel_augmented.py` — common kernels over the 746-row affine hull.
- `04a_export_rows.py` — exports augmented rows npz + labels.
- `05_exact_nullspace.py` — exact Fraction RREF per family and `T_aug`.
- `05b_verify_T.py` — exact mod-prime verification of `A_aug T_aug = 0`.
- `06_dual_ansatz.py` — block-scalar/diagonal dual stationarity LSQR tests.
- `07_diagonal_dual_lp.py` — HiGHS LP for the optimal diagonal dual.
- `08_rationalize_dual.py` — exact rational verification of the 1/49 dual.
- `09_reduced_model.py` — builds `A_red = A T_aug`, `q_red`, saves them.
- `10_summary.py` — `REDUCTION_SUMMARY.json` + `SHA256.json`.
- `clique_localizers.py` — read-only copy of the prior w06 orbit/block builder
  (required by scripts; needs the workspace tree at its original location).

Outputs (`outputs/`, hashes in `outputs/SHA256.json`):
- `augmented_rows_basis.npz` (746×4957 int64 CSR, 12,016 nnz) — **use this for SCS**.
- `augmented_rows_all.npz` (778×4957), `augmented_rows_labels.json`,
  `augmented_rows_meta.npz`, `augmented_rows_README.json`.
- `augmented_nullspace_T_float.npz` (4957×4211 CSR, 16,962 nnz),
  `augmented_nullspace_exact.npz`, `exact_nullspace_report.json`.
- `A_red_nullspace.npz`, `q_red.npy`, `b_original.npy`, `reduced_model_info.json`.
- `common_kernel_full.{json,npz}`, `common_kernel_aug.{json,npz}`.
- `dual_ansatz.json`, `diagonal_dual_lp.json`, `diagonal_dual_rational.json`,
  `diagonal_dual_lp_{asbuilt53,tightened746}_x.npy`.
- `REDUCTION_SUMMARY.json`.
- Logs: `exact_nullspace.log`, `kernel_aug.log`.

## Reproduce

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w14
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/04a_export_rows.py
$PY -B -W error scripts/05_exact_nullspace.py
$PY -B -W error scripts/05b_verify_T.py
$PY -B -W error scripts/07_diagonal_dual_lp.py
$PY -B -W error scripts/08_rationalize_dual.py
$PY -B -W error scripts/09_reduced_model.py
```
`01`–`03`/`06` take 10–60 s each; all scripts run on CPU, no installs, no git.
Environment: pinned Python 3.15 with numpy/scipy/cvxpy/clarabel/scs; `sympy` not
used. Read-only inputs: prior campaign `runs/round2/pod4_upper_round2/agents/lq-p4u-w06/`
(exported m=11 SDP) and `scripts/clique_localizers.py` copy.

## What was NOT done / open

- No exact full-SDP optimum at m=11 (no exact rational primal point); no
  `alpha*(C7⊠²) ≤ 10` or `≥ 11` claim.
- Facial-reduction kernel vectors are numerical, not exactly verified in
  `Q(√2,√(m−1))`.
- Non-diagonal PSD dual search not attempted (only diagonal/block-scalar ansatz).
- Gap strip inequality / projection rank for d≥4 not addressed here.
