# qd-p4-w23 — Round-2 consolidated CERTIFICATION / HANDOFF seat

Agent: `qd-pod4/qd-p4-w23`. Task `task-44` (R2-4), tree `tree-a7e8c2de89848c9d`.
Write scope: `runs/round2/pod4_vq_certification/agents/qd-p4-w23/` only.

## Deliverables

- [`CERTIFICATION_REPORT.md`](CERTIFICATION_REPORT.md) — consolidated Round-2
  certification/handoff report (human-readable).
- [`CERTIFICATION_REPORT.json`](CERTIFICATION_REPORT.json) — machine-readable
  companion (certificate status, erratum, structural checks, solve ledger,
  exact gaps, handoff, limitations).
- [`submission.json`](submission.json) — agent submission.
- [`scripts/collect_round2_status.py`](scripts/collect_round2_status.py) —
  read-only Round-2 status collector: per-pod file inventory + sha256,
  Pod-1 V_Q model hash/shape/permutation/exact-parameterization checks,
  solver-receipt and manifest extraction, pinned-verifier verdicts.
- [`scripts/verify_vq_sign.py`](scripts/verify_vq_sign.py) — independent check
  of the V_Q export sign convention against Round-1 blocks / candidate.
- [`outputs/status_snapshot.json`](outputs/status_snapshot.json),
  [`outputs/status_snapshot.txt`](outputs/status_snapshot.txt) — captured
  snapshot at 2026-12-21 11:31:08 ET.
- [`outputs/vq_sign_check.json`](outputs/vq_sign_check.json),
  [`outputs/vq_sign_check.txt`](outputs/vq_sign_check.txt) — captured sign check.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/verify_vq_sign.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/collect_round2_status.py --out outputs/status_snapshot.json
```

Both are read-only on the rest of the campaign tree and write only in this
agent directory. No installs, no git, no `__pycache__`, no binaries.

## Bottom line

- **NO CERTIFICATE** for `alpha*(C7⊠²) ≤ 10`; `alpha* ∈ {10,11}` remains open;
  corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged.
- **Valid V_Q Gram localizer:** intended `K_V ⪰ 0` is valid (Gram matrix of
  `{H w, V_Q w}`); `R_Q = H − V_Q ⪰ 0` / `L_{R_Q}` is invalid (exact m=2
  counterexample, min eig `−0.125`).
- **Sign erratum (fixed):** initial Round-2 Pod-1 export stored VQ rows as `+R`
  instead of `−R`, enforcing invalid `K_V ⪯ 0`; Pod1 re-exported corrected
  `−R` rows at 16:23:35Z. The Round-1 SCS `p=1.697e-4` lead is **WITHDRAWN**.
  On the corrected export my check gives `A_vq = −Rstack` exactly; at the old
  candidate the exported slack has min eig `−0.0426222975257` = direct `K_V`
  min eig.
- **Corrected model structural checks PASS:** 21/21 hashes, 32 blocks
  (22 old + 10 VQ), dims/rows `19,496 + 13,552 = 33,048`, 4,957 vars (4,208
  reduced), `A_col = A_row[perm]`, `E793·T = 0` exactly, rank `749` mod two
  primes, `b_psd` row 3444=1, `b_ineq` row 1=1, `q=−e_p`.
- **Corrected-sign solves at snapshot:** none converged. Pod1 corrected SCS
  `scs_corrF1.log` only iteration 0; CLARABEL no completed iteration in 30 s;
  w12 "corrected" run double-flipped sign (VQ eigenvalues all `≤0`) and is
  invalid; w07 approximate dual is float-only, pre-fix, 5 tiny negative PSD
  eigs; w06 CLARABEL NumericalError at iter 1; w16 CVXPY/SCS no result.
- **No rational / interval / Farkas / NPA / Lean certificate exists.** w19
  fixtures/templates and w14 prototype manifest are non-claims.
- **Handoff:** Pod5 — nothing to kernel-certify until a rational dual exists
  (bind to corrected hashes; use `checks/verify_rational_farkas.py` +
  rational PSD/Cholesky/Farkas modules; exact `VQ_exact_rational_*` export
  still missing). Pod2 — independent corrected-sign solve + `K_V` evaluation
  on m=11 candidates; no m=11 code (Round-1 best residual 1.6388e-6).

## Limitations

Snapshot during active Round 2 (1,060 files under `runs/round2/`; only
w04, w17, w18, w20, w21 submissions existed at 11:31:08 ET, plus this report).
No independent optimum for the corrected model; float32 VQ coefficients;
sign check validates convention/validity, not optimality. Full detail in
[`CERTIFICATION_REPORT.md`](CERTIFICATION_REPORT.md).
