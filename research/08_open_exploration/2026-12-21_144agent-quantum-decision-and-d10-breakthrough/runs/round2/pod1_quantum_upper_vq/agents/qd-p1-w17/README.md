# qd-p1-w17 — Round 2: independent cross-solver / dual-Farkas feasibility on the VQ model

**Status: numerical diagnostics only — NO certificate.** `alpha*(C7⊠²) ∈ {10,11}`
remains open. SCS is used as a diagnostic only, never as a sole claim.

Round 2, Pod 1, task-41, tree `tree-a7e8c2de89848c9d`; write scope
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w17/` only.

## Headline (corrected-sign VQ model, hashes re-verified)

1. **The corrected-sign VQ model is numerically FEASIBLE at `p = 0.001`.**
   SCS 3.4.0 returned `status = solved` in 125 iterations (123 s, eps 1e-5)
   for the feasibility problem with `p = 0.001` added:
   `p = 0.00099999999998`, ineq violation 3.1e-9, raw full-model equality
   residual 3.4e-20, min PSD eigenvalue **−2.65e-7**. Therefore the
   VQ-strengthened degree-4 clique-localizer relaxation admits a **positive-p**
   point, so **it does not exclude m=11** under the `max p = 0` criterion.
   (SCS-inaccurate: not an exact feasible point, but a strong numerical
   counterexample to "no positive-p solution".)
2. **SCS never reported primal infeasible** on any run. No Farkas dual
   `y ∈ K*`, `Aᵀy = 0`, `bᵀy < 0` was found. The extracted dual vectors were
   checked on the raw full model; all have `bᵀy ≥ 0` and nonzero stationarity.
3. **Max-p** SCS (150 s solve, 203 iters, time limit): primal `p = 0.0204156`
   (infeasible iterate, ineq violation 3.6e-4), min-form `dobj = −0.0203795`
   → dual bound `p ≤ +0.0203795`; reduced stationarity 0.031 (not converged).
   No drop toward 0 in this short run.
4. **Elastic phase-I** (`min t` with `p=p0`, `b_ineq−A_ineq z + t ≥ 0`,
   `b_psd−A_psd z + t·I ⪰ 0`): time-limited unconverged at both `p0=1/49`
   (`t ≈ −2.9e-6`, 301 iters) and `p0=0.001` (`t ≈ −2.4e-6`, 201 iters);
   trend `t→0` (no positive margin). Consistent with feasibility.
5. **Direct dual Farkas margin SDP** (`max t s.t. z∈K*, Aᵀz=0, bᵀz+t≤0`,
   trace normalization `=1`, `z_zero=u−v`): at `p0=0.001`, SCS `solved` in
   25 iterations: `t_margin ≈ −5.17e-7 ≈ 0` → **no Farkas certificate**
   (returned z also violates cones at SCS tolerance). At `p0=1/49`,
   time-limited at 201 iters with `t_margin ≈ −1.42e-3` (unconverged, no
   positive margin, `z_psd_min_eig = −1.9e-3`). No certificate.
6. At the cap `p0 = 1/49`, the feasibility problem was still unconverged at
   232 iterations (time limit): `p = 0.02040816`, ineq violation 0,
   min PSD eig **−4.05e-4**, primal residual 1.2e-3; extracted dual
   `bᵀy = +2.15e-6 > 0` (not Farkas).

## Erratum handling

The lead's sign erratum (VQ rows were `+R`, enforcing `K_V ⪯ 0`; fixed
~11:23 ET to `−R`, slack `b−Az = +svec(K_V)`) was applied. Earlier old-sign
smoke outputs were deleted and **all** runs in this directory were made on the
corrected model. Re-verification against the updated manifest
`sha256 ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`:
all 22 file hashes match; full rowmajor `51caee1a…`, red4208 rowmajor
`3d1a3a2d…`, interface `6b2f83ff…`.

## Independent model verification (`scripts/verify_vq_model.py`)

- all model file SHA-256 hashes match the updated manifest (`hashes_all_ok`);
- shapes: 33,048 PSD rows (32 blocks), 4,957 full vars, 4,208 reduced vars,
  749 equality rows, 44 inequalities, T 4957×4208;
- `Apsd_full @ T == Apsd_red` and `Aineq_full @ T == Aineq_red` exactly
  (max diff 0.0, diff nnz 0); `Aeq749 @ T = 0` (nnz 0); `qred = Tᵀ q` exact;
  `b_psd` nonzero only at row 3444 (=1), `b_ineq` only at row 1 (=1), `q` only
  at index 0 (=−1); `T` row 0 = e0;
- row-major/col-major: `Ared_colmajor == Ared_rowmajor[perm]` exact;
- **svec convention tested empirically on a 3×3 PSD matrix**: SCS `s` cone
  accepts row-major and rejects column-major; CLARABEL `PSDTriangleConeT`
  accepts column-major and rejects row-major. Confirms the interface's
  conventions; all SCS runs here use row-major.
- **VQ sign convention**: full `Apsd` VQ rows equal `−R_k` exactly for all 10
  blocks (0.0 diff) where `R_k z = svec(K_V(z))`, so the slack is
  `b − A z = +R z = svec(K_V) ⪰ 0`. Corrected sign independently confirmed.

## Files

```
scripts/w17vq.py                    loader / row-major svec / eval helpers
scripts/verify_vq_model.py          hashes, shapes, reduction and sign checks
scripts/run_scs_vq.py               SCS tasks: maxp, feas_p, elastic_p, farkas_p
scripts/verify_vq_candidates.py     full raw-model verification of saved x/y
outputs/vq_model_verification.json
outputs/vq_candidate_verification.json
outputs/summary.json                consolidated machine-readable summary
outputs/scs_vq_{maxp150,feas_p_1e-3,feas_p_cap,elastic_cap,elastic_1e-3,farkas_1e-3,farkas_cap}.json
outputs/scs_vq_*_x.npz / _y.npz / _w.npz   saved arrays
outputs/log_scs_vq_*.txt            captured SCS logs
```

Reproduce (env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`):

```
python scripts/verify_vq_model.py
python scripts/run_scs_vq.py --task feas_p --p0 0.001 --eps 1e-5 --time-limit 120 --tag feas_p_1e-3
python scripts/run_scs_vq.py --task feas_p --p0 0.02040816326530612 --eps 1e-5 --time-limit 120 --tag feas_p_cap
python scripts/run_scs_vq.py --task maxp --eps 1e-4 --time-limit 150 --tag maxp150
python scripts/run_scs_vq.py --task elastic_p --p0 0.001 --eps 1e-4 --time-limit 120 --tag elastic_1e-3
python scripts/run_scs_vq.py --task elastic_p --p0 0.02040816326530612 --eps 1e-4 --time-limit 150 --tag elastic_cap
python scripts/run_scs_vq.py --task farkas_p --p0 0.001 --eps 1e-4 --time-limit 90 --tag farkas_1e-3
python scripts/run_scs_vq.py --task farkas_p --p0 0.02040816326530612 --eps 1e-4 --time-limit 90 --tag farkas_cap
python scripts/verify_vq_candidates.py
```

## Honest caveats

- SCS is an inaccurate first-order solver; all primal/dual points have
  residuals 1e-7 … 1e-3 and cannot be treated as exact certificates. The
  `p=0.001` feasibility point has min PSD eig −2.65e-7 and ineq violation
  3.1e-9 (within SCS eps 1e-5), i.e. numerical evidence only.
- The host load average was ~370 on 8 CPUs during these runs; cap tasks
  (`p=1/49`) hit wall-clock limits at ~200–300 iterations and did not
  converge, so their outcomes are inconclusive rather than "infeasible".
- No CLARABEL run was completed here (Round-1/Round-2 experience and w08
  benches show CLARABEL stagnates on the full-size model); the direct Farkas
  margin SDP and all elastic runs were solved with SCS as diagnostics only.
- No certificate of any kind is claimed; `alpha*(C7⊠²) ∈ {10,11}` remains open.
  Hygiene: wrote only under this agent directory; no git/installs/binaries/
  `__pycache__`/`.pyc`.
