# W05 Round 2 — high-precision polish of low-rank general-POVM near-candidates and r=6..8 extension

**Agent:** `lq-p4l-w05` (existing seat, no new spawn)  
**Pod:** `pod4_lower`  
**Round:** 2, task R2-6 / task-33, campaign tree `tree-cf3b9aaf4be9b9c1`  
**Write scope:** all new files are under `runs/round2/pod4_lower_round2/agents/lq-p4l-w05/`; round-1 artifacts were read-only inputs.

## 0. Headline (Round 2)

- **No m=11 POVM code found; no residual anywhere near 1e-12.** No `povm_code` manifest was written.
  Best round-2 numerical results (all `verify_ensemble` residual metrics, cross-product Frobenius max):

| r | field | best observed residual | best **saved** residual | best round-1 residual | saved candidate |
|---:|:---:|---:|---:|---:|---|
| 2 | complex | 1.472526e-04 | 1.472526e-04 | 1.472525e-04 | `outputs/arrays/r2_best_2_cplx_povm2_cplx.npz` |
| 2 | real | 1.472526e-04 | 1.472526e-04 | 1.472526e-04 | `outputs/arrays/r2_best_2_real_povm2_real.npz` |
| 3 | complex | 8.015415e-05 | 8.015415e-05 | 9.61860e-05 | `outputs/arrays/r2_best_3_cplx_povm3_cplx.npz` |
| 3 | real | 8.015414e-05 | 8.015414e-05 | 1.05001e-04 | `outputs/arrays/r2_best_3_real_povm3_real.npz` |
| 4 | complex | 6.648452e-05 | 6.648452e-05 | 6.82139e-05 | `outputs/arrays/r2_best_4_cplx_povm4_cplx.npz` |
| 4 | real | 6.300059e-05 | 6.326082e-05 | 6.45212e-05 | `outputs/arrays/r2_best_4_real_povm4_real.npz` |
| 5 | complex | 4.742089e-05 | 4.742089e-05 | 4.86170e-05 | `outputs/arrays/r2_best_5_cplx_povm5_cplx.npz` |
| 5 | real | **4.706035e-05** | 4.742964e-05 | 5.11757e-05 | `outputs/arrays/r2_best_5_real_povm5_real.npz` |
| 6 | complex | 9.001752e-05 | 9.001752e-05 | n/a | `outputs/arrays/r2_best_6_cplx_r6_w11_r6_K4_warm_seed20268121.npz` |
| 7 | complex | 8.015403e-05 | 8.015403e-05 | n/a | `outputs/arrays/r2_best_7_cplx_r7_w11_r7_K7_warm_seed20269421.npz` |
| 8 | complex | 1.469897e-04 | 1.469897e-04 | n/a | `outputs/arrays/r2_best_8_cplx_r8_w11_r8_K8_warm_seed20270521.npz` |

- **Best overall round-2 observed residual:** `4.706035e-05` (`r=5`, real, continue/perturbation refinement); best saved array residual: `4.742089e-05` (`r=5`, complex, continued from the round-1 `povm_5_cplx_best`). Both are far above `1e-12`; `feasible_numeric_1e-12=false` for every saved candidate.
- **Largest relative improvements:** `r=3` complex `-16.67%`, `r=3` real `-23.66%`, `r=5` real observed `-8.04%`, `r=4` complex `-2.54%`, `r=5` complex `-2.46%`; `r=2` is already at a converged local minimum and is unchanged.
- **r=6..8 extension:** warm starts from W11 general-K block frames (converted to the exact-sum general POVM parametrisation at full rank r) improved enormously in O (e.g. r=8: O from ~0.13 to ~0.003) and reached residual metrics `9.0e-5` (r=6), `8.0e-5` (r=7), `1.47e-4` (r=8). These are **not** better than the best r=5 values, and all hit the L-BFGS-B iteration limit rather than a stationary point.
- **All saved arrays are numerical near-candidates only.** `outputs/candidates/near_candidate_*.json` are explicitly labelled `NUMERICAL_NEAR_CANDIDATE_ONLY_NOT_POVM_CODE`; no `checks/verify_lower_and_quantum.py` `povm_code` manifest was emitted because the required `<1e-12` threshold was not met.

## 1. Method

Round-2 scripts are copies/adaptations of the round-1 W05 engine in this directory:

- `scripts/searchlib.py` — C7⊠² mask `M` (441 ordered confusable pairs, 196 edges), exact-sum general POVM parametrisation
  `X_i^u = L_i^u L_i^{u*}`, `S_i=sum_u X_i^u`, `A_i^u=S_i^{-1/2}X_i^u S_i^{-1/2}`,
  `rho=diag(lam)`, objective
  `O = 2 sum_{i<j} sum_{u,v} M_uv ||A_i^u rho A_j^v||_F^2`.
  `L` is lower triangular (`r²` real params/site in complex mode; `r(r+1)/2` in real mode). This covers all
  general PSD `beta_i^u = rho^{1/2} A_i^u rho^{1/2}` at rank r, with `sum_u A_i^u=I_r` exact.
  The round-2 copy vectorises `POVMParams.pack/unpack` and gradient extraction (`_povm_slots`,
  `_extract_L_grad_batch`), making r=6..8 evaluations practical.
- `scripts/r2_polish.py` — loads any near-candidate (`betas`/`rho`, `A`/`rho`, `Q`/`lam`, or `Y`/`rho`),
  diagonalises `rho`, conjugates `A` into that eigenbasis, packs lower Cholesky factors, perturbs in `L`
  space when requested, and runs L-BFGS-B with analytic gradients (`ftol=1e-16`, `gtol=1e-13..1e-14`,
  `maxcor=40..50`, `maxls=100`).
- `scripts/run_r2_polish.py` — 8-worker driver. Each job record includes `O0_packed`, `O_final`, `nit`, `nfev`,
  `status`, `lam`, and the full `common.verify_ensemble` residual block. The runner retains the O-best
  array per group in `outputs/arrays/r2_best_*.npz`; `scripts/r2_summarize.py` rescans **every** saved
  array and independently re-verifies its residual.
- `scripts/r2_summarize.py` — aggregates all `r2_polish_*.jsonl` records, scans saved arrays, re-runs
  `common.verify_ensemble`, writes `outputs/summary.json` and the labelled near-candidate JSONs.

### Round-2 runs

1. **Phase A** (`plan_r2_polish_A.json`, tag `A`, 32 jobs, 8 workers, 755 s):
   - `continue` long-budget L-BFGS-B from each of the 8 round-1 W05 candidates
     (`r=2..5 × {complex, real}`), `maxiter=800`, `maxfun=1200`.
   - Perturbation restarts (`noise ∈ {0.01,0.03,0.08,0.2}` relative to the RMS `L` scale) from all
     `r=3,4,5` complex/real candidates, `maxiter=350`, `maxfun=500`.
2. **Phase B** (`plan_r2_polish_B.json`, tag `B`, 27 planned jobs, 8 workers, 428.5 s): r=6,7,8 extension.
   - Warm starts from W11 `blockframe_r{6,7,8}_K*_warm_seed*.npz` (three best-Fo block frames per rank),
     converted from `A`/`rho`/`betas` to the exact-sum diagonal-rho POVM parametrisation.
   - Warm starts from W01 `r{06,07,08}_best.npz` rank-one frames (`Q`/`lam`/`rho`).
   - Complex random starts were planned but **failed before running** because of an eager-default bug
     (`os.path.basename(job["source"])` evaluated when `source=None`). The bug was fixed in
     `scripts/r2_polish.py` (`job.get("name") or os.path.basename(job.get("source") or "random")`), but
     the wrap directive forbade re-running them. Therefore r=6..8 results below are from W11/W01 warm
     starts only; no random-start r=6..8 estimate and no real r=6..8 search were completed.
   - W07 `best_psd_r9..12_s2.npz` (rank 9–12) and the upper-half GNS rank-16 candidate are outside the
     r=6..8 target and were not converted; GNS matrices were not saved in round1.

### Per-r results and notes

- **r=2:** both complex and real candidates are already stationary; `continue` stopped at `nit=1`,
  residual unchanged (`1.472526e-04`). No evidence for further local improvement from our starts.
- **r=3:** `noise=0.2` perturbation improved both fields to `8.0154e-05` (from `9.62e-5` complex and
  `1.05e-4` real). Complex and real converge to the same residual/O to ~1e-14.
- **r=4:** complex `noise=0.2` gave `6.6485e-05`; real `continue` saved `6.3261e-05` (O `0.00232886`),
  with an observed `6.3001e-05` record for `noise=0.08` whose array was not retained because the runner
  saved only the O-best array per group. Complex/real differences are small.
- **r=5:** overall best. Complex `continue` `O=0.00197035`, residual `4.7421e-05`; real `continue`
  observed residual `4.7060e-05`, saved O-best array residual `4.7430e-05`. Round-1 best was
  `4.8617e-05` (complex).
- **r=6:** W11 `K4` warm start reached `O=0.00202431`, residual `9.0018e-05` after 350 iterations
  (iteration limit). W11 `K2`/`K6` warm starts and W01 best were worse (`residual ~6.1e-4` to `8.45e-4`).
- **r=7:** W11 `K7` warm start reached `O=0.00197814`, residual `8.0154e-05` after 300 iterations
  (iteration limit). This is the best r=7 result and appears anomalously close to the r=3 result; it is
  still ~8e7 times above `1e-12`.
- **r=8:** W11 `K8` warm start reached residual `1.4699e-04` (O `0.00318363`); W11 `K4` reached a lower
  O `0.00295859` but residual `1.596e-4`. Both hit the 250-iteration limit. W01 and W11 K1 warm starts
  were worse (~4–6e-4 residual).

## 2. Independent verification and saved artifacts

`scripts/r2_summarize.py` re-ran `lower/common/c7sq.verify_ensemble` on every saved round-2 array
(`outputs/arrays/r2_best_*.npz`). For all saved best candidates:

- `sum_residual` ~ `4e-16..8e-16` (exact-sum construction, below 1e-12);
- `cross_product_fro_max` equals the values in the table above (the bottleneck, `4.7e-5..1.47e-4`);
- `min_eig_rho > 0`, `min_eig_beta >= -1e-12` in the verified outputs (`feasible_numeric_1e-12=false`);
- no candidate satisfies the `<1e-12` gate; no `povm_code` manifest was produced.

Key files:

- `outputs/summary.json` — best observed and best saved per `(r,field)`, independent re-verification
  values, per-job group summary, array SHA-256 receipts.
- `outputs/candidates/near_candidate_r{2,3,4,5}_{cplx,real}.json` and
  `near_candidate_r{6,7,8}_cplx.json` — explicitly labelled numerical near-candidate records (not
  `povm_code` manifests).
- `outputs/arrays/r2_best_*.npz` — saved `(A,lam)` arrays for every group best / O-best.
- `outputs/runs/r2_polish_A.jsonl`, `outputs/runs/r2_polish_B.jsonl` — raw per-job records (including
  the 15 failed random-source jobs in B with tracebacks).
- `outputs/runs/plan_r2_polish_A.json`, `plan_r2_polish_B.json` — captured plans.
- `outputs/logs/r2_polish_A.log`, `r2_polish_B.log`, `r2_summarize.log` — captured logs.
- `scripts/` — runnable drivers listed above, plus `test_gradients.py` copied from round 1 for gradient
  validation of `searchlib.py`.

Reproduction from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_r2_polish.py \
  --plan outputs/runs/plan_r2_polish_A.json --tag A --workers 8
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_r2_polish.py \
  --plan outputs/runs/plan_r2_polish_B.json --tag B --workers 8
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/r2_summarize.py
```

## 3. Honest limitations

- All results are nonconvex local searches; nonzero residuals are numerical negative evidence only.
- Phase B random-start jobs failed due to the fixed source-default bug and were not rerun under the wrap
  directive. No real-field r=6..8 search was completed; no r=6..8 random-start statistics.
- All r=6..8 warm-start runs hit the L-BFGS-B iteration limit, so their residuals are upper bounds on
  the local minima reachable from those W11/W01 starts, not converged minima.
- The r=3/r=7 coincidental residual near `8.015e-5` is numerical, not a structural identity.
- No exact/algebraic lift of any near-candidate was attempted.
- No <1e-12 candidate exists in our outputs; therefore no `povm_code` manifest, no claim of
  `alpha*(C7⊠²)=11`, and no change to the `{10,11}` bracket.

## 4. Closed-bucket avoidance

Constructive quantum lower-bound search only (Pod 4 Lower, `alpha*(C7⊠²)`), no upper-bound proposal.
Does not use or revive closed Buckets 1–37 of `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, `POD1C`, the
`T4-SHEARER-TC-1118` line, single-vertex `P3^⊠d` variance floors, or any classical spectral/entropy/LP/SOS
upper-bound engine.
