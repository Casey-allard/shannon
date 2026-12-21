# W03 Round-2 (R2-6, task-33) — factor-rank-s general PSD beta targeted search

| Field | Value |
| :--- | :--- |
| Agent | `lq-p4l-w03` (existing seat, Lower half of Pod 4, lead `lq-pod4-lower`) |
| Round / task | Round 2, **R2-6** (`task-33`), tree `tree-cf3b9aaf4be9b9c1` |
| Pod label | `pod4_lower` |
| Status | **numerical** — warm-start baselines only; **no optimisation steps were run in Round 2** (wrap-up directive arrived before the Adam batches were launched) |
| Witness | **none**; no residual < 1e-12; **no m=11 `povm_code` manifest written** |

**Headline (honest).** Round-2 wrap-up was called while the engine and search
driver were ready but before any `factor_search.py` plan was launched.
Therefore this directory contains **zero new factor-rank-s optimisation
results**. What is delivered: the validated, fast analytic-gradient
factor-rank-s engine (`K=s` block-frame form, `Y` shape `(11,49,r,s)`), the
runnable targeted search driver (`factor_search.py`, plans warm/low/high), and
a zero-step **warm-start baseline packaging** (`warm_baseline.py`, exit 0)
that converts the Round-1 W07/W05/W02 near-candidates into the Round-2
factor form, projects them to frame-exact `(Q,lam)`, verifies them with
`common/c7sq.verify_ensemble`, and saves arrays + metadata manifests under
`outputs/best/`.

Warm-start residuals reproduce the Round-1 numbers exactly (so the conversion
is exact):
- W07 factor-rank `s=2`, `r=9,10,11,12`: cross-product residual
  **4.9484e-4, 3.4924e-4, 4.0510e-4, 2.8616e-4** (sum residual ~3e-16–5e-16).
- W05 `r=5` complex factored to `s=5` (exact): **4.8617e-5**.
- Best overall measured here: **4.8617e-5** at `(r,s)=(5,5)`; far above the
  1e-12 witness threshold. All saved points are numerical near-candidates /
  controls only.

---

## 1. Exact factor-rank-s parametrisation used

`beta_i^u = Y_i^u Y_i^{u*}` with `Y` shape `(11,49,r,s)`, `r` = Schmidt
rank (`rho` is `r x r`), `s` = per-site factor rank (`2 <= s <= min(r,8)`).
Put `W_i in C^{(49s) x r}` with `W_i[(u,k),a] = conj(Y_i^u[a,k])` (rows
`w^*`). Then

- `W_i^* W_i = sum_u Y_i^u Y_i^{u*} = rho` for all i (completeness),
- `(W_i W_j^*)_{(u,k),(v,l)} = (Y_i^{u*} Y_j^v)_{kl}`, so
  `MK o (W_i W_j^*) = 0` with `MK = M kron ones(s,s)` is equivalent to
  `Y_i^{u*} Y_j^v = 0` for every confusable pair and `i != j`, which is
  equivalent to `beta_i^u beta_j^v = 0`;
- frame-exact form `W_i = Q_i diag(lam)`, `Q_i^*Q_i = I_r`, `rho=diag(lam^2)`
  is obtained from any ensemble via `frame_project` (polar projection +
  common eigenbasis of `Hbar = (1/m) sum_i (W_i^*W_i)^{1/2}`; since
  `Hbar = rho^{1/2}`, its eigenvalues are `lam`; fixed in Round 2 to be an
  exact right-unitary reparametrisation, reproducing Round-1 residuals).

Objective optimised by the engine:
`Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2
    = 2 sum_{i<j} sum_{u,v conf} ||Y_i^{u*} Y_j^v||_F^2` (0 iff feasible).
`factor_engine.py` implements the blockwise shift-convolution objective and
analytic Riemannian (Stiefel-product) gradient, Adam with cosine decay, and
Y/frame conversions. Fast-vs-original check in `outputs/warm_baseline.json`:
Fo absdiff `2.22e-16`, gradient maxdiff `3.75e-17`, `gl` maxdiff `4.44e-16`
(PASS). Round-1 timing of the fast kernel (in-session): 0.027 s/step at
r=3,s=3; 0.029 at r=5,s=5; 0.065 at r=8,s=8; 0.059 at r=12,s=2; 0.092 at
r=12,s=8; 0.088 at r=16,s=2; 0.230 at r=16,s=8.

## 2. Files

Scripts (`scripts/`):
- `factor_engine.py` — validated round-2 engine: general block-frame (K=s)
  objective/gradient (shift-convolution fast path + original path), Adam
  (`AdamStateFast`, `adam_run_fast`), `W_from_Y`, `frame_to_Y`,
  `frame_project`, `factor_betas_to_Y`, `ensemble_from_Q`, plus
  `save_npz`/hashing helpers inherited from Round 1.
- `factor_search.py` — targeted search driver (CLI `--plan warm|low|high1|high2|mid|test`):
  warm starts from W07 npz (`Y,L,rho`; `beta=(L Y)(L Y)^*`), from
  W05/W02 candidates factored to `s`, m=10-classical-warm and random-Haar
  starts; analytic-gradient Adam, cosine lr; appends every run to
  `outputs/results.jsonl`, saves best arrays per `(r,s)` to `outputs/best/`,
  updates `outputs/best_summary.json`. A `FOUND_FEASIBLE.json` / claim
  manifest path only triggers if `verify_ensemble` reports
  `feasible_numeric_1e-12`. **Not executed in Round 2 (wrap-up directive).**
- `warm_baseline.py` — **executed, exit 0**: zero-step packaging of the
  warm starts listed above; writes `outputs/warm_baseline.json/.log`,
  `outputs/summary.json`, `outputs/best_summary.json` and
  `outputs/best/best_r{r}_s{s}.npz` + `.meta.json`.

Outputs (`outputs/`):
- `warm_baseline.json` (all 17 records, engine check, summary),
  `warm_baseline.log` (captured stdout),
  `summary.json` (best per (r,s), status, explicit note that no search was
  launched), `best_summary.json`.
- `best/best_r{r}_s{s}.npz` for the 13 measured `(r,s)` pairs:
  `(9,2),(10,2),(11,2),(12,2),(5,2),(5,3),(5,4),(5,5),(3,2),(3,3),(4,2),(4,3),(4,4)`,
  each with keys `Y (11,49,r,s)`, `rho`, `Q`, `lam`, `betas`, `r`, `s`, plus
  `best_r{r}_s{s}.meta.json` with shape/dtype/sha256 hashes and verification
  residuals (numerical near-candidate/control; **not** a povm_code manifest).

## 3. Best measured residual per (r,s) (warm-start baselines, steps=0)

`cross` = common.verify_ensemble `cross_product_fro_max`;
`sum` = `sum_residual`; `Fo` = block-frame objective.

| r | s | init/source | cross | sum | Fo |
|---:|---:|:---|---:|---:|---:|
| 9 | 2 | W07 exact factor | 4.9484e-4 | 4.30e-16 | 2.189 |
| 10 | 2 | W07 exact factor | 3.4924e-4 | 3.05e-16 | 1.962 |
| 11 | 2 | W07 exact factor | 4.0510e-4 | 4.03e-16 | 1.777 |
| 12 | 2 | W07 exact factor | 2.8616e-4 | 4.58e-16 | 1.624 |
| 5 | 2 | W05 r=5 cplx truncated | 9.2579e-4 | 8.88e-16 | 6.739 |
| 5 | 3 | W05 r=5 cplx truncated | 4.1154e-4 | 5.55e-16 | 6.459 |
| 5 | 4 | W05 r=5 cplx truncated | 5.5377e-5 | 8.33e-16 | 4.962 |
| 5 | 5 | W05 r=5 cplx exact factor | **4.8617e-5** | 5.00e-16 | 4.439 |
| 3 | 2 | W05 r=3 cplx truncated | 3.5630e-4 | 9.44e-16 | 7.385 |
| 3 | 3 | W05 r=3 cplx exact factor | 9.6186e-5 | 8.88e-16 | 6.735 |
| 4 | 2 | W05 r=4 real truncated | 1.1545e-3 | 1.06e-15 | 8.164 |
| 4 | 3 | W05 r=4 real truncated | 8.3991e-5 | 1.17e-15 | 6.724 |
| 4 | 4 | W05 r=4 real exact factor | 6.4521e-5 | 8.88e-16 | 5.373 |

W02 `r=3` factor baselines were worse for both s (s=2: 4.6428e-4 and
8.4800e-4; s=3: 7.1399e-4 and 7.7523e-4), so `summary.json` keeps the W05
values for `(3,2)`,`(3,3)`. All measured points have `min_eig_beta >= -1e-17`
and `min_eig_rho > 0`; none is within 8 orders of magnitude of the 1e-12
threshold.

## 4. Not completed (explicit, never presented as done)

- **No Adam/L-BFGS optimisation was run in Round 2** (`factor_search.py`
  plans `warm`, `low` (m10/random for r=3..8, s=2..r), `high1` (r=9..16 s=2;
   r=9..12 s=8), `high2` (r=13..16 s=3,4,8), `mid` (r=9..12 s=3..7) were
  prepared but not launched). Consequently there is **no Round-2 improved
  residual** and no complete best-residual table over the requested grid
  `r=3..16, s=2..min(r,8)`; only the 13 warm-start entries above are measured.
- No saved candidate arrays beyond these warm-start baselines; no `results.jsonl`
  from search runs; no `povm_code` manifest and no "<1e-12" candidate.
- W11-block-frame-derived warm starts and rank-16 GNS extraction were not
  attempted.

## 5. Falsifiers / next steps

- Any factor-rank-s run reaching `feasible_numeric_1e-12` would be a genuine
  candidate; it must be saved via `common.save_candidate`, re-verified by the
  shared `checks/verify_lower_and_quantum.py` (`povm_code`, m=11), and the lead
  messaged immediately. None was found here (best 4.86e-5).
- Continuing `factor_search.py --plan warm` (W07 long polish, W05/W02 factor
  starts) is the cheapest next step; `low`/`high1`/`mid`/`high2` cover the
  remaining grid. Fast-kernel timings indicate the full low/high grids are
  ~10-20 min single-process at the stated step counts.
- A negative Round-2 result here is not evidence against m=11; numerical
  near-candidates only.

## 6. Reproduction commands (from this directory)

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/warm_baseline.py
# search (not run in Round 2):
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/factor_search.py --plan warm
```

Closed-bucket avoidance: target is only the quantum `alpha*(C7^{boxtimes2})`
lower-bound problem (R2-6); no closed classical upper-bound bucket 1–37, no
SCS-only claims, all writes inside
`runs/round2/pod4_lower_round2/agents/lq-p4l-w03/`, Round-1 inputs read-only.
