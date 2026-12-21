# lq-p4u-w05 — Round 2 (R2-5, task-32): primary direct-CLARABEL solver for the full K clique-localizer lift

**Status: numerical/incomplete — honest failure to obtain a CLARABEL solve result before the Round-2 wrap-up.**
No certificate, no m=10 or m=11 objective/status was captured in Round 2. No SCS was used. No claim about `alpha*(C7⊠²)` or m=11 feasibility/infeasibility is made.

## What was done

Round-1 tooling was copied into this directory (`direct_sdp.py`, `npa3_data.py`, `clique_data.py`, `d4_conditioning.py`) and the workspace-root paths were corrected for the Round-2 location. `clique_data.py` was extended with a memory-lean exact svec builder `_svec_block_K_build` for the realification of the w06 master block
`K = [[HH, HA], [HA†, AA]]` (2b×2b complex → 4b×4b real), verified against the dense `svec_block_hermitian` reference on random blocks (max abs diff 0.0, identical nnz). A new driver `r2_solve.py` builds mode `K` (old degree-3 SDP + w06 clique-localizer master blocks) with sparse svec data, applies diagonal variable scaling `x = diag(column_norm) y` and block scaling `w_k = 1/max|coeff block k|`, solves with the direct CLARABEL Python API (`tol=1e-8`, `max_iter=200`), and saves raw `x,z,s`, reconstructed primal/dual PSD block matrices, hashes, status/objectives/residuals/settings/timing to `outputs/raw_<key>.npz` + `outputs/raw_<key>.meta.json` and incremental `outputs/r2_runs.json`.

## Captured result (m=10 full K-lift build)

`outputs/build_m10.json` + `outputs/r2_solve.log`:

- mode `K`, m=10 (orbit counts at m≥4 are the same as m=11: X 20, E 1463, T 3082);
- **4,957 variables**, **22 PSD blocks** (old 12 realified + 10 doubled K blocks);
- block names/sizes: old `A1_triv 42, A1_std 20, A2_triv 12, A2_std 6, B1_triv 24, B1_std 12, B2_triv 24, B2_std 12, E_triv 48, E_std 24, M2_triv 50, M2_std 49`; K blocks `A1_triv 84, A1_std 40, A2_triv 24, A2_std 12, B1_triv 48, B1_std 24, B2_triv 48, B2_std 24, E_triv 96, E_std 48`;
- coefficient svec nnz **1,528,868**; 53 equality rows; 44 inequality rows;
- model build time **187.2 s** under campaign CPU contention (machine load average ~270 on 3 cores).

The direct-CLARABEL `max_p` solve at m=10 (`m10_maxp_colnorm_blockscaled`, settings above) was launched at 23:12 and was still actively running (RSS ~2.37 GB, ~54% of one core, ~16 min elapsed without returning) when the Round-2 finalize order arrived. Therefore **no status, objective, primal/dual residuals, min eigenvalues, dual margin, or raw primal/dual vectors exist for m=10 or m=11**; `outputs/r2_runs.json` and `outputs/raw_*.npz` were not created. The log was captured continuously and is included.

## Honest outcome / why no certificate

- The full K lift is much heavier than the Round-1 reduced modes: 4,957 vars and 22 PSD blocks, and the running direct-CLARABEL process already occupied ~2.4 GB RSS and had not completed even the m=10 calibration under load ~270. No m=11 attempt was started (the driver runs m=10 first as ordered).
- No primal/dual receipt, no `npa_degree4` manifest, no positive `>=1e-6` margin, no infeasibility/Farkas direction, no fixed-p grid and no phase-I result were obtained in Round 2.
- CLARABEL-only; SCS was not used at any point. Zero SCS claims.
- Round-1 results remain the only captured numbers from this seat (degree-3 m=10 positive control `AlmostSolved`, p=0.02040816340791271, direct-CLARABEL).

## Red-team caveat flagged for w03/w06 (not resolved before wrap-up)

While adapting the w06 reduced blocks, I noticed that `lq-p4u-w06/clique_localizers.py::build_reduced_blocks` computes each orbit coefficient matrix as
`Mo = Qs[ws, :].T @ Qs[wt, :]`. For 1-D row slices this is a scalar inner product, not the outer product `np.outer(Qs[ws, :], Qs[wt, :])`, whereas `full_K_matrices` uses the pair values pointwise. The Round-1 m=3 validation log reports a tiny spectrum error, so this may be an artifact of the current file state or an unintended regression; **it must be audited by w03/w06 before the Round-2 K-lift model is used for any manifest or certificate.** The Round-2 build above used the w06 blocks exactly as returned by the current file. The low coefficient nnz (1.53M) is consistent with the blocks as produced.

## Files

- `direct_sdp.py`, `npa3_data.py`, `clique_data.py`, `d4_conditioning.py` — copied Round-1 tooling with path fixes; `_svec_block_K_build` added and unit-tested against the dense reference.
- `r2_solve.py` — Round-2 driver (mode K build + direct CLARABEL maxp/phase1/fixedp + raw receipt saving).
- `outputs/build_m10.json` — captured m=10 K-lift structural summary.
- `outputs/r2_solve.log` — continuously captured log: build completed, m=10 solve started, no return before finalize.
- `submission.json` — machine-readable summary.

**Verdict:** Round-2 primary full-K solve did not finish; no certificate, no calibration objective, no decision. Report honestly as failure/incomplete due to CPU contention and solver cost.
