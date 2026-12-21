# qd-p4-w07 — Round-2 independent dual/Farkas search on the V_Q-strengthened degree-4 model

**Status: honest negative — NO dual/Farkas certificate of infeasibility on the corrected-sign model.**
The earlier apparent V_Q infeasibility was an artifact of a sign bug in the first Pod-1 export; after the 11:23 ET corrected re-export the valid V_Q model is numerically feasible near the d=1 normalization cap p≈1/49 and the SCS dual bound is positive (~0.02067), so no exclusion of m=11 is obtained. `alpha*(C7⊠2) in {10,11}` remains open.

## 1. Sign erratum (critical) and audit

* Pre-fix Pod-1 export (~11:11 ET) stacked the 10 V_Q Gram coefficient rows as **+R** in `Apsd`; with `A x + s = b` the PSD slack became `-R x = -K_V(x)`, i.e. it enforced the **invalid** direction `K_V(x) <= 0`. The Round-1 `scs_vq_probe.py` `p≈1.70e-4` diagnostic is withdrawn (wrong model).
* Pod-1 re-exported at 11:23 ET with the 13,552 V_Q rows negated (`-R`, slack `+K_V(x) >= 0`). Verified independently in `scripts/sign_audit.py`: current VQ tail minus `-Rstack` has **maxdiff 0** (exact on nonzeros), current plus R maxdiff 1400.82; current hashes: `VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a…199b2ad`, `VQ_full_Apsd_colmajor.npz` `cd68fa43…90db8db9`; manifest `ab7f1a54…`.
* All dual results below are explicitly labelled with the sign convention they refer to.

## 2. Dual/Farkas formulation and test criteria

Conic form: `A x + s = b`, `s ∈ K` (zero eqs, nonneg ineqs, PSD blocks), objective `min -p = q^T x` with `q=-e0`, `p=x[0]`. For exclusion of m=11 one needs either:
1. a **dual feasible homogeneous Farkas witness** `A_hom^T Y = 0`, `Y ∈ K*`, `b_hom^T Y = y_N < 0` for the direct `{p=1}` system (equivalently raw dual `A^T y = e0`, `y∈K*`, with `b^T y = 0` exactly; since x=0 is raw feasible any dual bound satisfies `D=b^T y >= 0`, so the only possible exclusion is **D=0 exactly**); or
2. an exact rational/D≤0 certificate; a positive dual bound `D>0` (such as the classical cap D=1/49) proves nothing about m=11.

We tested both the refined legacy candidate and a fresh corrected-model diagnostic.

## 3. Results

### (a) Legacy refined dual candidate — belongs to the pre-fix (+R, invalid) model; discarded for certification
Built by loading the then-published model and running affine/cone alternating projections (`scripts/dual_repair.py`, LSQR stationarity projection + PSD/nonneg cone projection), then saved as `outputs/dual_candidate_legacy_wrong_sign.npz`.

* canonical749, A shape 33841×4957, nnz 3,476,653; 32 PSD blocks (dims old22+VQ10), dual segments: y_eq (749 free), y_ineq (44), y_psd (33,048 svec rows).
* `y_ineq min = 0.0` exactly (all 44 ≥0 after clipping); PSD blocks min eigenvalue `-2.59e-16` (float roundoff; 5 blocks).
* `D = b^T y = 8.491002575269576e-05` (>0), `D-1 = -0.99991508997`. Since D>0 it is **NOT** a Farkas exclusion even for the model it was built on.
* Stationarity `max |A_legacy^T y - e0| = 9.786e-11` for the **pre-fix +R** matrix; for the **current corrected** matrix it is `877.286` (l2 1876.1), i.e. grossly infeasible. So it is **not** a certificate for the valid V_Q model.
* 53 total projection iterations reduced the legacy wrong-model stationarity from 3.13e-5 (Round-1 SCS `y`) to 9.79e-11; this demonstrates the repair pipeline works on a fixed matrix, not that any certificate exists.

### (b) Corrected-sign model — fresh independent SCS diagnostic
`scripts/scs_corrected.py` on the corrected canonical model (Aeq749, Aineq44, Apsd32 blocks including -R VQ; SCS row-major; q=-e0). One bounded run, 196 iterations / 151.9 s / status `solved (inaccurate - reached time_limit_secs)`:

* primal `p = 0.0204030168727` ≈ `1/49 = 0.0204081632653` (the d=1 normalization cap);
* dual `b^T y = 0.0206657326377` (>0), stationarity residual `0.06731`;
* primal residuals: eq max `6.33e-8`, nonneg min slack `-1.74e-7`, PSD min eig `-2.124e-4`;
* dual cone margins: y_ineq min `-8.17e-22`, PSD min eig `-4.06e-15` (cone-feasible to float precision) but stationarity is far from zero (not a usable dual bound to high precision).

**Interpretation (honest, diagnostic only):** on the corrected valid V_Q model, both the primal p and the dual bound are near the classical cap 1/49 and positive; there is **no numerical signal of infeasibility at m=11**. The pre-fix "p≈1.7e-4, 120× drop" was produced by enforcing the invalid `K_V(x)≤0` direction. The current SCS run is inaccurate/time-limited (primal PSD min eig −2.1e-4; dual stationarity 0.067), so it is **not** a proof of feasibility either; no m=11 protocol or primal witness is claimed.

## 4. Verdict / key numbers

* **Dual/Farkas infeasibility search: NO certificate found.** No `D≤0` dual, no exact rational witness.
* Legacy wrong-sign candidate: `D=8.491e-5>0`, wrong-model stationarity `9.8e-11`, corrected-model stationarity `877.29` → invalid for certification.
* Corrected-model SCS diagnostic: `p=0.0204030`, dual bound `0.0206657>0`, cap `1/49=0.0204082`; primal PSD min eig `-2.12e-4`, dual stationarity `0.0673`.
* Closed-bucket / assumption: this round-2 relaxation is not a new spectral-point mechanism; it is a degree-4 clique-localizer/NPA-type SDP for α*(C7⊠2). No closed Bucket 1–37 assumption is broken; no corridor move. No rational Farkas manifest can be emitted.
* Next step (outside this seat's run): re-run corrected model with CLARABEL COLUMN-major (or longer high-precision SCS) to decide feasibility; if positive feasible p persists, the V_Q Gram localizer alone is insufficient and the full degree-4 moment matrix is required. Do not use pre-fix numbers.

## 5. Files

* `scripts/dual_repair.py` — dual candidate construction (alternating LSQR affine projection + cone projection); configurable iterations/resume; output includes cone/stationarity/bTy checks.
* `scripts/sign_audit.py` — verifies current VQ rows = -Rstack, evaluates old-model SCS x under both slack signs, checks legacy candidate on wrong vs corrected model.
* `scripts/scs_corrected.py` — fresh SCS diagnostic on the corrected canonical VQ model.
* `scripts/corrected_scs_audit.py` — cone/stationarity/primal-dual audit of the corrected SCS output.
* `outputs/dual_candidate_legacy_wrong_sign.npz`, `outputs/dual_repair_summary_legacy_wrong_sign.json`, `outputs/dual_repair_run2.log` — refined legacy (wrong-sign) candidate and history.
* `outputs/sign_audit.json`, `outputs/sign_audit.log` — sign erratum verification.
* `outputs/scs_corrected.json`, `outputs/scs_corrected.log`, `outputs/scs_corrected_xy.npz`, `outputs/corrected_scs_summary.json`, `outputs/corrected_scs_audit.log` — corrected-model diagnostic.
* `outputs/dual_repair_failed_corrected_poccs.log` — POCS started from legacy candidate on corrected model stuck at stationarity ~414 (documented negative attempt).
* `submission.json`.

Reproduce (from repo root; pinned Python, no CUDA):
```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sign_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/corrected_scs_audit.py
# SCS corrected run (diagnostic; ~152 s): scripts/scs_corrected.py 4000 100
```
