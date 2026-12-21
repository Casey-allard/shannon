# W01 — Round-2 R2-6: general K>1 block-frame search (implementation + verified warm-source aggregation)

**Agent:** `lq-p4l-w01` · **Pod:** `pod4_lower` · **Tree:** `tree-cf3b9aaf4be9b9c1` · **Task:** R2-6
**Status:** `numerical` — no m=11 witness, no `<1e-12` candidate, no impossibility claim.
**Round-2 execution status (honest):** the seat was reactivated at 2026-12-20 23:04 ET; the
`scripts/r2lib.py` general-K block-frame library was written and is verified below, but the
Round-2 wrap-up directive ("stop launching new searches") arrived immediately afterwards. **No new
Adam/RCG/L-BFGS-B optimization sweep was launched.** The delivered work is: (i) the verified
general-K block-frame implementation, (ii) a rapid (<1 s) independent verification/aggregation of
the existing round-1 warm sources (W01, W11, W05, W07) inside the block-frame parametrisation,
and (iii) the best-Fo-per-(r,K) table of record with explicit provenance. Uncompleted items are
listed in §5.

---

## 1. Exact general-K block-frame formulation implemented

Shared definitions from `../../common/c7sq.py` (read-only): `V = Z7 x Z7`, `NV = 49`, confusability
mask `M` (441 ordered confusable pairs, 196 edges). For `K >= 1`, `N = 49K`, rows indexed `(u,k)`.

```
Q_i in C^{N x r},  Q_i^* Q_i = I_r,   theta in R^r,  rho_eig = softmax(theta) > 0,
D = diag(rho_eig),  rho = diag(rho_eig),  W_i = Q_i diag(sqrt(rho_eig)).
A_i^u = Q_i^{u*} Q_i^u  (r x r),  sum_u A_i^u = I_r.
beta_i^u = rho^{1/2} A_i^u rho^{1/2} = D^{1/2} A_i^u D^{1/2}.
Fo = 2 sum_{i<j} sum_{u~v} || W_i^u (W_j^v)^* ||_F^2
   = 2 sum_{i<j} sum_{u~v} Tr(D A_i^u D A_j^v)
   = 2 sum_{i<j} || (M kron ones(K,K)) o (W_i W_j^*) ||_F^2.
Fo = 0  <=>  exact m=11 zero-error ensemble for this ansatz.
K = 1 is the round-1 one-vector-per-site frame; K = r is COMPLETE for general PSD beta ensembles
(rank-one decomposition of each beta_i^u into <= r summands, placed in the r block rows).
```

Analytic gradients (`scripts/r2lib.py::blockframe_grad`), complex Wirtinger convention:

```
C_i^u = D A_i^u D,   Kmat_i^u = sum_{j != i} sum_v M[u,v] C_j^v
G_A = 2 Kmat,   G_Q = 2 Q G_A,   G_theta = J_softmax^T [4 Re diag(sum_{i<j} sum_{u~v} (M (A_i D)) A_j)]
```

Optimisers implemented and ready (not run in a sweep): `adam_block` (Stiefel polar retraction via
Gram-eigh, lr schedule), `rcg_block` (Riemannian Polak–Ribière+ CG with Armijo, projection vector
transport), `lbfgsb_block` (Euclidean `(Re Q, Im Q, theta)` with analytic gradient + quadratic
Stiefel penalty `mu ||Q^*Q - I||_F^2`, polar-projected audit). Warm helpers:
`classical_m10_Q_Kblock` (exact feasible m=10 code for all r <= 20, any K, built from the two
disjoint maximum independent sets `INDEP=(0,2,12,15,17,26,29,31,41,46)`,
`INDEP2=(1,3,13,16,18,21,30,32,35,47)`), `warm_m10_plus_random`, `random_stiefel_blocks`.

## 2. Verification completed (outputs/input_verification.json, log in outputs/logs/)

All checks ran in **0.44 s** under the mandated env (`CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `OPENBLAS_NUM_THREADS=1
OMP_NUM_THREADS=1`).

| Check | Result |
|---|---|
| Finite-difference gradient, r=4, K=2 (m=11) | `max abs err grad_theta = 1.24e-8`; `max rel err grad_Q = 2.15e-7` (convention `dFo = Re<G_Q,dQ>`) |
| Fo vs independent explicit block-`W` formula | `abs diff = 1.78e-15` |
| Exact m=10 calibration `Fo=0` for r=3..16, K in {2, min(4,r), r} | **all zero** (`Fo < 1e-24`, `Q` orth err `< 1e-12`) |
| W11 warm reconstruction r3 K2 (seed 20264921) | our Fo `0.4444614286556284` vs reported `0.4444614286556277` (`diff 7.8e-16`); cross max matches 0.03741221831 |
| W11 warm reconstruction r5 K5 (seed 20267221) | our Fo `0.2401281350204781` vs reported `0.2401281350204779` (`diff 2.2e-16`); cross max matches 0.00861119062 |
| W11 warm reconstruction r8 K4 (seed 20270121) | our Fo `0.1413515319524510` vs reported `0.1413515319524508` (`diff 2.8e-16`); cross max matches 0.00256245880 |
| W05 general POVM r5 complex `povm_5_cplx_best` | Fo from betas `4.4389036622` = Fo from reconstructed K=5 block frame `4.4389036622` (Q orth err 1.8e-15); W05's own limiting residual is a different loss normalisation |
| W07 psd s2 r9 `best_psd_r9_s2` | Fo from betas `2.188757394`; reconstructed K=2 block frame after polar projection `2.188568864` (rel. diff 8.6e-5 from truncation/projection); `sum_u A_i^u - I` max abs `3.1e-15` |
| W01/W07 K=1 best frames embedded into K=2 | Fo reproduced identically (see table, e.g. r12 `0.0976849589`, r16 `0.0855726358`) |

No candidate has any residual near `1e-12`; the minimum Fo among all inspected round-1 states is
`0.0840782636` (W07 r15 K=1). No `povm_code` m=11 manifest was written.

## 3. Best Fo known per (r,K) (from read-only round-1 inputs; independently re-verified where marked)

Source key: **W01** = round-1 W01 best frames K=1 (verified embedding), **W07f** = W07 frame_best K=1
(verified embedding), **W11** = W11 reported best block-frame per (r,K) (the three reconstructed
examples above match to `1e-15`; others are reported values not re-run), **W07s** = W07 psd s2
candidate converted to K=2 (Fo from block frame), **W05** = W05 general POVM converted to K=r
(not better than W11 for r=3..5).

| r | K=1 | K=2 | K=3 | K=4 | K=5 | K=6 | K=7 | K=8 | K=r |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.444444444 (W01) | 0.444461429 (W11) | 0.444449100 (W11) | — | — | — | — | — | =K3 |
| 4 | 0.312500024 (W01) | 0.312525938 (W11) | — | 0.312827305 (W11) | — | — | — | — | =K4 |
| 5 | 0.240177184 (W01) | 0.240725961 (W11) | — | 0.240325826 (W11) | 0.240128135 (W11) | — | — | — | =K5 |
| 6 | 0.194446346 (W01) | 0.195025975 (W11) | — | 0.195079034 (W11) | — | 0.195221877 (W11) | — | — | =K6 |
| 7 | 0.163277720 (W01) | — | — | 0.163861969 (W11) | — | — | 0.163712689 (W11) | — | =K7 |
| 8 | 0.140731265 (W01) | — | — | 0.141351532 (W11) | — | — | — | 0.141411516 (W11) | =K8 |
| 9 | 0.123458338 (W01) | 2.188568864 (W07s) | — | — | — | — | — | — | not tested |
| 10 | 0.110001081 (W01) | — | — | — | — | — | — | — | not tested |
| 11 | 0.104420150 (W01) | — | — | — | — | — | — | — | not tested |
| 12 | 0.097684959 (W01) | — | — | — | — | — | — | — | not tested |
| 13 | 0.097951630 (W07f) | — | — | — | — | — | — | — | not tested |
| 14 | 0.092800648 (W07f) | — | — | — | — | — | — | — | not tested |
| 15 | 0.084078264 (W07f) | — | — | — | — | — | — | — | not tested |
| 16 | 0.085572636 (W07f) | — | — | — | — | — | — | — | not tested |

Notes: `—` = not present in round-1 inputs (no R2 sweep was run to fill it). The best K=1 values
r9..16 come from W01 (r9..12) or W07 (r13..16). Round-1 W11 reported K>1 improvements over its own
K=1 values are modest (0.1–1.3%); no round-1 block-frame state is close to feasibility. The W07
psd-s2 and W05 general candidates have much larger Fo in this squared-trace normalisation (their
own reported residuals used different losses and are 2.86e-4..4.95e-4 and 4.86e-5 in their own
metrics, still >> 1e-12). `outputs/round2_summary.json` contains the machine-readable 29-entry
`best_foreknown_table` and full verification details; `outputs/input_verification.json` has all
per-state numbers.

## 4. Warm-source paths used for the verification (read-only inputs)

Round-1 root: `runs/round1/pod4_quantum_alpha/lower/agents/`
- `lq-p4l-w01/outputs/best_frames/r{03..12}_best.npz` (Q, lam; K=1)
- `lq-p4l-w07/outputs/frame_best/best_frame_r{9..16}.npz` (Q, lam; K=1)
- `lq-p4l-w11/outputs/arrays/blockframe_r{r}_K{K}_*.npz` (rho, A, betas; reconstructed to Q via eig)
- `lq-p4l-w05/outputs/candidates/povm_{3,4,5}_cplx_best.npz` (rho, betas general PSD, K=r)
- `lq-p4l-w07/outputs/psd_best/best_psd_r9..12_s2.npz` (Y, rho; rank-2, converted to K=2)

## 5. Uncompleted work / limitations (honest)

- **No Round-2 optimization run was executed** (wrap-up directive arrived immediately after
  activation). Consequently there are no new best arrays/manifests under
  `outputs/best_frames/` or `outputs/arrays/` (directories were created but remain empty).
- The requested full comparison `r=3..16`, `K=2..r` with longer Adam/L-BFGS-B warm+perturbed runs is
  **not completed**. Only round-1 values for K=1,2,4,r (r<=8) and K=1 (r=9..16) are available;
  K=3,5,6,... and all K>1 for r>=9 are untested in this seat.
- `scripts/r2lib.py` is ready for that sweep (analytic gradients verified; optimisers implemented),
  but no new numerical evidence about m=11 is claimed beyond the round-1 values above.
- This is a nonconvex local-search problem and all reported Fo>0 values are numerical negative
  evidence only, not impossibility certificates. `alpha*(C7⊠²) in {10,11}` is unchanged.
- Rank-one-per-block decomposition with K<r is a restriction; K=r is complete for general PSD beta
  at Schmidt rank r, but no search was run for r>16 or K=r on new seeds.

## 6. Falsifier and closed-bucket avoidance

**Falsifier:** an explicit block-frame state `(Q, theta)` (any r, K) with `Q_i^*Q_i=I_r`,
`sum_u beta_i^u = rho`, and all confusable cross-product residuals `< 1e-12` (equivalently Fo=0 to
machine precision, or a `common.verify_ensemble` audit with `feasible_numeric_1e-12=True`) would
falsify the negative result and must be saved via `common.save_candidate` with a `povm_code`
manifest. No such state was found.

**Closed-bucket avoidance:** constructive entanglement-assisted lower-bound search on C7⊠²
(CLMW / Li–Zuiddam operator condition) only; no classical upper-bound proposal, no revival of
closed Buckets 1–37, POD1C, T4-SHEARER-TC-1118, or single-vertex P3^⊠d local-field variance
floors; no protected paths and no old 2026-12-20 tournament files touched.

## 7. Artifact index (all under this round-2 agent dir)

- `scripts/r2lib.py` — exact general-K block-frame Fo/gradient, Stiefel polar/tangent ops, Adam,
  Riemannian CG, L-BFGS-B, classical m=10 calibration/warm helpers, save/verify utilities.
- `scripts/verify_inputs.py` — rapid verification + round-1 aggregation (exit 0, 0.44 s).
- `outputs/input_verification.json` — finite-difference check, calibration table, per-state
  reconstruction results, K=1 embeddings.
- `outputs/round2_summary.json` — captured summary: status, verification, 29-entry best known
  Fo per (r,K), warm sources, uncompleted items.
- `outputs/logs/verify_inputs.log` — captured stdout.
- `README.md`, `submission.json` — this report and machine-readable submission.

Reproduction:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_inputs.py
```
