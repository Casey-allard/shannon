# lq-p4l-w07 — High Schmidt rank r=9..16 and dimension-growing constructions on C7⊠²

Agent: `lq-p4l-w07` (Pod 4 Lower, tree `tree-cf3b9aaf4be9b9c1`).
**Status: numerical, no m=11 witness found; no exclusion proof claimed.**

Scope: unrestricted entanglement-assisted zero-error ensembles on
`G = C7 ⊠ C7` (49 vertices, closed-neighborhood confusability mask `M` with
441 ones = 49·9, 196 edges) for `m=11` messages and Schmidt rank `r=9..16`
(local support dimension D=r).  The exact CLMW/Li–Zuiddam ensemble condition is

```
beta_i^u >= 0,  sum_u beta_i^u = rho (Tr rho = 1),
beta_i^u beta_j^v = 0 for i != j and u ~ v (u=v or edge).
```

Everything wrote only inside
`runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w07/`.
CPU only (`CUDA_VISIBLE_DEVICES=""`), Python exactly
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no git, no packages installed.

## Headline results

1. **Frame-exact rank-one-per-site search (prong 1), r=9..16.**
   Parametrisation `W_i = Q_i diag(lam)`, `Q_i^* Q_i = I_r`, `lam>0`,
   `||lam||=1`, `beta_i^u = w_i^u (w_i^u)^*`, objective
   `Fo = 2 Σ_{i<j} ||M ∘ (W_i W_j^*)||_F²` (`Fo=0` ⇔ feasible inside the
   rank-one-per-site ansatz).  Primary sweep: 64 deterministic runs
   (8 ranks × inits {haar, warm_m10_random, basis_orthogonal, dft} × 2 seeds,
   500 Adam steps, QR retraction, lr 0.01 exponential decay to 0.001,
   198 s wall, 4 workers).  **No Fo reached 1e-12; overall minimum Fo =
   0.08407826364 at r=15.**  Best per r:

   | r | best Fo | diagonal part | distinct-edge part | best init | seed |
   |---:|---:|---:|---:|---|---:|
   | 9 | 0.1237708051 | 0.0586835 | 0.0650873 | warm_m10_random | 2026131201 |
   | 10 | 0.1102622116 | 0.0538633 | 0.0563989 | warm_m10_random | 2026132200 |
   | 11 | 0.1062437550 | 0.0478215 | 0.0584223 | warm_m10_random | 2026133200 |
   | 12 | 0.1016445506 | 0.0465957 | 0.0550489 | warm_m10_random | 2026134200 |
   | 13 | 0.0979516298 | 0.0449140 | 0.0530376 | warm_m10_random | 2026135201 |
   | 14 | 0.0928006480 | 0.0446475 | 0.0481531 | warm_m10_random | 2026136201 |
   | 15 | 0.0840782636 | 0.0362852 | 0.0477931 | warm_m10_random | 2026137200 |
   | 16 | 0.0855726358 | 0.0346745 | 0.0508982 | warm_m10_random | 2026138201 |

   Warm starts from a feasible m=10 frame + random 11th frame clearly dominate
   all cold starts (e.g. at r=16: warm 0.08557 vs basis_orthogonal 0.14497,
   haar 0.17582, dft 0.17794).  For comparison, lead's independent sweep gave
   best Fo r9 .1263, r10 .1141, r11 .1961, r12 .2082, r13 .2004, r14 .1784,
   r15 .1601, r16 .1484; these runs improve every rank except r9 (slightly
   better here: .12377), and the gain is largest at r>=11.

2. **General PSD beta with factor rank s=2 per site (prong 2), r=9..12.**
   Exact POVM form `A_i^u = Y_i^u (Y_i^u)^*` (`Y_i^u ∈ C^{r×2}`),
   `Σ_u A_i^u = I_r` enforced exactly by retraction `Y_i^u ← S_i^{-1/2}Y_i^u`,
   `rho = L L^*`, `Tr rho=1`, loss
   `F = Σ_{i<j} Σ_{u~v} ||A_i^u rho A_j^v||_F² = Σ Tr(H^* B_i H B_j)`,
   `H=(L^*Y_i^u)^*(L^*Y_j^v)`, `B_i^u=(Y_i^u)^*Y_i^u`.  Analytic gradients
   were finite-difference checked (`outputs/psd_grad_check.json`:
   max relative error 7.7e-10).  Calibration: direct-sum m=10 rank-2 ensemble
   gives F=0 and residual ≤1.4e-17 at r=9..12
   (`outputs/psd_calibration_m10.json`).  m=11 sweep (120 Adam steps,
   lr 0.08, 12 runs + 4 calibrations, 138 s, 3 workers) found **no witness**:

   | r | best F | max cross-product Fro | own residual metric | best init | seed |
   |---:|---:|---:|---:|---|---:|
   | 9 | 0.01192928462 | 0.000494842 | 0.000494842 | random | 2026131400 |
   | 10 | 0.01286517187 | 0.000349244 | 0.000349244 | random | 2026132400 |
   | 11 | 0.01364188462 | 0.000405105 | 0.000405105 | random | 2026133400 |
   | 12 | 0.01458372033 | 0.000286159 | 0.000286159 | random | 2026134400 |

   `F` is a different (squared-operator-norm) loss than `Fo`; values are not
   directly comparable across prongs, but both vanish exactly at feasibility.
   POVM completeness error is ~machine zero by exact retraction; `verify_ensemble`
   reports `feasible_numeric_1e-12=False` for every best array.  Warm starts from
   the prong-1 best frames stayed at F≈0.024–0.028; random/basis-orthogonal starts
   reached 0.012–0.016.  Rank>1 effects were therefore tested (s=2 strictly
   generalizes rank-one-per-site), and did not reach feasibility.

3. **Structural results / explicit constructions (prong 3).**
   - `alpha(C7⊠²)=10` (HiGHS MILP, exact integer).
   - **r=11 full-support rigidity (R2, reproduced/verified).** With all 11 rows
     nonzero, each vertex carries an orthonormal 11-frame in C^11; the cross
     Gram matrix between adjacent frames must be diagonal and unitary, hence
     the two bases coincide up to phases.  Connectivity gives one global basis;
     then each message frame is rank-1 on its own line and cannot equal the
     common rho for 11 distinct lines.  Numerically the off-diagonal cross Gram
     is 6.1e-16.
   - **Per-edge tilt budget for r=11+d.** If at a vertex u the 11 unit rows
     e_i^u form an orthonormal 11-frame and L_u is the d=(r-11)-dimensional
     complement, then every non-aligned vector at a confusable neighbour v has
     the form α_j e_j^u + β_j with β_j ∈ L_u; orthogonality of the vectors at v
     forces the β_j to be pairwise orthogonal, so **at most d directions can
     tilt across any edge**.  Explicit constructions for r=12..16 attain
     k=min(d,11) tilts with zero off-diagonal cross Gram
     (`outputs/constructions_analysis.json`, tilt_budget section).
   - **Why r≥11 does not trivially give m=11.** The diagonal constraints only
     need 11 pairwise orthogonal vectors per vertex, which is available for
     r≥11.  But the frame equality ties all messages to the same rho, and
     cross-vertex orthogonality forces the adjacent bases to align in a
     diagonal pattern; at r=11 this collapses to commuting/rank-1 frames
     (impossible), and at r=12..16 only d extra directions per edge are
     available for non-alignment.  Sparse supports (zeros) can break the basis
     rigidity at r=11, and higher-rank PSD effects break it at all r; those
     were partly covered by the sparse row search and the s=2 PSD search.
   - **Naive "m=10 + 1 by extra dimensions" fails for the saturated code.** For
     the standard classical m=10 frame at r=10..16, the independent set I is
     dominating (every vertex outside I has an I-neighbour); at every I vertex
     the 10 messages span the same 10-dimensional subspace S=range(rho).  Any
     extra rank-one message orthogonal to the 10 fixed messages at I vertices
     lies in S^⊥, and by domination also outside I; its frame is supported in
     S^⊥ and cannot equal rho (supported on S, Tr(rho²)>0).  Quantified in
     `outputs/constructions_analysis.json` (max row leak ≤1e-16, complement
     dimension r-10, Tr rho²>0).
   - **Direct sums preserve m.** Direct sum of two feasible rank-one m=10
     ensembles at ranks r1,r2 is a feasible general-PSD m=10 ensemble at
     r=r1+r2 with block-diagonal rank-2 beta (verified F=0, residual 0 at
     5+4=9, 10+2=12, 10+6=16, 8+8=16; number of rank-2 sites = 4,2,6,8).
     It does not create an 11th message; the same construction is a natural
     rank>1 calibration but is rank-2-per-site, not representable as
     rank-one-per-site at shared vertices.  Tensor/product tricks do not help
     since C7⊠² is a fixed strong square and alpha*(C7)=3 gives only 3²=9.

## Honest interpretation / falsifier

- These are finite, nonconvex local searches over restricted ansätze
  (rank-one-per-site; rank-2-per-site POVM factors) at finite ranks r=9..16.
  A nonzero `Fo` or `F` at a local minimum is **not** an exclusion proof; it
  is numerical negative evidence only.  In particular no claim is made about
  general rank>2 PSD beta, nor about r>16, nor about sparse rank-one solutions
  outside the sampled basins.
- **Falsifier for the numerical claim:** any m=11 candidate in r=9..16 whose
  `common.verify_ensemble` residuals (sum, cross-product Frobenius,
  Hermiticity/PSD violation) are all `<1e-12`, or a saved best array whose
  recomputed Fo/F differs from the reported values.  No such candidate was
  found (overall frame Fo min 0.08408; PSD F min 0.01193).
- Positive residual trend: warm-started Fo decreases with r (0.1238 at r=9 to
  0.0841 at r=15, 0.0856 at r=16) and PSD F decreases from 0.01193 at r=9 to
  values stay in 0.012–0.015 across r=9..12, while rank-2 reaches a much
  smaller squared-operator loss than rank-one at the same r).  No discontinuity
  or approach to 1e-12 was observed.

## Files

Scripts (all deterministic and runnable under the mandated environment):
- `scripts/graphutil.py` — mask, MILP independent set, warm m=10 frame for all
  r (rank-10 padded for r>10), frame objective/gradient, finite-diff self-test.
- `scripts/frame_search.py` — prong 1 multi-start Adam/QR-retraction sweep.
- `scripts/psd_search.py` — prong 2 rank-s POVM-factor PSD search with analytic
  gradients, `--check-grad`, `--calib`, independent residual report.
- `scripts/constructions_analysis.py` — prong 3 structural checks, direct-sum
  calibration, tilt budget, naive-allocation obstruction.

Outputs:
- `outputs/frame_search_primary.json` — 64 run records, best Fo by r, runtimes.
- `outputs/frame_search_primary.log` — captured stdout.
- `outputs/frame_best/best_frame_r{9..16}.npz` and `.manifest.json` — best
  Q (m,49,r) complex128 and lam arrays with shape/dtype/sha256 receipts.
- `outputs/psd_search_s2_r9_12.json` and `.log` — rank-2 PSD sweep records,
  residual reports by r.
- `outputs/psd_best/best_psd_r{9..12}_s2.npz` and `.manifest.json` — best Y,
  L, rho arrays with hashes.
- `outputs/psd_grad_check.json`, `outputs/psd_calibration_m10.json`,
  `outputs/constructions_analysis.json`.
- `outputs/pilot_*.json`, `outputs/pilot_best/` — development timing probes
  (not used as final evidence).

Reproduction (from this directory; replace `python3` with the mandated
interpreter `/opt/homebrew/opt/python@3.15/bin/python3` and prefix
`CUDA_VISIBLE_DEVICES=""`; we used `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/graphutil.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/frame_search.py \
  --ranks 9-16 --steps 500 --seeds 2 \
  --inits haar,warm_m10_random,basis_orthogonal,dft --workers 4 \
  --out outputs/frame_search_primary.json --best-dir outputs/frame_best --tag primary
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/psd_search.py --check-grad
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/psd_search.py --calib --ranks 9-12 \
  --out outputs/psd_calibration_m10.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/psd_search.py \
  --ranks 9-12 --rankA 2 --steps 120 --seeds 1 \
  --inits warm_frame,random,basis_orthogonal --workers 3 --lr 0.08 \
  --out outputs/psd_search_s2_r9_12.json --best-dir outputs/psd_best --tag s2_r9_12
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/constructions_analysis.py
```

Runtime on the shared 8-core host (heavily loaded by other agents): frame
primary sweep 198 s, PSD s=2 sweep 138 s, constructions 8 s, gradient check ~4 s,
calibration 7 s.  All commands exited 0 under the mandated interpreter.

## Closed-bucket / isolation statement

Work is restricted to the Pod-4 lower-bound decision `alpha*(C7⊠²) ∈ {10,11}`
under the unrestricted POVM/ensemble definition.  It does **not** propose or
revive any classical upper-bound engine or any of Buckets 1–37, `POD1C`,
`T4-SHEARER-TC-1118`, or single-vertex `P3^⊠d` local-field variance floors.
It did not read other pods' or Upper-half Round-1 outputs; only `lower/common/c7sq.py`
and the lead's `lower/agents/lq-pod4-lower/notes_exact_constraints.md` were used
as shared lower-half context.  No protected paths were modified.
