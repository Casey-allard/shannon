# lq-p4u-w11 — Upper-half reproducibility and certificate red team (seat 11)

**Agent:** `lq-p4u-w11` · **Pod:** `pod4_upper` · **Seat:** 11
**Tree/task references:** `tree-cf3b9aaf4be9b9c1`, `lq-pod4`, shared `task-25`.
**Status:** audit complete at 2026-12-20 22:04–22:07 EST.

## Deliverables

| File | Purpose |
| :--- | :--- |
| [AUDIT.md](AUDIT.md) | Full red-team findings: certified vs numerical-only claims, baseline recomputation, per-seat ledger, overclaim flags, blockers, scope check |
| [receipt_checker.py](receipt_checker.py) | Generic independent receipt checker + baseline adapter + artifact/submission auditor |
| [selftest_receipt_checker.py](selftest_receipt_checker.py) | 7 positive/intentional-failure fixtures for the checker |
| [baseline_clarabel_rerun.py](baseline_clarabel_rerun.py) | Fresh in-memory CLARABEL rerun of the old degree-3 NPA SDPs (read-only import; no writes outside this dir) |
| [outputs/audit.json](outputs/audit.json) | Machine-readable final audit: per-agent inventory, hashes, static compile checks, claim-language samples, solver discipline, scope audit |
| [outputs/baseline_receipt.json](outputs/baseline_receipt.json) | Recomputed old campaign degree-3 data from stored vectors (m=11 SCS witness) + structural recomputation |
| [outputs/baseline_clarabel_fresh.json](outputs/baseline_clarabel_fresh.json) | Fresh CLARABEL rerun (old wrapper): m=10 max-p, m=11 unscaled max-p, m=11 scaled fixed p=0.001 |
| [outputs/baseline_clarabel_fresh.log](outputs/baseline_clarabel_fresh.log) | Short log of the fresh CLARABEL rerun |
| [outputs/selftest_receipt_checker.json](outputs/selftest_receipt_checker.json) | Selftest result: 7/7 PASS |
| [outputs/selftest_run.txt](outputs/selftest_run.txt) | Selftest stdout capture |
| [outputs/audit_run.log](outputs/audit_run.log) | Final audit summary log |
| [outputs/selftest_fixtures/](outputs/selftest_fixtures/) | Synthetic fixtures (good, SCS-only, bad PSD, bad hash); excluded from agent scans |

## What the checker does

`receipt_checker.py` evaluates an explicit SDP receipt (`schema:
sdp_receipt_v1`): affine PSD blocks `M_k(x)=const_k+Σ_j x_j C_k[j]`, linear
equalities/inequalities, primal vector `x`, optional dual `(y, λ, Z_k)`. It
recomputes primal objective, equality/inequality residuals, every block minimum
eigenvalue (complex Hermitian supported), dual objective, stationarity
residual, dual PSD margins and gap. It also has a `npa_degree4` adapter matching
Pod 6's shared-verifier manifest format (recomputes SHA-256/shape/dtype and
minimum eigenvalue of every declared sentinel matrix; checks level 4,
CLARABEL-only solver, primal/dual gap, residual/eigenvalue tolerances,
`threshold − dual ≥ 1e−6`, and flags the fact that residuals/objectives are
manifest-claimed unless raw vectors/SDP data exist).

Solver discipline: a claim is accepted only with a CLARABEL solver tag and a
CLARABEL status (`optimal`/`optimal_inaccurate`); SCS-only data is labelled
`rejected_scs_only`/`rejected_scs_only_diagnostic` even when numerical
residuals look small. Floating-point CLARABEL passes are labelled
**numerical certificate**; this checker never promotes them to an exact proof.
A dual certificate needs dual feasibility (PSD + λ≥0 + stationarity) and gap
within tolerance. Overclaim flags fire on SCS-only evidence paired with
certificate/proof language, infeasible residuals paired with feasible/optimal
claims, missing dual data, or non-feasible duals.

Audit mode scans `upper/agents/lq-p4u-w01..w11`: file inventory with SHA-256,
submission.json field/reference validation, static compile of all `.py` under
the locked interpreter, claim-language samples, heuristic SDP-receipt
discovery, reuse of Pod 6's shared verifier when an `npa_degree4` manifest
exists, out-of-scope file check, `__pycache__`/`.pyc` check, and old-campaign
mtime check. A sandbox replay helper (`--replay-agent NAME`) copies an agent
directory into this agent's `replay/` and runs its verify/check-named scripts
there; it never executes against another agent's directory. (No full replay
was run at cutoff because no worker verification script was final.)

## Locked reproduction commands

Run from this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# 1. checker selftests (7/7 PASS)
$PY -B -W error selftest_receipt_checker.py

# 2. baseline degree-3 recomputation from stored vectors (fast)
$PY -B -W error receipt_checker.py --baseline --baseline-out outputs/baseline_receipt.json

# 3. fresh CLARABEL reruns of old degree-3 SDPs (slow ~2–2.5 min per solve)
$PY -B -W error baseline_clarabel_rerun.py

# 4. full upper-half audit (fast; writes outputs/audit.json)
$PY -B -W error receipt_checker.py --audit --out outputs/audit.json

# 5. evaluate one explicit sdp_receipt_v1 JSON
$PY -B -W error receipt_checker.py --check-receipt path/to/receipt.json --out outputs/receipt_eval.json

# 6. sandbox-replay an agent's verify/check scripts (copies into replay/<agent>/src)
$PY -B -W error receipt_checker.py --replay-agent lq-p4u-w09 --replay-timeout 300
```

`--rerun-baseline` on `receipt_checker.py` performs a strict `-W error` rerun
(no warning capture); it records status None when cvxpy/CLARABEL emits a
`UserWarning`. `baseline_clarabel_rerun.py` uses the old campaign's
warning-catching `_solve_sdp` wrapper and reproduces the stored legacy status
and residuals.

## Headline audit results (see [AUDIT.md](AUDIT.md) for detail)

- **Final refresh (22:13 EST): 7/11 workers had `submission.json` + `README.md`**
  (w02, w05, w06, w07, w09, w10, w11; missing: w01, w03, w04, w08) and
  **0 CLARABEL degree-4 receipts/manifests exist** (0 receipts evaluated,
  0 SCS-only claim flags, 0 overclaim flags). No m=11 exclusion is certified;
  `alpha*(C7⊠²) ∈ {10,11}` remains open.
- Baseline m=11 SCS p=0.0005 witness recomputed from its 392-vector: worst
  block eigenvalue **−1.920352989609255e−9**, max equality residual
  **3.823800034474887e−13**, full M/L min eigenvalues
  **−1.6619323781374184e−12** / **−1.920352989609279e−9**; all stored values
  match (0.0 abs diff on full matrices). **SCS-only → rejected for
  certificates.**
- Baseline m=10 CLARABEL calibration reproduced bit-for-bit:
  `optimal_inaccurate`, p=**0.02040816326787014**, worst block eig
  **−4.295672620045006e−13**, equality residual **6.344298001580368e−13**.
- m=11 CLARABEL unscaled → `SolverError` (no x); scaled fixed p=0.001 →
  `optimal_inaccurate` with worst block eig **−1.0895516223624263e−6** and
  `S−p=−6.3056e−4` (not feasible, not a certificate). Both reproduce legacy
  residuals to 0.0 abs diff.
- Available worker artifacts (w01–w10): structural/orbit counts and degree-4
  block structure (w01/w02/w03; w02 independently recomputed: 80 blocks, max
  148, Σsize²=226483, m=11 reconstructed dim 291061); direct-CLARABEL
  conditioning m=10 control only (w05); degree-4 clique-localizer
  formulation + m=3 validation only (w06); local Gap-Lemma lemmas L3/L4 +
  refuted candidates, no global D≥9 proof (w07); strip/rank diagnostics and
  an SCS-only baseline copy (w08); baseline independent audit 52/52 (w09);
  θ/θ′ alternative-bound analysis (w10). All are numerical or exact-count
  diagnostics; none is a degree-4 CLARABEL dual certificate or a global
  Gap-Lemma proof.
- Scope: all observed files are within allowed upper-half locations; no
  `__pycache__`/`.pyc`; old campaign untouched; no lower/other-pod files read.
- Red-team flags: w10's key `best_proven_upper_bound_from_this_seat` is
  misleading wording for the known θ floor (`proved_new_theorem_here: False`);
  w07 strip scan is incomplete (40/91 and 40/239 patterns tested for d=5/6);
  w03 `.time.txt` and w05 `deg4_X_m11.log` are empty placeholders.

## Files / directories

```
lq-p4u-w11/
├── AUDIT.md
├── README.md
├── submission.json
├── receipt_checker.py
├── selftest_receipt_checker.py
├── baseline_clarabel_rerun.py
├── replay/                       # sandbox for --replay-agent (empty at cutoff)
└── outputs/
    ├── audit.json
    ├── audit_run.log
    ├── baseline_receipt.json
    ├── baseline_clarabel_fresh.json
    ├── baseline_clarabel_fresh.log
    ├── baseline_rerun.log
    ├── selftest_receipt_checker.json
    ├── selftest_run.txt
    ├── selftest_fixtures/
    └── shared_verifier/
```
