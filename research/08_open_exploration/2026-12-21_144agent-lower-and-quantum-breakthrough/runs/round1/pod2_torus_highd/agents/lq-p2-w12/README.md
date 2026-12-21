# lq-p2-w12 — Continuous-torus non-lattice packing search in d=8

Agent: `lq-p2-w12` (Pod 2, `pod2_torus_highd`, tree `tree-cf3b9aaf4be9b9c1`, shared task `task-23`).

## Result (honest, final)

- **No continuous-torus packing with M > 12143 in d=8 was found; target M ≥ 12721 was not reached.**
- Best exact verified object: the **baseline reproduction** obtained by mapping the
  discrete Z_7^8 seed `seeds/d8_M12143.txt` via `x -> x/2`:
  - `M = 12143`, `d = 8`, root `12143^(1/8) = 3.2399682127669966`
  - exact cyclic L_inf minimum separation `= 1` (Fraction-verified, common denominator `L = 2`)
  - does **not** beat the certified baseline (`12143 < 12721`).
- Status: `numerical` (negative numerical search + exact baseline reproduction).
  A structural obstruction from the Pod-2 lead/w13 (checked by lead) explains the
  negative: the half-grid rounding `R(2x) = floor(2x + 1/2) mod 7` maps every valid
  continuous-torus packing to a zero-conflict Z_7^d code of the same M, hence
  `M_torus(d) = alpha(C7^{⊠d})` exactly and continuous relaxation cannot beat the
  discrete d=8 record at any d.

## Files

| file | content |
|---|---|
| `torus_opt.py` | torus energy/gradient: `E = sum_{i<j} max(0, R - d_inf_cyclic(i,j))^2`, periodic `scipy.spatial.cKDTree(boxsize=3.5)` neighbor pairs, FIRE, L-BFGS-B, farthest insertion |
| `pack_search.py` | adaptive pressure continuation, basin hopping, sequential insertion wrappers |
| `maximin.py` | smooth-maximin objective `G_beta = +(1/beta) log sum exp(-beta d_ij)` with analytic gradient, stagewise beta schedule |
| `finalize.py` | materializes + exactly verifies the d=8 baseline reproduction and writes the numerical log |
| `witness_d8_baseline_M12143.json` | exact rational continuous-torus witness (baseline reproduction, NOT an improvement) |
| `verification_d8_baseline.json` | `tools/pod2_exact.py` output: `verify_torus`, `check_bound`, sha256 |
| `check_verifier_output.txt` | `checks/verify_lower_and_quantum.py --witness ...` output: verified, 73,720,153 pairs checked |
| `numerical_log.json` | all diagnostic measurements (covering radius, pair counts, failed relaxations, lattice scans) |
| `finalize_output.txt` | captured stdout of `finalize.py` |

## Exact verification (captured)

Witness sha256:
`54f700c387be6c73290fe7f7a2293f2b65feeaada3c2401da92be8237e4dee74`

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize.py
-> verify_torus: {"ok": true, "kind": "continuous_torus", "d": 8, "n": 12143,
                  "reason": "ok", "L": 2, "min_sep": "1"}       (runtime 17.8 s)
-> check_bound: {"M": 12143, "d": 8, "beats_certified_baseline": false,
                 "root_float": 3.2399682127669966, "threshold_d": 12721,
                 "meets_threshold": false}

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness runs/round1/pod2_torus_highd/agents/lq-p2-w12/witness_d8_baseline_M12143.json
-> "ok": true, "status": "verified", "method": "exact_integer_lcm_pairwise",
   "pairs_checked": 73720153, "summary": {"accepted_as_certificate": 1,
   "checked": 1, "failed": 0, "passed": 1}
```

## Method and numerical findings

- Implemented squared-hinge soft-cube energy on cyclic L_inf (KD-tree periodic
  neighbor lists), FIRE and L-BFGS-B minimizers, adaptive pressure continuation
  in target separation R, and a smooth-maximin (soft-min) all-pairs optimizer
  with L-BFGS.
- **d=8 seed (M=12143) diagnostics:** dmin = 1.0 exactly; `cKDTree.query_pairs(r=1.0,p=inf)`
  gives 5,235,741 boundary pairs (grid shell); energy/gradient walltime
  18.4 s / 21.5 s / 25.0 s at R = 1.00 / 1.02 / 1.05. Sampling 50,000 uniform
  points gives max hole (covering radius) 0.749999 (< 1); quantiles
  `[0.4955, 0.6254, 0.7091, 0.7402]`. The seed is saturated: no single point can
  be inserted without global rearrangement.
- **Pressure continuation** on the d=4 M=108 seed stalled at Rmax = 1.000000
  (no positive slack found); sequential farthest-point insertion attempts
  (12 tries) all failed with residual energy 0.12–0.35.
- **Maximin** from the d=4 M=108 seed reached only dmin = 0.997452; adding a
  109th point (best of 10×5 farthest candidates) reached only dmin = 0.953824.
- **d=2 calibration:** M=10 discrete seed (dmin 1.0) compressed to dmin = 1.05;
  M=11 from compressed M=10 + insertion always collapsed to dmin = 0.875.
- **d=3:** random greedy discrete seed 29 -> maximin dmin 1.05; Z_7^3 MILP with
  60 s time limit returned only 31; cyclic-lattice scan found none for M=33..36.
- **d=4 cyclic lattice scan** (all canonical `w in (Z/M)^4`, separation condition
  `7*max_j min(k w_j, M-k w_j) >= 2M`): no cyclic lattice for M = 109, 110, 111.
- These failures are local-jamming observations only (not a proof of
  infeasibility by themselves); the rigorous obstruction is the lead's half-grid
  rounding lemma `M_torus(d) = alpha(C7^d)`.

## Commands

All Python runs used:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
No packages installed, no `__pycache__`/`.pyc` left, no writes outside this agent directory, no git operations.
