# qd-p1-w21 — Round 2: Gap strip general-PSD counterexample search

Pod 1 Gap Lemma sub-track, Round 2. Lead `qd-pod1`; tree
`tree-a7e8c2de89848c9d`, task `task-41`. Full report:
[`SEARCH_REPORT_R2.md`](SEARCH_REPORT_R2.md).

## Outcome

**No feasible strip-local general-PSD configuration with
`Tr V_{P_a} = T > 3` was found for d=4..8.** The Gap strip inequality remains
open; no proof and no counterexample. All `T > 3` numerical points are
infeasible (orthogonality penalty `P ≥ 0.078` at the best d=4 point, larger
elsewhere). Exact rational T=3 witnesses for every d=4..8 are verified
(`X_0^0 = X_1^2 = X_2^4 = I_d`).

Highlights:
- w19 (d=4, `Σ dim V_i = 13 > 12`) SDP-optimal effect trace is only
  `T = 2.329`; w20 (d=7, `λ_max(ΣP_b)=22/7>3`) plus complement effects gives
  `T = 19/7 = 2.714`. Neither extremal structure yields a trace violation.
- Projected search at target `T ≥ 3.02` gives `P_min = 0.0776, 0.0980,
  0.1181, 0.1378, 0.1582` for d=4..8 (classical/equality basin); the penalty
  floor scales linearly to 0 as `T → 3⁺`.
- Ratio maximisation: no `f > 3` with small orthogonality residual; high
  `f = 4–7.9` occurs only at `g ≈ 0.03–0.05` (infeasible).
- 29 additional multi-start runs (perturbed seeds + random) did not improve
  the equality-basin floor or find a feasible point above 3.

## Files

- `SEARCH_REPORT_R2.md` — full report and tables.
- `submission.json` — structured Round-2 seat submission.
- `scripts/`:
  - `seed_analysis.py` — SDP-optimal PSD effects on w19/w20 range arrangements.
  - `build_seeds.py` — builds 18 Round-2 seeds (`outputs/seeds_r2.npz`).
  - `r2_ratio.py` — scale-invariant ratio maximisation L-BFGS-B d=4..8.
  - `r2_pg.py` — projected-gradient feasibility search over the convex body.
  - `r2_pg_curve.py` — penalty floor `P_min(T)` curve.
  - `r2_multistart.py` — 29 perturbed/random starts.
  - `exact_T3_witnesses.py` — exact rational T=3 and w20 identities.
  - `psd_lib.py`, `tangent_check.py` — shared helpers (tangent copy unused in R2).
- `outputs/`: `seed_analysis.json`, `seeds_r2.npz`, `seeds_r2_meta.json`,
  `r2_ratio.json`, `r2_pg.json`, `r2_pg_test.json`, `r2_pg_curve.json`,
  `r2_multistart.json`, `exact_T3_witnesses.json`.

## Reproduce

From this directory, with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:

```bash
python3 -B scripts/build_seeds.py
python3 -B scripts/r2_ratio.py --d 4 5 6 7 8 --maxiter 140 --random_starts 2
python3 -B scripts/r2_pg.py --d 4 5 6 7 8 --target 3.02 --mu 200 --iters 200 --inner 12 --max_seeds_per_d 8
python3 -B scripts/r2_pg_curve.py
python3 -B scripts/r2_multistart.py
python3 -B scripts/exact_T3_witnesses.py
```

CPU only; no git; no installs; writes only under this directory; no
`__pycache__`/`.pyc`/binaries.
