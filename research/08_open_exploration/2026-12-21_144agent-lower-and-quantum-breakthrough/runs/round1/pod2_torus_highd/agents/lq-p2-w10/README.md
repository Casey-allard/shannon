# lq-p2-w10 — continuous-torus non-lattice packing search in d=6

**Assignment:** soft-cube relaxation (L-BFGS / FIRE / Langevin) on `(R/(7/2)Z)^6`,
target exact zero-conflict `M >= 1198`, plus exact rational snapping and verification.
**Tree:** `tree-cf3b9aaf4be9b9c1`; **task:** `task-23`; **pod:** `pod2_torus_highd`.

## Outcome (honest)

- **No exact witness with `M > 1118` was found; no witness JSON was produced.**
- Best numerical configurations:
  - `M = 1198`, random Sobol initialization + gradual compression: highest feasible
    compression target `mu = 0.700` (energy `E = 2.08e-15`, exact float min-sep
    `0.69343`); at `mu = 0.725` the relaxation jammed with `E = 6.25e-3`,
    `minsep_exact = 0.70000` (far below the required 1.0).
  - `M = 1118` mapped from the discrete seed `x -> x/2`: exact float min-sep
    `1.00000` (feasible baseline, already the known record via half-integers);
    attempting to expand to `mu = 1.01` failed (`E = 0.646`, `minsep = 0.97449`).
  - `M = 1118`, random Sobol compression: jammed at `mu = 0.800`, best exact
    float min-sep `0.76856`.
  - Seed + 1 inserted hole point (exact max potential): `E 0.6539 -> 0.1322`,
    `minsep 0.7412 -> 0.72111` (no feasible insertion). Seed + 2: `E 1.1599 ->
    0.3175`, `minsep 0.7340 -> 0.69936`.
- **Structural obstruction (half-grid rounding lemma, w13 / lead, re-derived and
  checked here):** the map `R(x)_k = floor(2 x_k + 1/2) mod 7` sends every valid
  continuous-torus packing in `(R/(7/2)Z)^d` (cyclic `L_inf >= 1`) to a
  zero-conflict code in `Z_7^d` of the same cardinality. Proof: in a coordinate
  with `L_inf` separation `>= 1`, put `y = 2x` (separation `>= 2` on the circle of
  circumference 7). For any `y_i, y_j` with cyclic distance `>= 2`, the rounding
  errors lie in `(-1/2, 1/2]`, so the rounded cyclic distance is strictly `> 1`,
  hence (integer) `>= 2`, i.e. the rounded vectors are non-confusable in
  `Z_7^d`. Conversely `x = s/2` embeds any `Z_7^d` code. Therefore
  `M_torus(d) = alpha(C_7^{boxtimes d})` exactly. In particular a continuous
  packing at `M >= 1198` can only exist if a discrete `Z_7^6` code of that size
  exists; the certified discrete baseline in d=6 is 1118 and no larger discrete
  code was found by this track. This explains the failure of all
  non-lattice relaxation attempts above.
- The numerical jamming margins above are **not** certificates of infeasibility:
  random-init compression is a weak local optimizer in high d (in d=3 it stalls
  around min-sep 0.867 even at M=33/34/35, while the known d=3 discrete record
  33 is feasible with min-sep 1.0). The infeasibility conclusion rests on the
  exact rounding lemma + discrete record, not on float heuristics.

## Method

Energy for `n = M` points `X` in `[0, 3.5)^d`:
`E_mu(X) = 0.5 * sum_{i<j} (mu - dtilde_ij(X))_+^2`, where
`dtilde_ij = logsumexp(beta * |s_ij,k|)/beta` over coordinates (smoothed cyclic
`L_inf` distance, `beta = 30..100`), or the exact max (`exact=True`). Gradients are
analytic. Neighbor lists are built with `scipy.spatial.cKDTree(boxsize=3.5)` and
vectorised `query(k, p=inf)` with a saturation fallback. Optimizer: `scipy`
L-BFGS-B (`ftol=1e-14..1e-16`, `gtol=1e-10..1e-12`, `maxcor=20`).
Gradual compression: start at `mu0=0.4`, increase `mu` by `0.025`; if `E < 1e-5`
accept and continue, otherwise stop and record the jam. A FIRE and Adam optimizer
are implemented in `torus_pack.py` (not needed for the final result).
Exact snapping machinery (`snap_grid`, `U_to_frac_strings`) is included and
would round to multiples of `1/q` with `q` even, but was never invoked on a
passing `minsep >= 1` configuration because none existed.

## Files

| file | purpose |
|---|---|
| `torus_pack.py` | sparse/dense soft-cube energy+gradient, exact-max variant, L-BFGS/Adam/FIRE, seed/hole helpers, rational snapping helpers |
| `compress_run.py` | gradual-compression driver with JSONL logs and `.npy` checkpoints |
| `rounding_lemma_check.py`, `rounding_lemma_check.out/.json` | exact-grid check of the rounding inequality, seed round-trip, rounded-relaxation conflict check |
| `exp_seed1118/` | M=1118 seed (`x=s/2`) compression: `log.jsonl`, `best_X.npy` (mu=1.0), `jammed_X.npy` (mu=1.01) |
| `exp_sobol1118_s11/` | M=1118 Sobol compression: jam at mu=0.800, best exact min-sep 0.76856 |
| `exp_sobol1198_s12/` | M=1198 Sobol compression: jam at mu=0.725, best feasible-stage min-sep 0.69343, jam min-sep 0.70000 |
| `exp_d3_M33/`, `exp_d3_M34/`, `exp_d3_M35/` | d=3 calibration runs (all jam mu=0.900, min-sep ~0.86–0.87) |
| `tmp_insertK1.npy`, `tmp_insertK2.npy`, `tmp_X1198_b20.npy` | residual checkpoints from the first probe (small, ~57 KB each) |

`rounding_lemma_check.out`:
```
1d_grid_check: {'grid_step': '1/100', 'pairs_with_cyc_y_dist_ge_2': 105350, 'violations': 0, 'ok': True}
seed_roundtrip: {'M': 1118, 'recovered_identical': True, 'verify_discrete_ok': True, 'min_cycle_check': True}
exp_sobol1198_s12 {'M': 1198, 'rounding_is_zero_conflict': False, 'verify_reason': 'kdtree found 3658 conflicting pairs; first [346, 442]'}
exp_sobol1118_s11 {'M': 1118, 'rounding_is_zero_conflict': False, 'verify_reason': 'kdtree found 2824 conflicting pairs; first [460, 620]'}
ALL_OK True
```

Key sha256:
- `torus_pack.py` `b153f5b13e4119ffcdfd3b11cd45f340ecf530027a553fee0a161a6245c5654e`
- `compress_run.py` `26c177fd1951fc13695089250d17c204d42b56bfb55d3e42c76e2ed7140ec4fa`
- `rounding_lemma_check.py` `cec80dc864de2f99553021e51cbbcf881c05f759f365d9f4ed06aa7faf071373`
- `exp_sobol1198_s12/log.jsonl` `f58c5255cccc597c1e9f4f8df97624d91c3af25e92aa55a3b0b3e245d1875769`
- `exp_sobol1198_s12/best_X.npy` `73e55d0ff484757784dc59861b329e4d920e22ba79e1ad3922d7dccddecc341f`
- `exp_seed1118/log.jsonl` `d0ecad6f3dcbe9962c5a083d1f7ce4780a2516ba152612b913e9238a995ef54b`

## Commands (all runs used the mandated environment)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd .../runs/round1/pod2_torus_highd/agents/lq-p2-w10

$PY -B -W error compress_run.py --d 6 --M 1118 --init seed --mu0 1.0 \
   --dmu 0.01 --mu_max 1.25 --iters 300 --beta 30 --workers 8 --out exp_seed1118

$PY -B -W error compress_run.py --d 6 --M 1118 --init sobol --seed 11 \
   --mu0 0.4 --dmu 0.025 --mu_max 1.10 --iters 300 --beta 100 --workers 4 \
   --k 320 --out exp_sobol1118_s11

$PY -B -W error compress_run.py --d 6 --M 1198 --init sobol --seed 12 \
   --mu0 0.4 --dmu 0.025 --mu_max 1.06 --iters 300 --beta 100 --workers 4 \
   --k 320 --out exp_sobol1198_s12

$PY -B -W error rounding_lemma_check.py
```

No other paths were modified; no git operations were performed; no witness
was certified (so `tools/pod2_exact.py verify_torus` / campaign verifier were
not run on a candidate).
