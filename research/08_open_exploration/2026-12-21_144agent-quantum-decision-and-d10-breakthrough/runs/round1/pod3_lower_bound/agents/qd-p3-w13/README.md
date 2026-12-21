# qd-p3-w13 — d=9 twisted-phase k0≠0 global BP/WP decimation

- **Agent:** `qd-p3-w13` (Pod 3, `pod3_lower_bound`, Part B non-K5 seat 2/12)
- **Subtask:** d=9 twisted-phase k0≠0 global belief/warning propagation decimation
- **Write scope:** this directory only (no git, no installs, no agents spawned; pinned Python `-B -W error`, `CUDA_VISIBLE_DEVICES=""`).
- **Baseline:** `B = 3.2588407547461085`; d=9 beats B iff `M >= 41455` exactly. Prior best explicit d9: `M = 39636` (108×367 product, verified control below).
- **Status:** `explored_negative_no_improvement` — **no baseline-beating witness and no improvement above 39636**.

## Headline result (honest)

No new d=9 record was obtained. The best **overall verified** witness saved here is the prior seed control
`M=39636` (`witnesses/qd-p3-w13-d9-M39636-seed-control-v1.json`, sha256
`84edb8ebce171182507974e481ff9869dc6f8a91cfd99a16a031cf8bd53a2c4d`), accepted by the pinned verifier
(`outputs/verify_seed_control.json`, status `verified`, `beats_certified_baseline=false`).

The best **own** construction is a coset-union lift of a gauge-reduced twisted-phase BP decimation:
`M = 31213` (`13 × 7^4`), `witnesses/qd-p3-w13-d9-M31213-coset-bp-v1.json`, sha256
`d3388d637b5c145c982b03154b7d8256683ec6887596df0d4c435e2cdf236976`, pinned verifier accepted
(`outputs/verify_coset_M31213.json`). This is below the prior 39636 by 8423 points.

A direct full-torus Z7^9 mean-field BP diagnostic gave valid but small sets: `M=8877` for k0=0 and
`M=3750` for the all-ones tilt (`outputs/full_d9_k0zero_pts.npy`, `outputs/full_d9_all1_pts.npy`; the
k0=0 one was also passed through the pinned verifier, `outputs/verify_fullbp_M8877.json`).

## Important structural correction to the literal task formulation

The task description says "at-most-one constraints on closed neighborhoods" on Z7^9. In
`C7^⊠9`, `N[v] = v + {-1,0,1}^9` is **not** a clique (e.g. `v-e_1` and `v+e_1` both lie in `N[v]`
but differ by 2 in coordinate 1, so they are non-adjacent and may both be selected). Requiring at most
one selected point per closed neighborhood is a strictly stronger condition and would give
`M <= 7^9 / 3^9 = 2050.45`, i.e. `M <= 2050` — it can never approach 39636, let alone 41455.
All BP/WP runs here therefore use the **exact** pairwise strong-product conflicts:
`x_u + x_v <= 1` whenever `u-v` has all cyclic coordinates in `{-1,0,1}` (degree `3^9-1 = 19682`),
with box/FFT convolutions and exact greedy decimation.

## What was actually done

### 1. Gauge-reduced (quotient) twisted-phase BP/WP on F7^5 (`scripts/bp_decimation.py`)

Because the literal Z7^9 factor graph has 40,353,607 variables × 19,682 neighbors (~4e11 edges),
message arrays per edge are intractable here. We gauge-reduce by a cube-free 4-dimensional
F7-subspace `H = rowspace[I_4 | A] <= F7^9`:
- `pi(x1,x2) = x2 - x1 A mod 7` maps Z7^9 onto the quotient torus F7^5 (n = 16807),
- `S = pi(B)\{0}`, `B = {0,±1}^9`, is the exact conflict set (degree |S|),
- any independent `T` in the quotient Cayley graph lifts to an independent set `pi^{-1}(T)` in Z7^9
  of size `7^4 |T| = 2401 |T|`.
- Characters `chi_k0(x) = omega^{k0·x}` of F7^5 are the twisted boundary conditions / phase tilts;
  k0=0 is the uniform Bragg mode. Real fields were initialized with `h0 + amp·Re chi_k0`; complex
  phases `Im chi_k0` were recorded; gauge shifts were applied through `phi`.

We first optimized `A` with an F7 hill-climb minimizing |S| while maintaining `H ∩ B = {0}`
(`scripts/explore_A.py`): random cube-free A had mean |S| ≈ 12061 (60 samples, range 9330–13220);
hill-climbing reached |S| = 3380 at
`A = [[4,2,5,5,0],[5,5,1,1,0],[1,5,3,3,0],[5,2,1,1,0]]` (`outputs/bestA_k4.npy`,
`outputs/quotient_best_stats.json`). Theta bound on quotient α is ⌊48696.23/2401⌋ = 20;
Hoffman spectral bound on this quotient is 3549 (very loose). A bitset/FFT LNS max-clique heuristic
(`scripts/mis_search.py`, `scripts/sample_quots.py`) reached |T|=13.

Soft BP is the hard-core naive/TAP mean-field iteration
`h_i ← λ − Σ_{j∈N(i)} log(1+e^{h_j})`, computed exactly as a length-7 5-D group FFT convolution
with `1_S`; damping `alpha=0.25`, 35 iterations per decimation round. Decimation picks `argmax h`
among available vertices, excludes its closed conflict neighborhood, and re-runs BP from the current
field. WP is the discrete warning-thresholded sibling on the same convolution (`theta_thresh=0.5`,
λ=6, 20 iterations). All 19 runs gave exactly independent quotient sets
(`outputs/bp_decimation_results.json`, `logs/bp_decimation_stdout.txt`).

| k0 vector | soft BP best |T| (M) | WP |T| (M) |
|---|---|---:|---:|
| k0=0 (uniform + 0.02 noise) | 11 (26411) | 11 (26411) |
| (1,0,0,0,0) | 12 (28812) | 12 (28812) |
| (1,1,0,0,0) | 11 (26411) | 9 (21609) |
| (1,1,1,1,1) | **13 (31213)** | 9 (21609) |
| (1,2,3,4,5) | 10 (24010) | 9 (21609) |
| (2,0,3,0,1) | 12 (28812) | 9 (21609) |

So nonzero phase tilt genuinely breaks the k0=0 uniform lock-in and raises the best quotient
independent set from 11 to 13 cosets (+18% in M: 26411 → 31213), but the gauge-reduced family's
attained values stay below the 39636 seed (needing |T|≥17 to beat 39636, ≥18 to beat baseline).

### 2. Direct full-torus Z7^9 mean-field BP (`scripts/bp_full_d9.py`)

We also ran direct float32 BP on all 40,353,607 vertices, with the exact open-neighborhood sum as
9 rolling periodic 3-point axis sums (`conv_open`). Parameters: λ=12.6, h0=−6.85, damping 0.08,
6 BP iterations, then BP-guided greedy decimation over the top 250,000 beliefs (exact 3^9 blocking).
- k0=0 (+0.02 noise): max_h reached −6.85, sum_belief 40182 at iter 5 → greedy `M=8877`.
- k0=(1,…,1), amp=1.5: max_h −6.52, sum_belief 40380 → greedy `M=3750` (the tilt clustered the
  highest beliefs so greedy accepted fewer from the top slice).
Both are exactly 0-conflict (`exact_independent=true` in `outputs/full_d9_*_hist.json`); both are
far below 39636. The mean-field field stayed nearly uniform (Bragg lock-in / no sharp crystallization
in this budget). Captured logs: `logs/full_d9_k0zero_stdout.txt`,
`logs/full_d9_all1_stdout.txt`, `logs/full_d9_timing_stdout.txt`.

## Exact commands (all pinned, CUDA hidden)

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w13
PY=/opt/homebrew/opt/python@3.15/bin/python3
CAMP=../../../../../   # campaign root path

CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/explore_A.py
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/bp_decimation.py > logs/bp_decimation_stdout.txt 2> logs/bp_decimation_stderr.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/bp_full_d9.py --k0 0,0,0,0,0,0,0,0,0 --amp 0 --bp-iters 6 --top-k 250000 --rounds 0 --tag k0zero > logs/full_d9_k0zero_stdout.txt 2> logs/full_d9_k0zero_stderr.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/bp_full_d9.py --k0 1,1,1,1,1,1,1,1,1 --amp 1.5 --bp-iters 6 --top-k 250000 --rounds 0 --tag all1 > logs/full_d9_all1_stdout.txt 2> logs/full_d9_all1_stderr.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error $CAMP/checks/verify_lower_and_quantum.py --witness witnesses/qd-p3-w13-d9-M39636-seed-control-v1.json --json-out outputs/verify_seed_control.json
CUDA_VISIBLE_DEVICES="" $PY -B -W error $CAMP/checks/verify_lower_and_quantum.py --witness witnesses/qd-p3-w13-d9-M31213-coset-bp-v1.json --json-out outputs/verify_coset_M31213.json
CUDA_VISIBLE_DEVICES="" $PY -B -W error $CAMP/checks/verify_lower_and_quantum.py --witness witnesses/qd-p3-w13-d9-M8877-full-bp-k0zero-v1.json --json-out outputs/verify_fullbp_M8877.json
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/make_summary.py
```

Verifier results (pinned `verify_lower_and_quantum.py`, both exact methods, exit 0):
- `outputs/verify_seed_control.json`: `ok=true`, status `verified`, `M=39636`, `d=9`, `beats=false`.
- `outputs/verify_coset_M31213.json`: `ok=true`, status `verified`, `M=31213`, `d=9`, `beats=false`, root `3.1576981486393`.
- `outputs/verify_fullbp_M8877.json`: `ok=true`, status `verified`, `M=8877`, `d=9`, `beats=false`.

## Deliverables / artifact map

- `submission.json` — machine-readable deliverable (agent, seat, subtask, status, best, witness paths, verification, artifacts, summary).
- `outputs/summary.json` — full aggregated numerical record (19 quotient BP/WP runs, full-d9 runs, hashes, spectral stats).
- `witnesses/` — three complete `discrete_z7` witness JSONs (all pinned-verifier accepted).
- `scripts/` — runnable code: `f7quot.py`, `explore_A.py`, `try_mis.py`, `mis_search.py`, `sample_quots.py`, `spectral_quot.py`, `bp_decimation.py`, `bp_full_d9.py`, `make_summary.py`.
- `outputs/` — JSON results, NPY point sets/matrices, verification reports.
- `logs/` — captured stdout/stderr.

## Honest limits / blockers

- No full 40M-variable edge-message BP was run (4e11 directed edge messages intractable on this
  machine); the gauge-reduced quotient BP and the full-torus vertex-field mean-field BP are the two
  implemented variants. The full-torus mean-field variant stayed near-uniform in the bounded run.
- The best quotient `T` found is 13 cosets; reaching 17 would require finding a larger independent
  set in a quotient graph whose theta bound is only 20.28 — heuristic BP/LNS found 13, not a proof
  of the quotient maximum.
- No baseline beat, no improvement over prior d9 39636; no corridor movement claimed.
- `scripts/try_mis.py` has a slow 500-round local-improve tail and timed out (exit 124) when re-run;
  its result is independently captured in `scripts/bp_decimation.py` / `scripts/mis_search.py`.
