# p3-w18 — P3-PAIRMI-KILL worker diagnostics

**Assignment:** build the KILL-RECORD candidate `P3-PAIRMI-KILL` testing a 2-point
Shearer/entropy margin (mean pairwise coordinate mutual information), plus prior-art
and record queries. **Status:** `killed` · **Gate:** `passed: false`
(failing check `species1.beats_local_decay.d5`). **Label:** finite-level numerical;
not a proof and not a Θ(C₇) bound.

## Definitions

For each staged record code I ⊂ Z₇^d of size M, with X uniform on I:

- `I(X_i;X_j) = H(X_i) + H(X_j) − H(X_i,X_j)` in **nats**, from the exact empirical
  stored-coordinate marginals `p_i(a)=#{v∈I:v_i=a}/M` and joint
  `p_ij(a,b)=#{v∈I:v_i=a,v_j=b}/M`.
- code score = mean over all `C(d,2)` pairs; **margin `M_d` = min over staged codes
  at dimension d** of that mean.
- direction `higher_is_better`, frozen baseline `(3/7)^d`.

Staged codes: d=4 `M=108`, d=5 `M=367`, d=6 `M=1109`, d=7 `M=3670` and `M=3686`
(seeds under stage12 `plan_a1_cont_md/seeds/` and stage25 `d7_seed_3670_chiral.json`).
All five codes independently audited: unique points, **0 adjacent pairs** (FFT
autocorrelation rounded, `lib/seed_io.py` method).

## Exact values (output.json)

| d | margin M_d (nats) | baseline (3/7)^d | excess | ratio | beats? |
|---|---|---|---|---|---|
| 4 | 0.051226601720 | 0.033735943357 | +0.017490658363 | 1.518458 | yes (advisory) |
| 5 | **0.005476436065** | 0.014458261439 | **−0.008981825374** | 0.378776 | **NO** |
| 6 | 0.007346234723 | 0.006196397759 | +0.001149836963 | 1.185565 | yes (marginal) |
| 7 | 0.065837459419 | 0.002655599040 | +0.063181860379 | 24.791943 | yes |

Per-code mean / min / max pairwise MI (nats):

| code | d | M | mean | min (pair) | max (pair) |
|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | 0.051226601720 | 0.012045981699 [1,2] | 0.122725621572 [2,3] |
| M367_d5 | 5 | 367 | 0.005476436065 | 0.001561073895 [1,4] | 0.009709261673 [1,3] |
| M1109_d6 | 6 | 1109 | 0.007346234723 | 0.001799580505 [0,1] | 0.025421300310 [1,5] |
| M3670_d7 | 7 | 3670 | 0.072377521876 | 0.000000000000 [0,2] | 1.470808476322 [0,1] |
| M3686_d7 | 7 | 3686 | 0.065837459419 | 0.000170395180 [0,5] | 1.349552319528 [5,6] |

`output.json` also carries the symmetric per-pair MI matrix (in nats, null diagonal),
the pair list, min/max pairs, source paths and SHA-256s, and the independence audits.

## Smallest falsifying witness

d = 5 code **M = 367** (`seed_d5_367.txt`, sha256
`d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`):
mean pairwise MI = **0.005476436065 nats < (3/7)⁵ = 0.014458261439**,
deficit **0.008981825374 nats** (ratio 0.378776). Gate check
`species1.beats_local_decay.d5` observes `excess = -0.008981825373691974`.

## Interpretation / kill

The pair-marginal mutual-information structure collapses below the local-conditioning
baseline at d = 5, so this 2-point entropy statistic cannot supply a uniform-scale
global-in-d obstruction. d = 6 clears its baseline only marginally, and the d = 7
mean is dominated by a few strongly correlated pairs (max pair MI ≈ 1.47 nats while
some pairs are ~0), not by a uniform pair lower bound.

## Scripts

- `script.py` → `output.json` (1.8 s): detailed per-code MI, matrices, audits,
  margin table, witness. Reproduce:
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
- `prior_art.py` → `prior_art_queries.json`: 12 FTS5 queries against
  `memory/ARCHIVE_INDEX.sqlite` (read-only). `scripts/archive_search.py` could not run
  because it hardcodes `REPO_ROOT=/home/callard/shannon`; the sqlite index was queried
  directly instead. Hit counts: `mutual information` 49, `Shearer` 429,
  `pairwise mutual` 45, `pairwise mutual information` 0, `Shearer AND Marton` 42,
  `"pairwise mutual"` 1 (an unrelated gen14 proposal).
- `submission.json` — machine-readable summary; candidate files live in
  `../../candidates_lead/P3-PAIRMI-KILL/` (`manifest.json`, `evaluate.py`,
  `output.json`, `gate_result.json`, `submission.json`, `README.md`).

## Prior-art / bucket placement

Closest closed buckets **7, 18, 19**. Not a channel capacity / induced-subgraph-cover
Shannon–ZY–Ingleton bound (Bucket 7), not a Bohr-bias SDP (Bucket 18), not 2^d-cube
hole counting (Bucket 19). The repo's FI-4 / Shearer–Marton hits are fractional-cover
block-Marton channel bounds in `c7_discovery_lab`, not this coordinate-marginal
statistic. Result is reported as a killed finite-level test.
