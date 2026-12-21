# p3-w10 — P3-BOHR-RANK worker submission (Pod 3, `pod3_globald`)

**Status:** `numerical` (finite-level d=4..7 diagnostic; not a Theta(C_7) bound)  
**Candidate:** `P3-BOHR-RANK` (Species 1), metric `heavy_b1_mode_f7_rank_fraction`, direction `higher_is_better`  
**Frozen gate:** `passed: true`, `failed_checks: []`, evaluator exit 0, runtime ~0.7 s.

## Deliverables (redirected paths)

- `workers_lead/p3-w10/script.py` — standalone detailed per-code evidence generator (does not import lib/ or candidate evaluator).
- `workers_lead/p3-w10/output.json` — per-code heavy b=1 count, exact F_7 rank, rank/d, heavy vectors, exact near-threshold audit, independence/Parseval checks.
- `workers_lead/p3-w10/submission.json` — evidence-contract submission (`is_candidate: true`, `gate_passed: true`, `status: "numerical"`).
- `workers_lead/p3-w10/README.md` — this file.
- `candidates_lead/P3-BOHR-RANK/manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`, `README.md` — complete candidate directory.

## Exact values

Metric: for each d, minimum over staged record codes at that d of
`rank_{F_7}(heavy b=1 Fourier modes)/d`, where `b(chi)=1` means exactly one
coordinate of `chi` is in `{3,4}` (outside `B_0={0,±1,±2}^d`) and heavy means
`|xhat(chi)|/M >= 0.25` (threshold fixed a priori). Rank is exact Gaussian
elimination over F_7 on the integer frequency vectors; the full `7^d` grid is
scanned.

| code | d | M | heavy b=1 | F_7 rank | rank/d | near-threshold exact |
|---|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | 34 | 4 | 1.0 | 0 |
| M367_d5 | 5 | 367 | 52 | 5 | 1.0 | 0 |
| M1109_d6 | 6 | 1109 | 70 | 6 | 1.0 | 16 (all agree) |
| M3670_d7 | 7 | 3670 | 72 | 7 | 1.0 | 0 |
| M3686_d7 | 7 | 3686 | 70 | 7 | 1.0 | 4 (all agree) |

Per-dimension minima (candidate `values`): `{"d4": 1.0, "d5": 1.0, "d6": 1.0, "d7": 1.0}`.
These strictly beat `(3/7)^d` at d=5,6,7:
`(3/7)^5=0.0144583`, `(3/7)^6=0.0061964`, `(3/7)^7=0.0026556`.

All five codes audit as independent (`0` adjacent pairs; autocorrelation worst
rounding fraction `<1e-6`), Parseval residual `0.0`. Heavy-mode membership is
float64 FFT for modes with margin `>2e-3` from 0.25 and exact cyclotomic
integer arithmetic for modes within `2e-3`; all 20 near-threshold decisions
agree with the float decisions. All `checks` in `output.json` are true.

## What is proved vs. numerical

- Exact arithmetic: F_7 rank of the listed heavy b=1 vectors; independence and
  Parseval audits; near-threshold cyclotomic threshold decisions.
- Numerical: FFT magnitudes identifying non-near heavy modes; finite-level
  observations on the five stored record codes only.
- Not claimed: no all-d theorem, no Theta(C_7) bound, no statement over all
  independent sets.

## Prior art / novelty

Closest closed Buckets: **18** (exp111 already reported full-rank heavy-mode
analysis on record codes), **17** (codim-1 Bohr bias), **27** (fixed-level
Terwilliger/Lasserre SDP). This is an exact full-grid F_7 rank certificate of
heavy b=1 modes, not a fixed-level SDP or codim-1 Bohr restriction; it makes
no new spectral-bound claim. Prior-art searches were run read-only against
`memory/ARCHIVE_INDEX.sqlite` (queries: `heavy AND Bohr AND rank`,
`"full-rank" AND "Bohr"`, `"b=1" AND "Fourier" AND "rank"`,
`"heavy modes" AND "rank"`); hits were the obstruction map Bucket 18 and §5
Target (a).

## Inputs

- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt`
- `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`

## Reproduce / falsifier

Run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error workers_lead/p3-w10/script.py`
from `runs/round1/pod3_globald/`; inspect `records[*].heavy_b1_f7_rank`,
`records[*].near_threshold_classifications`, and `checks`. Smallest falsifier:
any code whose heavy b=1 vectors have F_7 rank `< d`, or any near-threshold
mode whose exact cyclotomic decision flips the float decision, refutes the
reported 1.0 values. Frozen gate rerun:
`python3 -B -W error lib/gate_harness.py candidates_lead/P3-BOHR-RANK`.
