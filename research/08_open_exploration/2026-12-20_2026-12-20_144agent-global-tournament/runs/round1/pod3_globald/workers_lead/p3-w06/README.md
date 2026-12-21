# P3-B1-SURPLUS — b=1 Bohr-mass surplus over the flat baseline (KILL RECORD)

- **Candidate ID:** `P3-B1-SURPLUS`
- **Worker / pod:** `p3-w06` / `pod3_globald`
- **Species:** `species1` (finite-level, `d=4,5,6,7`)
- **Status:** `killed` (finite-level numerical; **not** a Θ(C₇) bound, not an all-`d` theorem)
- **Frozen gate:** `passed: false`, exit code `2`, **19/20 checks pass**, sole failure
  `species1.beats_local_decay.d7`
- **Gate version recorded:** `2026-12-20-v2`; evaluator exit 0; gate run time `0.993431 s`
  (gate-harness direct evaluator time `1.7912 s`; both far below 60 s)
- **Falsifier:** `d=7 M=3670 surplus < 0` (confirmed)

## What was tested

The naive extrapolation from the finite-`d` heavy-mode structure of the `exp111`
record codes (Master Obstruction Map §5 Target (a), Bucket 18): that the heavy
`b=1` Bohr modes produce a positive global-in-`d` excess of non-principal `b=1`
Fourier mass over the uniform flat baseline, large enough to beat the
local-conditioning decay `(3/7)^d` through `d=7`.

**Result: the hypothesis is killed numerically at `d=7`.** The surplus is
positive at `d=4,5,6`, shrinks monotonically, and turns negative at `d=7` on
both staged `d=7` records, falling below zero and below the frozen gate
baseline. This sharpens the Bucket 18 Inverse-Theorem blocker: the `b=1` mass
fraction cannot be used as a global margin.

## Definitions (exactly as implemented)

Work on `Z_7^d` (all `7^d` coordinates).

- `B_0 = {0, ±1, ±2}^d`; an **outside coordinate** is `χ_j ∈ {+3,-3} = {3,4} mod 7`.
- `b(χ)` = number of coordinates of `χ` in `{3,4}`.
- `x` is the 0/1 indicator of a stored record-code independent set `I`;
  `xhat(χ) = Σ_{v∈I} exp(-2πi χ·v / 7)` is the unnormalised DFT
  (`numpy.fft.fftn` over all `7^d` entries).
- **Non-principal `b=1` Bohr mass fraction:**
  `p1(I) = Σ_{χ≠0, b(χ)=1} |xhat(χ)|² / Σ_{χ≠0} |xhat(χ)|²`.
- **Flat uniform baseline:**
  `p_flat(d) = d · 2 · 5^{d-1} / (7^d - 1)`
  (number of `b=1` frequencies: choose 1 of `d` coordinates, 2 signs `±3`,
  and `5^{d-1}` values in `B_0` for the rest; total non-principal frequencies
  `7^d - 1`).
- **Per-code surplus:** `surplus(I) = p1(I) - p_flat(d)` (higher is better).
- **Reported margin at dimension `d`:** minimum of `surplus(I)` over the staged
  record codes at that `d` (single codes at `d=4,5,6`; `M=3670` and `M=3686`
  at `d=7`).
- **Frozen gate requirement:** `margin(d) > (3/7)^d` for `d=5,6,7` (plus finite
  values at `d=4,5,6,7` and metadata checks).

All numbers are finite-level float64 evaluations from the actual stored
coordinate files; the printed Parseval defect `Σ|xhat|²/(7^d M) - 1` is `0.0`
for every record.

## Input coordinates and per-code results

| record | d | M | source file | p1 | p_flat(d) | surplus = p1 − p_flat |
|---|---:|---:|---|---:|---:|---:|
| `M108_d4` | 4 | 108 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` | 0.6342400396538368 | 0.4166666666666667 (`1000/2400`) | **+0.2175733729871701** |
| `M367_d5` | 5 | 367 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` | 0.5356495831951493 | 0.37189099131262643 (`6250/16806`) | **+0.1637585918825229** |
| `M1109_d6` | 6 | 1109 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` | 0.3533630761177585 | 0.31874745002039984 (`37500/117648`) | **+0.03461562609735869** |
| `M3670_d7` | 7 | 3670 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` | 0.20049387742674124 | 0.265620939794206 (`218750/823542`) | **−0.06512706236746474** |
| `M3686_d7` | 7 | 3686 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` | 0.2418648521821767 | 0.265620939794206 (`218750/823542`) | **−0.02375608761202927** |

For reference, the same `b=1` power divided by **total** Parseval power
(including the principal mode) is `0.605711124917221`, `0.5239530640642741`,
`0.35003215404094873`, `0.1996004055252666`, `0.240782317517753`; the metric
above uses the specified non-principal normalisation.

## Margins, baselines, and exact gate outcomes

| d | margin = min surplus | gate baseline (3/7)^d | excess over baseline | gate outcome |
|---|---:|---:|---:|---|
| 4 | +0.2175733729871701 | 0.033735943356934604 | +0.1838374296302355 | finite value present; d=4 is advisory only |
| 5 | +0.1637585918825229 | 0.014458261438686257 | +0.14930033044383664 | **PASS** |
| 6 | +0.03461562609735869 | 0.0061963977594369675 | +0.02841922833792172 | **PASS** |
| 7 | **−0.06512706236746474** | 0.0026555990397587 | **−0.06778266140722344** | **FAIL** |

The 20 gate checks: all metadata/runtime/output checks pass, `d=5` and `d=6`
beat the baseline, and the only failure is:

```json
{
  "id": "species1.beats_local_decay.d7",
  "passed": false,
  "observed": {
    "margin": -0.06512706236746474,
    "baseline_(3/7)^d": 0.0026555990397587,
    "excess": -0.06778266140722344
  },
  "required": "> (3/7)^7 = 0.0026555990397587"
}
```

## Exact witness (smallest falsifying record)

- **Falsifier:** `d=7 M=3670 surplus < 0`.
- **Actual witness:** for `M3670_d7`,
  `p1 = 0.20049387742674124 < p_flat(7) = 0.265620939794206`, hence
  `surplus = -0.06512706236746474 < 0`. This is also the reported `d=7`
  margin because it is the smaller of the two staged `d=7` surpluses.
- **Not a single-code artifact:** the other `d=7` record `M3686_d7` is also
  negative, `p1 = 0.2418648521821767`, `surplus = -0.02375608761202927`.
- **Gate gap:** `margin(7) = -0.06512706236746474` misses the required
  baseline by `-0.06778266140722344` and is below zero by `0.06512706236746474`.

## What is killed vs. what is not claimed

- **Killed:** the naive `b=1` heavy-mass excess over the flat uniform Fourier
  baseline as a global-in-`d` Species-1 margin. Its `d=7` value is negative on
  both staged record codes and fails the frozen gate.
- **Not killed:** the finite-`d` heavy `b=1` modes and full-rank Bohr structure
  reported by `exp111` / Bucket 18 remain empirical facts about those records,
  and the Inverse-Theorem blocker remains open. This record only shows that the
  non-principal `b=1` mass share relative to the flat baseline does not survive
  as a positive excess at `d=7`.
- **No Θ(C₇) bound or all-`d` theorem is claimed.** The `d=4,5,6` gate passes
  are formal finite-level checks only. This candidate does not enter the pool;
  it is retained as an obstruction-map kill record.

## Closed-bucket and prior-art audit

- **Closest bucket:** Bucket 18 (Multi-Mode Bohr-Set Dichotomy; Master
  Obstruction Map §2 and §5 Target (a)).
- **Why not a closed-bucket re-proposal:** it proposes no fixed-level Lasserre,
  Hilbert/PSD, field/submodular/fractional Haemers rank, degree-2 RLT/Shor LP,
  or scalar 3-tensor functor. It is a finite-level numerical kill of the naive
  `b=1` mass-excess extrapolation from Bucket 18's finite-`d` data.
- **Prior-art queries executed** (full strings, recorded non-tournament hits,
  line ranges, and snippets are in `prior_art_queries.json`):
  - `b=1 Bohr mass fraction heavy mode record codes`
  - `Bohr set flat spectrum inverse theorem independent set C7`
  - `b1 mass fraction flat baseline 5^{d-1}`
  - `exp111 record codes full rank heavy modes`
  - `Bohr bias theta_single mode restriction`
  - `Fourier flat spectrum independent set Z_7^d quasi-random`
  - `heavy mode full-rank Bohr bias record code parseval`
  - `Inverse Theorem flat spectrum independent set quasi-random`
- **Tool note:** `scripts/archive_search.py` calls `archive_index.ensure_synced`,
  which attempts to create `/home/callard/shannon/.agents/state` on this host and
  fails because that path is absent. The searches were run by importing the
  same `search()` function with the local `memory/ARCHIVE_INDEX.sqlite` opened
  read-only (`mode=ro&immutable=1`) and sync bypassed. No index or protected file
  was modified. Current-tournament pod paths were filtered out of the recorded
  hits to respect Round-1 pod isolation.

## Reproduction

From the campaign root
(`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
C=runs/round1/pod3_globald/candidates_lead/P3-B1-SURPLUS
python3 -B -W error "$C/evaluate.py"          # prints the required JSON object
python3 -B -W error runs/round1/pod3_globald/lib/gate_harness.py "$C"
# -> output.json + gate_result.json; gate passed=false, failed_checks=["species1.beats_local_decay.d7"]
python3 -B -W error runs/round1/pod3_globald/workers_lead/p3-w06/script.py > runs/round1/pod3_globald/workers_lead/p3-w06/output.json
```

## Artifacts

Candidate directory `runs/round1/pod3_globald/candidates_lead/P3-B1-SURPLUS/`:

- `manifest.json` — Species-1 contract, claim, definitions, novelty, prior-art queries.
- `evaluate.py` — standalone evaluator (`<60 s`; prints JSON with `d4..d7`).
- `output.json` — exact captured evaluator stdout.
- `gate_result.json` — frozen verifier output (`passed: false`).
- `submission.json` — `is_candidate: true`, `gate_passed: false`, `status: "killed"`, falsifier.
- `README.md` — this file.
- `prior_art_queries.json` — recorded prior-art queries and filtered hits.

Worker directory `runs/round1/pod3_globald/workers_lead/p3-w06/`:

- `script.py` — recomputes per-code `p1`, `p_flat`, `surplus` and embeds the exact failing gate check.
- `output.json` — worker evidence output.
- `submission.json` — worker submission.
- `README.md` — copy of this file.
- `prior_art_queries.json` — prior-art query record.
- `harness_stdout.json` — raw `gate_harness.py` run summary.
