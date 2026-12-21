# p3-w19 — heavy b=1 non-principal Fourier mass certificate (worker evidence)

| Field | Value |
| :--- | :--- |
| Pod / worker | `pod3_globald` / `p3-w19` |
| Candidate | `P3-HEAVY-MASS` (Species 1), dir `../../candidates_lead/P3-HEAVY-MASS/` |
| Status | **numerical** (finite-level only; NOT a Theta(C7) bound) |
| Gate | **PASSED** (`passed: true`, `failed_checks: []`) |

Roster update: final artifacts live in `workers_lead/p3-w19/` and
`candidates_lead/P3-HEAVY-MASS/` only.

## Metric

For a stored independent set `I subset Z_7^d` of size `M` with unnormalised DFT
`xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)` over all `7^d` coordinates:

* `b(chi) = #{j : chi_j in {3,4} mod 7}` (coordinates outside `B_0 = {0,+-1,+-2}^d` are `+-3`).
* `chi` is heavy b=1 iff `b(chi) == 1` and `|xhat(chi)|/M >= 0.25`.
* fraction = `sum_{heavy b=1} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2`.
* Per-d margin `F_d` = **minimum** fraction over the staged record codes at `d`
  (d=4: M=108; d=5: M=367; d=6: M=1109; d=7: M=3670 and M=3686).

## Exact values

### Per-code heavy counts and masses

| Code | d | M | heavy b=1 count | heavy mass sum `sum |xhat|^2` | non-principal mass sum | heavy fraction |
| :--- | :-: | :-: | ---: | ---: | ---: | ---: |
| `M108_d4` | 4 | 108 | 34 | 102079.90188424208 | 247644 | 0.4122042201072591 |
| `M367_d5` | 5 | 367 | 52 | 1753846.9269292057 | 6033480 | 0.2906857944219929 |
| `M1109_d6` | 6 | 1109 | 70 | 10236091.945275193 | 129242860 | 0.07920044438257706 |
| `M3670_d7` | 7 | 3670 | 72 | 235796281.65278423 | 3008933910 | 0.07836539076818216 |
| `M3686_d7` | 7 | 3686 | 70 | 168318219.09061643 | 3021992902 | 0.05569775461061505 |

### Per-dimension certified margin (minimum over codes at d)

| d | F_d | argmin code | baseline `(3/7)^d` | F_d - baseline | ratio |
| :-: | ---: | :--- | ---: | ---: | ---: |
| 4 | 0.4122042201072591 | `M108_d4` | 0.033735943356934604 | 0.3784682767503245 | 12.218547314537398 |
| 5 | 0.2906857944219929 | `M367_d5` | 0.014458261438686257 | 0.2762275329833066 | 20.105169328602617 |
| 6 | 0.07920044438257706 | `M1109_d6` | 0.0061963977594369675 | 0.0730040466231401 | 12.781691469363253 |
| 7 | 0.05569775461061505 | `M3686_d7` | 0.0026555990397587 | 0.05304215557085635 | 20.97370641302687 |

All three required beats hold strictly: d=5, d=6 and d=7 margins exceed
`(3/7)^d` (ratios 20.11x, 12.78x, 20.97x). d=4 also exceeds its baseline.

## Exact-arithmetic cross-check (in `output.json`)

* Independence audit: adjacent pairs = 0 for all five codes (exact integer
  autocorrelation over `{0,+-1}^d`).
* Parseval: `sum |xhat|^2 / (7^d M) - 1 = 0.0` in double for all five codes.
* Denominator: `sum_{chi != 0} |xhat|^2 = 7^d M - M^2` exactly (integer),
  matched by the FFT sum to at most `4.77e-7` absolute (relative `~1.6e-16`).
* Numerator: `|xhat(chi)|^2` summed over heavy modes in the cyclotomic ring
  `Z[zeta_7]` using integer dot-product histograms; canonical integer
  coefficients in basis `1, zeta_7, ..., zeta_7^5` are recorded per code.
  FFT vs exact evaluation relative difference `<= 1.77e-16` (max absolute
  `2.98e-8` on `~2.36e8`).
* Threshold membership is unambiguous: minimum gap of `|xhat|/M` to `0.25`
  among all b=1 modes is `1.043e-4` (d=6); the per-code minimum gaps are
  `0.002409` (d4), `0.010250` (d5), `0.000104` (d6), `0.009252` (M3670),
  `0.000700` (M3686).

## Files

* `script.py` — detailed per-code analysis (FFT + exact `Z[zeta_7]` cross-check); writes `output.json`.
* `output.json` — detailed per-code heavy counts/masses, exact coefficient vectors, per-dim table, gate expectation.
* `submission.json` — worker evidence record (`is_candidate: true`, `gate_passed: true`, `status: numerical`).
* `README.md` — this file.
* Mirrors for convenience: `manifest.json`, `evaluate.py`, `gate_result.json`
  (canonical copies live in `../../candidates_lead/P3-HEAVY-MASS/`).
* Candidate captured stdout is `../../candidates_lead/P3-HEAVY-MASS/output.json`
  (the Species-1 JSON object); this worker's `output.json` is the detailed
  per-code table requested for `script.py`.

## Reproduce

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w19
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Gate (already run; `passed: true`, `failed_checks: []`, evaluator exit 0,
evaluator runtime ~1.15 s, gate runtime ~1.71 s, limit 60 s):

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-HEAVY-MASS
```

## Scope / what is NOT proved

Finite-level numerical certificate only, on the five listed stored record
codes. It is not a Theta(C7) bound, not an all-d proof, and does not close the
Bucket 18 inverse-theorem gap. The margin decreases with d
(`0.4122 -> 0.2907 -> 0.0792 -> 0.0557`); it only records that these record
codes retain a heavy b=1 mass share strictly above the local-conditioning
baseline `(3/7)^d`.

## Prior art and novelty

Closest closed buckets: **18** (multi-mode full-rank Bohr heavy-mode analysis,
`exp111`) and **17** (single-kernel `L^{2q}` Holder / codim-1 Bohr restriction).
The metric is a thresholded heavy b=1 non-principal mass share computed over
all `7^d` coordinates; it is not a fixed-level SDP, PSD/Hilbert bound,
rank/Haemers functional, degree-2 RLT/Shor bound, or scalar 3-tensor functor.
Prior-art queries (recorded in `manifest.json`) were run read-only via SQLite
FTS5 against `memory/ARCHIVE_INDEX.sqlite`; relevant earlier context is master
map Target (a) / `exp111`, Stage-36 giant-Fourier-mode inverse work, and Cycle-6
heavy-mode slab capture.
