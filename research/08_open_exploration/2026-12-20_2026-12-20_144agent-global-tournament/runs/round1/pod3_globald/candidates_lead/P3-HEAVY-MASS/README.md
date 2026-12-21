# P3-HEAVY-MASS — heavy b=1 non-principal Fourier mass certificate

| Field | Value |
| :--- | :--- |
| Candidate ID | `P3-HEAVY-MASS` |
| Species | 1 (d -> infinity obstruction) |
| Pod / worker | `pod3_globald` / `p3-w19` |
| Status | **numerical** (finite-level only; NOT a Theta(C7) bound) |
| Metric | `heavy_b1_nonprincipal_mass_fraction` (higher is better) |
| Gate | **PASSED** (`passed: true`, `failed_checks: []`) |

## Claim

On the five canonical staged record codes (d=4 M=108; d=5 M=367; d=6 M=1109;
d=7 M=3670 and M=3686), the minimum non-principal Fourier mass fraction carried
by **heavy b=1** modes (`b(chi)=1` and `|xhat(chi)|/M >= 0.25`) is:

| d | Certified margin F_d | Local-conditioning baseline (3/7)^d | Excess F_d - (3/7)^d | Ratio F_d / (3/7)^d |
| :-: | ---: | ---: | ---: | ---: |
| 4 | 0.4122042201072591 | 0.033735943356934604 | 0.3784682767503245 | 12.218547314537398 |
| 5 | 0.2906857944219929 | 0.014458261438686257 | 0.2762275329833066 | 20.105169328602617 |
| 6 | 0.07920044438257706 | 0.0061963977594369675 | 0.0730040466231401 | 12.781691469363253 |
| 7 | 0.05569775461061505 | 0.0026555990397587 | 0.05304215557085635 | 20.97370641302687 |

The d = 5, 6, 7 margins each strictly beat `(3/7)^d` (by 20.1x, 12.8x, 21.0x).
This is a finite-level numerical heavy-mode mass certificate for the
Bohr-structure branch of the dichotomy; it is **not** a proof of any all-d
statement and **does not** move the Theta(C7) corridor.

## Definition (exact)

* Input: stored coordinate set `I subset Z_7^d` (an independent set of
  `C7^{\\boxtimes d}`), size `M = |I|`, indicator `x`, with
  `xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)` (unnormalised DFT, all
  `7^d` frequencies).
* `B_0 = {0, +-1, +-2}^d`; a coordinate is outside `B_0` iff it is `+-3`,
  i.e. in `{3, 4} mod 7`. `b(chi) = #{j : chi_j in {3,4} mod 7}`.
* `chi` is a **heavy b=1 mode** iff `b(chi) == 1` and
  `|xhat(chi)| / M >= 0.25`.
* Per-code fraction:
  `sum_{heavy b=1 chi} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2`.
* Per-dimension certified margin: the **minimum** over all staged record codes
  at that dimension. d=4,5,6 have one code each; d=7 takes
  `min(M=3670, M=3686) = M=3686`.

## Input record codes (read-only, unmodified)

| Code | d | M | `7^d` | Stored coordinate file |
| :--- | :-: | :-: | :-: | :--- |
| `M108_d4` | 4 | 108 | 2,401 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` |
| `M367_d5` | 5 | 367 | 16,807 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt` |
| `M1109_d6` | 6 | 1109 | 117,649 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt` |
| `M3670_d7` | 7 | 3670 | 823,543 | `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json` |
| `M3686_d7` | 7 | 3686 | 823,543 | `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt` |

## Per-code results

| Code | heavy b=1 count | heavy mass sum (FFT) | non-principal mass sum | fraction | all b=1 modes | all b=1 non-principal fraction |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `M108_d4` | 34 | 102079.90188424208 | 247644.0 | 0.4122042201072591 | 1000 | 0.6342400396538367 |
| `M367_d5` | 52 | 1753846.9269292057 | 6033480.0 | 0.2906857944219929 | 6250 | 0.5356495831951494 |
| `M1109_d6` | 70 | 10236091.945275193 | 129242860.0 | 0.07920044438257706 | 37500 | 0.3533630761177585 |
| `M3670_d7` | 72 | 235796281.65278423 | 3008933909.9999995 | 0.07836539076818216 | 218750 | 0.20049387742674124 |
| `M3686_d7` | 70 | 168318219.09061643 | 3021992902.0 | 0.05569775461061505 | 218750 | 0.2418648521821767 |

Full machine-readable per-code counts/masses and exact-arithmetic diagnostics:
[`../../workers_lead/p3-w19/output.json`](../../workers_lead/p3-w19/output.json).

## Gate result

Run from the campaign root via the Pod-3 harness on this directory
(`candidates_lead/P3-HEAVY-MASS`):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/lib/gate_harness.py \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/candidates_lead/P3-HEAVY-MASS
```

* `evaluate.py` exit code 0, runtime ~1.2 s standalone (1.15 s captured by the
  harness; 1.71 s inside `verify_candidate.py`, limit 60 s).
* `gate_result.json`: `passed: true`, `failed_checks: []`.
* All metadata, runtime, output-shape, finiteness, and
  `species1.beats_local_decay.d5/d6/d7` checks pass; see `gate_result.json`.

## Rigor checks performed by p3-w19

1. **Exact independence audit.** Each stored code is verified to be an
   independent set of `C7^{\\boxtimes d}` via rounded integer autocorrelation
   `r(e)` over all `e in {0,+-1}^d` (adjacent pairs = 0 for all five codes).
2. **Parseval identity.** `sum_chi |xhat(chi)|^2 = 7^d M` holds to float roundoff
   (`|sum/(7^d M) - 1| = 0.0` in double for all five codes).
3. **Exact denominator.** `sum_{chi != 0} |xhat(chi)|^2 = 7^d M - M^2`, an
   exact integer, matched by the FFT sum to at most `4.77e-7` absolute
   (relative `~1.6e-16`).
4. **Exact numerator in `Z[zeta_7]`.** For every heavy mode the dot-product
   histogram over the stored points gives integer coefficients of `|xhat|^2`
   in `Z[zeta_7]`; sums are stored as canonical integer coefficients in the
   basis `1, zeta_7, ..., zeta_7^5`. FFT vs exact evaluation agrees to relative
   difference `<= 1.77e-16` (max absolute `2.98e-8` on `~2.4e8`).
5. **Threshold robustness.** Across all b=1 modes of all five codes, the
   smallest distance of `|xhat|/M` to the `0.25` boundary is
   `1.043e-4` (d=6); heavy-mode membership cannot flip under double-precision
   roundoff.
6. **Standalone evaluator.** `evaluate.py` imports no Pod-3 library code; it
   loads the stored coordinate files itself, re-verifies independence and
   Parseval, computes all `7^d` frequencies with `numpy.fft.fftn`, and prints
   only the Species-1 JSON object.

## What is NOT proved (honest scope)

* **No Theta(C7) bound.** All values are finite-level numerical mass fractions
  on five fixed stored codes; the status is `numerical`, not proved.
* **No all-d obstruction.** The margin decays with d
  (`0.4122 -> 0.2907 -> 0.0792 -> 0.0557`); it only certifies that these
  particular record codes retain a heavy b=1 mass share strictly above the
  local-conditioning baseline `(3/7)^d`. It does not rule out flat-spectrum
  independent sets and does not supply the inverse theorem missing from
  Bucket 18.
* **Only the five listed codes.** The per-d margin is a minimum over the
  staged record codes listed above, not over all independent sets.

## Prior art and novelty

Closest closed buckets: **18** (multi-mode Bohr heavy-mode analysis, `exp111`)
and **17** (single-kernel `L^{2q}` Holder and codim-1 Bohr restriction).
The metric is a thresholded (`|xhat|/M >= 0.25`) heavy b=1 mass share normalized
by non-principal mass, computed globally over all `7^d` coordinates of stored
independent sets. It is not a fixed-level Lasserre/Terwilliger SDP, not an
l2/Hilbert PSD bound, not a rank/submodular/fractional Haemers functional, not
degree-2 RLT/Shor, and not a scalar 3-tensor functor. The prior-art FTS5 queries
recorded in `manifest.json` were run read-only against
`memory/ARCHIVE_INDEX.sqlite`; relevant earlier context is the master map
Target (a) / `exp111` b=1 mass migration (`63.4% -> 24.2%`), Stage-36
giant-Fourier-mode inverse work, and Cycle-6 heavy-mode slab capture. Those
sources motivate the quantity; this candidate contributes only the exact
per-code heavy-mass table and gate-passing numerical margin above.

## Files

* `manifest.json` — Species-1 gate contract.
* `evaluate.py` — standalone evaluator.
* `output.json` — exact captured evaluator stdout (Species-1 JSON object).
* `gate_result.json` — frozen verifier output (`passed: true`).
* `submission.json` — evidence-contract record (`is_candidate: true`, `status: numerical`).
* `README.md` — this file.
* `../../workers_lead/p3-w19/script.py` and `output.json` — per-code heavy
  counts/masses plus exact `Z[zeta_7]` cross-check.
