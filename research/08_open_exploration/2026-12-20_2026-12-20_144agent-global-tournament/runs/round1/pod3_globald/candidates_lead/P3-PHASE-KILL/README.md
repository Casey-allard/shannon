# P3-PHASE-KILL — raw 3-point phase-coherence diagnostic (Bucket 22)

**Status: `killed` — duplicate of closed Bucket 22.** Finite-level / numerical.
`gate_result.json` records `passed: true` with 0 failed checks; that numeric
gate pass is recorded separately and does **not** make this a survivor.

- **Metric:** `phase_coherence_eff(d) = min over staged record codes at d of eff = S3/S3_abs`
- **Direction:** `higher_is_better` (Species-1 contract orientation only)
- **Source:** pod `pod3_globald`, agent `p3-w15`
- **Closest closed bucket:** `[22]`

## Values (finite-level, verified)

| d | record(s) | S3 = 7^{2d}M (exact) | S3 rel. residual | S3_abs | S3_abs/S3 | eff | `(3/7)^d` |
|---:|---|---:|---:|---:|---:|---:|---:|
| 4 | M=108 | 622,598,508 | 1.91e-16 | 1.769715e9 | 2.8425x | **0.35180717** | 0.03373594 |
| 5 | M=367 | 103,668,416,383 | 2.94e-16 | 4.307710e11 | 4.1553x | **0.24065781** | 0.01445826 |
| 6 | M=1109 | 15,349,987,505,909 | 3.82e-16 | 1.386404e14 | 9.0320x | **0.11071801** | 0.00619640 |
| 7 | M=3670 | 2,489,078,677,355,830 | 4.02e-16 | 1.489314e16 | 5.9834x | 0.16712922 | 0.00265560 |
| 7 | M=3686 | 2,499,930,246,521,414 | 6.00e-16 | 2.639455e16 | 10.5581x | **0.09471388** | 0.00265560 |

Candidate `values = {d4: 0.35180717, d5: 0.24065781, d6: 0.11071801, d7: 0.09471388}`.
All five codes verified independent (0 adjacent pairs).

## Gate result

`gate_result.json`: `passed = true`, `failed_checks = []`, evaluator exit 0,
runtime 3.17 s (< 60 s). Checked: `output.species=species1`,
`output.metric_name=phase_coherence_eff`, `output.direction=higher_is_better`,
finite d4..d7 values, and `species1.beats_local_decay` at d=5,6,7 all true.
The pass is **vacuous**: `(3/7)^d -> 0` exponentially while `eff` decays much
more slowly.

## Why killed (duplicate of Bucket 22)

- `S3 = sum_{a+b+c=0} xhat(a)xhat(b)xhat(c) = 7^{2d} M` is an exact identity
  for **every** 0/1 indicator (`x^3 = x` pointwise), independent or not.
  Proof by character orthogonality: the inner sum is `7^{2d}` iff `u=v=w`,
  else 0.
- `S3_abs = sum_a f(a) conv(-a)` (`f=|xhat|`, `conv=ifftn(fftn(f)^2)`) is an
  unconstrained absolute-mass normaliser that outgrows `S3` exponentially
  (2.84x -> 10.56x surplus from d=4 to d=7/M3686).
- Therefore no phase-frustration bound follows; this is exactly the closure of
  **Bucket 22** (`exp122`–`exp123`): raw phase-frustration bounds fail because
  `S_{3,abs}` outgrows `S_{3,tot}` exponentially. It is killed as a duplicate,
  not a survivor.

**Map value note:** the map quotes `eff = 0.1003` at d=7 (3686); this direct
evaluation gives `eff = 0.09471388` (10.558x surplus), a 5.57% relative
difference. The qualitative kill is confirmed; the 4-digit quoted value is not
reproduced from the stored `seed_d7_3686.txt` under the stated definition.
Verified by the exact integer `S3` residual (<= 6.1e-16) and independent
O(7^{2d}) direct sums at d=4,5 (<= 1.32e-15 relative).

## Files

`manifest.json`, `evaluate.py`, `output.json` (captured evaluator stdout),
`gate_result.json`, `submission.json`, `README.md`.
Worker reproduction with full per-code residuals: `../../workers_lead/p3-w15/`.

## Run

```bash
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  lib/gate_harness.py candidates_lead/P3-PHASE-KILL
```
