# p3-w15 — raw 3-point phase-coherence diagnostic (Bucket 22): reproduction and kill

**Status:** `killed` — duplicate of closed **Bucket 22** of the obstruction map
(`Naive 3-Point S_3-Efficiency & Macroscopic B_0-Leakage`, `exp122`–`exp123`).
**Finite-level / numerical only.** No all-d theorem is claimed.
The candidate passes the weak Species-1 numeric gate (`gate_result.json`
`passed: true`), recorded separately; it is **not** a survivor.

## What is defined and computed

For a 0/1 indicator `x` on `Z_7^d` (the staged record code) and unnormalised DFT
`xhat(chi) = sum_v x(v) exp(-2*pi*i*chi.v/7)` (numpy `fftn`):

- `S3     = sum_{a+b+c=0 mod 7} xhat(a) xhat(b) xhat(c)`
- `S3_abs = sum_{a+b+c=0 mod 7} |xhat(a)| |xhat(b)| |xhat(c)|`
- `eff    = S3 / S3_abs  in [0,1]`
- candidate metric `phase_coherence_eff(d) = min over staged record codes at d of eff`

`S3_abs` is computed as the cyclic convolution `f = |xhat|`,
`conv(a) = sum_b f(b) f(a-b) = ifftn(fftn(f)^2)`,
`S3_abs = sum_a f(a) conv(-a)`. `S3` is also computed from the complex
convolution `ifftn(fftn(xhat)^2)` and checked against the exact integer
`7^{2d} M`.

## What is proved (exact arithmetic, written proof)

For **every** 0/1 indicator `x` on `Z_7^d` (independent set or not):

```
S3 = sum_{a+b+c=0} xhat(a) xhat(b) xhat(c)
   = sum_{u,v,w in Z_7^d} x(u)x(v)x(w) * sum_{a+b+c=0} exp(-2*pi*i (a.u+b.v+c.w)/7)
   = 7^{2d} * sum_w x(w)^3 = 7^{2d} * sum_w x(w) = 7^{2d} M.
```

The inner character sum is `7^{2d}` iff `u=v=w mod 7` and `0` otherwise.
Thus `S3 = 7^{2d} M` carries **no** independence or obstruction content; the
signed cubic moment is identically maximal for any 0/1 set.

## What is numerical (finite-level, verified)

All five staged codes loaded from the canonical seed files, sizes and
uniqueness checked, exact adjacent-pair count 0 (independent):

| code | d | M | S3 = 7^{2d} M (exact int) | S3 spectral | S3 rel. residual | S3_abs | S3_abs/S3 | eff |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 622,598,508 | 622,598,507.9999999 | 1.91e-16 | 1.769715e9 | 2.8425x | **0.35180717** |
| M367_d5 | 5 | 367 | 103,668,416,383 | 103,668,416,382.99997 | 2.94e-16 | 4.307710e11 | 4.1553x | **0.24065781** |
| M1109_d6 | 6 | 1109 | 15,349,987,505,909 | 15,349,987,505,908.994 | 3.82e-16 | 1.386404e14 | 9.0320x | **0.11071801** |
| M3670_d7 | 7 | 3670 | 2,489,078,677,355,830 | 2,489,078,677,355,829.0 | 4.02e-16 | 1.489314e16 | 5.9834x | **0.16712922** |
| M3686_d7 | 7 | 3686 | 2,499,930,246,521,414 | 2,499,930,246,521,412.5 | 6.00e-16 | 2.639455e16 | 10.5581x | **0.09471388** |

Candidate values (`min` over codes at d): **d4 = 0.35180717, d5 = 0.24065781,
d6 = 0.11071801, d7 = 0.09471388** (d7 min is M=3686; M=3670 gives 0.16712922,
so the two d=7 records are clearly distinguished).

Local-decay baselines `(3/7)^d`: d4 = 0.03373594, d5 = 0.01445826,
d6 = 0.00619640, d7 = 0.00265560. All values exceed them, so the formal
Species-1 inequality passes — vacuously.

Independent direct checks (O(7^{2d}) double sums, no FFT):
- d=4: direct `S3` vs exact = 3.83e-16; direct vs spectral = 1.91e-16;
  direct `S3_abs` vs convolution = 1.35e-16.
- d=5: direct `S3` vs exact = 1.32e-15; direct vs spectral = 1.03e-15;
  direct `S3_abs` vs convolution = 5.67e-16.
- Sign/indexing cross-check `sum_a f(a) conv(a)` vs `sum_a f(a) conv(-a)`:
  relative difference 0.0 on all five codes (f is even).
- Conflict audit: adjacent pairs = 0 on all five codes; autocorrelation
  rounding residual below 1e-6 tolerance.

## Why the mechanism is KILLED (duplicate of Bucket 22)

1. `S3 = 7^{2d} M` is an exact identity for every 0/1 indicator, independent or
   not — it is not a signature of extremal independent sets.
2. `S3_abs` is an unconstrained absolute-mass normaliser that outgrows `S3`
   exponentially: the surplus `S3_abs/S3 = 1/eff` is 2.84x, 4.16x, 9.03x, 5.98x
   and 10.56x on the five codes and grows from ~2.8x at d=4 to ~10.6x at d=7.
   Hence no raw phase-frustration bound can follow.
3. The gate comparison `eff > (3/7)^d` is vacuous: `(3/7)^d` decays
   exponentially while `eff` decays much more slowly; the identity
   `S3 = 7^{2d} M` plus the triangle inequality gives only `0 < eff <= 1`.
   Choosing `higher_is_better` is a contract orientation, not a proof; smaller
   eff means more phase frustration.

This is exactly the mechanism the map already closed as **Bucket 22**
(`exp122`–`exp123`: raw phase-frustration bounds fail because `S_3,abs` outgrows
`S_3,tot` exponentially; map reports eff = 0.1003 at d=7 (3686), ~10x surplus).

**Map value verification:** this evaluation gives `eff = 0.09471388` at d=7,
M=3686 (surplus 10.558x), relative difference 5.57% from the map's quoted
`0.1003`. The qualitative kill is confirmed (~10x surplus, eff ~0.09–0.10);
the 4-digit map value is **not** reproduced from the stored
`seed_d7_3686.txt` under the stated definition. The evaluator is validated by
the exact integer `S3` residual and the independent direct sums at d=4,5.

## Prior-art queries recorded

`scripts/archive_search.py` was attempted with
`"phase coherence S3 efficiency cubic Fourier three-point"` and
`"exp122 exp123 S3_abs naive 3-point phase frustration"`; the tool failed
because it hard-codes `REPO_ROOT=/home/callard/shannon` (path absent on this
macOS copy). Fallback: read-only SQLite FTS5 on `memory/ARCHIVE_INDEX.sqlite`:

- `"phase" AND "coherence" AND "efficiency"` → Bucket 22 map row, Pod-6 duplicate checklist entries
- `"S3_abs" OR "S_{3,abs}" OR "S3abs"` → map Bucket 22, `upper_attack_v6/gen12/redteam/audit_gen12_fourier_d.py`
- `"cubic" AND "booleanity"` → `c7_new_math/cycle23/sift/cycle23_sift.md` (Boolean Fourier cubic convolution; related but different)
- `"phase" AND "frustration"` → no direct duplicate beyond map
- `exp122 OR exp123` → only the map Bucket 22 row
- `"three-point" AND "Fourier" AND "indicator"`, `"S3" AND "efficiency"` → no additional survivors

Direct grep over `research/` confirmed the only substantive prior hits are the
map Bucket 22 row and general phase-coherence mentions in stage reports.

## Files (written to the redirected roster paths)

- `workers_lead/p3-w15/script.py` — full reproduction script (5 codes, direct checks at d=4,5)
- `workers_lead/p3-w15/output.json` — exact captured stdout (pure JSON)
- `workers_lead/p3-w15/stderr.log` — per-code progress log
- `workers_lead/p3-w15/submission.json` — machine-readable submission
- `workers_lead/p3-w15/README.md` — this file
- `candidates_lead/P3-PHASE-KILL/manifest.json` — Species-1 manifest, `closest_buckets=[22]`, killed disclosed
- `candidates_lead/P3-PHASE-KILL/evaluate.py` — standalone evaluator (3.2 s)
- `candidates_lead/P3-PHASE-KILL/output.json` — captured evaluator stdout
- `candidates_lead/P3-PHASE-KILL/gate_result.json` — `passed: true`, 0 failed checks
- `candidates_lead/P3-PHASE-KILL/README.md`, `submission.json` — candidate copies

## Reproduce

```bash
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  workers_lead/p3-w15/script.py > workers_lead/p3-w15/output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  lib/gate_harness.py candidates_lead/P3-PHASE-KILL
```
