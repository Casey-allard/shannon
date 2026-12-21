# P3-COLLISION — global additive-collision energy margin (Species 1)

**Agent:** `p3-w22` (Pod 3, `pod3_globald`); **candidate id:** `P3-COLLISION`
**Status:** `numerical` — finite-level diagnostic only; **no Θ(C₇) bound is claimed.**

## Definition

For a finite set $I \subset \mathbb{Z}_7^d$ with $M=|I|$, let
$r(s)=\#\{(a,b)\in I^2 : a-b=s \pmod 7\}$ and
$\hat x(\chi)=\sum_{v\in I} e^{-2\pi i\,\chi\cdot v/7}$ for all $\chi\in\mathbb{Z}_7^d$.
The **normalized additive collision energy** is the dimensionless global quantity

$$E_{\mathrm{add}}(I)/M^3
:= \frac{1}{7^d}\sum_{\chi\in\mathbb{Z}_7^d}\frac{|\hat x(\chi)|^4}{M^3}
= \frac{1}{M^3}\sum_{s\in\mathbb{Z}_7^d} r(s)^2
= \frac{\#\{(a,b,c,d)\in I^4 : a+b=c+d\}}{M^3}.$$

It is computed from **all $7^d$ Fourier coordinates** (global over the whole
group, no vertex conditioning or truncation). The Species-1 value at dimension
$d$ is the **minimum** over the staged record codes at $d$:

| d | staged record(s) | selected | E_add (exact integer from autocorrelation) | E_add / M³ | (3/7)^d | ratio | excess |
|---:|---|---|---:|---:|---:|---:|---:|
| 4 | M=108 | M108_d4 | 249,980 | 0.198442183610222 | 0.033735943356934604 | 5.8822 | 0.1647062402532874 |
| 5 | M=367 | M367_d5 | 6,674,267 | 0.13502226331755526 | 0.014458261438686257 | 9.3388 | 0.12056400187886901 |
| 6 | M=1109 | M1109_d6 | 55,111,833 | 0.040406405443806276 | 0.0061963977594369675 | 6.5210 | 0.03421000768436931 |
| 7 | M=3670, M=3686 | M3686_d7 | 1,871,432,138 | 0.03736870869050153 | 0.0026555990397587 | 14.0717 | 0.034713109650742834 |

Both d=7 staged records were evaluated: M=3670 gives E_add = 3,147,582,010 and
E_add/M³ = 0.06367645270526634; the minimum at d=7 is the M=3686 value above.

## Identity check (d = 4)

`evaluate.py` independently checks the convolution identity on M108_d4
(M=108, 7⁴=2401) by exact integer pairwise-difference counting (all M² ordered
pairs bucketed by difference vector, then Σ r(s)²):

- exact pair-count E_add = **249,980**
- integer autocorrelation E_add = **249,980** (`equal: true`)
- Fourier E_add = (1/7⁴) Σ |x̂|⁴ = **249,980.0** (difference `0.0`)
- Parseval check Σ|x̂|²/(7ᵈM) = 1.0
- maximum FFT→integer rounding residual on r(s): 2.84e-14 (d=4), ≤ 2.3e-12 on all records
- every record passes the exact independence audit (sum of r(e) over {0,±1}ᵈ equals M, adjacent pairs = 0)

## Gate result

Run from `pod3_globald/`:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  lib/gate_harness.py candidates_lead/P3-COLLISION
```

- `gate_passed: true`, `gate_exit_code: 0`, `failed_checks: []`
- evaluator exit 0, stderr empty, gate-measured runtime **2.001278 s** (< 60 s)
- all 20 checks PASS (20/20), including `species1.beats_local_decay.d5/d6/d7`
  and an advisory d=4 comparison (also above baseline)

## What is and is not proved

- **Numerical, finite-level only.** These are exact energy integers (via
  rounded inverse FFT autocorrelation, cross-checked by the Fourier sum and,
  at d=4, by exact pairwise counting) for five fixed stored codes. The margin
  is a diagnostic of those codes; it does not establish any inequality for
  all independent sets or for all d, and it is not an upper-bound mechanism.
- Passing the Species-1 gate means only "eligible for adversarial
  verification", per `COMMON_BRIEF.md`.

## Prior art and bucket check

- Closest closed buckets: **12** (low-order U²/Cauchy–Schwarz additive energy,
  exp100–101) and **18** (multi-mode Bohr / heavy-mode diagnostics, exp111).
- This candidate is the exact global additive energy normalized by M³ rather
  than the local L⁴ Cauchy–Schwarz lower bound or a fixed-level moment/SDP.
  It does not revive either closed route as an upper-bound engine.
- Prior-art queries executed 2026-12-20 with read-only FTS5 against
  `memory/ARCHIVE_INDEX.sqlite` (`chunks_fts`; the wrapper
  `scripts/archive_search.py` hardcodes `/home/callard/shannon` and writes
  state, so it was not run and no state was created):
  `"additive energy"`, `"additive collision"`,
  `"additive energy" AND "record codes"`,
  `"additive energy" AND "autocorrelation"`, `"E_add" AND "Cauchy"`,
  `"normalized additive"`, `"additive energy" AND "C7" AND "d=4"`.
- Stage 36 (`BEAT1_T36_1_LFIC_AND_POS_POLY.md`) already reports related
  $E(C)/M^3$ diagnostics on other saved codes (e.g. NL_d5_367 0.1367,
  NL_d6_1109 0.0404, NL_d7_3686 0.0374); the values here come from the
  canonical staged seed files and agree at d=6,7 (d=5 differs in the third
  decimal). This candidate packages the quantity as a finite-level Species-1
  diagnostic with an exact identity check, not as a new Θ(C₇) theorem.

## Inputs

Canonical staged record codes (resolved from repo root, same paths as
`pod3_globald/lib/seed_io.py`):

- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt`
- `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt`
- `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`

## Files and falsifier

- `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`,
  `submission.json`, `README.md` (this directory)
- Worker ledger: `../../workers_lead/p3-w22/script.py` and `output.json`

**Falsifier:** recompute E_add(I)/M³ on the same record; the finite-level claim
is refuted if the computed E_add for a stated record is not the recorded
integer, or if the d=4 exact pair count differs from (1/7⁴)Σ|x̂|⁴.
