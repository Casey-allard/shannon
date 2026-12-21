# p3-w22 — global additive-collision ledger for the staged record codes

**Agent:** `p3-w22` (Pod 3, `pod3_globald`) · **Status:** `numerical` (finite-level only)
**Candidate:** `P3-COLLISION` at `../../candidates_lead/P3-COLLISION/` (gate passed)
**Write scope:** per the pod lead's roster update, all final artifacts are in
`workers_lead/p3-w22/` and `candidates_lead/P3-COLLISION/`.

## What was computed

For each of the five canonical staged record codes $I\subset\mathbb{Z}_7^d$,
using the full $7^d$-coordinate DFT (normalisation $|\hat x|^2/(7^dM)=1$):

$$E_{\mathrm{add}}(I)/M^3
=\frac{1}{7^d}\frac{\sum_{\chi\in\mathbb{Z}_7^d}|\hat x(\chi)|^4}{M^3}
=\frac{\sum_{s\in\mathbb{Z}_7^d}r(s)^2}{M^3}
=\frac{\#\{(a,b,c,d)\in I^4:a+b=c+d\}}{M^3}.$$

| code | d | M | E_add integer (autocorr) | E_add Fourier | E_add/M³ | (3/7)^d | ratio | rounding residual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 249,980 | 249,980.0 | 0.198442183610222 | 0.033735943356934604 | 5.8822 | 2.84e-14 |
| M367_d5 | 5 | 367 | 6,674,267 | 6,674,267.0 | 0.13502226331755526 | 0.014458261438686257 | 9.3388 | 1.71e-13 |
| M1109_d6 | 6 | 1109 | 55,111,833 | 55,111,833.0 | 0.040406405443806276 | 0.0061963977594369675 | 6.5210 | 2.27e-13 |
| M3670_d7 | 7 | 3670 | 3,147,582,010 | 3,147,582,009.9999995 | 0.06367645270526634 | 0.0026555990397587 | 23.9782 | ~1.4e-12 |
| M3686_d7 | 7 | 3686 | 1,871,432,138 | 1,871,432,137.9999998 | 0.03736870869050153 | 0.0026555990397587 | 14.0717 | 2.27e-12 |

Minimum over staged records at each d (the Species-1 margin):
`d4=0.198442183610222`, `d5=0.13502226331755526`,
`d6=0.040406405443806276`, `d7=0.03736870869050153` (from M=3686).
All four exceed the local-conditioning decay $(3/7)^d$.

Every record passes: Parseval ratio 1.0, exact independence audit
(Σ_{e∈{0,±1}ᵈ} r(e) = M, adjacent pairs 0), nonnegative integer
autocorrelation with total M².

## d = 4 convolution identity check

Exact integer pairwise-difference counting on M108_d4 (all 108² ordered pairs,
bucketed in $\mathbb{Z}_7^4$):

- exact E_add = **249,980**
- autocorrelation E_add = **249,980** (equal)
- Fourier `(1/7^4) Σ |xhat|^4` = **249,980.0** (difference 0.0)
- exact counts sum = M² = 11,664
- maximum FFT→integer rounding residual on r(s): 2.84e-14

## Gate

`evaluate.py` in `../../candidates_lead/P3-COLLISION/` is standalone (self-contained;
no imports from pod3 `lib/`), runs in ~2.0 s under the frozen gate, and prints
only the Species-1 JSON object. `gate_harness.py` result:
`gate_passed: true`, `gate_exit_code: 0`, `failed_checks: []`, 20/20 checks pass.

## Prior art / bucket note

Queries run 2026-12-20 read-only against `memory/ARCHIVE_INDEX.sqlite`
(`chunks_fts`; `scripts/archive_search.py` hardcodes `/home/callard/shannon`
and attempts state-directory writes, so it was not used):
`"additive energy"`, `"additive collision"`, `"additive energy" AND "record codes"`,
`"additive energy" AND "autocorrelation"`, `"E_add" AND "Cauchy"`,
`"normalized additive"`, `"additive energy" AND "C7" AND "d=4"`.
Closest closed buckets: **12** (U²/Cauchy–Schwarz additive energy; exp100–101)
and **18** (Bohr/heavy-mode diagnostics; exp111). Stage 36 reports related
E(C)/M³ diagnostics on other saved codes (NL_d5_367 0.1367, NL_d6_1109 0.0404,
NL_d7_3686 0.0374); staged-file recomputation agrees at d=6,7 and differs in
the third decimal at d=5. This is a finite-level numerical diagnostic margin,
not a new upper-bound engine and not a Θ(C₇) bound.

## Files

- `script.py`, `output.json` — per-code values, identity checks, prior-art queries
- `submission.json`, `README.md`
- Candidate: `../../candidates_lead/P3-COLLISION/{manifest.json,evaluate.py,output.json,gate_result.json,submission.json,README.md}`
