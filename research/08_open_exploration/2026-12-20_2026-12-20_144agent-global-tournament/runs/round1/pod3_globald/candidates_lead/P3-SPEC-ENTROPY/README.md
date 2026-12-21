# P3-SPEC-ENTROPY — Species-1 candidate (full-grid spectral entropy flatness deficit)

**Status: `numerical` (finite-level only). Not a proof of any Θ(C₇) bound.**
The 60-second gate passing only makes this candidate eligible for adversarial
verification.

- **candidate_id:** `P3-SPEC-ENTROPY`
- **species:** `species1`
- **metric_name:** `spectral_entropy_flatness_deficit_per_coord`
- **direction:** `higher_is_better`
- **source:** `{pod: "pod3_globald", agent: "p3-w07"}`
- **gate:** `passed: true`, `failed_checks: []`, evaluator exit 0, runtime ≈ 1.9 s

## Definition

For a record code $I \subset \mathbb{Z}_7^d$ with indicator $x$, unnormalised
DFT $\hat x(\chi)=\sum_{v\in I} e^{-2\pi i\chi\cdot v/7}$, define over all
$7^d-1$ non-principal characters $\chi \ne 0$:

$$p(\chi)=\frac{|\hat x(\chi)|^2}{\sum_{\chi'\ne 0}|\hat x(\chi')|^2},
\qquad
D_d(I)=\frac{\log(7^d-1)-H(p)}{d},$$

with $H(p)=-\sum_{\chi\ne 0}p(\chi)\log p(\chi)$ in nats. Units: nats per
coordinate. $D_d(I)=0$ iff the non-principal spectrum is perfectly flat;
larger is flatter. The staged margin at $d$ is the **minimum** of $D_d(I)$
over the staged record codes at that $d$ (d4 M108; d5 M367; d6 M1109;
d7 M3670 and M3686).

## Values (exact captured output.json)

| d | staged margin D_d | source code(s) | (3/7)^d baseline | excess |
|---:|---:|---|---:|---:|
| 4 | 0.46937543622901234 | M108 | 0.033735943356934604 | 0.43563949287207776 |
| 5 | 0.4716492770112136 | M367 | 0.014458261438686257 | 0.45719101557252734 |
| 6 | 0.32491677326234897 | M1109 | 0.0061963977594369675 | 0.318720375502912 |
| 7 | 0.391922002719816 | M3686 (min of M3670=0.5061928962547212, M3686) | 0.0026555990397587 | 0.38926640368005727 |

Per-code entropies (nats): M108 5.905722271419988; M367 7.371244859432096;
M1109 9.72595175486191; M3670 10.078019555337729;
M3686 10.877915810082065. Parseval residual 0.0 on all five codes.

## Evaluator contract

`evaluate.py` is standalone (walks up from its directory to `lakefile.toml`,
loads the five seed files itself, imports only stdlib + numpy), finishes in
≈ 1.9 s, and prints ONLY one JSON object on stdout:

```json
{"species": "species1", "candidate_id": "P3-SPEC-ENTROPY", "metric_name": "spectral_entropy_flatness_deficit_per_coord", "direction": "higher_is_better", "values": {"d4": 0.46937543622901234, "d5": 0.4716492770112136, "d6": 0.32491677326234897, "d7": 0.391922002719816}}
```

`output.json` is the exact captured stdout; `gate_result.json` is the frozen
`checks/verify_candidate.py` output written by `lib/gate_harness.py`.

## What is / is not claimed

- **Numerical finite-level values only**, separately cross-checked by
  `workers_lead/p3-w07/independent_check.py` (direct character-grid DFT without
  numpy FFT for d=4,5; `math.fsum` entropy for d=7 M3686) to ≤ 1e-15.
- **Not claimed:** a universal lower bound on $D_d$ over all independent sets
  (the Bucket-18 `d=4, M=95` flat record has max|x̂|=0.2987), any all-d
  theorem, or any Θ(C₇) upper bound. This is a diagnostic for the entropy-method
  structure branch, not a proof.

## Novelty

Closest buckets: **18** (multi-mode Bohr-set dichotomy), **21** (pure
g-Parseval water-filling), **7** (entropic / chain-rule / non-Shannon).
Breaks the Bucket-21 weighted-L2 water-filling assumption by using the Shannon
entropy of the full 7^d−1-mode spectral intensity distribution, breaks the
Bucket-7 classical-channel/Shannon–ZY–Ingleton entropy-basis assumption, and
breaks the Bucket-18 finite-heavy-mode / codim-1-bias / fixed-level-SDP
restriction by using a full-grid statistic over all 7^d coordinates.
Prior-art FTS queries and hits are recorded in
`workers_lead/p3-w07/prior_art_search.json`; no prior instance of this exact
metric was found. No closed-bucket construction is used.

## Falsifier

Recompute `p(chi)` from any listed seed file (FFT or direct DFT) and compare
`D_d` against the table; a mismatch, or any staged margin ≤ `(3/7)^d`, fails
the claim. An independent set with negative/zero deficit at the record scale
does not refute the reported values but shows the diagnostic is not universal.

## Provenance

Worker package: `runs/round1/pod3_globald/workers_lead/p3-w07/`
(`script.py`, `output.json`, `independent_check.py`, `independent_check.json`,
`prior_art_search.py`, `prior_art_search.json`, `submission.json`, `README.md`).
Redirected by roster update to `workers_lead/` and `candidates_lead/`.
