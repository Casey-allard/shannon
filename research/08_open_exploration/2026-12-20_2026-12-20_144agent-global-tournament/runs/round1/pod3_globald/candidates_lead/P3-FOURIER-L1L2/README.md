# p3-w17 — P3-FOURIER-L1L2 (global non-principal Fourier L1/L2 concentration)

**Status: `numerical`, finite-level only. NOT a Θ(C7) bound and no asymptotic claim.**
Candidate directory: `runs/round1/pod3_globald/candidates_lead/P3-FOURIER-L1L2/`.

## Metric

For a 0/1 independent-set indicator `x` on `Z_7^d` with unnormalised DFT
`xhat(chi) = sum_v x(v) exp(-2*pi*i*chi.v/7)` (numpy `fftn`), define

```
R_d(x) = ( sum_{chi != 0} |xhat(chi)| / sqrt( sum_{chi != 0} |xhat(chi)|^2 ) )^(1/d),
```

the geometric per-dimension root of the non-principal L1/L2 ratio (effective
number of spectral modes raised to `1/d`). Both sums run over **all `7^d - 1`
non-principal characters**, so the quantity is a global L1-vs-L2
spectral-concentration / uncertainty diagnostic. Higher = more concentrated
(more structured) spectrum.

For each `d`, the reported margin is the **minimum** of `R_d` over the staged
record codes at dimension `d`:
`d=4 M=108`; `d=5 M=367`; `d=6 M=1109`; `d=7 M=3670` and `M=3686`
(actual stored seed files; see `POD3_DEFINITIONS.md` §1 and `lib/seed_io.py`).
Inputs are loaded from the repository seed files, not copied into this
directory. Every code is checked to be a unique independent set of
`C7^{boxtimes d}` (zero adjacent pairs, via exact-integer-rounded FFT
autocorrelation) and Parseval `sum_chi |xhat|^2 = 7^d M` is checked before the
margin is emitted.

## Exact values (float64, 1.4–2.4 s total)

| record | d | M | independent / adjacent pairs | per-coordinate margin R_d |
|---|---:|---:|---|---:|
| M108_d4 | 4 | 108 | yes / 0 | 2.3510085214950642 |
| M367_d5 | 5 | 367 | yes / 0 | 2.369588713571517 |
| M1109_d6 | 6 | 1109 | yes / 0 | 2.454602179697849 |
| M3670_d7 | 7 | 3670 | yes / 0 | 2.3269749562075788 |
| M3686_d7 | 7 | 3686 | yes / 0 | 2.4234952562061025 |

Per-dimension minima (gate values):

| d | margin | local baseline `(3/7)^d` | beats baseline |
|---:|---:|---:|---|
| 4 | 2.3510085214950642 | 0.033735943356934604 | yes |
| 5 | 2.369588713571517 | 0.014458261438686257 | yes (strict) |
| 6 | 2.454602179697849 | 0.0061963977594369675 | yes (strict) |
| 7 | 2.3269749562075788 | 0.0026555990397587 | yes (strict) |

At d=7 the binding code is M3670 (2.326974956208); M3686 gives 2.423495256206.
The d=7 minimum 2.32697 sits in the expected 2.32–2.45 band.

## Gate result

Run from `runs/round1/pod3_globald/`:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  lib/gate_harness.py candidates_lead/P3-FOURIER-L1L2
```

Output: `gate_passed: true`, `failed_checks: []`, evaluator exit 0, runtime
1.53 s (<=60 s; observed 1.3–2.4 s across runs), stderr empty. `gate_result.json` contains 20 checks, all
`passed: true`: metadata (candidate_id, claim, definitions, source, novelty /
buckets / prior-art queries, species, script), runtime, JSON output, species,
candidate_id, metric_name, direction, finite d=4..7 values, and strict
`species1.beats_local_decay` at d=5,6,7. `output.json` is the exact captured
evaluator stdout (also byte-identical to `workers_lead/p3-w17/output.json`,
produced by the identical standalone `workers_lead/p3-w17/script.py`).

## What is proved / only numerical / killed

- **Proved:** nothing mathematical beyond the finite arithmetic identities and
  the exact independence audit of the five stored codes. This is a
  finite-level numerical computation.
- **Only numerical:** the five R_d values and the four minima above; all are
  float64 FFT evaluations with Parseval and non-principal-L2 identities
  satisfied to float64 roundoff. No interval/exact-arithmetic certificate is
  claimed here.
- **Not claimed / killed on arrival:** this is **not** a Θ(C7) upper bound, not
  an all-d obstruction, and not a proof that no flat-spectrum independent set
  exists. The gate baseline `(3/7)^d` is tiny and passing it is a formal
  eligibility check only. The margin is a diagnostic showing the staged record
  spectra are strongly concentrated at finite d; it does not by itself rule out
  flat spectra at `(ϑ−ε)^d`.

## Novelty (Buckets 1–28)

Closest buckets: **17** (single-kernel L^{2q} Hölder & codim-1 Bohr bias),
**21** (pure g-Parseval water-filling), **12** (low-order U^2 additive energy).
This candidate uses the unweighted non-principal **L1/L2 effective-support
ratio over all `7^d` characters** computed from the full FFT: no fixed kernel
or product weight, no even-moment-only Parseval quadratic form, no
`O(1)`-vertex conditioning, and no local U^2 inequality. Prior-art queries
recorded in `manifest.json`: "Fourier L1 L2 ratio concentration", "spectral
concentration nonprincipal Fourier uncertainty", "l1 over l2 fourier spectrum
independent set record code", "Parseval concentration", "nonprincipal
concentration", "Fourier concentration independent set".

## Files

- `workers_lead/p3-w17/script.py` — standalone evaluator (identical to
  candidate `evaluate.py`; no pod-lib imports).
- `workers_lead/p3-w17/output.json` — exact captured stdout of `script.py`.
- `workers_lead/p3-w17/submission.json` — this worker's submission record.
- `candidates_lead/P3-FOURIER-L1L2/manifest.json` — Species 1 manifest.
- `candidates_lead/P3-FOURIER-L1L2/evaluate.py` — standalone evaluator.
- `candidates_lead/P3-FOURIER-L1L2/output.json` — exact captured evaluator stdout.
- `candidates_lead/P3-FOURIER-L1L2/gate_result.json` — frozen verifier output.

## Falsifier

Recompute the full `7^d` FFT on the five staged record codes
(`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
evaluate.py` in the candidate directory). Refuted if any staged code has a
duplicate point or adjacent pair, if Parseval `sum_chi |xhat|^2 = 7^d M` fails,
or if any reported per-dimension minimum is exceeded below — most directly if
`M3670_d7 < 2.3269749562075788` or `M108_d4 < 2.3510085214950642`.
