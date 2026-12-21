# P3-SLAB3 — 3-consecutive-coset Fourier mass fraction (finite-level numerical diagnostic)

**Status: numerical (finite-level only). NOT a Θ(C₇) bound and NOT an all-d theorem.**
Candidate for the Species-1 gate pool (`is_candidate: true`, `gate_passed: true`).

## Object

For a code $I \subset \mathbb{Z}_7^d$ with indicator $x$, take the unnormalised full DFT
$\hat{x}(\chi)=\sum_{v\in I}e^{-2\pi i\,\chi\cdot v/7}$ over **all** $7^d$ frequencies
(via `numpy.fft.fftn`), and let $T=\sum_{\chi\ne 0}|\hat{x}(\chi)|^2$. For each coordinate
$j\in\{1,\dots,d\}$ and window start $a\in\{0,\dots,6\}$ set
$W_a=\{a,a+1,a+2\}\bmod 7$ and
$$m_{j,a}(I)=\frac{\sum_{\chi\ne 0,\ \chi_j\in W_a}|\hat{x}(\chi)|^2}{T}.$$
Per-code margin $M(I)=\max_{j,a}m_{j,a}(I)$; per-dimension margin
$V_d=\min_{I\text{ staged at }d}M(I)$ — the MINIMUM over record codes at that $d$ of the
max-over-coordinates/3-windows slab mass fraction. `direction = higher_is_better`.

The denominator excludes only the single principal frequency $\chi=0$; every one of the
$7^d$ Fourier coefficients enters the residue marginals.

## Results (computed from the stored seed files, float64 FFT, $<3$ s)

| d | record(s) | per-code best (j, a), W | max fraction | V_d (min over codes) | flat 3/7 | baseline (3/7)^d |
|---|---|---|---|---|---|---|
| 4 | M=108 | j=3, a=2, W={2,3,4} | 0.4617117274179291 | **0.4617117274179291** | 0.42857142857142855 | 0.033735943356934604 |
| 5 | M=367 | j=1, a=2, W={2,3,4} | 0.4400663969837783 | **0.4400663969837783** | 0.42857142857142855 | 0.014458261438686257 |
| 6 | M=1109 | j=6, a=6, W={6,0,1} | 0.47404936703272404 | **0.47404936703272404** | 0.42857142857142855 | 0.0061963977594369675 |
| 7 | M=3670 | j=2, a=6, W={6,0,1} | 0.4737943090810018 | | 0.42857142857142855 | 0.0026555990397587 |
| 7 | M=3686 | j=6, a=6, W={6,0,1} | 0.45923088675594653 | **0.45923088675594653** | 0.42857142857142855 | 0.0026555990397587 |

All five codes pass the exact independence audit (0 adjacent pairs; `adjacent_pairs=0`).
The finite margins are 2.7–10.6% above the flat-window reference 3/7 and, as expected for a
bounded O(1) fraction, trivially exceed the local-conditioning decay $(3/7)^d$ required by
the gate at d=5,6,7.

**Conjugate-window tie:** for real $x$, $|\hat{x}(\chi)|^2=|\hat{x}(-\chi)|^2$, so the
window $W_a$ and its conjugate $W_{(5-a)\bmod 7}$ have mathematically equal mass. For
M108 (j=3) and M367 (j=1) the maximum is attained by the pair $a=2$ ($W=\{2,3,4\}$) and
$a=3$ ($W=\{3,4,5\}$); we report the canonical smallest $a=2$. For M1109 (j=6),
M3670 (j=2) and M3686 (j=6), $a=6$ ($W_6=\{6,0,1\}$) is self-conjugate and unique.
An independent boolean-mask recomputation reproduced every per-code maximum to
$\le 5.6\times10^{-16}$ (float summation-order only).

## Files

- `manifest.json` — Species-1 manifest, metric `max_3_consecutive_coset_mass_fraction`.
- `evaluate.py` — standalone evaluator (stdlib + numpy only); self-locates the seed files
  relative to its own path; prints **only** the single Species-1 JSON object.
- `output.json` — exact captured evaluator stdout.
- `gate_result.json` — frozen verifier (`checks/verify_candidate.py`) output: `passed: true`,
  `failed_checks: []`, evaluator exit 0, ~2.5 s.
- Worker evidence: `../../workers_lead/p3-w11/{script.py,output.json,submission.json,README.md}`
  contains per-code best `(j,a)`, per-coordinate windows, top-5 windows and adjacency audits.

Reproduce the gate:
```
cd runs/round1/pod3_globald
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error lib/gate_harness.py candidates_lead/P3-SLAB3
```

## Prior-art / bucket check

Closest buckets: **17** (single-kernel $L^{2q}$ Hölder / codim-1 Bohr bias) and **18**
(multi-mode Bohr–set dichotomy). This object is only a finite-level structure diagnostic on
actual record codes; it is not an SDP/RLT/Lasserre relaxation, not a norm/rank bound, not a
multiplicative functional, and claims no upper bound and no asymptotic theorem. Searches via
`memory/ARCHIVE_INDEX.sqlite` FTS5 (read-only; `scripts/archive_search.py` hardcodes a
Linux `/home/callard/shannon` path and errored on this macOS copy) for
`"consecutive cosets" OR "consecutive residues"`, `"3 consecutive" AND "coset"`,
`"three consecutive" AND "Fourier"`, `"mass fraction" AND "coset"`,
`"Bohr" AND ("88" OR "93")`, `"exp111" OR "3670" OR "3686"` surfaced only the master map's
Target (a) / exp111 high-d structure statement and the Bucket 17/18 entries; no prior exact
tabulation of this 3-consecutive-coset margin was found.

## What is proved / what is not

- **Reproducible finite-level arithmetic/numerics:** the five values above are the exact
  float64 outputs of the stated FFT computation on the five stored codes.
- **Not proved:** any statement for all independent sets, any $d\to\infty$ limit, any
  quasi-random/Bohr dichotomy theorem, or any improvement to $\Theta(C_7)$. The margin is a
  descriptive Fourier concentration score. Finite-level numerical only.
- **Falsifier:** recompute $V_d$ independently from the seed files; any disagreement with the
  listed values kills the numerics.
