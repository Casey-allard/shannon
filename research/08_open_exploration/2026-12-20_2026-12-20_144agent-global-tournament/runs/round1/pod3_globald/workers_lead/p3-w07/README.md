# p3-w07 — Full-grid non-principal spectral entropy deficit (P3-SPEC-ENTROPY)

**Status: `numerical` (finite-level only). Not a proof of any Θ(C₇) bound.**
Passing the Species-1 gate means *eligible for adversarial verification*, not proof.

## What was computed

For a staged record code $I \subset \mathbb{Z}_7^d$ (an independent set of
$C_7^{\boxtimes d}$), let $x = \mathbf{1}_I$ and $\hat x(\chi) = \sum_{v\in I}
e^{-2\pi i \chi\cdot v/7}$ its unnormalised DFT. Define the non-principal
spectral intensity distribution over **all** $7^d-1$ characters $\chi \ne 0$:

$$p(\chi) = \frac{|\hat x(\chi)|^2}{\sum_{\chi'\ne 0}|\hat x(\chi')|^2},
\qquad
H(p) = -\sum_{\chi\ne 0} p(\chi)\log p(\chi)\ \text{(nats)},$$

$$D_d(I) = \frac{\log(7^d-1) - H(p)}{d}\quad \text{(nats per coordinate)}.$$

$D_d(I)=0$ iff the full non-principal spectrum is perfectly flat; larger is
flatter (higher is better). The staged margin at dimension $d$ is the
**minimum** of $D_d(I)$ over the staged record codes at that $d$
(for $d=7$: minimum of $M3670$ and $M3686$).

Inputs (read-only, located via `lakefile.toml` walk-up):
- d=4 M=108: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`
- d=5 M=367: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`
- d=6 M=1109: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt`
- d=7 M=3670: `research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json`
- d=7 M=3686: `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt`

## Exact numerical values (natural logs; per coordinate)

| code | d | M | H(p) | log(7^d−1) | D_d | max p(χ) | nonzero modes |
|---|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 5.905722271419988 | 7.783224016336037 | 0.46937543622901234 | 0.022075473525581743 | 2400 |
| M367_d5 | 5 | 367 | 7.371244859432096 | 9.729491244488164 | 0.4716492770112136 | 0.010142983593701086 | 16806 |
| M1109_d6 | 6 | 1109 | 9.72595175486191 | 11.675452394436004 | 0.32491677326234897 | 0.004389669395632038 | 117648 |
| M3670_d7 | 7 | 3670 | 10.078019555337729 | 13.621369829120777 | 0.5061928962547212 | 0.0024550762641974183 | 823542 |
| M3686_d7 | 7 | 3686 | 10.877915810082065 | 13.621369829120777 | 0.391922002719816 | 0.002155929177703547 | 823542 |

**Certified staged margin (min over codes at d):**

| d | margin D_d | local-decay baseline (3/7)^d | excess over baseline |
|---:|---:|---:|---:|
| 4 | 0.46937543622901234 | 0.033735943356934604 | 0.43563949287207776 |
| 5 | 0.4716492770112136 | 0.014458261438686257 | 0.45719101557252734 |
| 6 | 0.32491677326234897 | 0.0061963977594369675 | 0.318720375502912 |
| 7 | **0.391922002719816** (M3686; M3670 is 0.5061928962547212) | 0.0026555990397587 | 0.38926640368005727 |

Parseval check `sum |xhat|^2 / (7^d M) = 1` exact to float64 residual 0.0 on
all five codes. Every non-principal mode is nonzero on each record code.

## Gate result

`candidates_lead/P3-SPEC-ENTROPY/gate_result.json`: `passed: true`,
`failed_checks: []`, evaluator exit 0, runtime ≈ 1.90 s (< 60 s).
Required beats all hold: d=5, 6, 7 margins each strictly exceed `(3/7)^d`.
Output is one JSON object with `metric_name = spectral_entropy_flatness_deficit_per_coord`,
`direction = higher_is_better`, `values = {d4,d5,d6,d7}`.

## Independent cross-check

`independent_check.py` (no numpy FFT; direct character-grid DFT with explicit
phases for d=4 and d=5, plus `math.fsum` entropy summation on the d=7 M=3686
FFT intensities) reproduces H and D_d to ≤ 1e-15:
- d4: H = 5.905722271419988, D = 0.46937543622901234
- d5: H = 7.371244859432096, D = 0.4716492770112136
- d7 M3686: H = 10.877915810082069, D = 0.3919220027198155

## What is proved vs. only numerical / what is NOT claimed

- **Numerical only:** the table above and the gate pass. No analytic all-d
  theorem is proved here, and nothing here moves the corridor or bounds Θ(C₇).
- **Not claimed:** that every independent set has D_d > 0. The Bucket-18
  `d=4, M=95` record has a much flatter spectrum (max|x̂| = 0.2987), so
  "positive entropy deficit for every independent set" is false. The margin
  is a finite-level full-grid spectral-flatness diagnostic on the staged record
  codes / the entropy-method *structure branch*; it does not by itself rule out
  flat-spectrum independent sets at (ϑ−ε)^d.
- **Killed:** nothing. No falsifying witness found for the reported values.

## Novelty vs. Buckets 1–28

Closest buckets: **18** (multi-mode Bohr-set dichotomy), **21** (pure
g-Parseval water-filling), **7** (entropic / chain-rule / non-Shannon).
This candidate uses the Shannon entropy of the full 7^d−1-mode non-principal
spectral intensity distribution — not weighted Parseval L2 water-filling
(Bucket 21), not a classical channel / Shannon–Zhang–Yeung–Ingleton entropy
bound (Bucket 7), and not a finite heavy-mode list / codim-1 Bohr bias / SDP
(Bucket 18). No fixed-level SDP, Hilbert/ℓ₂ PSD, submodular rank, RLT-2/Shor
LP, or scalar 3-tensor functor is used.

## Prior-art queries (recorded in `prior_art_search.json`)

Read-only FTS5 queries against `memory/ARCHIVE_INDEX.sqlite` (`archive_search.py`
hardcodes a Linux repo root not present on this host):
`"spectral entropy" Fourier`, `"Shannon entropy" Fourier coefficients`,
`"non-principal" entropy Fourier`, `"Bohr" "quasi-random" spectrum`,
`"entropy method" Shearer independent`, `Fourier entropy uncertainty subset`,
`"flat spectrum" independent set`.
Hits are the known Bucket 7/18/21 material and the stage37 pass-band identity;
no prior occurrence of this exact min-over-record-codes full-grid entropy
deficit metric was found.

## Files

- `script.py` → `output.json` (per-code entropies, values, baselines; stdout)
- `independent_check.py` → `independent_check.json`
- `prior_art_search.py` → `prior_art_search.json`
- `submission.json`, `README.md`
- Candidate: `candidates_lead/P3-SPEC-ENTROPY/{manifest.json,evaluate.py,output.json,gate_result.json,submission.json,README.md}`

**Smallest falsifier:** recompute `p(chi)` from `np.fft.fftn` (or a direct
DFT) on any listed seed file and compare `(log(7^d-1)-H(p))/d` against the
table above; or replace `output.json` with a direct evaluation showing any
staged margin ≤ `(3/7)^d`.
