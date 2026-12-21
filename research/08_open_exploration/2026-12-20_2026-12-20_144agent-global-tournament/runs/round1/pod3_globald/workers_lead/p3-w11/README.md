# p3-w11 worker evidence — P3-SLAB3

**Assignment (latest roster update):** build Species-1 candidate
`candidates_lead/P3-SLAB3/`; all writes directed to
`workers_lead/p3-w11/` and `candidates_lead/P3-SLAB3/`. No subagents spawned.
**Status: numerical, finite-level only; no Θ(C₇) bound claimed.**

## Files here

- `script.py` — standalone diagnostic (stdlib + numpy). Loads the five canonical stored
  record codes, verifies each is an independent set via integer-rounded autocorrelation,
  computes the full-7^d FFT margin for every coordinate/window, writes `output.json`.
- `output.json` — full per-code diagnostics: best `(j,a)`, best window and value, per-coordinate
  best and all seven window fractions `a=0..6`, top-5 windows, flat reference, baselines.
- `submission.json` — evidence-contract record (status `numerical`, `is_candidate: true`,
  `gate_passed: true`).
- `README.md` — this file.

Candidate deliverable: `../../candidates_lead/P3-SLAB3/`.

## Exact results

Per-code maximum over j∈1..d and a∈0..6 of the cyclic-3-window non-principal Fourier mass
fraction, and per-dimension minimum across staged codes:

| code | d | M | independent / adjacent pairs | best j | best a | W_a | value |
|---|---|---|---|---|---|---|---|
| M108_d4 | 4 | 108 | true / 0 | 3 | 2 | {2,3,4} | 0.4617117274179291 |
| M367_d5 | 5 | 367 | true / 0 | 1 | 2 | {2,3,4} | 0.4400663969837783 |
| M1109_d6 | 6 | 1109 | true / 0 | 6 | 6 | {6,0,1} | 0.47404936703272404 |
| M3670_d7 | 7 | 3670 | true / 0 | 2 | 6 | {6,0,1} | 0.4737943090810018 |
| M3686_d7 | 7 | 3686 | true / 0 | 6 | 6 | {6,0,1} | 0.45923088675594653 |

Certified per-dimension margins `V_d` (min over codes):
- d=4: **0.4617117274179291** (M108)
- d=5: **0.4400663969837783** (M367)
- d=6: **0.47404936703272404** (M1109)
- d=7: **0.45923088675594653** (min(M3670=0.4737943090810018, M3686=0.45923088675594653))

Flat reference for a 3-residue window: 3/7 = 0.42857142857142855 (ratios 1.0773, 1.0268,
1.1061, 1.0715). Local-conditioning baseline (3/7)^d at d=4..7: 0.033735943356934604,
0.014458261438686257, 0.0061963977594369675, 0.0026555990397587. All gate beats hold.

Runtime of `script.py`: ~1.7 s; evaluator under gate: ~0.5–2.5 s (well under 60 s).

**Conjugate-window tie:** $|\hat{x}(\chi)|^2=|\hat{x}(-\chi)|^2$ implies
$W_a$ and $W_{(5-a)\bmod 7}$ tie. For M108 (j=3) and M367 (j=1), both $a=2$
($W=\{2,3,4\}$) and $a=3$ ($W=\{3,4,5\}$) maximize; the canonical smallest $a=2$ is
reported (see `maximizing_a` / `conjugate_tie_mate_a` per coordinate in `output.json`).
M1109 (j=6), M3670 (j=2), M3686 (j=6) have the self-conjugate unique maximizer
$a=6$, $W_6=\{6,0,1\}$. A separate boolean-mask recomputation reproduced all five
maxima to $\le 5.6\times10^{-16}$ (summation-order rounding only).

## Prior-art queries (recorded)

`scripts/archive_search.py` failed on this macOS copy because it hardcodes
`/home/callard/shannon/.agents/state`. The same FTS5 table `chunks_fts` in
`memory/ARCHIVE_INDEX.sqlite` was queried **read-only** directly (URI `mode=ro&immutable=1`)
with:
- `"consecutive cosets" OR "consecutive residues"`
- `"3 consecutive" AND "coset"`
- `"three consecutive" AND "Fourier"` (no hits)
- `"mass fraction" AND "coset"` (no hits)
- `"Bohr" AND ("88" OR "93")`
- `"exp111" OR "3670" OR "3686"`

Hits were the master obstruction map Target (a) (exp111 high-d Bohr structure), Bucket 17/18
material, and unrelated stage notes; no exact prior tabulation of this margin was found.

## Falsifier

Recompute any `V_d` independently from the listed seeds with a separate FFT implementation;
a conflicting value, a nonzero adjacency count, or an evaluator that prints anything other
than the single Species-1 JSON object refutes the submission.
