# p6-w09 — machine-readable bucket-signature database (Pod 6 data layer)

**Agent:** `p6-w09` · **Pod:** `pod6_redteam` · **Round:** 1 (pre-sync)
**Status:** `computer-assisted (exact arithmetic)` — deterministic string/regex data validation only.
**Scope:** data layer only; the duplicate-audit CLI is owned by another worker and is not built here.

## What this deliverable is

`bucket_signatures.json` is a machine-readable signature database for all 28 buckets of
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`, plus the five
auto-rejected families from `checks/exclusion_buckets.json`. It lets a downstream audit CLI
score candidate text against each closed bucket and report the closest matches.

Every bucket record carries:

- `id` (1..28), `name` (byte-equal copy of `checks/exclusion_buckets.json`);
- `auto_rejected_family` (one of the five exact family strings, or `null`);
- `signature_patterns` (9–16 Python regex strings, used with `re.IGNORECASE`);
- `negative_controls` (terms that must **not** match this bucket, 5–8 per bucket);
- `map_line` (the map table row; rows are lines 20–47);
- `closest_confusable_buckets` (non-self bucket ids);
- `positive_probe` and `probe_expected_min_hits` (a crafted probe built from that bucket's
  distinctive vocabulary; used by the validator and reusable by the audit CLI).

`match_semantics` in the JSON fixes the scoring convention: **score** = number of distinct
`signature_patterns` in a bucket that match the text via `re.search(..., re.IGNORECASE)`;
highest score wins; a tie is a residual confusion.

## Files

| File | Role |
|---|---|
| `bucket_signatures.json` | the database (28 buckets + 5 families + coverage map + match semantics) |
| `validate_signatures.py` | full independent validator (`validate(...)` + CLI); standard library only |
| `script.py` | runnable driver; prints the deterministic validation report to stdout |
| `generate_bucket_signatures.py` | provenance/regeneration script; reads exact names, families, and map rows from the authoritative files, then writes `bucket_signatures.json` |
| `output.json` | exact captured stdout of `python3 -B -W error …/p6-w09/script.py` |
| `README.md` | this file |

## Validation results (`output.json`, exact)

Command (from the repository root):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w09/script.py
```

Result: **passed = true**, exit 0, **24/24 checks pass, 0 failures**.

- ids `1..28` exactly, in order (and equal to `exclusion_buckets.json`): **PASS**.
- names byte-equal (UTF-8) to `exclusion_buckets.json`: **28/28 PASS**.
- all regexes compile under `-W error`: **329/329 PASS**; 9–16 patterns per bucket (min 9).
- no duplicate pattern inside a bucket; no pattern shared across buckets: **PASS**.
- no banned bare-generic pattern; **0/107 generic terms** matched any pattern: **PASS**.
- negative controls: **198 tested, 0 self-matches**: **PASS**.
- `closest_confusable_buckets`: valid, distinct, non-self ids for 28/28 buckets: **PASS**.
- `map_line`: for 28/28 buckets it equals the unique table row `| **<id>.` for that id,
  the row carries the id marker, and ≥60 % of normalised name tokens (name-token overlap
  is printed per bucket in `bucket_results[].map_line_ok` via `checks` details) — all in
  the declared `source_lines` range 18–47: **PASS**.
- positive probes: **28/28 PASS**; own-bucket hits range **7–13** (min 7, threshold 4);
  own score is strictly greater than every other bucket for 28/28 probes: **PASS**.
- cross-negative simulation: **correct-bucket rank 1 for 28/28 probes**; the full 28×28
  score matrix is in `output.json.score_matrix`; **0 off-diagonal hits**
  (`max_off_diagonal_probe_hits = 0`, `residual_confusion_count = 0`): **PASS**.
- auto-rejected families: 5/5 byte-equal to `exclusion_buckets.json`, every per-bucket
  value is `null` or an exact member, coverage map is complete and the exact inverse of
  the per-bucket values, and the map-anchored buckets are present: **PASS**.

Residual cross-confusion: **none**. Earlier drafts had four single-hit cross matches
(probe 8→2 `nullcone`, 14→8 `flattening rank`, 15→12 `cauchy-schwarz`, 17→9
`I + eA_C7`). They were removed by anchoring those patterns to their owning context
(`SL_r … nullcone`, `flattening rank … min/=/≥`, `Cauchy-Schwarz … additive/energy/L^4/U^k`,
`N(e) = I + eA_C7`). Remaining `negative_controls` keep these boundaries explicitly tested
(e.g. bucket 8 lists `polynomial slice rank`, bucket 13 lists `Cone-Bessel` and `quasi-norm`,
bucket 17 lists `multi-mode Bohr-set`, bucket 20 lists `RLT-2 clique moments`).
Confusion naming convention if a future edit reintroduces one:
`p6-w09:<probe_bucket>-><other_bucket>(<off_diagonal_hits>)` in
`residual_confusion_pairs`, with full matched-pattern lists in `residual_confusions`.

## Bucket → signature summary

`probe` = own-bucket hits on that bucket's positive probe (all off-diagonal scores are 0);
`patterns` = number of signature regexes. Exact names are in `bucket_signatures.json`.

| ID | Name | Map line | Patterns | Probe | Auto-rejected family | Closest confusable |
|---:|---|---:|---:|---:|---|---|
| 1 | Volume / Nonnegative Packing | 20 | 9 | 7 | — | 2, 7, 16 |
| 2 | GL-Invariant / Rank / Haemers / CVZ | 21 | 10 | 10 | any field/submodular Haemers rank | 16, 28, 8 |
| 3 | Hilbert-Space / PSD / Orthogonal Rep | 22 | 13 | 12 | any l2/Hilbert norm | 10, 15, 13 |
| 4 | Banach-Space / Operator-Norm Extensions | 23 | 9 | 8 | — | 13, 15, 3 |
| 5 | Krein-Space alpha = 0 Relaxation | 24 | 9 | 7 | — | 3, 6, 2 |
| 6 | Higher-Degree Polynomial & Tensor Cones | 25 | 11 | 10 | — | 10, 14, 24 |
| 7 | Entropic / Chain-Rule / Non-Shannon | 26 | 14 | 13 | — | 1, 16, 12 |
| 8 | Characteristic-p P_3 Slice Rank | 27 | 12 | 11 | — | 11, 2, 14 |
| 9 | Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle | 28 | 13 | 10 | — | 17, 18, 21 |
| 10 | Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm | 29 | 12 | 12 | — | 3, 14, 24 |
| 11 | Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d | 30 | 12 | 9 | — | 8, 12, 19 |
| 12 | Low-Order (U^2) Cauchy-Schwarz Additive Energy | 31 | 11 | 9 | — | 11, 18, 21 |
| 13 | Schatten-p Pinching & l_p-Bessel (p < 2) | 32 | 9 | 9 | — | 23, 3, 4 |
| 14 | Clique 3-Tensor Functor T_G^(3)(c) | 33 | 10 | 9 | any scalar 3-tensor functor | 24, 2, 10 |
| 15 | Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz | 34 | 10 | 7 | — | 4, 3, 10 |
| 16 | Fractional / Non-Commutative Haemers H_f^F | 35 | 13 | 12 | any field/submodular Haemers rank | 2, 28, 1 |
| 17 | Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias | 36 | 13 | 12 | — | 18, 21, 9 |
| 18 | Multi-Mode Bohr-Set Dichotomy | 37 | 14 | 12 | — | 17, 9, 12 |
| 19 | 2^d-Cube Hole-Counting / Parity Defect | 38 | 11 | 11 | — | 12, 21, 11 |
| 20 | l_infinity & Degree-2 / Shor Optimal-Face Booleanity | 39 | 11 | 9 | any degree-2 RLT/Shor LP | 25, 26, 21 |
| 21 | Pure g-Parseval Water-Filling | 40 | 12 | 11 | — | 9, 17, 18 |
| 22 | Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage | 41 | 11 | 9 | — | 26, 27, 19 |
| 23 | Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices | 42 | 10 | 9 | — | 13, 2, 16 |
| 24 | Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors | 43 | 12 | 10 | any scalar 3-tensor functor | 14, 13, 10 |
| 25 | Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero | 44 | 13 | 11 | any degree-2 RLT/Shor LP | 20, 26, 27 |
| 26 | UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts | 45 | 14 | 12 | — | 25, 27, 20 |
| 27 | Fixed-Level Terwilliger / Lasserre-k Hierarchy | 46 | 15 | 13 | any fixed-level Lasserre/Terwilliger SDP | 26, 25, 18 |
| 28 | C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros | 47 | 16 | 12 | any field/submodular Haemers rank | 2, 16, 3 |

## Auto-rejected family coverage

| Family (byte-equal to `exclusion_buckets.json`) | Primary buckets |
|---|---|
| `any fixed-level Lasserre/Terwilliger SDP` | 27 |
| `any l2/Hilbert norm` | 3 |
| `any field/submodular Haemers rank` | 2, 16, 28 |
| `any degree-2 RLT/Shor LP` | 20, 25 |
| `any scalar 3-tensor functor` | 14, 24 |

All other buckets have `auto_rejected_family: null`; they remain closed under their own
bucket id but are not one of the five summary families. The validator asserts coverage is
exactly the inverse of the per-bucket values and that the anchor ids above are present.

## Exact vs numerical, and what is killed

- **Exact:** bucket ids/names/families, regex compilation, pattern counts, generic-term and
  negative-control boundaries, map-row identity, probe score matrix, coverage consistency.
  No floating-point arithmetic, no SMT/SDP/LP solving, no randomness, no wall-clock or
  environment-dependent output; `output.json` is byte-reproducible from the same inputs.
- **Numerical / mathematical:** none claimed. This is tooling/data; it does not assert any
  bound on Θ(C₇), does not enter the candidate pool (`is_candidate: false`,
  `gate_passed: false`), and does not import any candidate evaluator.
- **Killed:** no mathematical candidate is killed here; the transient cross-confusion
  patterns listed above were killed during self-validation.

## Falsifier

Run `python3 -B -W error runs/round1/pod6_redteam/p6-w09/script.py` from the repository
root. Any name byte mismatch against `checks/exclusion_buckets.json`, any regex compile
error, any bucket with fewer than 4 patterns, any probe that fails to hit its own bucket
strictly more often than every other bucket, any negative-control self-match, any
map-line mismatch, or any uncovered/inconsistent auto-rejected family makes the script
exit non-zero and appears under `failures` in `output.json`.

## Path note

Per the lead's correction, all files for this worker live in the zero-padded
`runs/round1/pod6_redteam/p6-w09/` directory; the adjacent `p6-w9/` directory was left
empty and untouched after the move. Both `script.py` and `validate_signatures.py` locate
the campaign root (for `checks/exclusion_buckets.json`) and repository root (for the
master map) by walking up from the script's own directory, so they run from any cwd.
