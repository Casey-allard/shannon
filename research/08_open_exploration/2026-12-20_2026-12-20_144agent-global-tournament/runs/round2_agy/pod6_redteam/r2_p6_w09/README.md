# r2_p6_w09 — Deterministic Duplicate Detector for Buckets 29–31

**Agent:** `r2_p6_w09` · **Pod:** `pod6_redteam` · **Round:** `round2_agy`  
**Status:** `computer-assisted (exact arithmetic)` — deterministic string/regex/AST screening tool (not a $\Theta(C_7)$ upper-bound candidate).

## Scope & Architecture

Encodes Buckets 29–31 of `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (SHA-256 `735c93f7443cec3441cf74e67e73248da7387d474a55ffc533721ce16717654f`, lines `271–273`) using three orthogonal weighted layers in pure Python 3.15 standard library (zero external dependencies):

| Bucket | Short name | Map line | Keyword (w=1) | Primitive (w=2) | Signature (w=3) | Total |
|---:|---|---:|---:|---:|---:|---:|
| **29** | CB / Paulsen / Haagerup / Kosaki | 271 | 15 | 16 | 7 | 38 |
| **30** | Diagonal-slice Haemers / MPS / $M^k$ / tdet / multiplicity-CLP | 272 | 12 | 13 | 6 | 31 |
| **31** | Ordered deg-3 & $H \le S_4$ deg-4 gauge | 273 | 10 | 8 | 5 | 23 |
| **Total** | | | **37** | **37** | **18** | **92** |

Decision rule (`detector.py:classify_bucket`):
- `CLOSED_DUPLICATE`: `(total_score >= 4 and distinct_layers >= 2)` OR `(primitive_hits >= 2)` OR `(signature_hits >= 1 and (keyword_hits >= 1 or primitive_hits >= 1))`.
- `ADJACENT_REVIEW`: `total_score >= 2 or signature_hits >= 1` (without meeting `CLOSED_DUPLICATE`). Requiring at least one keyword or primitive hit prevents quoting a shared blow-up constant alone from triggering an auto-kill.
- `CLEAR`: otherwise.

Text normalization folds Unicode math symbols and LaTeX macros to lowercase ASCII. Directory scanning (`--submission-dir`) reads `submission.json`, `manifest.json` (if present), `README.md`, and Python AST literals/identifiers/comments/docstrings from `*.py`, and records `provenance_note` (`claim_or_code_corroborated` vs `rebuttal_only_warning`).

## Files

- `bucket_signatures_29_31.json` — schema `bucket-signatures/2.0-r2-b29-31` (92 unique regexes, 38 per-bucket negative controls, sub-family labels, required rebuttals).
- `detector.py` — importable module and CLI (`--text` or `--submission-dir`, optional `--no-python`).
- `script.py` — deterministic validation & positive/negative-control test suite.
- `output.json` — exact captured stdout of `script.py` under Python 3.15 `-B -W error`.
- `submission.json` — Round-2 tournament metadata matching `templates/SUBMISSION_TEMPLATE.json`.

## Exact Validation Results (`output.json`)

Command:
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w09/script.py
```

- **Overall:** `passed = true`, exit `0`, **`14/14` checks pass**, `0` failures, `0` warnings.
- **Exact checks (proved by deterministic execution):**
  - Source map SHA-256 and line anchors `271–273`: **3/3 exact match**.
  - Pattern hygiene (unique within/across buckets, no banned bare-generic regexes): **92/92 pass**.
  - Bare generic math terms (`matrix`, `bound`, `norm`, `rank`, `SDP`, `Haemers`, `tropical`, etc.): **0/53 hits**.
  - Explicit per-bucket negative controls: **0/38 self-hits**.
  - Crafted positive probes (canonical + sub-families): **15/15 `CLOSED_DUPLICATE`** (`min_own_score = 5`, `max_other_score = 0`, `cross_duplicates = 0`).
  - Canonical 3×3 score matrix: `29→[21, 0, 0]`, `30→[0, 22, 0]`, `31→[0, 0, 19]` (**strict diagonal, 0 off-diagonal hits**).
  - Disguised-terminology probes (all `keyword = 0`, primitive + signature layers only): **6/6 `CLOSED_DUPLICATE`** (`score = 4..9`, `0` cross-duplicates).
  - Adjacent-bucket (1–28, 32–37) + 3 new Round-2 exclusions: **0/21 false positives** (`max_score = 0`, `review_count = 0`).
  - CLI subprocess smoke check: exit `0`, `duplicate_buckets = [29]`.
  - Determinism SHA-256 check across repeated runs: exact match (`ab3b64458d2bd01eee4fea2232235fff273cd8bf83cdca6112ccd07ad1da2e42`).
- **Real Round-1 corpus checks (read-only from `runs/round1/`):**
  - Map §8 cited Bucket 29–31 submissions (`p1_os_lead`, `p1_os_w1..w3`, `p1_ag_w2..w3`, `p2_w01..w10`, `p2_w15`, `p2_w20`, `p2_w22`): **19/19 expected primary buckets detected as `CLOSED_DUPLICATE`**. Multi-bucket overlaps surfaced cleanly: `p2_w08` → `[29, 30]` (scores `8, 4, 0`); `p2_w09` → `[31]` (`18`) with `review_buckets = [30]` (`2`, via `B2_nuc_C3` / clique-supported $C_3(G)$ flattening Schatten-$p$); `p2_w06` → `[30]` (`14`) with `review_buckets = [31]` (`2`).
  - Out-of-scope Bucket 32/33/36/37 submissions (`p2_w11..w14, w16..w19, w21, w23`): **0/10 false `CLOSED_DUPLICATE`s**. One legitimate `ADJACENT_REVIEW`: `p2_w14` (Bucket 32) scored `6` on Bucket 29 (`keyword=0, primitive=0, signature=2`, `provenance_note = "rebuttal_only_warning"`) because its Model B1 `README.md` reproduces Bucket 29's exact $S_\infty$ blow-up numbers `7.7254248635` and `19.6474745325`.

## Usage

```sh
# Score inline text
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w09/detector.py \
  --text "Paulsen 2x2 operator system BP(2,n) with dual certificate Y = [[D, B-D], [B-D, D]]"

# Scan a candidate submission directory (includes *.py AST extraction)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w09/detector.py \
  --submission-dir <path/to/submission>
```

## Proved / Exact vs Empirical Note

All regex/AST matching, source-map hash checks, and synthetic/corpus test counts are deterministic exact string/AST computations. No new $\Theta(C_7)$ upper or lower bound is claimed. A `CLOSED_DUPLICATE` flag is a deterministic screening verdict; final kill confirmation checks whether the candidate breaks the bucket's `required_rebuttal` assumption.
