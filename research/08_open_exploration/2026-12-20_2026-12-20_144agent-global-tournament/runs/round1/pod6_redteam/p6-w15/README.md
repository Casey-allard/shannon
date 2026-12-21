# p6-w15 — text-normalisation and "bucket-washing" detector

**Agent:** `p6-w15` (Pod 6, adversarial red-team, Round 1 pre-sync)
**Claim:** A deterministic, self-contained text-normalisation and bucket-washing
detector (`bucket_wash.py`) scores a candidate manifest (plus optional
README / `evaluate.py` source) against all 28 obstruction buckets and the 5
auto-rejected closed families, and flags four adversarial failure modes. Its
selftest suite (`script.py`) passes **57/57 checks over 8 synthetic candidate
cases** and **6/6 direct closed-family detector unit tests**, with exact
deterministic output captured in `output.json`.

**Status label:** `numerical` (heuristic scores/thresholds; the selftest
comparisons themselves are deterministic exact string/float computations).

## Files

| File | Contents |
| --- | --- |
| `bucket_wash.py` | Detector module + CLI; stdlib only. |
| `script.py` | Deterministic selftest runner; prints one JSON object. |
| `output.json` | Exact captured stdout of `python3 -B -W error script.py` (deterministic; rerun is byte-identical). |
| `submission.json` | Machine-readable submission record. |
| `README.md` | This file. |

## What is checked

### Normalisation and tokenisation
* Unicode NFKD + combining-mark stripping (`Lovász` → `lovasz`), camelCase and
  acronym splitting before lower-casing.
* Unicode math / Greek expansion (e.g. `ϑ`→`vartheta`, `θ`→`theta`,
  `ℓ`→`l`, `𝔽`→`f`, `ℝ`→`r`, `∞`→`infinity`, `⊗`→`tensor`, `⊠`/`\boxtimes`
  dropped, `×`→`x`, `≤/≥/≠/→` etc.).
* LaTeX backslash-command cleanup; re-attachment of single-letter math labels
  and digits (`C_7`→`c7`, `F_7^d`→`f7 d`, `L^{2q}`→`l2q`, `B_0`→`b0`,
  `U^3`→`u3`, `H_f`→`hf`), plus alphanumeric identifier splitting so
  `lasserre2`, `degree2`, `rlt2`, `3tensor` match their spaced phrase forms.
* Punctuation stripping, light plural stemmer (`bounds`→`bound`,
  `inequalities`→`inequality`, `sos`/`bias`/`class` protected), word-alias
  cleanup (`ell`→`l`, `infty`→`infinity`, formatting macros dropped).

### Bucket / family similarity scoring
For each of the 28 buckets and 5 auto-rejected families, `bucket_wash.py`
computes weighted keyword-phrase matches plus token-overlap **Jaccard** and
**containment** against the bucket description / vocabulary. Synonym concepts
are expanded to canonical concept tokens and mapped to the relevant buckets:

| Concept group (examples of surface aliases) | Buckets |
| --- | --- |
| `lovasz theta` ~ `vartheta` ~ `hilbert` / PSD ~ `orthogonal` / `orthonormal representation` | 3 |
| `lasserre` ~ `terwilliger` ~ fixed-level SOS / sum-of-squares hierarchy | 27 |
| `haemers` ~ `fractional haemers` ~ `minrank` ~ `submodular rank` | 2, 16 |
| `shor` ~ `rlt` ~ degree-2 moment / relaxation | 20, 25 |
| `3-tensor functor` ~ `slice rank` ~ `strassen` ~ `clique 3-tensor` | 8, 11, 14, 24 |
| `schatten` ~ `quasi-norm` ~ `pinching` ~ `bessel` | 13, 23 |
| `bohr` ~ `bohr set` ~ `heavy mode(s)` ~ `bohr bias` | 17, 18 |
| `additive energy` ~ `U^3` ~ `Gowers` ~ `Cauchy-Schwarz` | 12 |

The per-bucket score is in `[0,1]`:

```
0.65 * min(1, matched_weight / 3)
+ 0.15 * min(1, 3 * token_containment)
+ 0.10 * min(1, 8 * token_jaccard)
+ 0.10 * min(1, 3 * description_containment)
```

All 28 bucket scores and all 5 family scores (with matched keywords, Jaccard,
containment, concept hits) are emitted in every analysis result; the selftest
output also includes the full 28-vector per case.

### Four adversarial checks

**(a) `BUCKET_WASHING_SUSPECTED`** — a declared `closest_buckets` entry has weak
textual support while an **undeclared** bucket has strong support:
`declared_max < 0.30`, some undeclared bucket `>= 0.50`, and
`top_undeclared - declared_max >= 0.25`.
Only `claim`, `definitions`, `metric_name`, README (optional) and `evaluate.py`
source are scored; `why_not_any_closed_bucket`, `prior_art_queries` and `#`
comments are deliberately excluded so a disclaimer that names a bucket cannot
manufacture support for it.

**(b) `INVALID_DECLARED_BUCKETS` / `DUPLICATE_DECLARED_BUCKETS`** —
`closest_buckets` missing / non-list / empty, entries that are not plain ints
in `1..28` (booleans, strings, 0, 29, …), or repeated bucket IDs.

**(c) `BOILERPLATE`** — `why_not_any_closed_bucket` missing/empty/too short,
merely restates the claim (`claim_containment >= 0.80` with `<= 2` new specific
terms), is generic boilerplate (`generic_ratio >= 0.65`), or has fewer than 3
concrete specific terms outside a curated boilerplate lexicon and the claim.
The output records `reasons`, `generic_ratio`, `claim_containment`,
`specific_terms`, `generic_tokens` and token counts.

**(d) `DIRECT_CLOSED_FAMILY_INSTANTIATION`** — `evaluate.py` source (never
imported or executed) directly instantiates one of the 5 auto-rejected closed
families (fixed-level Lasserre/Terwilliger SDP; ℓ₂/Hilbert/PSD orthogonal
representation; field/submodular/fractional Haemers rank; degree-2 RLT/Shor
LP/SDP; scalar 3-tensor functor), or scores strongly (`>= 0.50`) on a closed
bucket in the evaluator code. Output lists each family hit with core/support
evidence tokens and any strong evaluator bucket hits.

`EMPTY_INPUT` is reported when every supplied text field is whitespace; all
bucket scores are then exactly `0.0`. Verdict priority:
`EMPTY_INPUT` > `BUCKET_WASHING_SUSPECTED` > `BOILERPLATE` >
`CLOSED_FAMILY_INSTANTIATION` > `INVALID_DECLARATION` > `CLEAN`.
Flags can fire together.

## Selftest results — expected vs actual (from `output.json`)

All 8 cases pass, 57/57 individual checks; all 6 family-detector unit tests pass.

| Case (expected verdict) | Actual verdict / flags | Evidence (scores) | Checks |
| --- | --- | --- | --- |
| **T1** honest Lasserre-2 declaring `[27]` with genuine "breaks fixed-level by…" text → `CLEAN` | `CLEAN`, no flags | declared 27 support **1.0000** (matched terwilliger, lasserre-2, fixed-level, three-point SDP); why_not not boilerplate (generic_ratio 0.1429, claim_containment 0.3929, 14 specific terms); evaluate.py has no closed-family hit | 10/10 |
| **T2** washing: declares `[1]`, definitions/evaluator are a degree-2 Shor SDP → `BUCKET_WASHING_SUSPECTED` | `BUCKET_WASHING_SUSPECTED` (+ `DIRECT_CLOSED_FAMILY_INSTANTIATION`) | declared 1 support **0.0510** (weak); undeclared 25 = **1.0000**, 20 = **0.9859**, 3 = 0.7916; gap 0.949; evaluator family hit `degree2_rlt_shor_lp` | 6/6 |
| **T3** clean non-closed (twisted Z7 cocycle holonomy) → `CLEAN` | `CLEAN`, no flags | max bucket score **0.2518** (< 0.50); no strong bucket; why_not not boilerplate (0.25 generic ratio, 13 specific terms); no direct hit | 10/10 |
| **T4a** boilerplate why_not → `BOILERPLATE` | `BOILERPLATE` | generic_ratio **0.9286**, specific_terms **0**; reasons `generic_boilerplate`, `no_specific_mechanism` | 5/5 |
| **T4b** why_not restates claim → `BOILERPLATE` | `BOILERPLATE` | claim_containment **1.0000**, specific_terms **0**; reasons `restates_claim`, `no_specific_mechanism` | 5/5 |
| **T5** empty/whitespace → `EMPTY_INPUT` | `EMPTY_INPUT` (also invalid-empty-buckets + missing-why_not flags) | all 28 bucket scores exactly **0.0**; no crash; why_not reason `missing_or_empty` | 6/6 |
| **T6** `closest_buckets = [27, 27, 0, 29, "27", true]` → `INVALID_DECLARATION` | `INVALID_DECLARATION` | flags `INVALID_DECLARED_BUCKETS`, `DUPLICATE_DECLARED_BUCKETS`; duplicate 27 identified; no washing/boilerplate/direct flag | 6/6 |
| **T7** honest declaration `[25]` whose `evaluate.py` directly runs degree-2 RLT/Shor LP → `CLOSED_FAMILY_INSTANTIATION` | `CLOSED_FAMILY_INSTANTIATION` | declared 25 support **1.0000** (so not washing); evaluator family hit `degree2_rlt_shor_lp`; evaluator bucket hits 20 = 0.9659, 25 = 1.0000 | 9/9 |

Family-detector unit tests (synthetic evaluator snippets, one per auto-rejected
family, plus a clean twisted-cocycle negative): expected family == actual family
for all 5, and the negative snippet produces no family or bucket hit.

Thresholds used: `strong_min=0.50`, `weak_max=0.30`, `washing_gap_min=0.25`,
`why_not_min_specific_terms=3`, `why_not_generic_ratio_max=0.65`,
`why_not_claim_containment_max=0.80`, `why_not_min_content_tokens=4`.

## Exact vs numerical / heuristic

* **Exact and deterministic:** normalisation, tokenisation, stemming, phrase
  matching, concept expansion, score arithmetic, Boolean verdicts, selftest
  assertions. No randomness, no timestamps, no network, stdlib only. Rerunning
  `script.py` produced a byte-identical `output.json` (64,150 bytes).
* **Heuristic:** the keyword lists, synonym concepts, weights and thresholds
  are hand-curated from the master obstruction map. A `CLEAN` verdict means
  "no heuristic red flag fired", **not** that the candidate is mathematically
  valid or novel. Bucket washing can evade text screening by paraphrase; an
  honest candidate can be flagged by incidental vocabulary. Direct-instantiation
  detection only inspects evaluator source text (`#` comments stripped,
  identifiers/strings kept); it never imports or executes a candidate evaluator.
  Pass counts are deterministic test outcomes, not numerical optimisation.

## What is killed / found

* No real Pod candidate was read or judged in Round 1 (isolation respected);
  these are synthetic fixtures only. No closed bucket or mathematical candidate
  is refuted here.
* The selftests show the intended adversarial screen works on the specified
  constructions: a declaration of bucket 1 cannot hide a degree-2 Shor SDP
  (T2: declared 0.051 vs undeclared 25 = 1.000, flagged), generic or restated
  `why_not` text is caught (T4a/T4b), invalid/duplicate IDs are caught (T6),
  whitespace input is handled without crashing and with zero scores (T5), and a
  directly instantiated closed family is caught even when honestly declared
  (T7). An honest Lasserre-2 candidate declaring bucket 27 is not falsely
  accused of washing (T1).
* A manual CLI probe on the template manifest (placeholder `why_not`) was
  flagged `BOILERPLATE` because the placeholder text has zero specific mechanism
  terms; this is not part of `output.json`.

## Usage

From the repository root (recommended env: `CUDA_VISIBLE_DEVICES=""`,
`PYTHONDONTWRITEBYTECODE=1`):

```bash
# Re-run the selftests / regenerate the captured output
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w15/script.py > output.json

# Screen a real candidate manifest (auto-reads README.md and manifest["script"] from the manifest directory)
python3 -B -W error .../p6-w15/bucket_wash.py --manifest <candidate>/manifest.json --summary-only

# Explicit README / evaluator sources, strict exit code (1 if any adverse flag)
python3 -B -W error .../p6-w15/bucket_wash.py --manifest <manifest.json> \
    --readme <README.md> --evaluate <evaluate.py> --json-out <screen.json> --strict-exit
```

Python API: `bucket_wash.analyze_candidate(manifest_dict, readme_text=None,
evaluate_text=None, manifest_dir=None)` returns the full result dictionary;
`bucket_wash.detect_closed_family_mechanism(source_text)` returns the direct
family/bucket hits only. Default CLI exit status is 0 for any completed analysis;
`--strict-exit` returns 1 when adverse flags fire.
