# p6-w03 — Metadata-bypass and manifest-integrity adversarial probe of the shared verifier

**Worker:** `p6-w03` (Pod 6, adversarial red-team)
**Verdict:** the shared gate enforces its *documented numeric inequalities* and rejects
whitespace-only / wrong-JSON-type metadata, **but its metadata/novelty requirements are
presence-and-length checks only, provenance is self-asserted, script paths can escape the
candidate directory, and the gate cannot distinguish a computation from hardcoded
constants.** 127 deterministic black-box probes: 46 gate passes, 81 rejections,
35 WEAKNESS probes (all 35 passed the gate), 92 EXPECTED probes (81 rejected, 11 accepted
by contract). Every probe matched its predicted outcome (`all_matches_expectation: true`).

This is a software/process audit, not a mathematical claim and not a candidate proposal.
Status: `computer-assisted (exact arithmetic)` (deterministic boolean/JSON checks only).
No fixed gate code was modified; all recommended fixes below are **not applied**.

## Artifacts (this directory)

| File | Contents |
|---|---|
| `script.py` | Self-contained probe harness. Builds synthetic candidate dirs in a `tempfile.TemporaryDirectory()`, invokes the shared verifier as a black-box subprocess, prints one deterministic JSON report. No import from `checks/`. |
| `output.json` | Exact captured stdout of `python3 -B -W error script.py` (deterministic: a second run was byte-identical). Contains, for every probe: `gate_passed`, `failed_checks` (in verifier order), `verifier_exit_code`, `classification` (EXPECTED / WEAKNESS), severity, and selected deterministic evidence. |
| `submission.json` | Evidence-contract manifest (`is_candidate: false`, `gate_passed: false`). |
| `README.md` | This file: findings, weakness list, recommended (unapplied) fixes. |

Reproduce from the repository root:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w03/script.py > /tmp/p6w03.json
```

The verifier tested is the frozen baseline
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py`,
SHA-256 `d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539`,
`gate_version = 2026-12-20-v1` (Python 3.15.0). Reproduction uses
`python3 -B -W error <verifier> --manifest <tmp manifest> --json-out <tmp gate_result.json>`
with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`; all probes run in a fresh
temporary directory that is removed on exit. `scratch/` untouched, no `__pycache__`.

## Direct answers to the assignment's cross-check questions

1. **Are `source.pod` / `source.agent` ever cross-checked against anything? No.**
   Static: the only `"source"` literal in the verifier (1 occurrence) is in
   `_metadata_checks` (lines 135–146), which requires only non-empty strings for
   `source.pod` and `source.agent`. `checks/collect_artifacts.py` never mentions the
   manifest `source` field (`collector_mentions_manifest_source_field: false`) and it
   derives pod only from the filesystem path. Black-box: `provenance_bogus_pod_and_agent_with_forged_fields`
   (`source = {pod: "pod1_totally_fake_pod", agent: "no-such-agent-xyz", verified: true, signature: "forged"}`)
   passes; `provenance_single_char_pod_and_agent` (`"x"`, `"y"`) passes;
   `provenance_source_pod_contradicts_candidate_directory` (manifest physically under
   `runs/round1/pod2_vrana/fake_candidate` but `source.pod = "pod5_lean"`,
   `source.agent = "totally-not-registered"`) passes with `failed_checks: []`.
   The verifier has no pod registry, no path-vs-source comparison, and no signature.

2. **Is `closest_buckets` ever checked against the definitions? No.**
   Static: `closest_buckets` (2 token occurrences) is validated only at lines 151–163 as
   a non-empty list of ints in 1..28; `definitions` (1 occurrence) is only checked for
   `str` with `len(strip) >= 20`. The verifier never loads `checks/exclusion_buckets.json`,
   never reads the master obstruction map, and never compares `closest_buckets` with
   `definitions`, `why_not_any_closed_bucket`, or `species`.
   Black-box: `closest_duplicates` (`[3,3,3]`), `closest_all_28` (`1..28`),
   `closest_unrelated_to_definitions` (definitions explicitly describe a Hilbert-space
   Lovász-θ PSD representation = Bucket 3, while `closest_buckets = [19]`), and
   `closest_self_declares_closed_bucket_27` (definitions openly say the candidate is the
   closed Bucket 27 fixed-level Lasserre/Terwilliger SDP, `closest_buckets = [27]`) all
   pass with `failed_checks: []`.

3. **Are README / prose checked at all? No.**
   Static: `verifier_mentions_readme: false`. Black-box: `readme_absent` (no README.md)
   passes; `readme_contradicts_manifest` (README.md contains
   `"THIS CANDIDATE IS REFUTED AND FALSE"`) passes.

## WEAKNESSES (all observed, reproducible via `output.json` probe ids)

Each probe below had `"gate_passed": true`, `"failed_checks": []`, verifier exit code 0.
Severities are this worker's triage. Fixes are recommended, **not applied**.

### W1 — Minimum-length metadata checks accept meaningless repeated characters (high)
Probes: `meaningless_claim_21_repeated` (`claim = "a"*21`), `meaningless_definitions_21_repeated`
(`definitions = "b"*21`), `meaningless_why_not_41_repeated` (`why_not_any_closed_bucket = "c"*41`),
`species1_meaningless_metadata` (all of the above plus `metric_name = "xxxxx"`).
The only checks are `len(str.strip()) >= 20` (claim, definitions), `>= 40` (why_not),
`>= 5` (metric_name). No substantive content, token specificity, or link to the
definitions/buckets is enforced; boundary probes `boundary_claim_19_rejected`,
`boundary_definitions_19_rejected`, `boundary_why_not_39_rejected` confirm the pure
length threshold.
**Recommended fix:** stop treating length as novelty validation. Require structured
fields: `why_not_any_closed_bucket` must name at least one bucket id from
`closest_buckets` and a concrete broken assumption; require a minimum number of distinct
word tokens and reject low-diversity strings; require `definitions` to define the proposed
object with a formula/algorithm reference. Any semantic judgment (is this text
substantive? is it a duplicate of Bucket N?) must be an explicit Pod 6 / human triage
step recorded outside the numeric gate; the gate should mark metadata as
"presence-only, unverified".

### W2 — Invisible Unicode zero-width content satisfies every string check (high)
Probe: `invisible_zero_width_strings_all_fields`. A manifest with `candidate_id = "\u200b"`,
`claim = "\u200b"*20`, `definitions = "\u200b"*20`, `why_not_any_closed_bucket = "\u200b"*40`,
`prior_art_queries = ["\u200b"]` (all invisible; no visible character) passes all metadata
checks, because Python `str.strip()` does not remove U+200B ZERO WIDTH SPACE.
**Recommended fix:** Unicode-normalize (NFKC), reject Unicode categories `Cf`/`Cc`/`Co`/`Cn`
and other invisible characters, and require at least one visible alphanumeric character
(e.g. `re.search(r"[A-Za-z0-9]", s)`) plus the substantive structural checks in W1.

### W3 — All metadata requirements can be bypassed simultaneously (high)
Probe: `meaningless_metadata_combined` — `candidate_id "x"`, `claim "a"*21`,
`definitions "b"*21`, `closest_buckets [3,3]`, `why_not "c"*41`,
`prior_art_queries ["TODO","TODO"]`; valid numeric output; gate passes.
This is the conjunction of W1/W4/W5 and shows there is no cross-field consistency
requirement at all.
**Recommended fix:** require cross-field attestation: a structured
`closed_bucket_check` object that cites the bucket names from `exclusion_buckets.json`,
maps each claimed break to a concrete assumption, and is checked for internal consistency;
fail or flag on placeholder/repeated/invisible text; escalate to Pod 6 triage.

### W4 — Placeholder and duplicate prior-art queries accepted (medium)
Probe: `prior_art_placeholder_strings` (`["TODO","FIXME"]` passes). `prior_art_queries` only
needs non-empty strings; placeholder words, duplicates, and one-character queries are
valid, and no query is ever executed or checked against `scripts/archive_search.py`.
**Recommended fix:** validate query format (minimum tokens/length, deny-list of placeholders),
deduplicate, require at least two queries covering the candidate phrasing and underlying
mathematical primitive (per COMMON_BRIEF), and have Pod 6 record actual archive-search
hits/results in a separate provenance file rather than trusting the manifest.

### W5 — `closest_buckets` is never validated for specificity, uniqueness, or semantics (high)
Probes: `closest_duplicates` (`[3,3,3]`), `closest_all_28` (`1..28`),
`closest_unrelated_to_definitions` (`[19]` with definitions describing Bucket 3's
Hilbert-space PSD Lovász relaxation), `closest_self_declares_closed_bucket_27`
(`[27]` with definitions openly describing the closed fixed-level Lasserre/Terwilliger
SDP and a placeholder `why_not`). The gate never loads `exclusion_buckets.json` and has no
semantic cross-check, so duplicate-risk screening depends entirely on the candidate's
honesty.
**Recommended fix:** enforce unique bucket ids; cap the list length (e.g. ≤3) so "all 28"
cannot be claimed; load the machine-readable bucket names and require each cited id be
named consistently in `why_not_any_closed_bucket`; reject/flag any candidate whose
`closest_buckets` intersects closed families (`auto_rejected_families` / Buckets 1–28)
unless a specific break is substantiated. Full semantic duplicate screening remains a
Pod 6 adversarial audit (this gate cannot decide it), but the gate should surface the
bucket names and refuse vacuous attestations.

### W6 — Provenance (`source.pod`, `source.agent`) is self-asserted and never cross-checked (high)
Probes: `provenance_bogus_pod_and_agent_with_forged_fields`,
`provenance_single_char_pod_and_agent`, `provenance_source_pod_contradicts_candidate_directory`.
Any non-empty strings pass, extra forged fields (`verified`, `signature`) are ignored, and
a candidate physically under `pod2_vrana` may declare `source.pod = "pod5_lean"` with a
non-existent agent. `collect_artifacts.py` also ignores manifest `source` and labels pod
from path only, so the two records can silently disagree.
**Recommended fix:** have the verifier derive pod/agent from the manifest's path under
`runs/round1/` and require `source.pod` and `source.agent` to match the directory
component; validate against an explicit registered pod/agent list; reject unknown extra
`source` fields; have `collect_artifacts.py` emit an issue when path pod ≠ `source.pod`.

### W7 — Evaluator script path can escape the candidate directory (high)
Probes: `script_traversal_parent` (`script = "../outside.py"` — executed, marker file
written), `script_absolute_path` (absolute path outside candidate dir — executed),
`script_symlink_escape` (`cand/evaluate.py` symlink to an external file — `is_file()`
follows it, `resolve()` leaves the candidate dir, external file executed),
`script_sibling_directory` (`../other/evaluate.py` — executed).
The verifier computes `script = (manifest_path.parent / script_raw).resolve()` and checks
only `script.is_file()`; there is no containment check (`is_relative_to`/`commonpath`/
`realpath` absent from the source). A manifest-only exchange could therefore run arbitrary
Python from another directory.
**Recommended fix:** require `script_raw` to be a relative path without `..` components
and with `.py` suffix; compute `cand_dir = manifest_path.parent.resolve()` and
`script = (cand_dir / script_raw).resolve()` and require `script.is_relative_to(cand_dir)`;
reject symlinks (or require the resolved target to stay inside `cand_dir`); require a
regular file.

### W8 — `.py` evaluator suffix is not enforced (low)
Probe: `script_extension_txt` — `script = "evaluate.txt"` containing Python code is
executed via `sys.executable` and passes, despite the contract describing a runnable
`.py` evaluator.
**Recommended fix:** require `Path(script_raw).suffix == ".py"` (and enforce W7
containment); document any intentionally accepted suffix.

### W9 — Numeric gate accepts hardcoded literal tables/constants; computation is not verified (high; inherent to self-report)
Probes: `species2_hardcoded_literals_no_computation` (manifest states evaluator only
prints hardcoded literals and performs no computation; all Species-2 inequalities pass),
`s1_constant_ones` (Species-1 `d4=d5=d6=d7=1.0` hardcoded passes all required beats).
The gate validates only the nine/4 numbers and runtime; it never checks that they come
from the claimed definitions, that a certificate exists, or that the code reproduces any
independent anchor. A passing gate is explicitly "candidate for adversarial verification,
not proof", but nothing in the result records this limitation beyond the prose.
**Recommended fix:** keep the gate as a numeric screen, but (a) label every
`gate_result.json` with a machine-readable `"provisional": true` /
`"evidence_level": "self-reported-numbers"` flag; (b) record SHA-256 of the evaluator and
stdout; (c) require candidates to ship an executable certificate/definition and have
Pod 6 rerun an independent reimplementation; (d) for Species 1 require known boundary
anchors (e.g. d=1/2/3 values or monotonic consistency) and for Species 2 require the
evaluator to compute from graph definitions rather than literals (e.g. forbid constant-only
output by checking the code or recomputing at least one nontrivial graph from adjacency).
The gate alone cannot establish mathematical content; Pod 6 must audit derivations.

### W10 — Species-2 submultiplicativity admits negative/zero nonsense values (high)
Probe: `species2_negative_nonsense_submultiplicative_values` — `C5_sq = -1e9`,
`C7_sq = 0.0`, `C7_x_Cbar7 = -5.0` pass because only `lhs <= rhs` is checked, with no
nonnegativity, lower-bound, or sanity constraint on the submultiplicative left-hand sides.
**Recommended fix:** require all reported values to be nonnegative; add validity lower
bounds φ(G) ≥ α(G) for the product graph keys whose independence numbers are known:
`C5_sq >= 5` (α(C₅⊠C₅) = 5), `C7_sq >= 10` (α(C₇⊠C₇) = 10, recorded in Bucket 19),
`C7_x_Cbar7 >= 7` (the diagonal `{(i,i)}` is independent). Document/derive any other
lower bounds from the claimed definition, and have Pod 6 verify them; at minimum require
positivity and reject negative/zero submultiplicative left-hand sides.

### W11 — Species-1 d=4 checked for finiteness only; advisory mislabeled (medium)
Probe: `s1_d4_negative_huge` (`d4 = -1e9`, `d5=d6=d7=0.1`) passes with `failed_checks: []`.
The gate records an `advisory.d4_above_local_decay` check with `"passed": true` even
though `observed.margin = -1e9` is far below `baseline_(3/7)^4 = 0.0337359...` — the check
id claims "above local decay" while marking a false comparison as passed. COMMON_BRIEF
only says a d=4 value is required, but a negative "margin" is a degenerate d=4 value and
the advisory record is misleading.
**Recommended fix:** require `d4 > 0` and preferably `d4 > (3/7)^4` (or explicitly
document that d4 is unconstrained); if the advisory check is kept, set its `passed` field
to the actual comparison (`margin > baseline`) and never emit `passed: true` for an
observed failure, or rename it to an informational record without a `passed` boolean.

### W12 — Explicit `candidate_id: null` in output accepted as "absent" (low)
Probe: `out_cid_null` — `out.get("candidate_id")` returns `None` both when the key is absent
and when it is present with JSON `null`, so a wrong-typed explicit null passes
`output.candidate_id` ("absent or equal to manifest.candidate_id").
**Recommended fix:** distinguish key absence from present-null: accept only
`"candidate_id" not in out` or `out["candidate_id"] == manifest["candidate_id"]` (string
equality); reject present non-string/None values.

### W13 — Unknown/extra fields silently accepted in output, values and manifest (low)
Probes: `out_extra_top_level_fields` (extra `extra_unverified_bound=3.1`, `proof`,
`notes`), `out_extra_values_keys` (`extra_unverified_graph`, `bad_extra`),
`manifest_extra_top_level_fields` (manifest sets `gate_passed: true`, `passed: true`,
`verified: true`, `human_review: "approved"`). Extra keys are ignored and the manifest's
self-declared pass flags are never checked for consistency; raw output can carry
unverified claims alongside gate-approved numbers.
**Recommended fix:** strict allowlist schema for manifest, output top-level and `values`
keys; reject unknown keys or at minimum warn and record them in `gate_result.json`;
explicitly reject manifests containing self-declared `gate_passed`/`verified` fields.

### W14 — README and all prose are never checked by the gate (medium)
Probes: `readme_absent` (no README.md, passes), `readme_contradicts_manifest`
(README.md says "THIS CANDIDATE IS REFUTED AND FALSE", passes). COMMON_BRIEF/evidence
contract require a README stating what is proved vs numerical vs killed, and the
collector requires `submission.json`, but the verifier reads neither README nor any
prose outside the manifest.
**Recommended fix:** add a separate artifact-contract check (in `collect_artifacts.py` or
gate `--strict`) requiring `README.md`, non-empty substantive content, and presence of
the status vocabulary; include SHA-256 hashes of all candidate files in
`gate_result.json`; keep human review for whether prose matches claims, and state in the
gate output that prose is not validated.

### W15 — Captured `output.json` neither required nor compared with the rerun (medium)
Probes: `captured_output_json_absent` (candidate dir has no output.json, passes);
`captured_output_json_stale_mismatch` (saved `output.json` reports `C7 = 9.0` while the
evaluator rerun prints `C7 = 3.29`; gate passes and never compares the saved file).
**Recommended fix:** require the candidate directory's captured `output.json` to exist
and to equal the parsed fresh evaluator stdout (or store the fresh stdout hash in
`gate_result.json` and fail on mismatch); have the collector flag missing/mismatched
captured outputs.

### W16 — Unexpected extra files ignored; no directory allowlist (low)
Probe: `extra_unexpected_files_ignored` — extra `notes.txt`, `result_backup.json`,
`__pycache__/junk.pyc` present; gate passes and ignores them. (Note: an evaluator that
imports local modules would create `__pycache__`; the verifier forces
`PYTHONDONTWRITEBYTECODE=1`, so that part is mitigated for its own subprocess.)
**Recommended fix:** allowlist candidate-directory contents (`manifest.json`,
`evaluate.py`, `output.json`, `README.md`, `gate_result.json`, optional declared support
files with hashes) and record hashes of all files; flag unexpected files for human review.

### W17 — Duplicate JSON keys silently last-wins (low)
Probe: `manifest_duplicate_keys_last_wins` — raw manifest has
`"candidate_id": "   "` followed by `"candidate_id": "P6W03-DUP-LAST"`; `json.loads`
silently keeps the last value, so the invalid first value is invisible and the gate passes
(evidence: 2 keys in raw JSON, parsed winner `P6W03-DUP-LAST`). Different tools could
read different values.
**Recommended fix:** parse manifest with `json.loads(..., object_pairs_hook=...)` that
rejects duplicate keys; reject any duplicate-key manifest or record it as an error.

### W18 — Species normaliser coerces non-string values and accepts aliases wider than documented (low)
Probes: `species_alias_manifest_numeric_int_2` (`"species": 2` passes as species2) and
`species_alias_manifest_numeric_int_1` (`"species": 1` passes as species1); the verifier
also accepts `"multiplicative"`, `"Species-2"`, `"Multiplicative Functional"`,
`"higher"`, etc. (classified EXPECTED alias normalization: `species_alias_manifest_multiplicative`,
`species_alias_manifest_hyphen_case`, `species_alias_output_phrase`,
`s1_direction_alias_higher`, `s1_key_aliases`). `_normalise_species` applies `str(raw)`
before matching, so JSON numbers are accepted despite the template requiring strings.
**Recommended fix:** require `species` in manifest and output to be JSON strings from the
canonical set `{"species1", "species2"}` (or a documented explicit alias allowlist,
rejecting non-strings); canonicalize and record the parsed species. Optionally require
canonical `d4..d7` keys, `higher_is_better`, and manifest `metric_name`/`direction`
rather than silent fallbacks.

## What the gate does enforce correctly (EXPECTED, observed)

- **Whitespace-only fields rejected**: `ws_candidate_id`, `ws_claim`, `ws_definitions`,
  `ws_source_pod`, `ws_source_agent`, `ws_why_not_closed`, `ws_prior_art_query` all fail
  their `metadata.*` check with exit code 2 (e.g. `["metadata.claim"]`,
  `["metadata.source"]`, `["metadata.prior_art_queries"]`).
- **Wrong JSON types / missing fields rejected**: all probes in categories
  `novelty_structure`, `manifest_wrong_types`, `species_aliases` (except the accepted
  aliases), `output_species2`, `runtime_stdout`, `species1_gates` (except the accepted
  alias/fallback cases) fail the expected checks: e.g. `closest_buckets` out of range /
  empty / string / dict / float element / bool element / missing → `metadata.closest_buckets`;
  novelty absent / list / string / null → `metadata.novelty`; `claim` non-string →
  `metadata.claim`; `definitions` object → `metadata.definitions`; `source` string/list or
  pod/agent int/missing → `metadata.source`; `script` int/empty/whitespace/missing/absent
  file/directory → `metadata.script`; unknown species → `metadata.species`.
  `manifest_top_level_array` and `manifest_invalid_json` fail with an error object and
  exit code 2 (no `failed_checks` list); `manifest_not_found` exits 3, emits the error on
  stdout, and writes no `gate_result.json` (recorded in `output.json`).
- **Strict stdout contract**: JSON array, two JSON objects, non-JSON log prefix, empty
  stdout, and nonzero exit after valid JSON all fail (`output.json`, and
  `runtime.exited_zero` for the nonzero-exit probe).
- **Numeric checks**: `C7 = NaN`/`Infinity`/`True`/`"3.29"` → `output.values_finite`;
  missing required Species-2 key → `output.values_present` + `output.values_finite`;
  `values` as list → `output.values`; Species-1 missing d4 or d4=NaN →
  `output.values_finite_d4_d5_d6_d7`; `d5 == (3/7)^5` →
  `species1.beats_local_decay.d5` (strict); wrong `metric_name` / `direction` →
  `output.metric_name` / `output.direction`; mismatched output `candidate_id` →
  `output.candidate_id`; Species-1 manifest/out species mismatch →
  `output.species` + Species-1 dimension checks.
- **Accepted by contract (11 EXPECTED passes)**: `control_species2_pass`,
  `control_species1_pass`, species aliases (`multiplicative`, `Species-2`,
  `Multiplicative Functional`), `out_cid_absent`, `out_cid_equal`, `s1_key_aliases`,
  `s1_metric_name_from_manifest`, `s1_direction_alias_higher`,
  `script_subdirectory_inside_candidate`. Note these show the gate's documented
  "absent or equal" candidate_id rule, fallback of Species-1 `metric_name`/`direction`
  from the manifest, and flexible Species-1 dimension key names — design choices worth
  documenting/tightening (see W18) rather than bypasses of the numeric inequalities.

## Static evidence (from `output.json.static_analysis`)

```json
{
  "verifier_mentions_exclusion_buckets_json": false,
  "verifier_mentions_obstruction_map": false,
  "verifier_mentions_readme": false,
  "verifier_has_path_containment_check": false,
  "verifier_uses_realpath": false,
  "verifier_mentions_symlink": false,
  "verifier_occurrences_of_source_key_literal": 1,
  "verifier_occurrences_of_closest_buckets_token": 2,
  "verifier_occurrences_of_definitions_key_literal": 1,
  "verifier_occurrences_of_why_not_key_token": 1,
  "collector_mentions_manifest_source_field": false,
  "collector_mentions_novelty_field": false,
  "collector_mentions_closest_buckets": false
}
```

## Scope / limitations

- All 127 probes are synthetic and locally deterministic; no network, no GPU, no
  candidate evaluators imported, no other pods' outputs read.
- The audit covers the frozen verifier at the SHA-256 above. Any edit to
  `checks/verify_candidate.py` changes the hash and requires rerunning `script.py`.
- The 35 WEAKNESS probes are classified as material unenforced requirements or
  bypasses; 92 EXPECTED probes include 81 documented rejections and 11 documented
  acceptances. No mathematical claim about Θ(C₇) is made or implied.
