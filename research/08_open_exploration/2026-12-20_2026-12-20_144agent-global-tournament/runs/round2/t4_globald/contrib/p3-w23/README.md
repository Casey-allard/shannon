# p3-w23 — T-4 gate engineer + T-4 validator (Round 2, `t4_globald`)

**Status:** `computer-assisted (exact arithmetic)` for the artifact validator and exact-rational gate recomputation; the packaged candidate is a **finite-level numerical diagnostic only**. No all-d theorem is proved and **no $\Theta(C_7)$ bound is claimed**; a gate pass is provisional, never a survivor.

All writes are inside `runs/round2/t4_globald/contrib/p3-w23/`. Round-1 artifacts are untouched.

## Deliverables

| Path | Role |
|---|---|
| `validate_t4.py` | T-4 validator: read-only audit of the seven official agents' dirs and all candidate dirs beneath `contrib/`; prints one JSON object, optional `--json-out`; never executes evaluators; no `__pycache__`. |
| `validation.json` | Exact output of `validate_t4.py` (latest run). |
| `output.json` | Exact captured stdout of `validate_t4.py` (same content as `validation.json`). |
| `submission.json` | This worker's evidence-contract record. |
| `README.md` | This note. |
| `candidates/T4-BOHR-LINF-1118/` | Packaged Species-1 candidate: `manifest.json`, standalone `evaluate.py`, captured `output.json`, `gate_result.json`, `README.md`, pinned `data/` copies. |

## Part A — candidate `T4-BOHR-LINF-1118` (corrected d=6 M=1118 benchmark)

Metric `t4_bohr_linf_bias_corrected_1118`, higher-is-better: for an independent set $I\subset\mathbb{Z}_7^d$ of size $M$ with indicator $x$ on all $7^d$ vertices, $B_d(I)=\max_{\chi\ne 0}|\hat x(\chi)|/M$; the reported margin is the minimum of $B_d(I)$ over the corrected stored records per dimension.

| d | codes | value | baseline $(3/7)^d$ (d=5..7) |
|---|---|---|---|
| 4 | M=108 | 0.6846130347527161 | (advisory only) |
| 5 | M=367 | 0.6740633834483571 | 0.014458261438686261 (exact 243/16807) |
| 6 | two distinct zero-conflict **M=1118** sets (`d6_stage25_1118.txt` bias 0.6438110947933214; `d6_stage25_1118_cycle2.txt` bias 0.651090270590329) | **0.6438110947933214** | 0.006196397759436969 (exact 729/117649) |
| 7 | M=3670 chiral (0.740581320741451), M=3686 (0.6924822313683227) | 0.6924822313683227 | 0.002655599039758701 (exact 2187/823543) |

Excesses d5/d6/d7: +0.6596051220096709, +0.6376146970338845, +0.689826632328564; ratios ~46.6x, ~103.9x, ~260.8x. The two M=1118 sets were independently verified zero-conflict by rounded FFT autocorrelation over all $3^d$ shifts and by an exact integer neighbour-membership check; their intersection is 718 and union 1518 (matches SYNC_01 E3). All six record files are pinned by sha256 and copied into `candidates/T4-BOHR-LINF-1118/data/`.

**Gate:** `gate_result.json` was produced by the on-disk frozen `checks/verify_candidate.py` with `--json-out`. At run time the verifier reported `gate_version = "2026-12-20-v7"` (checks/README updated to v7 at 19:17; the species-1 gate inequalities are identical to v6: exact rational `(3/7)^d*(1+1e-9)` headroom, d=5,6,7 required). Result: **`passed: true`, 21/21 checks passed, `failed_checks: []`, evaluator exit 0, runtime ~6.1 s**. A gate pass is provisional and is **not** an all-d theorem: this is a fixed-record finite-level Fourier diagnostic, not a survivor.

**All-d theorem status (precise failure):** absent. No global-in-d argument is attached; the metric is defined only on the six stored record codes, and the Round-2 brief's requirement of a genuine all-d theorem is not met. The result is therefore labelled `numerical` for the candidate / gate-only and **killed as a candidate mechanism**, retained only as a corrected-benchmark diagnostic (`closest_buckets [18, 22]`; it is not a closed-bucket engine and re-proposes no Bucket 1-28 family).

Prior-art queries actually executed: repository grep of the campaign and Round-1 Pod-3 artifacts for `bohr_linf_bias_margin` / `P3-BOHR-LINF` / `max_{chi != 0} |xhat(chi)| / M`, and for `d6_stage25_1118` / `d6_chiral_1118_champion` / `M=1118` (hits: SYNC_01.md §1/§3, APPEND_01 E3, P3-BOHR-LINF candidate, pod4 witness data). `scripts/archive_search.py` was attempted but fails on this macOS checkout because it hardcodes a `/home/callard/shannon/.agents` state path; repo grep was used instead.

## Part B — `validate_t4.py` (validator)

Run from `contrib/p3-w23/`:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error validate_t4.py --json-out validation.json > output.json
```

(Classic `> output.json` is safe: a zero-byte own `output.json` during shell redirection is reported as warning `validator_self_output_pending`, not an error; the complete report replaces it at run end.)

What it inspects:

- **Official T-4 agents (7 expected):** `contrib/p3-w01,p3-w02,p3-w03,p3-w12,p3-w18,p3-w20,p3-w23`. Required per dir: `submission.json`, at least one direct `.py` script, `output.json`, non-empty `README.md`. Submission checks: agent matches dir name, pod `pod3_globald`, workstream `t4_globald`, non-empty claim, valid status vocabulary, non-empty `scripts`/`outputs`/`files` lists, `closed_bucket_check.closest_buckets` non-empty ints 1..28 and `why_not_closed` >= 40 stripped chars. Missing template-advisory fields (`is_candidate`, `gate_passed`, `falsifier`, `subteam`, `workstream`) are warnings only; unexpected `contrib/` entries are informational; any extra `p3-wXX` dirs are validated too but counted separately.
- **Candidate dirs:** discovered robustly as directories containing `manifest.json` or leaf dirs of `candidates/`/`candidates_lead/`/`candidate/` beneath any worker dir. Required: `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`. Manifest metadata mirrors frozen `verify_candidate.py`: `candidate_id`; species1; claim>=20; definitions>=20; metric_name>=5; direction `higher_is_better` (verifier aliases warned); `script` relative, contained in the manifest directory and existing; `source.pod`/`agent` non-empty; `novelty.closest_buckets` non-empty ints 1..28; `why_not_any_closed_bucket`>=40; `prior_art_queries` non-empty.
- **Output:** object with `species1`, `metric_name`>=5, `direction`, finite non-boolean margins at d4..d7 found with the verifier's key aliases (alias-only keys warned). `expected_pass` is recomputed with **exact rational arithmetic**: `Fraction(str(float(value))) > Fraction(3,7)^d * (1 + Fraction(STRICT_MARGIN))` for d=5,6,7, with `STRICT_MARGIN` parsed from the frozen gate file (1e-9), plus finite d4.
- **Gate result:** `gate_version` reported and compared with `GATE_VERSION` read live from `checks/verify_candidate.py` (currently `2026-12-20-v7`; `2026-12-20-v6` is treated as a known species-1-compatible version with a `version_not_current` warning; unknown versions are errors); strict boolean `passed`; `failed_checks` reported; stored `species1.beats_local_decay.d5..d7` flags compared with the exact recomputation; `failed_checks` compared with failed ids in `checks`; `raw_output.values` compared with captured `output.json`; `passed` vs `expected_pass` compared (error unless `passed=False` with only non-inequality failures → warning `gate_mismatch_explained`).
- **Report shape:** top-level `validator`, `generated_at_utc`, `official_agent_count_expected`, `expected_official_agents`, `workers_complete`, `gate_expected_version`, `summary`, `workers`, `candidates`, `candidate_details`, `issues`, `warnings`, `missing_items`. Each entry under `candidates` reports `path`, `candidate_id`, `species`, `metric_name`, `gate_version`, `passed`, `gate_passed`, `failed_checks`, `expected_pass`, `expected_failed_checks`, `gate_expected_match`, exact `values`, `schema_clean`, error/warning codes.

### Snapshot (`generated_at_utc = 2026-12-21T00:27:51Z`, 19:27 EST)

- **Gate detected from `checks/verify_candidate.py`:** `gate_version = 2026-12-20-v7`, `STRICT_MARGIN = 1e-9` (on-disk frozen verifier was upgraded to v7 at 19:17; its species-1 checks are identical to v6 — the v7 additions are species-2 monotonicity checks). Any older v6 `gate_result.json` is reported as warning `version_not_current`; unknown versions are errors.
- **Official T-4 agents (7 expected):** 7 present, **5 complete** (`p3-w01`, `p3-w02`, `p3-w03`, `p3-w12`, `p3-w23`), 2 incomplete (`p3-w18`, `p3-w20` — both missing `submission.json` and `README.md` at snapshot time; `p3-w18`'s candidate `T4-ENTROPY-FOURIER` was already complete).
- **Real errors:** 4, all those missing official-worker files (`missing_items = 4`). **Warnings:** 2 — `p3-w02` `submission.subteam` absent (template-advisory) and `validator_self_output_pending` on the validator's own `output.json` (transient zero-byte file during stdout redirection; advisory, cleared when the report replaces it).
- **Candidates:** 2 dirs discovered, **2 schema-clean**, **2 gate passed**, 0 gate failed, **2 expected_pass true, 2 gate/expected match, 0 mismatch**:
  - `T4-BOHR-LINF-1118` (`contrib/p3-w23/candidates/T4-BOHR-LINF-1118`): `gate_version=2026-12-20-v7`, `passed=true`, `failed_checks=[]`, `expected_pass=true`, `gate_expected_match=true`, values `{d4:0.6846130347527161, d5:0.6740633834483571, d6:0.6438110947933214, d7:0.6924822313683227}`.
  - `T4-ENTROPY-FOURIER` (`contrib/p3-w18/candidates/T4-ENTROPY-FOURIER`): `gate_version=2026-12-20-v7`, `passed=true`, `failed_checks=[]`, `expected_pass=true`, `gate_expected_match=true`, values `{d4:0.08223016171431297, d5:0.07169059888445373, d6:0.08288019287619386, d7:0.07957766303397251}`.
- **Extra non-official `p3-wXX` dirs:** 8 present under `contrib/` (`p3-w06`, `p3-w08`, `p3-w14`, `p3-w15`, `p3-w17`, `p3-w19`, `p3-w21`, `p3-w22`), currently incomplete; they are validated and reported under `extra_workers`/`extra_agent_issues` (29 informational issues, **not counted** in the official summary or `issues`). No candidates were found beneath them.
- Both candidates are finite-level numerical diagnostics; a gate pass is provisional and neither is a survivor or an all-d theorem.

The lead should re-run the same command at freeze time — the validator re-reads the live tree and only `generated_at_utc` changes.

### Out of scope

Static artifact/schema and exact numerical-inequality audit only. The validator does not execute evaluators or re-run the gate, does not certify any mathematical theorem, and does not judge whether a margin is tautological or all-d; that is Pod 6's role.
