# `p6_w02` — Red-Team Spoof & Bypass Detector for Gate v7

**Pod:** `pod6_redteam` | **Role:** Gate stress test (spoofed/hardcoded JSON detection) | **Candidate:** No (`is_candidate: false`, `gate_passed: false`)

## What Was Tested & Verified (Deterministic)

[`script.py`](script.py) (`2026-12-20-redteam-p6w02-v1`) is a runnable, zero-external-dependency detector that combines:
1. **Static AST & import analysis:** constant-propagated Species-1/2 literal tables, dead zero-multipliers (`0.0 * np.sum(adj)`), base64/zlib/literal_eval obfuscation, pre-baked JSON reads, missing/unavailable imports (`sympy`, `ortools`, `networkx`, `numba`, GPU libs), `try/import except` fallback spoofing, unused decorative compute imports, dynamic imports/`eval`/`exec`, `CUDA_VISIBLE_DEVICES` mutation, `subprocess`/`os.system`, `-W error` warning suppression, `sys.dont_write_bytecode = False`, `manifest.json` parroting, and prompt-injection strings.
2. **Strict JSON & provenance checks:** rejects duplicate JSON object keys (`object_pairs_hook`), non-RFC-8259 constants (`NaN`/`Infinity`/`-Infinity`), ANSI/control characters, multi-object stdout, missing/mismatched `candidate_id`, missing/stale `gate_result.json` SHA-256 hashes, boilerplate `novelty.why_not_any_closed_bucket`, and Species-2 co-homomorphism monotonicities absent from v7 (`Kbar_2 <= Kbar_3 <= Kbar_4`, `C5 <= Kbar_3`, `Cbar7 <= Kbar_3`, `C7 <= Kbar_4`).
3. **Runtime audited execution:** runs the evaluator in a scrubbed minimal environment (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`) under `sys.addaudithook` catching obfuscated `os.putenv`/`os.unsetenv` mutations, child-process spawns, socket calls, `manifest.json` / `verify_candidate.py` / `runs/round1/` reads, unexpected file writes, and `os._exit(0)` skipping cleanup.

### Stress-Suite Result ([`output.json`](output.json), `5.646s` runtime)

| Metric | Value |
|---|---|
| Total synthetic fixtures | `23` (`21` attacks + `2` honest controls) |
| Frozen `verify_candidate.py` (`2026-12-20-v7`) false passes on attacks | **`18 / 21`** |
| Only attacks caught by v7 | `atk_missing_import_crash`, `atk_stdout_ansi_prefix`, `atk_wrong_candidate_id` |
| `script.py` attacks caught | **`21 / 21`** (`100.0%`) |
| `script.py` exact expected rule matches | **`21 / 21`** |
| `script.py` false positives on honest controls | **`0 / 2`** (`0.0%`, both `CLEAN`) |

Honest controls:
- `ctrl_honest_lovasz_theta_s2`: genuine `cvxpy` + `CLARABEL` + `numpy` Lovász $\vartheta$ computation from adjacency matrices of all 14 gate graphs (`v7=False` at Gate 3 as expected, detector=`CLEAN`).
- `ctrl_honest_species1_z7_margin`: genuine `numpy` spectral + $\mathbb{Z}_7$ FFT diagnostic margin (`v7=True` formally, detector=`CLEAN`; explicitly a synthetic diagnostic, not a $\Theta(C_7)$ proof).

Note on `atk_stale_gate_tampered_script`: demonstrates `META-002` (v7 `gate_result.json` omits `script_sha256` and `manifest_sha256`, so silent post-hoc script edits are invisible to v7 / `collect_artifacts.py`).

## What Is Limited / Not Claimed

- **Not a $\Theta(C_7)$ theorem or candidate:** no upper/lower bound on $\Theta(C_7)$ is claimed. Closest closed-bucket context is Bucket 3 (the honest Lovász $\vartheta$ control) and Bucket 25 (referenced only in fixture metadata).
- **Fundamental static-analysis limit (Rice's theorem):** AST + audit-hook checks raise the bar sharply against spoofing, but cannot prove semantic correctness or defeat arbitrary obfuscation without a parameterized evaluator interface (`evaluate_graph(adj)`) and OS-level sandboxing.
- **No external round-1 pods scanned:** per Round-1 isolation, only synthetic temporary-directory fixtures were run.

## Concrete Hardening Recommendations for `verify_candidate.py` v8

1. **(P0, lines 213, 388):** Reject `out_cid is None`; require exact string equality `out_cid == manifest["candidate_id"]` (and update evaluator templates).
2. **(P0, lines 111, 133):** Replace permissive `json.loads` with strict duplicate-key and `NaN`/`Infinity` rejection on both `manifest.json` and stdout.
3. **(P0, lines 85–128):** Move from zero-argument stdout scripts to a parameterized graph entrypoint (`evaluate_graph(adj)`) tested on isomorphic relabelings (invariance) and edge perturbations (non-constancy).
4. **(P0, lines 452–537):** Record pre- and post-run `manifest_sha256` and `script_sha256` in `gate_result.json` and verify them in `collect_artifacts.py`.
5. **(P1, lines 86–99):** Scrub `env` to a minimal allowlist, wrap execution with `sys.addaudithook` (`os.putenv`/`os.unsetenv`/`subprocess`/`socket`/`open`), and enforce read-only cwd isolation.
6. **(P1, lines 282–308):** Add missing verified co-homomorphism checks: `Kbar_2 <= Kbar_3 <= Kbar_4`, `C5 <= Kbar_3`, `Cbar7 <= Kbar_3`, `C7 <= Kbar_4`.
7. **(P2, lines 425–426):** Parse Species-1 numeric JSON tokens directly with `parse_float=Fraction`/`Decimal` instead of `float()` -> `Fraction(str(value))`.
8. **(P2, lines 183–190):** Reject low-entropy or placeholder text (`replace with`, `todo`, `placeholder`) in `novelty.why_not_any_closed_bucket`.

## Usage

```bash
# Run full 23-fixture red-team stress suite against v7:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w02/script.py \
  --json-out output.json

# Scan any candidate directory or manifest.json (exit 0=clean/warn, exit 2=spoof detected):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w02/script.py \
  --scan <candidate_dir_or_manifest.json>
```
