# lq-p5-w13 — Round 2 clean copy (`thresholds`, R2-7)

**Round:** 2  
**Agent:** `lq-p5-w13` (Pod 5 Round 2)  
**Pod:** `pod5_lean_round2`  
**Status:** `proved (Lean)` — strict v1.1.0 verifier accepted, `ok: true`.

## Round-2 note

- Primary Lean file `lq-p5-w13.lean` was copied read-only from Round 1
  `runs/round1/pod5_lean/agents/lq-p5-w13/lq-p5-w13.lean`; sha256 identical
  (`4261ba9a484e1e75c030173fff88f1adadd078fa4467ad3301ede9b3fc765af1`).
- No `#eval` or other forbidden token was present, so no cleanup/removal was
  needed; the source is byte-identical to Round 1. Same theorem statements.
- Imports: `Init` only. All 32 exported theorems depend on **no axioms**.
- Fresh Round-2 compile from this directory: `/opt/homebrew/bin/lean lq-p5-w13.lean`
  exit code **0** (real 10.607 s, user 4.786 s, sys 0.312 s); `compile.log` =
  32 `#print axioms` lines; `axioms.log` = same 32 lines; `exit_code.txt` = 0.
- `lean_manifest.json` regenerated under strict v1.1.0 schema
  (`manifest_kind:"lean_module"`, `claim_id:"pod5r2-lq-p5-w13"`, 32 declarations
  parsed from `compile.log` by the verifier's v1.1 parser, axioms all `[]`).
- Strict validation from campaign root:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w13/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w13/verifier_result.json`
  → exit 0, `ok: true`, `summary: {checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`,
  `status: "verified"`, `accepted: true`.

## Theorems (32, unchanged from Round 1)

- For `d = 5..16`: `p5Threshold_d{d}_lower` and `p5Threshold_d{d}_upper`, exact
  integer threshold inequalities against the certified baseline
  `32588407547461085 / 10^16`:
  `(M_d - 1) * 10^(16d) < 32588407547461085^d < M_d * 10^(16d)`.
- `p5Threshold_table` — conjunction of all 24 facts.
- d=4: `p5Threshold_d4_lower`, `p5Threshold_d4_upper`, `p5Threshold_d4_noImprove`,
  `p5Threshold_d4_seed108`, `p5Threshold_d4_facts`.
- Erratum diagnostics: `p5Threshold_literal_d5_lower_refuted`,
  `p5Threshold_literal_d4_refuted`.

Axioms for every theorem: `[]` (kernel-checked `decide`, Init only).

## Files

`lq-p5-w13.lean`, `lean_manifest.json`, `compile.log`, `axioms.log`,
`exit_code.txt`, `time.log`, `verifier_result.json`, `verifier_stdout.txt`,
`README.md`, `submission.json`.

## Part B scope note

No Part B D6 intermediate module was produced: the lead's Round-2 wrap-up
instructed to skip new D6 modules and finish only Part A. (Exact Python check,
not formalized: `1119 * 10^96 < 32588407547461085^6` and
`1120 * 10^96 < 32588407547461085^6` are true; the literal extra-`^6` forms
are false. Both records are strictly below the certified baseline M>=1198.)

## Blockers

None for Part A.
