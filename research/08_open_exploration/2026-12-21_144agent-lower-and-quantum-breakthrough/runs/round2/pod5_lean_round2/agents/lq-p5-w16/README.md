# lq-p5-w16 — Round-2 clean copy (`small_witnesses`, Pod 5 Round 2)

**Round:** 2 (R2-7 reactivation)
**Agent:** `lq-p5-w16`
**Pod:** `pod5_lean_round2`
**Primary file:** [`lq-p5-w16.lean`](lq-p5-w16.lean) — self-contained pure Lean 4.32.2 `Init` + `Init.Omega`.
**Status:** `proved (Lean)`; fresh Round-2 compile exit code **0**; strict v1.1.0 verifier `ok: true` (`--rerun-lean`).
**Blockers:** none.

## Round-2 note

- The primary Lean source was copied unchanged (read-only copy) from Round 1:
  `runs/round1/pod5_lean/agents/lq-p5-w16/lq-p5-w16.lean`
  (source SHA-256 `8e9d3c9b220893e9e252f6bd2310253c2a1b3e0b69ba90e2cbf11c68077fd8cb`,
  identical before and after copy).
- Cleanup applied: **none needed** — the Round-1 primary contains no `#eval` / diagnostic
  lines and no forbidden tokens; its only imports are `Init` and `Init.Omega`.
- Same theorem statements and proofs as Round 1; nothing was weakened or removed.
- Fresh Round-2 compile from this directory:
  `/opt/homebrew/bin/lean lq-p5-w16.lean > compile.log 2>&1; echo $? > exit_code.txt`
  → exit code **0**, wall time ≈ 9.9 s (`compile_time.txt`); `compile.log` has only the 17
  `#print axioms` lines, no warnings/errors. `axioms.log` is the exact extraction.
- Strict v1.1.0 manifest regenerated with the shared verifier's own parsers
  (`parse_print_axioms_report`, `lean_static_scan`, `lean_declarations_and_imports`):
  `claim_id = "pod5r2-lq-p5-w16"`, `manifest_kind = "lean_module"`, one file
  `lq-p5-w16.lean`, 17 declared names (all theorems listed below), declarations sorted,
  `lean.version = "4.32.2"`, `lean.exit_code = 0`, `lean.log_path = "compile.log"`,
  `lean.command = ["/opt/homebrew/bin/lean", "lq-p5-w16.lean"]`, `axioms` mapping for every
  declared name.
- Strict validation from campaign root:
  ```
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w16/lean_manifest.json \
    --rerun-lean \
    --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w16/verifier_result.json
  ```
  Result (`verifier_result.json`): `ok: true`, `status: "verified"`,
  `version: "1.1.0"`, `summary = {checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`,
  exit code 0. Static scan: 0 forbidden-token hits; imports `["Init", "Init.Omega"]`;
  source declarations extracted: 34; manifest declarations: 17; axiom union
  `["Quot.sound", "propext"]`. `--rerun-lean` re-executed pinned Lean 4.32.2 on the source
  with the 17 `#print axioms` queries appended and all replay checks passed.

## Exact statements (unchanged from Round 1)

Canonical definitions from `WORKER_BRIEF.md` §3 (`p5Cyc`, `Z7Point`, `p5Z7Conflict`,
`p5Z7Packing`, `ThetaGe`), with helper decidable instances `z7PointDecEq`,
`p5Z7ConflictDecidable`, `p5Z7PackingDecidable`.

| Theorem | Statement | Axioms |
|---|---|---|
| `Pod5.p5Small_d1_M3` | `p5Z7Packing 1 S1 ∧ S1.length = 3` | `[propext, Quot.sound]` |
| `Pod5.p5Small_d2_M7` | `p5Z7Packing 2 S2_7 ∧ S2_7.length = 7` | `[propext, Quot.sound]` |
| `Pod5.p5Small_d2_M10` | `p5Z7Packing 2 S2_10 ∧ S2_10.length = 10` | `[propext, Quot.sound]` |
| `Pod5.p5Small_d3_M33` | `p5Z7Packing 3 S3_33 ∧ S3_33.length = 33` | `[propext, Quot.sound]` |
| `Pod5.p5Small_thetaGe_d1_M3` | `ThetaGe 3 1` | `[propext, Quot.sound]` |
| `Pod5.p5Small_thetaGe_d2_M7` | `ThetaGe 7 2` | `[propext, Quot.sound]` |
| `Pod5.p5Small_thetaGe_d2_M10` | `ThetaGe 10 2` | `[propext, Quot.sound]` |
| `Pod5.p5Small_thetaGe_d3_M33` | `ThetaGe 33 3` | `[propext, Quot.sound]` |

Supporting exported theorems (also `[propext, Quot.sound]`): `Pod5.joinPoint_left`,
`Pod5.joinPoint_right`, `Pod5.joinPoint_inj`, `Pod5.joinPoint_conflict`,
`Pod5.joinList_length`, `Pod5.mem_joinList`, `Pod5.joinList_nodup`,
`Pod5.p5Z7Packing_prod`, `Pod5.thetaGe_of_packing`.

Witnesses (identical explicit data as Round 1):
- `S1 = {0,2,4}`;
- `S2_7 = {(t, 2t mod 7) : t = 0..6}`;
- `S2_10 = [(5,5),(5,0),(3,1),(0,6),(6,2),(3,6),(0,4),(4,3),(1,2),(2,4)]`;
- `S3_33` = 33 explicit points in the source (and Round-1 `witnesses_raw.json`,
  copied here as `witnesses_raw.json` / `witness_d*.json` for convenience).

Proof idea: `joinPoint` splits `Fin (d+e)` into left/right blocks; `joinList` is the
Cartesian-product list; `joinList_nodup` uses `Pairwise.map` plus injectivity;
`p5Z7Packing_prod` uses `joinPoint_conflict`; `thetaGe_of_packing` iterates the product
by induction on `k`, with base `k=0` the singleton packing in dimension `0`.

Honest scope: existence only; no maximality claims; `ThetaGe 10 2` yields
`Theta(C7) ≥ √10 > 3.1622`, `ThetaGe 33 3` yields `Θ(C7) ≥ 33^(1/3) ≈ 3.2075`;
neither exceeds the certified record `3.2588407547461085`.

## Axioms

Every one of the 17 exported theorems depends on exactly `[propext, Quot.sound]`
(no `sorryAx`, no `Classical.choice`, no `Lean.ofReduceBool`). Full list in
`axioms.log` (17 lines) and in `submission.json` / `lean_manifest.json`.

## Files

| File | Purpose |
|---|---|
| `lq-p5-w16.lean` | primary Lean source (Round-2 clean copy) |
| `compile.log` | exact stdout+stderr of fresh Round-2 compile |
| `exit_code.txt` | `0` |
| `compile_time.txt` | fresh compile timing |
| `axioms.log` | 17 `#print axioms` lines |
| `lean_manifest.json` | strict v1.1.0 manifest (`claim_id pod5r2-lq-p5-w16`) |
| `verifier_result.json`, `verifier_stdout.txt` | strict verifier `--rerun-lean` output (`ok: true`) |
| `make_manifest_r2.py` | manifest generator using shared verifier parsers |
| `witnesses_raw.json`, `witness_d*.json`, `verify_witnesses.py`, `verify_witnesses.out` | copied witness data and exact Python verification (informational) |
| `README.md` | this file |
| `submission.json` | Round-2 machine-readable submission |
