# Pod 5 Round-2 brief — R2-7 Lean cleanup + intermediate-record formalization

Timeline `tree=tree-cf3b9aaf4be9b9c1`; tasks `lq-pod5,lq-reallocate`; shared task `task-34`.
Read `../../../../SYNC_01.md` (Pod 5 section and §R2-7) before working.

## Hard scope (Round 2)
Write ONLY under `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/`.
Round-1 files (`runs/round1/...`) are READ-ONLY inputs for copying; never modify them.
No git. No new workers/subagents. No protected paths. `CUDA_VISIBLE_DEVICES=""` for Python.
Lean: `/opt/homebrew/bin/lean` (4.32.2), imports only `Init` / `Init.Omega`, no Mathlib/Std.

## Strict v1.1.0 verifier policy (new since Round 1)
`checks/verify_lower_and_quantum.py` v1.1.0 now rejects in manifest-listed `.lean` files:
- any `#eval`, `#eval!`, `#exit`, `#guard_msgs`, `#guard_panic`, `#info_trees` token;
- any forbidden token outside comments/strings (`sorry`, `admit`, `axiom`, `unsafe`, `partial`,
  `native_decide`, `macro`, `syntax`, `elab`, `run_cmd`, ...); comments/strings are stripped first;
- any import other than `Init` / `Init.<Module>` (so manifests must list self-contained files only).
It also requires: manifest declarations introduced by source text, `#print axioms` capture parsed
with the strict greedy quoted-name grammar (handles primed names like `Pod5.p5FloorLemma_indep'`),
exit code 0, version 4.32.2, axioms mapping matching parsed output.

## Part A — every agent (lead + w01..w23): Round-2 clean copy
In `runs/round2/pod5_lean_round2/agents/<your-name>/`:
1. Copy your Round-1 primary Lean file read-only from
   `runs/round1/pod5_lean/agents/<your-name>/<primary>` to the Round-2 agent dir
   (`lq-pod5`: `Pod5Master.lean`; workers: `<your-name>.lean`).
2. If your Round-1 primary contains any `#eval` lines (Round-1: w12, w14, w15, w18):
   remove those lines from the Round-2 primary and move them verbatim into
   `diagnostics/eval_receipts.lean` inside your agent dir, clearly labelled
   "non-proof diagnostics; not part of the kernel-checked proof set". Do not list that
   file in `lean_manifest.json`. Also remove any `#eval` inside comments? (comments are
   stripped by the scanner, but remove actual `#eval` commands only; keep proofs intact.)
3. Compile the clean primary from the Round-2 agent dir with
   `/opt/homebrew/bin/lean <primary>.lean > compile.log 2>&1; echo $? > exit_code.txt`.
   Log must be exit 0 with only `#print axioms` output (plus harmless warnings if any).
   Copy the exact `#print axioms` lines to `axioms.log`.
4. Regenerate `lean_manifest.json` (strict v1.1.0 schema):
   `manifest_kind:"lean_module"`, `claim_id:"pod5r2-<your-name>"`, `files:[{path:<primary>, sha256, declarations:<sorted names parsed from compile.log by the v1.1 parser>}]`,
   `lean:{"version":"4.32.2","exit_code":0,"log_path":"compile.log","command":["/opt/homebrew/bin/lean","<primary>.lean"]}`,
   `axioms:{name:[axioms]}` for every declared name.
   You may import `checks/verify_lower_and_quantum.py` (read-only) to call
   `parse_print_axioms_report` / `lean_static_scan` / `lean_declarations_and_imports`.
5. Validate strictly from campaign root:
   `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/<your-name>/lean_manifest.json --rerun-lean --json-out <agentdir>/verifier_result.json`
   Must be `ok: true`. Report the summary and any fix needed.
6. Update `README.md` (Round-2 note: source copied from Round-1, cleanup applied, same theorem
   statements) and `submission.json` (`round: 2`, `agent`, `pod:"pod5_lean_round2"`, `status:"proved (Lean)"`,
   `theorems` with name/axioms, `files`, `blockers`).

### Specific fixes
- `lq-p5-w23`: Round-1 manifest had parser-arrefact `Pod5.p5FloorLemma_indep''` (double prime).
  The true source declaration is `Pod5.p5FloorLemma_indep'` (single prime). Regenerate the manifest
  with the v1.1 parser so the declaration name is exactly `Pod5.p5FloorLemma_indep'`. If any parser
  ambiguity remains, rename the Round-2 theorem to an unprimed name such as
  `Pod5.p5FloorLemma_indep_contra` and update the manifest/proofs consistently; never list a
  non-existent name.
- `lq-p5-w12`, `lq-p5-w14`, `lq-p5-w15`, `lq-p5-w18`: remove `#eval` from primary as in step 2.
  `lq-p5-w18`: keep the honest state — only the 100-point kernel subset `p5SeedD5Sub_packing` is
  claimed; the full 367-point `decide` is NOT proved; `#eval` receipts are non-proof diagnostics only.
- All other agents: source should be unchanged; fresh Round-2 compile + strict manifest validation.

## Part B — intermediate records M1119/M1120 (and any new Round-2 witness)
Verified Round-1 exact candidates (read-only inputs, both exact-verified by shared verifier v1.1.0):
- `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json` (d=6, M=1119, sha256 53f0c2b0...)
- `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1120.json` (d=6, M=1120, sha256 ed86c4fe...)
Both are strictly below the baseline threshold M>=1198; intermediate records only, no corridor move.
Goal: pure-Lean kernel-certified theorem `p5Z7Packing 6 S ∧ S.length = 1120` (and similarly for 1119)
in a self-contained Init-only module under `runs/round2/pod5_lean_round2/witness_d6/`, with allowed axioms.
Kernel `decide` on all 626,640 pairs naively costs ~18 min CPU (measured ~1.75 ms/pair), so use a
pruned certificate: e.g. partition points by their first 3 coordinates into prefix buckets, only
cross-check buckets whose prefixes are cyclic-close in all 3 prefix coordinates, check the remaining
3 coordinates; prove the generic bucket-checker soundness theorem, then instantiate. Any Round-2 new
verified witness found in `runs/round2/pod1_d6_push`, `pod2_d5_push`, `pod3_d6_support` may also be formalized.
Deliverables: `.lean` module(s), spec/README, compile.log/axioms.log, data manifest, evidence JSON.

## Reporting
Reply to lead with: agent dir, primary file, strict verifier summary (`--rerun-lean`), theorem count,
axioms, any blocker. Keep artifacts on disk continuously. Do not modify Round-1 files.
