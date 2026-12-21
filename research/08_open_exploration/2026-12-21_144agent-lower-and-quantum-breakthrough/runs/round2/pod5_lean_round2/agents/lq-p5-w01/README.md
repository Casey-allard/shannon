# lq-p5-w01 — cyclic distance on `Fin n` (Round-2 clean copy)

**Round:** 2
**Agent:** `lq-p5-w01`
**Pod:** `pod5_lean_round2` (R2-7)
**Task:** `cycdist` (Part A only)
**Status:** `proved (Lean)` — strict v1.1.0 verifier `ok: true`, compile exit code **0**.

## Round-2 provenance and cleanup

- Primary source copied read-only from Round 1:
  `runs/round1/pod5_lean/agents/lq-p5-w01/lq-p5-w01.lean`
  → `runs/round2/pod5_lean_round2/agents/lq-p5-w01/lq-p5-w01.lean`
  (identical bytes; both sha256
  `25dcd25b3d5fedcf61df1b192ec8f75d9111e8709a1a344d8be2b94ea2dd49de`).
- Cleanup applied: **none needed** — the Round-1 primary contains no `#eval`
  (or `#eval!`, `#exit`, `#guard_msgs`, `#guard_panic`, `#info_trees`)
  commands, and no `sorry`/`admit`/`axiom`/`unsafe`/`partial`/`native_decide`.
  No diagnostics file is required.
- Imports are exactly `Init` and `Init.Omega`; no Mathlib/Std/Lake.
- All theorem statements and proofs are unchanged from Round 1.

## Canonical definition

```lean
namespace Pod5

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
```

## Compiled theorems (10 declarations in manifest)

1. `Pod5.p5Cyc_eq_of_le` — case formula for `b ≤ a < n`.
2. `Pod5.p5Cyc_eq_of_ge` — case formula for `a ≤ b < n`.
3. `Pod5.p5Cyc_symm {n : Nat} (a b : Fin n) : p5Cyc n a.val b.val = p5Cyc n b.val a.val`.
4. `Pod5.p5Cyc_lt {n : Nat} (hn : 0 < n) (a b : Fin n) : p5Cyc n a.val b.val < n`.
5. `Pod5.p5Cyc_le_half {n : Nat} (hn : 0 < n) (a b : Fin n) : 2 * p5Cyc n a.val b.val ≤ n`.
6. `Pod5.p5Cyc_zero_iff {n : Nat} (hn : 0 < n) (a b : Fin n) : p5Cyc n a.val b.val = 0 ↔ a = b`.
7. `Pod5.p5Cyc7_lt_two_iff (a b : Fin 7) : p5Cyc 7 a.val b.val < 2 ↔ a = b ∨ p5Cyc 7 a.val b.val = 1`.
8. `Pod5.p5Cyc7_eq_one_iff_adj (a b : Fin 7) : p5Cyc 7 a.val b.val = 1 ↔ (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val`.
9. `Pod5.p5Cyc_eq_one_iff_adj_of_le` — general-`n` (`1 < n`, `b ≤ a`) adjacency form.
10. `Pod5.p5Cyc_eq_one_iff_adj` — general-`n` (`1 < n`) adjacency form.

All four required `cycdist` targets are included: symmetry, zero iff equality,
`< n` plus `2 * · ≤ n`, and both finite `C_7` facts. The two general-`n`
adjacency lemmas are extra.

## Axioms (`#print axioms`, strict v1.1 parser)

| theorem | axioms |
|---|---|
| `Pod5.p5Cyc_eq_of_le` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc_eq_of_ge` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc_symm` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc_lt` | `propext` |
| `Pod5.p5Cyc_le_half` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc_zero_iff` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc7_lt_two_iff` | `Quot.sound`, `propext` |
| `Pod5.p5Cyc7_eq_one_iff_adj` | none |
| `Pod5.p5Cyc_eq_one_iff_adj_of_le` | `Classical.choice`, `Quot.sound`, `propext` |
| `Pod5.p5Cyc_eq_one_iff_adj` | `Classical.choice`, `Quot.sound`, `propext` |

Axiom union = `{Classical.choice, Quot.sound, propext}` ⊆ allowed set.

## Round-2 build and strict validation

From the Round-2 agent directory:

```
/opt/homebrew/bin/lean lq-p5-w01.lean > compile.log 2>&1; echo $? > exit_code.txt
# exit_code.txt -> 0
grep -E "depends on axioms|does not depend on any axioms" compile.log > axioms.log
```

Manifest generation (`make_manifest.py`) uses the shared verifier's own
`parse_print_axioms_report`, `lean_static_scan`, and
`lean_declarations_and_imports`; manifest has 10 declarations (all 10
`#print axioms` results in `compile.log`), 1 file, `claim_id`
`pod5r2-lq-p5-w01`, `lean.version` `4.32.2`, `lean.exit_code` 0.

Strict validation from the campaign root:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w01/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w01/verifier_result.json
```

Result: verifier version 1.1.0, `ok: true`, `status: "verified"`,
`summary: {"checked": 1, "passed": 1, "failed": 0, "accepted_as_certificate": 1}`,
60/60 per-check results passing (including `--rerun-lean` replay and
capture-vs-replay axiom agreement). Full output: `verifier_result.json` /
`verifier_stdout.txt`.

## Files

`lq-p5-w01.lean`, `compile.log`, `axioms.log`, `exit_code.txt`,
`lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`,
`make_manifest.py`, `README.md`, `submission.json`.

## Blockers

None. Part B (d6 M1119/M1120 intermediate-record Lean formalization) was not
started by order of the Round-2 wrap-up; this directory covers Part A only.
