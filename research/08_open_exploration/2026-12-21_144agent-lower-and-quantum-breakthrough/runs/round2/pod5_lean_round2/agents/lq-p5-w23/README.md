# lq-p5-w23 — Round-2 clean copy (R2-7)

## Round-2 note

Source copied read-only from Round 1:
`runs/round1/pod5_lean/agents/lq-p5-w23/lq-p5-w23.lean` to this directory as
`lq-p5-w23.lean`. The Round-2 file is byte-identical to Round 1
(sha256 `b3b3065d3f8d410d571090932daf5f50c7aeb482714a8a3e248e179b713fa25a`).
It contains no `#eval` lines, so no diagnostic receipt move was needed; the
proof file is unchanged and all theorem statements are the same as Round 1.

## Part A fix — single-prime declaration name

The Round-1 manifest parser artifact `Pod5.p5FloorLemma_indep''` (double prime)
is gone. The actual source declaration is `Pod5.p5FloorLemma_indep'` (single
prime), and the strict v1.1.0 parser of `compile.log` now yields exactly:

```text
Pod5.p5FloorLemma_indep'
```

This name is used consistently in `lean_manifest.json` (declaration list and
`axioms` mapping), `axioms.log`, and `submission.json`. No double-prime name
appears anywhere in the Round-2 manifest.

## Main theorem statements (unchanged, `namespace Pod5`)

```lean
theorem p5FloorLemma_indep {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7*q) u.val v.val < 2*q

theorem p5FloorLemma_indep' {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : 2*q ≤ p5Cyc (7*q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q)

theorem p5FloorSharp (q : Nat) (hq : 0 < q) :
    ∃ u v : Fin (7*q),
      u.val / q + 1 = v.val / q ∧
      p5Cyc (7*q) u.val v.val = 2*q - 1
```

The proof strategy is the independent Round-1 strategy: cyclic-distance normal
form `p5Cyc_eq_min_dist`, finite kernel-checked `Fin 7` adjacency
classification `cases7`, and generic `omega` inequalities over the five
adjacency cases. Imports are `Init` and `Init.Omega` only.

## Compile and strict v1.1.0 verification

Compiled from this directory with
`/opt/homebrew/bin/lean lq-p5-w23.lean > compile.log 2>&1`; exit code `0`
(recorded in `exit_code.txt`), Lean 4.32.2. `axioms.log` contains the exact 13
`#print axioms` lines. `Pod5.cases7` depends on no axioms; every other declared
theorem depends only on `[propext, Quot.sound]`.

Strict verifier command, run from the campaign root:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w23/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w23/verifier_result.json
```

Result: verifier exit `0`, `ok: true`, `version: "1.1.0"`,
`summary: {checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`.
It validated the sha256, clean static scan, Init-only imports, source
provenance of all 13 declarations (including the single-prime name), exit code
0, pinned Lean 4.32.2 replay, and matching claimed/parsed/replayed axioms.
Full output is in `verifier_result.json`.

## Files (Round 2)

- `lq-p5-w23.lean` — clean copy of the proven module.
- `compile.log`, `exit_code.txt`, `axioms.log` — fresh Round-2 compile receipts.
- `lean_manifest.json` — strict v1.1.0 manifest with corrected declaration names.
- `verifier_result.json` — strict `--rerun-lean` verification report (`ok: true`).
- `README.md`, `submission.json`.

## Blockers

None.
