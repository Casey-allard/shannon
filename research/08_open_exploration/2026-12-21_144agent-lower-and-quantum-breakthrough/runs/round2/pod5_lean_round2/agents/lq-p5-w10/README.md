# lq-p5-w10 — Round-2 clean copy (R2-7 Part A)

## Round-2 note

This directory is the Round-2 clean copy of the Round-1 deliverable
`runs/round1/pod5_lean/agents/lq-p5-w10/lq-p5-w10.lean` (sha256
`a593f7a25314c1850bb6edebbf77443011e8adcb0b6e03262429e778e336a232`,
byte-identical to the Round-1 primary). The Round-1 file contained no
`#eval` lines and required no source cleanup; the theorem statements and
proofs are unchanged. The primary was freshly compiled from this Round-2
agent directory with Lean 4.32.2 (exit code 0) and validated with the strict
v1.1.0 verifier `checks/verify_lower_and_quantum.py --manifest ... --rerun-lean`.

Round-1 files remain untouched and read-only.

## Task

Pure-integer lower-bound predicates `Pod5.ThetaGe M d` and
`Pod5.ThetaGeRat a b d` from `WORKER_BRIEF.md` §3 and their arithmetic
calculus, including the concrete `d = 5` baseline corollary.

## Files

- `lq-p5-w10.lean` — primary Lean file (`Init` + `Init.Omega` only)
- `compile.log` — fresh Round-2 compile output (exit code 0)
- `exit_code.txt` — `0`
- `axioms.log` — exact `#print axioms` lines for all 12 theorems
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `verifier_result.json` — output of strict `--manifest ... --rerun-lean`
- `README.md`, `submission.json`
- `verify_manifest.py` — helper that regenerates the manifest from source/logs

## Environment and compile command

- Lean: `/opt/homebrew/bin/lean`, version 4.32.2 (arm64-apple-darwin24.6.0).
- Imports: `Init` and `Init.Omega` only.
- Command from this directory:
  `/opt/homebrew/bin/lean lq-p5-w10.lean > compile.log 2>&1; echo $? > exit_code.txt`
- **Exit code: 0.** No `sorry`, `admit`, `axiom` declaration, `unsafe`,
  `partial`, `native_decide`, `#eval`, or other forbidden tokens.

## Definitions (namespace `Pod5`)

- `p5Cyc n a b`, `TorusPoint q d`, `p5TorusConflict`, `p5TorusPacking`,
  `Z7Point d`, `p5Z7Conflict`, `p5Z7Packing`.
- `ThetaGe M d := ∀ k, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k`.
- `ThetaGeRat a b d := ∀ k, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length`.

## Compiled theorems and axioms

| theorem | axioms |
|---|---|
| `Pod5.p5ThetaGe_mono` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_bound` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_ThetaGe` | `[propext]` |
| `Pod5.p5ExistsPacking_congr` | none |
| `Pod5.p5ThetaGe_double_index` | `[propext]` |
| `Pod5.p5BaselineSideInequality` | none |
| `Pod5.p5ThetaGe368_implies_baseline` | `[propext]` |
| `Pod5.p5ThetaGeRat_one` | `[propext, Quot.sound]` |
| `Pod5.p5ThetaGeRat_mono_num` | none |
| `Pod5.p5ThetaGeRat_mono_den` | none |
| `Pod5.p5ThetaGeRat_scale` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_le_ratio` | `[propext]` |

All axioms are within `{propext, Classical.choice, Quot.sound}`.

## Key exact statements

- `p5ThetaGe_mono : ThetaGe M d → N ≤ M → ThetaGe N d`
- `p5ThetaGeRat_of_bound : 0 < b → a^d ≤ M * b^d → ThetaGe M d → ThetaGeRat a b d`
- `p5ThetaGeRat_of_ThetaGe : ThetaGe M d → a^d ≤ M → ThetaGeRat a 1 d`
- `p5ThetaGe_double_index : ThetaGe M d → ThetaGe (M^a) (d*a)`
- `p5BaselineSideInequality : 32588407547461085^5 ≤ 368 * (10^16)^5` (kernel `decide`)
- `p5ThetaGe368_implies_baseline : ThetaGe 368 5 → ThetaGeRat 32588407547461085 (10^16) 5`

## Honest scope limits

No `368`-point packing is constructed; the `d = 5` corollary is conditional on
`ThetaGe 368 5`. `p5ThetaGeRat_of_bound` carries the requested `_hb : 0 < b`
hypothesis but its proof does not use it. No blockers.
