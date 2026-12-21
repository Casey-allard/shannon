# lq-p5-w09 — Round-2 clean copy (`z7_power`)

**Round 2 note:** Primary file `lq-p5-w09.lean` was copied read-only from
`runs/round1/pod5_lean/agents/lq-p5-w09/lq-p5-w09.lean` (unchanged; the
Round-1 file contained no `#eval` lines, so no cleanup other than the fresh
Round-2 compile/manifest was needed). Fresh compile from this directory:
`/opt/homebrew/bin/lean lq-p5-w09.lean`, exit code **0** (wall time 1.20 s,
recorded in `compile.time`). Strict v1.1.0 verifier with `--rerun-lean`:
**ok: true**, 68/68 checks passed (`verifier_result.json`). Manifest:
`lean_manifest.json`, claim_id `pod5r2-lq-p5-w09`, 12 declarations, allowed
axioms only. Theorem statements are identical to Round 1.

# lq-p5-w09 — `z7_power`: finite-to-asymptotic bridge for `Z_7^d` packings

Agent: `lq-p5-w09` (Pod 5, pure Lean 4.32.2, `Init` only, no Mathlib/Std/Lake/packages).
Task: `z7_power`.

## Result

Compiled with `/opt/homebrew/bin/lean lq-p5-w09.lean` from this directory.
Shell exit code: **0**. Zero `sorry`, zero `admit`, no `axiom` declarations,
no `native_decide`, no `unsafe`/`partial`; `import Init` and `import Init.Omega`
only (both are Lean core `Init`).

### Exported theorems

1. `Pod5.p5Z7Packing_pow {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
   ∀ k : Nat, ∃ T : List (Z7Point (d * k)), p5Z7Packing (d * k) T ∧ T.length = S.length ^ k`
2. `Pod5.p5ThetaGe_of_z7Packing {d : Nat} {S : List (Z7Point d)}
   (hS : p5Z7Packing d S) : ThetaGe S.length d`
3. `Pod5.p5ThetaGe_of_z7PackingAtLeast {d M : Nat} {S : List (Z7Point d)}
   (hS : p5Z7Packing d S) (hM : M ≤ S.length) : ThetaGe M d`

Auxiliary product/append lemmas:

- `Pod5.p5Left_join`, `Pod5.p5Right_join`, `Pod5.p5Join_inj`
- `Pod5.mem_p5Prod`
- `Pod5.nodup_map_of_inj`
- `Pod5.p5Prod_nodup`, `Pod5.p5Prod_length`
- `Pod5.p5Z7Conflict_join`, `Pod5.p5Prod_packing`

## Definitions

The canonical vocabulary of WORKER_BRIEF §3 is copied verbatim at the top of
`lq-p5-w09.lean`: `p5Cyc`, `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`
(namespace `Pod5`).

## Proof idea

- `p5Join : Z7Point d → Z7Point e → Z7Point (d + e)` concatenates coordinate
  functions: index `< d` reads the first point, otherwise the second. The
  projection functions `p5Left`, `p5Right` invert it, giving injectivity.
- `p5Prod A B := A.flatMap (fun x => B.map (fun y => p5Join x y))`.
  - `p5Prod_nodup` uses `List.pairwise_flatMap` plus injectivity of `p5Join`.
  - `p5Prod_length` gives `(p5Prod A B).length = A.length * B.length`.
  - `p5Prod_packing`: a conflict in the glued point restricts to conflicts on
    both coordinate blocks (`p5Z7Conflict_join`), contradicting the packing
    property of `A` or `B`.
- `p5Z7Packing_pow` is induction on `k`. Base `k = 0`: dimension `0`, singleton
  list `[fun i => Fin.elim0 i]` of length `1 = |S|^0`. Step: the product of the
  `k`-th power packing with `S` lives in dimension `d*k + d = d*(k+1)` and has
  length `|S|^k * |S| = |S|^(k+1)`; the dimension arithmetic is definitional
  (`Nat.mul_succ` is the defining equation of `Nat.mul`).
- `p5ThetaGe_of_z7Packing` is the definition of `ThetaGe`. The `AtLeast`
  variant takes the prefix of length `M^k` of the product packing (`M^k ≤ |S|^k`
  and `List.take` preserves `Nodup` and the conflict condition).

## Axioms

Every exported theorem is checked with `#print axioms` at the bottom of the
file; exact kernel output is in `axioms.log`:

- `propext, Quot.sound` for the basic join/product/projection lemmas.
- `propext, Classical.choice, Quot.sound` for `p5Prod_packing` and the three
  main theorems (from `by_cases`).

All are within the allowed set `{propext, Classical.choice, Quot.sound}`.
No `sorryAx` and no `Lean.ofReduceBool`.

## Files

- `lq-p5-w09.lean` — primary Lean module (all definitions, lemmas, theorems,
  `#print axioms` lines).
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w09.lean`
  (exit code 0; no errors, no warnings).
- `axioms.log` — exact `#print axioms` lines extracted from `compile.log`.
- `submission.json` — machine-readable submission.
- `README.md` — this file.

## Honest status / blockers

`proved (Lean)`: all three requested/optional theorem statements compiled with
exit 0 and only allowed axioms. No blockers. Scope is finite-to-asymptotic
transfer only; this module proves no numerical lower-bound improvement or
upper bound.
