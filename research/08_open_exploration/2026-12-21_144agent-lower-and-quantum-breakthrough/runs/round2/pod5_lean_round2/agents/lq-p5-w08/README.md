# lq-p5-w08 — Round 2 clean copy (supermultiplicativity of discrete `Z_7` packings)

## Round-2 status

- **Source:** copied read-only from
  `runs/round1/pod5_lean/agents/lq-p5-w08/lq-p5-w08.lean` (sha256
  `cd7774d270d36486d782ed150149413e3f360b81ac3d38d5347bad730269b411`).
- **Cleanup applied:** none needed. The Round-1 primary contains no `#eval` /
  `#eval!` / `#exit` / `#guard_msgs` / `#guard_panic` / `#info_trees`
  commands, no `sorry`/`admit`/`axiom`/`unsafe`/`partial`/`native_decide`, and
  imports only `Init` and `Init.Omega`. The source is byte-identical to Round 1.
- **Theorem statements:** unchanged from Round 1.
- **Fresh compile (from this directory):**
  `/opt/homebrew/bin/lean lq-p5-w08.lean > compile.log 2>&1`; exit code `0`
  (also recorded in `exit_code.txt`).
- **Strict verifier (`v1.1.0`, `--rerun-lean`):** `ok: true`, `accepted: true`,
  `status: verified`, 64/64 checks passed, 0 failed, 11 declared theorems
  replayed cleanly. Full report: `verifier_result.json`.

## Task

Prove in standalone pure Lean 4.32.2 (`Init` only) that the Cartesian product of
a `d1`-dimensional discrete `Z_7` packing of size `M1` and a `d2`-dimensional
discrete `Z_7` packing of size `M2` is a `(d1+d2)`-dimensional packing of size
`M1 * M2`, using the explicit concatenated-tuple product list
`p5ProductList`.

## Main theorem

```lean
theorem p5Z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    p5Z7Packing (d1 + d2) (p5ProductList S T) ∧
      (p5ProductList S T).length = S.length * T.length
```

Here `p5Cat x y` concatenates tuples via `Fin.addCases`, and
`p5ProductList S T := S.flatMap fun x => T.map fun y => p5Cat x y`.

## Exported theorems and axioms

All declarations listed in `lean_manifest.json` (all `Pod5.*`):

| Theorem | Axioms |
|---|---|
| `p5Z7Packing_product` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5ProductList_noConflict` | `propext`, `Classical.choice`, `Quot.sound` |
| `p5Cat_castAdd` | `propext`, `Quot.sound` |
| `p5Cat_natAdd` | `propext`, `Quot.sound` |
| `p5Z7Conflict_p5Cat` | `propext`, `Quot.sound` |
| `p5Cat_injective` | `propext`, `Quot.sound` |
| `p5ProductList_length` | `propext`, `Quot.sound` |
| `p5ProductList_mem` | `propext`, `Quot.sound` |
| `p5Row_nodup` | `propext`, `Quot.sound` |
| `p5Row_disjoint_product` | `propext`, `Quot.sound` |
| `p5ProductList_nodup` | `propext`, `Quot.sound` |

All axioms lie in the allowed set `{propext, Classical.choice, Quot.sound}`.
Exact `#print axioms` lines are in `compile.log` and `axioms.log`; the strict
manifest `lean_manifest.json` was generated with the v1.1 parser from
`compile.log` and validated with `--rerun-lean`.

## Proof summary

`p5Z7Conflict_p5Cat` splits conflicts coordinatewise using `Fin.addCases`;
`p5Cat_injective` recovers both tuple blocks via `congrFun` on `Fin.castAdd` /
`Fin.natAdd`; `p5ProductList_length` follows by induction; `p5ProductList_nodup`
combines row injectivity with row disjointness through `List.nodup_append`; and
`p5ProductList_noConflict` uses the conflict characterization plus the two
input packing conditions. `p5Z7Packing_product` packs these together.

## Files

- `lq-p5-w08.lean` — primary Lean module (Round-2 clean copy)
- `compile.log`, `exit_code.txt`, `axioms.log`
- `lean_manifest.json` — strict v1.1.0 Lean manifest
- `verifier_result.json`, `verifier_stdout.log`, `verifier_stderr.log`
- `README.md`, `submission.json`

## Blockers

None.
