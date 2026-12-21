# lq-p5-w03 — Round-2 clean copy: per-coordinate floor lemma

## Round-2 note

This is the Round-2 clean copy for `lq-p5-w03`, under:

`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w03/`

- **Source copied read-only from Round 1:**
  `runs/round1/pod5_lean/agents/lq-p5-w03/lq-p5-w03.lean`.
- **Copy is byte-identical to Round 1:** SHA-256
  `5fb05c00ccdeffd492981064d88537f0810bd6ae924a6cce64a9c0b0198ca9c3`.
- **Cleanup applied:** none was required.  The Round-1 primary contains no
  `#eval`/`#eval!`/`#exit`/`#guard_msgs`/`#guard_panic`/`#info_trees`
  commands and no forbidden token outside comments/strings.  It imports only
  `Init` and `Init.Omega` (no Mathlib/Std/Lake/packages).
- **Same theorem statements as Round 1.**  All proofs are unchanged.
- **Fresh Round-2 compile:** `/opt/homebrew/bin/lean lq-p5-w03.lean` from this
  directory exited **0**; exact output is in `compile.log` (only the 13
  `#print axioms` lines), with the same lines copied to `axioms.log` and the
  exit status in `exit_code.txt`.
- **Strict v1.1.0 manifest:** `lean_manifest.json`
  (`manifest_kind: "lean_module"`, `claim_id: "pod5r2-lq-p5-w03"`, 13
  declarations parsed by the v1.1.0 strict parser, Lean 4.32.2, exit 0).
- **Strict verifier (`--rerun-lean`), from the campaign root:**

  ```sh
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w03/lean_manifest.json \
    --rerun-lean \
    --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w03/verifier_result.json
  ```

  Exit **0**; result `ok: true`, summary
  `{"checked": 1, "passed": 1, "failed": 0, "accepted_as_certificate": 1}`.
  Pinned replay used Lean
  `/Users/casey.allard/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`
  (version 4.32.2, SHA-256
  `1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554`).
  Full result is in `verifier_result.json`.

## Mathematical content (unchanged from Round 1)

The file is self-contained and defines, inside `namespace Pod5`:

```lean
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
```

`p5Cyc n a b` is the cyclic distance of `a` and `b` on `Z/n`.

### Required theorems (both compiled)

```lean
theorem p5_floor_conflict_imp {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7 * q) u.val v.val < 2 * q

theorem p5_floor_nonconflict {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q)
```

Fully qualified names: `Pod5.p5_floor_conflict_imp`,
`Pod5.p5_floor_nonconflict`.  The second is the contrapositive of the first.

### Extra corollary

```lean
theorem p5_floor_labels_ne {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    u.val / q ≠ v.val / q
```

### Proof idea

Write `ku = u.val / q`, `kv = v.val / q`, `ru = u.val % q`,
`rv = v.val % q`.  By `Nat.div_add_mod`,
`u.val = q * ku + ru`, `v.val = q * kv + rv` with `ru, rv < q`, and
`ku, kv < 7` by `Nat.div_lt_iff_lt_mul`.  The finite `Z/7` lemma
`Pod5.cyc7_case` reduces `p5Cyc 7 ku kv < 2` to five cases:

1. `ku = kv`: ordinary difference is `|ru - rv| < q < 2q`;
2. `kv = ku + 1` or `ku = kv + 1`: ordinary difference is
   `q + rv - ru` or `q + ru - rv`, strictly between `0` and `2q`;
3. `(ku, kv) = (0, 6)`: short wrap distance is
   `u.val + 7q - v.val = q + ru - rv < 2q`;
4. `(ku, kv) = (6, 0)`: complementary short distance is
   `7q - (u.val - v.val) = q + rv - ru < 2q`.

Helper bounds `cyc_le_of_ge`, `cyc_le_of_ge_compl`, `cyc_le_of_lt`, and
`cyc_le_of_lt_mod` convert the cyclic distance into these differences; all
arithmetic side conditions are discharged by core `omega` (`Init.Omega`).
`p5_floor_nonconflict` follows by `by_cases` on the floor cyclic distance,
and `p5_floor_labels_ne` follows from `p5Cyc_self : p5Cyc n a a = 0`.

## Axioms (strict v1.1.0 parsed output; unchanged from Round 1)

| theorem | axioms |
|---|---|
| `Pod5.cyc_mod_of_le` | `[propext, Quot.sound]` |
| `Pod5.cyc_mod_of_lt` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_ge` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_ge_compl` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_lt` | `[propext, Quot.sound]` |
| `Pod5.cyc_le_of_lt_mod` | `[propext, Quot.sound]` |
| `Pod5.min7_lt_two` | `[propext, Quot.sound]` |
| `Pod5.cyc7_case` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.div_lt_seven` | `[propext]` |
| `Pod5.p5_floor_conflict_imp` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5_floor_nonconflict` | `[propext, Classical.choice, Quot.sound]` |
| `Pod5.p5Cyc_self` | `[propext, Quot.sound]` |
| `Pod5.p5_floor_labels_ne` | `[propext, Classical.choice, Quot.sound]` |

All axiom sets are subsets of `{propext, Classical.choice, Quot.sound}`; no
`sorryAx`/`Lean.ofReduceBool` appears.  Forbidden-token static scan is clean.

## Status

**proved (Lean)**.  Round-2 Part A complete: clean copy compiled, strict
v1.1.0 manifest validated with `--rerun-lean` and `ok: true`.
**Blockers: none.**

Files in this directory:
- `lq-p5-w03.lean` — primary Lean source (identical to Round 1).
- `compile.log` — fresh Round-2 Lean output (exit 0).
- `axioms.log` — exact `#print axioms` lines.
- `exit_code.txt` — `0`.
- `lean_manifest.json` — strict v1.1.0 manifest.
- `verifier_result.json` — full `verify_lower_and_quantum.py` output (`ok: true`).
- `README.md` — this Round-2 report.
- `submission.json` — Round-2 machine-readable submission.
