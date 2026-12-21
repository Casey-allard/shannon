# lq-p5-w23 — independent red-team verification of the Pod-5 floor lemma

## Task and scope

Worker `lq-p5-w23` in Pod 5 (`lq-pod5`), task `independent_floor_verification`.
The deliverable is a self-contained pure Lean 4.32.2 (`Init` only) proof of the
floor-map arithmetic lemma used by the Pod-5 torus-to-`Z_7^d` reduction, with a
proof strategy independent of the naive quotient/modular decomposition.

All writes are confined to
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w23/`.
No upper-bound obstruction bucket is used; this is lower-bound formalization
infrastructure only.

## Canonical definition

Copied verbatim from `WORKER_BRIEF.md` §3 (inside `namespace Pod5`):

```lean
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
```

## Exact theorem statements (all inside `namespace Pod5`)

Required floor lemma:

```lean
theorem p5FloorLemma_indep {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7*q) u.val v.val < 2*q
```

Required equivalent contrapositive:

```lean
theorem p5FloorLemma_indep' {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : 2*q ≤ p5Cyc (7*q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q)
```

Sharpness observation (proved):

```lean
theorem p5FloorSharp (q : Nat) (hq : 0 < q) :
    ∃ u v : Fin (7*q),
      u.val / q + 1 = v.val / q ∧
      p5Cyc (7*q) u.val v.val = 2*q - 1
```

Helper theorems in the file: `Pod5.p5Cyc_eq_min_dist`, `Pod5.p5Cyc_self`,
`Pod5.p5Cyc_lt_of_le_diff`, `Pod5.p5Cyc_lt_of_le_compl`,
`Pod5.p5Cyc_lt_of_ge_diff`, `Pod5.p5Cyc_lt_of_ge_compl`, `Pod5.cases7`,
`Pod5.qmul_add_lt_seven`, `Pod5.p5FloorLemma_core`, `Pod5.sharp_div`.

## Proof strategy (independent of the naive quotient decomposition)

1. **Normal form of cyclic distance.** `p5Cyc_eq_min_dist` proves, for
   `a,b < n`, that `p5Cyc n a b` is `min (b-a) (n-(b-a))` when `a ≤ b` and
   `min (a-b) (n-(a-b))` when `b ≤ a`. The proof uses only `Nat.mod_eq_of_lt`,
   `Nat.mod_eq_sub_mod`, and the definition of `p5Cyc`.
2. **Finite 7×7 adjacency classification.** `cases7` is a single kernel-checked
   `decide` over all 49 pairs `(a,b) : Fin 7 × Fin 7`: if
   `p5Cyc 7 a b < 2`, then either the values are equal, differ by one without
   wrapping (`a+1=b` or `b+1=a`), or form the wrapping adjacency
   `{0,6}`. This is ordinary kernel reduction, not a VM decision axiom.
3. **Generic inequalities.** Write `u.val = q*A + r`,
   `v.val = q*B + s` with `A = u.val/q`, `B = v.val/q`, `r = u.val%q < q`,
   `s = v.val%q < q`; `qmul_add_lt_seven` yields both numerators `< 7*q`.
   The five adjacency cases are closed by `omega` using the generic bound
   lemmas `p5Cyc_lt_of_{le,ge}_{diff,compl}`:
   - `A = B`: the two numerator values differ by `|r-s| < q < 2*q`;
   - `A+1 = B` (and symmetrically `B+1 = A`): the difference is
     `q + s - r < 2*q` and positive;
   - wrapping `{A,B} = {0,6}`: the complement `7*q - |u-v|` equals
     `q + |r-s| < 2*q`.
4. **Contrapositive.** `p5FloorLemma_indep'` is proved from
   `p5FloorLemma_indep` by a decidable case split on
   `p5Cyc 7 (u.val/q) (v.val/q) < 2`, using `omega`.

This is the finite 7×7-case-analysis-plus-generic-inequalities strategy
suggested in the task, rather than a direct modular quotient computation.

## Sharpness check: TRUE

For every `q > 0`, the explicit adjacent-floor pair

- `u = 0 : Fin (7*q)` (floor `0`, residue `0`),
- `v = 2*q - 1 : Fin (7*q)` (floor `1`, residue `q - 1`, the maximal residue),

has `(2*q - 1)/q = 1` (`sharp_div`), so the floors are adjacent, and
`p5Cyc (7*q) 0 (2*q-1) = min (2*q-1) (5*q+1) = 2*q - 1`.
Thus `2*q - 1` is attained and the strict threshold `2*q` in the floor lemma is
sharp. The phrase "residues are maximal" is realized as the maximal residue
difference across adjacent floor cells: lower endpoint residue `0`, upper
endpoint residue `q - 1`, giving separation `q + (q-1) = 2*q - 1`.

## Cross-check against `WORKER_BRIEF.md` §3

`WORKER_BRIEF.md` §3 states the key floor-map lemma as:

> for `q ≥ 1` and `u v : Fin (7*q)`, if
> `p5Cyc 7 (u.val / q) (v.val / q) < 2` then
> `p5Cyc (7*q) u.val v.val < 2*q`.

`Pod5.p5FloorLemma_indep` has exactly these binders, hypotheses, and
conclusion (including the `Fin (7*q)` argument type, the `/ q` floor division,
and the factor `2*q`). `Pod5.p5FloorLemma_indep'` is its exact order-theoretic
contrapositive (`2*q ≤ ... → 2 ≤ ...`). The definition `Pod5.p5Cyc` is
character-for-character the canonical definition in `WORKER_BRIEF.md` §3.
The sharpness theorem is an additional observation and does not alter the
statement or proof of the key lemma.

## Compilation and axioms

Compile command from this directory:

```sh
/opt/homebrew/bin/lean lq-p5-w23.lean > compile.log 2>&1; echo $?
```

Result: **exit code 0**, clean compile, no errors or warnings. Lean version
4.32.2 (`/opt/homebrew/bin/lean`). Only `import Init` and `import Init.Omega`
are used; no Mathlib, Std, Lake, or packages.

Every exported theorem was checked with `#print axioms` at the bottom of the
file (exact output in `axioms.log`):

- `Pod5.cases7`: does not depend on any axioms.
- All other exported theorems: `[propext, Quot.sound]`.

No `sorry`, `admit`, `axiom` declaration, `unsafe`, `partial`, or
`native_decide` occurs in the source. All axioms are a subset of the permitted
set `{propext, Classical.choice, Quot.sound}`.

## Files

- `lq-p5-w23.lean` — self-contained proof file.
- `compile.log` — exact Lean stdout/stderr (13 `#print axioms` lines).
- `axioms.log` — extracted exact axiom-check lines.
- `README.md` — this note.
- `submission.json` — machine-readable submission.

## Honest status and blockers

Compiled and proved: the required floor lemma, its contrapositive, and the
sharpness witness. Not attempted here (outside this worker's assignment): the
full torus-packing-to-`Theta(C7)` lower-bound engine. No blockers.
