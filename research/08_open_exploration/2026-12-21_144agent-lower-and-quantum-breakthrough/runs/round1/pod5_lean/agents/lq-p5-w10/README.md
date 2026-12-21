# lq-p5-w10 — pure-integer lower-bound predicates `ThetaGe` / `ThetaGeRat`

## Task

Deliver a self-contained Lean 4.32.2 (`Init` only) development of the
pure-integer lower-bound predicates `Pod5.ThetaGe M d` and
`Pod5.ThetaGeRat a b d` from `WORKER_BRIEF.md` §3 and their arithmetic
calculus, including the concrete `d = 5` baseline corollary.

## Directory and files

Directory: `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w10/`

- `lq-p5-w10.lean` — primary Lean file (definitions + all theorems)
- `compile.log` — exact stdout/stderr from `/opt/homebrew/bin/lean lq-p5-w10.lean`
- `axioms.log` — exact `#print axioms` lines for every exported theorem
- `README.md` — this file
- `submission.json` — machine-readable submission

## Environment and verification

- Lean: `/opt/homebrew/bin/lean`, version 4.32.2 (arm64-apple-darwin24.6.0).
- Imports: `Init` and `Init.Omega` only. No Mathlib/Std/packages.
- Compile command (from this directory):
  `cd <agentdir> && /opt/homebrew/bin/lean lq-p5-w10.lean > compile.log 2>&1; echo $?`
- **Compile exit code: 0** (zero errors, zero warnings).
- No `sorry`, `admit`, `axiom` declaration, `unsafe`, `partial`, or
  `native_decide` in the Lean file. Only kernel `decide` is used for finite
  side inequalities.
- All `#print axioms` results are within `{propext, Classical.choice,
  Quot.sound}`; in fact only `propext` and (for one theorem) `Quot.sound`
  occur, and several theorems are axiom-free.

## Definitions (copied from WORKER_BRIEF §3, namespace `Pod5`)

- `p5Cyc n a b` — cyclic distance `min d (n - d)`, `d = (a + n - b) % n`.
- `TorusPoint q d := Fin d → Fin (7 * q)`, `p5TorusConflict`, `p5TorusPacking`.
- `Z7Point d := Fin d → Fin 7`, `p5Z7Conflict d x y := ∀ i, p5Cyc 7 (x i).val (y i).val < 2`,
  `p5Z7Packing d S := S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y`.
- `ThetaGe M d := ∀ k, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k`.
- `ThetaGeRat a b d := ∀ k, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length`.

## Compiled theorems and axioms

All theorem names are fully qualified with namespace `Pod5`.

| theorem | statement (Lean) | axioms |
|---|---|---|
| `Pod5.p5ThetaGe_mono` | `{M N d : Nat} (h : ThetaGe M d) (hNM : N ≤ M) : ThetaGe N d` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_bound` | `(a b M d : Nat) (_hb : 0 < b) (hbound : a ^ d ≤ M * b ^ d) (h : ThetaGe M d) : ThetaGeRat a b d` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_ThetaGe` | `{a M d : Nat} (h : ThetaGe M d) (ha : a ^ d ≤ M) : ThetaGeRat a 1 d` | `[propext]` |
| `Pod5.p5ExistsPacking_congr` | `{n n' L L' : Nat} (hn : n = n') (hL : L = L') (h : ∃ S : List (Z7Point n), p5Z7Packing n S ∧ S.length = L) : ∃ S : List (Z7Point n'), p5Z7Packing n' S ∧ S.length = L'` | none |
| `Pod5.p5ThetaGe_double_index` | `{M d a : Nat} (h : ThetaGe M d) : ThetaGe (M ^ a) (d * a)` | `[propext]` |
| `Pod5.p5BaselineSideInequality` | `32588407547461085 ^ 5 ≤ 368 * (10 ^ 16) ^ 5` | none |
| `Pod5.p5ThetaGe368_implies_baseline` | `(h : ThetaGe 368 5) : ThetaGeRat 32588407547461085 (10 ^ 16) 5` | `[propext]` |
| `Pod5.p5ThetaGeRat_one` | `(d : Nat) : ThetaGeRat 1 1 d` | `[propext, Quot.sound]` |
| `Pod5.p5ThetaGeRat_mono_num` | `{a a' b d : Nat} (h : ThetaGeRat a b d) (ha : a' ≤ a) : ThetaGeRat a' b d` | none |
| `Pod5.p5ThetaGeRat_mono_den` | `{a b b' d : Nat} (h : ThetaGeRat a b d) (hb : b ≤ b') : ThetaGeRat a b' d` | none |
| `Pod5.p5ThetaGeRat_scale` | `{a b c d : Nat} (h : ThetaGeRat a b d) : ThetaGeRat (a * c) (b * c) d` | `[propext]` |
| `Pod5.p5ThetaGeRat_of_le_ratio` | `{a b c e d : Nat} (hb : 0 < b) (h : ThetaGeRat a b d) (hce : c * b ≤ a * e) : ThetaGeRat c e d` | `[propext]` |

`#print axioms` output is recorded verbatim in `axioms.log` (12 lines).

## Proof ideas

1. **`p5ThetaGe_mono`**: from the size-`M^k` packing `S`, take
   `S.take (N^k)`. `List.Pairwise.take` inherits `Nodup`; membership in the
   prefix gives membership in `S`, so the non-conflict condition is inherited
   (`List.mem_of_mem_take`). Length is `min (N^k) (M^k) = N^k` by
   `List.length_take`, `Nat.min_eq_left`, and `Nat.pow_le_pow_left`.
2. **`p5ThetaGeRat_of_bound`**: apply `Nat.pow_le_pow_left` to
   `a^d ≤ M * b^d` with exponent `k`, then rewrite
   `Nat.pow_mul`, `Nat.mul_pow`, and commute factors to obtain
   `a^(d*k) ≤ b^(d*k) * M^k = b^(d*k) * S.length`.
3. **`p5ThetaGeRat_of_ThetaGe`**: denominator-`1` special case `b = 1`, where
   `a^d ≤ M * 1^d` reduces to `a^d ≤ M`. (This is the correct b=1
   specialization: `ThetaGe M d` only gives `Theta(C_7) ≥ M^(1/d)`, not
   `Theta(C_7) ≥ M`.)
4. **`p5ThetaGe_double_index`**: apply `h` at `a * k` and transport the
   existential packing across `d * a * k = d * (a * k)` (`Nat.mul_assoc`)
   and `M ^ (a * k) = (M ^ a) ^ k` (`Nat.pow_mul`) using
   `p5ExistsPacking_congr`.
5. **`p5ThetaGe368_implies_baseline`**: instantiate
   `p5ThetaGeRat_of_bound` with `a = 32588407547461085`, `b = 10^16`,
   `M = 368`, `d = 5`. The side inequality is the separate theorem
   `p5BaselineSideInequality`, proved by kernel `decide` (compiles in ~1 s
   total for the whole file).
6. **Additional calculus**: denominator-1 trivial lower bound `Θ ≥ 1` via
   singleton packings; monotonicity in numerator and denominator; scaling
   `(a/b) ↦ (a*c)/(b*c)`; and cross-multiplied comparison transfer
   `c*b ≤ a*e → ThetaGeRat c e d`.

## Exact arithmetic of the `d = 5` side inequality

With `a = 32588407547461085` and `b = 10^16`:

- `a^5 = 36754938007497845824321384952606756192627923387199530883004681027339485252502678125`
- `368 * b^5 = 36800000000000000000000000000000000000000000000000000000000000000000000000000000000`
- Difference `368*b^5 - a^5 = 45061992502154175678615047393243807372076612800469116995318972660514747497321875 > 0`.
- Hence `a^5 ≤ 368 * b^5` is **true** (verified independently in exact
  Python integer arithmetic before writing `decide`). Note `a/b` is the
  certified baseline `3.2588407547461085`, while the exact threshold is the
  floor of the fifth root of `368 * b^5`, namely `32596394386926580`
  (`≈ 3.259639438692658 * 10^16`), so the required inequality has margin.

## Honest status / scope limits

- All twelve exported theorems compiled with exit code 0 and pass the
  `#print axioms` audit in `axioms.log`.
- This module formalizes the **arithmetic calculus of the predicates** only.
  It does not construct a `368`-point packing in `Z_7^5` (or any other
  packing); the `d = 5` corollary is conditional on `ThetaGe 368 5`.
  The torus-to-`Z_7^d` floor-map and the product construction proving
  `ThetaGe M d` from a finite packing are outside this task's deliverables.
- `p5ThetaGeRat_of_bound` carries the requested `_hb : 0 < b` hypothesis; the
  proof does not actually use it, so the implication also holds without it.
- No blockers.
