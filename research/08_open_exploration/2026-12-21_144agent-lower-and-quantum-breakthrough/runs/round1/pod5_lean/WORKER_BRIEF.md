# Pod 5 worker brief — pure Lean 4.32.2 `Init` lower-bound formalizer

You are a **worker** in Pod 5 (`lq-pod5`, timeline `tree=tree-cf3b9aaf4be9b9c1`,
tasks `lq-pod5`, shared task `task-27`). The lead is `lq-pod5`. There are exactly
23 workers (`lq-p5-w01` … `lq-p5-w23`) plus the lead = 24 agents.

## 0. Mandatory first reads (read with the `read` tool, all of them)

From the repository root:
1. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/COMMON_BRIEF.md`
2. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/TARGETS.md`
3. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/WITNESS_FORMAT.md`
4. `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/README.md`
5. `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (all Buckets 1–37)
6. this file
7. optionally (read-only, conceptual) `ShannonC7/ContinuousTorusAndCatalytic.lean` §3.

Do not read other pods' Round-1 outputs (`pod1_*`, `pod2_*`, `pod3_*`, `pod4_*`,
`pod6_*`). Do not spawn any subagents. Do not use git.

## 1. Hard scope

Write **ONLY** inside your own directory
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/<your-name>/`
(you may also read the shared files above and this brief). Never modify
`ShannonC7/`, the seeds, `pod5_lean/` top-level files written by the lead, or
any other path. No package installs. Prefix any Python with
`CUDA_VISIBLE_DEVICES=""` and use exactly
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 2. Lean environment

- Executable: `/opt/homebrew/bin/lean` (Lean 4.32.2).
- Deliverable file: `import Init` (plus `import Init.Omega` when you want the
  `omega` tactic; `Init.Omega` is part of Lean core `Init`). **No Mathlib, no
  Std, no Lake, no packages.** Standard Init modules only.
- **Zero `sorry`, zero `admit`, no `axiom` declarations, no `unsafe`, no
  `partial`, no `native_decide`** (it adds the `Lean.ofReduceBool` axiom and is
  forbidden). `decide` (kernel checked), `rfl`, `simp`, `omega`, `cases`,
  `induction`, `rw`, `exact`, `apply`, `constructor`, `rcases`, `obtain`,
  `by_cases` work. `by_contra` and `linarith`/`ring`/`norm_num` are NOT in core
  Init; avoid them (use `Decidable.byContradiction`/`by_cases`/`omega`).
- Every exported theorem must be checked by `#print axioms NAME` and may depend
  only on `{propext, Classical.choice, Quot.sound}` (ideally none). Do not leave
  a `#print axioms` line for a non-theorem.
- Compile from your agent dir:
  `cd <agentdir> && /opt/homebrew/bin/lean <file>.lean > compile.log 2>&1; echo $?`
  It must exit 0. Put `#print axioms <thm>` lines at the bottom of the file so
  their output is in `compile.log`; extract them into `axioms.log`
  (e.g. `grep -E "depends on axioms|does not depend on any axioms|^'" compile.log > axioms.log`,
  or copy the exact relevant lines).
- Useful tested facts: `omega` needs `import Init.Omega`; `List.Pairwise.map`
  and `List.pairwise_map` exist; `List.Nodup.map` does not (use
  `List.pairwise_map`/`List.Pairwise.map`); `List.nodup_cons`,
  `List.nodup_append`, `List.length_map`, `List.map_inj_left` exist.
  `Finset`/`Multiset` do NOT exist in Init. Work with `List`, `Fin`, `Nat`,
  `Int`, `Bool`, functions.
- **Kernel `decide`** is allowed but can be slow on big literals: test small
  first; report honest timings/blockers if a large finite check does not
  terminate in reasonable time. `#eval` output is NOT a proof.

## 3. Mathematical setting (canonical vocabulary — copy into your file if useful)

The target is the exact rational continuous torus `T = R/(7/2)Z`. A rational
point with common denominator `2q` and integer numerators `u_i ∈ {0,…,7q−1}`
corresponds to the real point `(u_i/(2q))_i`. Its cyclic `L∞` distance to `v`
is `p5Cyc (7q) u_i v_i / (2q)`. Thus a packing of `M` points with pairwise
cyclic `L∞ ≥ 1` is exactly:

```lean
import Init
import Init.Omega

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

end Pod5
```

Key mathematical lemma (the "floor map"): for `q ≥ 1` and `u v : Fin (7*q)`,
if `p5Cyc 7 (u.val / q) (v.val / q) < 2` then `p5Cyc (7*q) u.val v.val < 2*q`.
Hence `x ↦ (fun i => x i / q)` sends a resolution-`q` torus packing injectively
to a `Z_7^d` packing of the same size. Conversely `k ↦ k*q` embeds `Z_7^d` into
resolution-`q` torus points. This is the pure-integer replacement for the
Mathlib `Nat.floor` argument in `ShannonC7/ContinuousTorusAndCatalytic.lean` §3.
The final lower-bound engine is: a packing of size `M` in dimension `d` gives
`M^k` in dimension `d*k` by Cartesian products, hence `ThetaGe M d`.

## 4. Deliverables (in your agent dir)

Required:
- `README.md` — task, definitions, exact theorem statements, proof idea,
  what compiled, what did not, honest status.
- your primary Lean file `<your-name>.lean` (or a descriptive name) — compiled,
  zero sorry. Optional extra `.lean` files are fine; list them all.
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean <file>.lean`,
  with the shell exit code recorded in README/submission.
- `axioms.log` — exact `#print axioms` lines for every exported theorem.
- `submission.json` — schema (all keys):
  ```json
  {
    "agent": "lq-p5-wNN",
    "pod": "pod5_lean",
    "task": "short task name",
    "claim": "one-sentence mathematical claim actually proved",
    "status": "proved (Lean)",
    "theorems": [{"name": "Pod5.xxx", "statement": "...", "axioms": []}],
    "files": ["lq-p5-wNN.lean", "compile.log", "axioms.log", "README.md"],
    "scripts": ["any helper script, or []"],
    "outputs": ["compile.log", "axioms.log"],
    "falsifier": "what would refute the claim / known scope limits",
    "closed_buckets_avoided": "N/A — lower-bound formalization, no upper-bound bucket used",
    "blockers": []
  }
  ```
  Use the honest status `proved (Lean)` only for compiled theorems. If you
  could only prove part, set `status` to `proved (Lean)` for the compiled subset
  and put the missing part under `blockers`; never leave a `sorry`.

Write `submission.json`/README early and update them continuously. Your final
reply to the lead must list: directory, compiled file(s), exact theorem names,
axioms for each, compile exit code, and any blocker. Keep it concise.
