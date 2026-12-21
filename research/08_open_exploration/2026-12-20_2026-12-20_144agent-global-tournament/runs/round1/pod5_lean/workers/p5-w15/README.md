# p5-w15 — Power lower bounds for Shannon capacity (`PowerLowerBound.lean`)

**Worker:** `p5-w15` (Pod 5, Lean 4 formalizer & lemma library)
**Status:** `proved (Lean)`
**Candidate:** no (`is_candidate=false`, `gate_passed=false`) — this is reusable
lower-bound infrastructure, not a Species 1/2 candidate and not a new
$\Theta(C_7)$ upper bound.

## What is proved in Lean

File `PowerLowerBound.lean` imports `Mathlib` and `ShannonC7.Defs` and proves
five new declarations in namespace `ShannonC7`:

1. `ShannonC7.indepNum_pow_le_strongPow`:
   ```lean
   theorem indepNum_pow_le_strongPow {V : Type u} [Fintype V] (G : SimpleGraph V) :
       ∀ d : ℕ, G.indepNum ^ d ≤ (strongPow G d).indepNum
   ```
   Base `d = 0`: `strongPow G 0 = ⊥` on `StrongPowV V 0 = PUnit`, whose
   independence number is 1 (`Finset.univ` is independent and has card 1).
   Inductive step: `pow_succ'`, `Nat.mul_le_mul_left`, `indepNum_mul_le G
   (strongPow G d)`, and `strongPow G (d+1) = G ⊠ strongPow G d` definitionally.

2. `ShannonC7.exists_indepSet_card_pow`:
   ```lean
   theorem exists_indepSet_card_pow {V : Type u} [Fintype V] (G : SimpleGraph V) (d : ℕ) :
       ∃ s : Finset (StrongPowV V d),
         (strongPow G d).IsIndepSet (s : Set (StrongPowV V d)) ∧
           s.card = G.indepNum ^ d
   ```
   Obtained by taking a maximum independent set in `strongPow G d` (card
   `(strongPow G d).indepNum`) and shrinking it with
   `Finset.exists_subset_card_eq` to card `G.indepNum ^ d` (using theorem 1);
   subsets of independent sets are independent. For `d = 0`, take `Finset.univ`.

3. `ShannonC7.indepNum_le_strongPow_pow_root`:
   ```lean
   theorem indepNum_le_strongPow_pow_root {V : Type u} [Fintype V] (G : SimpleGraph V)
       {d : ℕ} (hd : 0 < d) :
       (G.indepNum : ℝ) ≤ ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ))
   ```
   The `d`-th root form of theorem 1:
   `((G.indepNum : ℝ)^d)^(1/d) = G.indepNum` because `G.indepNum ≥ 0` and
   `d ≠ 0`, then apply `Real.rpow_le_rpow`.

4. `ShannonC7.shannonCapacity_ge_indepNum`:
   ```lean
   theorem shannonCapacity_ge_indepNum {V : Type u} [Fintype V] (G : SimpleGraph V) :
       shannonCapacity G ≥ (G.indepNum : ℝ)
   ```
   The basic lower bound `α(G) ≤ Θ(G)`. It is derived from the library lemma
   `le_shannonCapacity_of_indepSet` applied at `d = 1` to the independent set
   in `strongPow G 1` supplied by theorem 2 (`s.card = G.indepNum ^ 1`).
   A distinct name is used because `ShannonC7/LinearPrimeCayley.lean` already
   contains an `indepNum_le_shannonCapacity` theorem (not imported by
   `ShannonC7.Defs`; that proof uses `strongPowOneIso`); importing both modules
   therefore stays clash-free.

5. `ShannonC7.indepNum_rpow_le_shannonCapacity`:
   ```lean
   theorem indepNum_rpow_le_shannonCapacity {V : Type u} [Fintype V] (G : SimpleGraph V)
       {d : ℕ} (hd : 0 < d) :
       (G.indepNum : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G
   ```
   The weaker root corollary (`α(G)^(1/d) ≤ Θ(G)` for `d > 0`): if
   `α(G) = 0` the left side is `0 ≤ shannonCapacity G` by
   `shannonCapacity_nonneg`; otherwise `α(G) ≥ 1` and
   `α(G)^(1/d) ≤ α(G)^1 = α(G) ≤ Θ(G)` by
   `Real.rpow_le_rpow_of_exponent_le` and theorem 4.

The sharp finite-power statement is theorem 1/3 (`α(G)^d ≤ α(G^⊠d)`, hence
`α(G) ≤ α(G^⊠d)^(1/d) ≤ Θ(G)`). The statement in item 5 is the weaker
`α(G)^(1/d) ≤ Θ(G)` requested as an alternative in the assignment; it is
included with that distinction documented.

## Compile evidence

- Checked from `pod5_lean/staging` with `lake env lean` (no `lake build`,
  no cache get, no writes to `staging/`).
- Log: `PowerLowerBound.lean.compile.log`
- `exit_code=0`
- `#print axioms` for all five declarations:
  ```
  'ShannonC7.indepNum_pow_le_strongPow' depends on axioms: [propext, Classical.choice, Quot.sound]
  'ShannonC7.exists_indepSet_card_pow' depends on axioms: [propext, Classical.choice, Quot.sound]
  'ShannonC7.indepNum_le_strongPow_pow_root' depends on axioms: [propext, Classical.choice, Quot.sound]
  'ShannonC7.shannonCapacity_ge_indepNum' depends on axioms: [propext, Classical.choice, Quot.sound]
  'ShannonC7.indepNum_rpow_le_shannonCapacity' depends on axioms: [propext, Classical.choice, Quot.sound]
  ```
- No `sorry`, `admit`, custom `axiom`, `native_decide`, `partial`, `unsafe`,
  or metaprogramming tricks are used anywhere in the module.

## Prior-art search notes

- Grep over `ShannonC7/` confirmed:
  - `ShannonC7/Fekete.lean`: `strongPow_indepNum_mul_le` proves
    `α(G^⊠m) * α(G^⊠n) ≤ α(G^⊠(m+n))` (the additive splitting form), and
    `ShannonC7/Defs.lean`: `indepNum_mul_le` proves
    `α(G) * α(H) ≤ α(G ⊠ H)`.
  - `ShannonC7/UniversalSOSAndTensorBarriers.lean` contains an inline local
    induction proving the `C_7`-specific instance
    `((strongPow C7 m).indepNum)^d ≤ (strongPow C7 (m*d)).indepNum`; the new
    `indepNum_pow_le_strongPow` is the general base-graph statement
    `α(G)^d ≤ α(G^⊠d)`.
  - `ShannonC7/LinearPrimeCayley.lean` already proves
    `indepNum_le_shannonCapacity : (G.indepNum : ℝ) ≤ shannonCapacity G`
    via `strongPowOneIso`; the new `shannonCapacity_ge_indepNum` is an
    independent proof via `le_shannonCapacity_of_indepSet` and the constructed
    independent set, with a non-clashing name.
- `scripts/archive_search.py "independence number power lower bound strong power" --lean`
  was attempted with `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, but the
  script is broken in this macOS workspace: `scripts/archive_index.py` hardcodes
  `REPO_ROOT = Path("/home/callard/shannon")` and fails creating
  `.agents/state/archive_index.lock`. The pod lead confirmed this is a known
  environment breakage; grep over `ShannonC7/` was used instead.

## Not attempted / limitations

- Optional stretch (root-product bound for `d, e > 0`: product of root lower
  bounds ≤ Θ(G)) was **not attempted**, as permitted by the assignment.
- This module does not modify or improve the certified $\Theta(C_7)$ corridor;
  it is pure reusable lower-bound infrastructure and introduces no candidate
  against the master obstruction map (Buckets 1–28).
- No external claims or numerical estimates are made here.

## Files

- `PowerLowerBound.lean` — Lean 4 source (imports `Mathlib`, `ShannonC7.Defs`).
- `PowerLowerBound.lean.compile.log` — exact command, output, `exit_code=0`.
- `submission.json` — machine-readable submission record.
- `README.md` — this file.
