# p5-w03 — Structural bounds / complement duality / asymptotic spectrum inventory

**Worker:** `p5-w03` (Pod 5, Lean 4 formalizer & lemma library)
**Assignment:** Inventory `ShannonC7/StructuralBounds.lean`,
`ShannonC7/ComplementDuality.lean`, `ShannonC7/AsymptoticSpectrumProbe.lean`,
and compile a standalone `StructuralScratch.lean` with ≥2 new small theorems.
**Status:** `proved (Lean)` for the four scratch theorems; inventory is
documentation of existing compiled declarations (not new proofs).
**Candidate / gate:** none (`is_candidate=false`, `gate_passed=false`); nothing
here enters the Species 1/2 candidate pool.

## Files

- `inventory.json` — machine-readable inventory (schema from ORCHESTRATION.md).
- `StructuralScratch.lean` — standalone new Lean 4 theorems, imports only
  `ShannonC7.Defs`.
- `StructuralScratch.lean.compile.log` — exact compile log, `exit_code=0`, with
  `#print axioms` output.
- `submission.json` — evidence-contract manifest.
- `README.md` — this file.

## Environment / prior-art duplicate check

- Compiled under `pod5_lean/staging` with `lake env lean` (Mathlib v4.32.2
  olean cache and `ShannonC7/Defs.olean`, `CycleC7.olean` prebuilt by the lead).
  I did **not** run `lake build` or `lake exe cache get`, did not modify
  `ShannonC7/`, `staging/`, `lakefile.toml`, or `lake-manifest.json`.
- All searches were with the `grep` tool over `ShannonC7/` (including
  `ShannonC7/Tests/`), per the lead's note that `scripts/archive_search.py` is
  broken on this macOS workspace (hardcoded `/home/callard/shannon` root).
  I also confirmed the failure directly (it tries to create
  `/home/callard/shannon/.agents/state`).
- Duplicate check for the scratch theorem names/statements found no prior
  declaration. Related weaker test statements **do** exist and are not
  duplicated: `topGraph_shannonCapacity_le_one` /
  `top_shannonCapacity_le_one_via_haemers_zmod2` (only `≤ 1`) and
  `bot_shannonCapacity_le_card_via_haemers_rat` (only `≤ |V|`); the general
  functional `indepNum_le_shannonCapacity` exists in
  `ShannonC7/LinearPrimeCayley.lean` (not imported by the scratch file).

## Inventory summary (documentation)

| Module | Lines | Declarations (grep counts) |
| :--- | ---: | :--- |
| `ShannonC7/StructuralBounds.lean` | 3822 | 78 public `theorem`, 36 `private lemma`, 13 `def`, 12 `noncomputable def`, 25 `private def`, 2 `private noncomputable def`, 4 `structure`, 3 `instance` (total 173) |
| `ShannonC7/ComplementDuality.lean` | 112 | 5 `theorem`, 1 `structure` (total 6) |
| `ShannonC7/AsymptoticSpectrumProbe.lean` | 1056 | 11 public `theorem`, 15 `private lemma`, 3 `def`, 1 `noncomputable def`, 1 `private def`, 1 `structure` (total 32) |

Central content of `StructuralBounds.lean` (see `inventory.json` for the
definition/theorem signatures and summaries):

- **Part 1 — odd-cycle powers:** `cycleGraph_sliceDoubleCount`
  (`2 α(C_n ⊠ H) ≤ n α(H)`), `oddCycle_indepNum` (`α(C_{2k+1}) = k`), and the
  exact square formula `oddCycle_pow2_indepNum`
  (`α(C_{2k+1}^⊠2) = k² + ⌊k/2⌋ = ⌊k(2k+1)/2⌋`; `k=3` gives 10), with
  `oddCycle_pow2_indepNum_le/_ge/_eq_div`.
- **Part 2A — fractional clique cover:** `FracCliqueCover`,
  `fracCliqueCoverNum`, `FracIndepSet`, `fracIndepNum`, weak duality
  `fracIndepSet_le_fracCliqueCover`, `shannonCapacity_le_fracCliqueCoverNum`,
  product/power multiplicativity, lexicographic-blowup construction.
- **Part 2B — vertex-transitive exactness:** `IsVertexTransitive`,
  `fracCliqueCoverNum_eq_card_div_cliqueNum_of_vertexTransitive`
  (`χ̄_f(G) = |V|/ω(G)`), `shannonCapacity_mul_cliqueNum_le_card_of_vertexTransitive`,
  `oddCycle_cliqueNum`, `oddCycle_fracCliqueCoverNum`,
  `c7_fracCliqueCoverNum = 7/2`, `c7_compl_fracCliqueCoverNum = 7/3`, and the
  trig-free bounds `c7_upper_fracCliqueCover` / `c7_compl_upper_fracCliqueCover`.
- **Part 2C — complement Lovász identity:** `lovaszThetaOddCycle`,
  `lovaszThetaOddCycleCompl`, `lovaszThetaC7Compl = 1 + sec(π/7)`,
  `lovaszThetaOddCycle_mul_compl`, `lovaszThetaC7_mul_compl` (`= 7`),
  `c7_shannonCapacity_mul_compl_le` (`Θ(C₇)Θ(C₇ᶜ) ≤ 7`), and exact
  `ℚ(cos(π/7))` polynomial/cubic identities.
- **Part 2D — torus packing, cohomomorphism, blowups:** `torusBox`
  (`card = 2^d`), `c7Pow_isIndepSet_iff_pairwiseDisjoint_boxes`,
  `c7Pow_volume_bound` (`2^d α(C₇^⊠d) ≤ 7^d`),
  `c7Pow_isIndepSet_iff_linf_ge_two`, `shannonCapacity_mono_cohom`,
  `shannonCapacity_mul_le`, `card_le_prod_compl_indepNum`,
  `c7_prod_compl_shannonCapacity_ge_seven`, `shannonCapacity_cliqueBlowup`,
  `shannonCapacity_disjointBlowup`, `lexIndepBlowup`, `HasCliqueCover`, and the
  Rosenfeld equivalence pair
  `fracCliqueCoverNum_le_of_lexBlowup_cliqueCover` /
  `exists_lexBlowup_cliqueCover_of_fracCliqueCover`.
- **Part 3A — unified primal/dual SDP:** `lovaszTheta`, `schrijverTheta`,
  `SchrijverCert`, `schrijverTheta_le_lovaszTheta`, primal/dual bound lemmas,
  `indepNum_le_schrijverTheta`, `indepNum_le_lovaszTheta`.
- **Part 3B — Gilbert-32:** `gilbert32` (Hamming distance 1 or 2 on `{0,1}^5`),
  `gilbert32_sq_indep_twenty` (`20 ≤ α(G₃₂^⊠2)`),
  `gilbert32_schrijverTheta_eq_four`, `gilbert32_indep_four`,
  `gilbert32_schrijver_fails_submult` (`ϑ'(G₃₂)² = 16 < 20 ≤ α(G₃₂^⊠2)`),
  `gilbert32_lovaszTheta_eq` (`16/3`).
- **Part 3C — Haemers-27 / Schläfli-27:** `haemers27` (`srg(27,10,1,5)`),
  `schlafli27 = haemers27ᶜ`, `haemers27FittingMatrix` (rank ≤ 7 over any
  field; `= 7` in char 0), `haemers27_haemers_beats_lovasz` (`6 ≤ α ≤ Θ ≤ 7 < 9 = ϑ`),
  `schlafli27_exact` (`α = Θ = ϑ = 3`), `haemers27_schlafli27_gate_g3`
  (`Θ(H₂₇)Θ(S₂₇) ≤ 21 < 27 = ϑ(H₂₇)ϑ(S₂₇)`).
- **Part 3D — Bukh–Cox fractional Haemers:** `FracHaemersRep`,
  `fracHaemers`, `indepNum_mul_le_of_fracHaemersRep`,
  `shannonCapacity_le_fracHaemers`, `fracHaemers_le_rank_of_fitting`,
  `fracHaemers_oddCycle` and `fracHaemers_c7` (`= 7/2` in every
  characteristic), `lovaszThetaC7_lt_fracHaemers_c7` (`ϑ(C₇) < 7/2`).

`ComplementDuality.lean` packages `SubmultGraphFunctional` (`val`,
`ge_indepNum`, `submult`) and proves the bottleneck:
`complement_duality_bottleneck` (if `F(C₇) < ϑ(C₇)` then
`ϑ(C₇ᶜ) < F(C₇ᶜ)`), `c7_compl_lovaszTheta_le`,
`no_functional_le_lovaszC7Compl_beats_c7`, and
`no_functional_le_lovasz_beats_c7`.

`AsymptoticSpectrumProbe.lean` contains `LovaszCert.lexIndepBlowup` +
`lovaszTheta_lexIndepBlowup` (`ϑ(G[E_s]) = s ϑ(G)`), `ProjRep` with projector
lemmas and rank obstructions (`projRank_ge_lovaszTheta`,
`projRank_ge_fracHaemers`, `projRank_c7_ge_seven_halves`), the explicit
nonnegative primal `c7NonnegPrimal`, and the Schrijver collapse theorems
`pow_schrijverTheta_eq_of_nonneg_primal` and `c7_pow_schrijverTheta_eq`
(`ϑ'(C₇^⊠d) = ϑ(C₇)^d`), plus `vrana_vt_simplex_collapse`.

Cross-module dependency note: `ComplementDuality` imports `StructuralBounds`;
`AsymptoticSpectrumProbe` imports `Defs`, `Lovasz`, `LovaszC7`, `Haemers`, and
`StructuralBounds`; the public API surface is summarised in
`ShannonC7/Main.lean` (lines 54-166, 168 onward).

## What is newly proved in Lean (`StructuralScratch.lean`)

All four are public theorems in namespace `ShannonC7.Scratch`, use only
`ShannonC7.Defs` (plus Mathlib transitively), and were duplicate-checked by
grep. They are not in `ShannonC7/` under these statements.

1. `ShannonC7.Scratch.indepNum_strongPowPi_bot`
   ```
   (strongPowPi (⊥ : SimpleGraph V) d).indepNum = Fintype.card V ^ d
   ```
   Edgeless strong powers are edgeless, so their independence number is the
   full vertex count `|V|^d`. This is the exact volume baseline behind the
   torus/packing bound and `χ̄_f(⊥) = |V|`.
2. `ShannonC7.Scratch.shannonCapacity_le_card`
   ```
   shannonCapacity G ≤ (Fintype.card V : ℝ)
   ```
   The cardinality upper bound `Θ(G) ≤ |V|` from
   `strongPow_indepNum_le_card_pow`.
3. `ShannonC7.Scratch.shannonCapacity_bot_eq_card`
   ```
   shannonCapacity (⊥ : SimpleGraph V) = (Fintype.card V : ℝ)
   ```
   Exact capacity of the edgeless graph (attains the cardinality bound).
4. `ShannonC7.Scratch.shannonCapacity_top_eq_one`
   ```
   [Nonempty V] → shannonCapacity (⊤ : SimpleGraph V) = 1
   ```
   Exact capacity of the complete graph, via completeness of
   `strongPow ⊤ (m+1)` (private helper `strongPow_top_adj_succ`) and the
   singleton independent set at `d = 1`.

Compile evidence (`StructuralScratch.lean.compile.log`):

```
$ lake env lean .../workers/p5-w03/StructuralScratch.lean
'ShannonC7.Scratch.indepNum_strongPowPi_bot' depends on axioms: [propext, Classical.choice, Quot.sound]
'ShannonC7.Scratch.shannonCapacity_le_card' depends on axioms: [propext, Classical.choice, Quot.sound]
'ShannonC7.Scratch.shannonCapacity_bot_eq_card' depends on axioms: [propext, Classical.choice, Quot.sound]
'ShannonC7.Scratch.shannonCapacity_top_eq_one' depends on axioms: [propext, Classical.choice, Quot.sound]
exit_code=0
```

No `sorry`, `admit`, custom `axiom`, `native_decide`, `partial`, `unsafe`, or
metaprogramming. Kernel axioms are inside `{propext, Classical.choice,
Quot.sound}` for all four theorems.

## Failed / killed / non-claims

- First compile attempt failed on the private helper `strongPow_top_adj_succ`
  base case: `Subsingleton (StrongPowV V 0)` instance synthesis failed; fixed
  by using `Subsingleton.elim (show PUnit from u) (show PUnit from v)`. Final
  compile is clean `exit_code=0`.
- I tested the tempting strengthening `(G ⊠ Gᶜ).indepNum = Fintype.card V` and
  rejected it before writing Lean: it is false in general (for `G = P₃` one
  gets an independent set of size 4 > 3 in `P₃ ⊠ P₃ᶜ`). Only the existing
  lower bound `card_le_prod_compl_indepNum` is inventoried; no false general
  equality was added.
- No candidate, no asymptotic bound, and no claim about `Θ(C₇)` was changed or
  killed. The strict inequality `Θ(C₇) < ϑ(C₇)` remains open.
- Closed-bucket check: this is an inventory + tiny calibration lemma task; it
  re-proposes none of Buckets 1-28 (the inventory explicitly records the
  closed fractional clique-cover/Haemers/SDP engines and their exact values).

## Blockers

None. Staging Mathlib and `ShannonC7.Defs` were ready and the module compiled
on the second attempt with `exit_code=0`. Only environmental note:
`scripts/archive_search.py` cannot run in this macOS checkout due to its
hardcoded `/home/callard/shannon` paths; grep over `ShannonC7/` was used as
instructed by the lead.
