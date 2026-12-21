# p5-w02 — Lovász upper-bound & upper-atlas inventory

**Worker:** `p5-w02` (Pod 5, Lean 4 formalizer & lemma library)  
**Assignment:** inventory `ShannonC7/Lovasz.lean`, `LovaszC7.lean`, `CubicBounds.lean`,
`Haemers.lean`, `NonPerronBarrier.lean`, and extract a compilable Mathlib-only
`UpperArithmetic.lean` with at least two genuine exact-arithmetic theorems.

**Status:** `proved (Lean)` for the exact arithmetic theorems in `UpperArithmetic.lean`;
the module inventory is documentation citing already-compiled declarations.
`is_candidate = false`, `gate_passed = false` (this is not a Species 1/2 candidate and
makes no new claim about Θ(C₇)).

## Deliverables in this directory

| File | Role |
| :--- | :--- |
| `submission.json` | machine-readable submission record |
| `README.md` | this report |
| `inventory.json` | schema-conformant inventory of the five upper-bound modules |
| `UpperArithmetic.lean` | standalone Mathlib-only exact-arithmetic module (11 theorems) |
| `UpperArithmetic.lean.compile.log` | exact compile command, output, `exit_code=0`, `#print axioms` |

## Inventory summary (documentation, not new proof)

Total source: 1,587 lines; 77 declarations (15 defs, 42 theorems, 18 lemmas,
2 structures), of which 57 are public and 20 private.

| Module | Lines | Def / Thm / Lemma / Struct | Public role |
| :--- | ---: | :--- | :--- |
| `ShannonC7.Lovasz` | 398 | 6 / 10 / 1 / 1 | `LovaszCert` Kronecker-multiplicative SDP certificate; umbrella bridge; exact C₅ = √5 |
| `ShannonC7.LovaszC7` | 560 | 4 / 4 / 8 / 0 | `lovaszThetaC7`, Fourier certificates for all odd cycles & complements; `c7_upper_lovasz`, `c7_compl_upper_lovasz` |
| `ShannonC7.CubicBounds` | 247 | 2 / 8 / 9 / 0 | minimal cubic `t³+7t²−49t+49`; zero-π rational enclosure `< 3317667207395/10¹²`; Galois unattainability |
| `ShannonC7.Haemers` | 185 | 1 / 9 / 0 / 1 | `IsFittingMatrix`, Kronecker rank bound, field-agnostic minrank bound; C₇ fitting rank ≥ 4 |
| `ShannonC7.NonPerronBarrier` | 197 | 2 / 11 / 0 / 0 | cubic irreducibility, conjugate root β < −11, ϑ(C₇)^d is not Perron / not a dominant integer-matrix eigenvalue |

Key reusable interfaces (details and exact signatures are in `inventory.json`):

- `ShannonC7.LovaszCert` + `shannonCapacity_le_of_cert`: any PSD matrix `W` with
  `W_ij = 0` on non-edges, `W_ii ≤ 1`, and `W − βJ ⪰ 0` gives `Θ(G) ≤ β⁻¹`.
  `LovaszCert.prod` and `LovaszCert.pow` give automatic strong-product closure;
  `LovaszCert.ofOrthonormalRep` is the umbrella bridge.
- `c7_upper_lovasz : Θ(C₇) ≤ lovaszThetaC7` and
  `c7_compl_upper_lovasz : Θ(C₇ᶜ) ≤ 1 + sec(π/7)` are the certified upper endpoints.
- `lovaszThetaC7_lt_of_cubic_pos` + `c7_upper_rational` give a zero-π rational
  upper bound; `c7_lovasz_unattainable` proves strict inequality at every finite power.
- `shannonCapacity_le_haemers_rank` is the arbitrary-field minrank upper bound;
  `haemers_minrank_c7_ge_four` is a barrier (minrank cannot go below 4 on C₇).
- `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow` is the formal non-Perron
  obstruction for integral dominant-eigenvalue certificates.

Caveat: `CubicBounds` privately writes `cubicPoly`/`cubicPoly_irreducible`, and
`NonPerronBarrier` re-proves the same polynomial publicly as
`lovaszCubicPoly`/`lovaszCubicPoly_irreducible` (deduplication opportunity for
future formalization).

## Lean module `UpperArithmetic.lean` — proved (Lean)

Standalone Mathlib-only module (no `ShannonC7` imports); imports
`Mathlib.Data.ZMod.Basic` and the `NormNum`, `Ring`, `Linarith` tactics.
No `sorry`, `admit`, custom `axiom`, `native_decide`, `partial`, or `unsafe`.
Eleven kernel-checked exact-arithmetic theorems:

1. `UpperArithmetic.upper_den_eq_power` — `(1000000000000 : ℕ) = 10 ^ 12`.
2. `UpperArithmetic.upperQ_gt_three` — `3 < 3317667207395 / 10^12` in `ℚ`.
3. `UpperArithmetic.upperQ_lt_four` — `3317667207395 / 10^12 < 4` in `ℚ`.
4. `UpperArithmetic.upperQ_cubic_pos` — `0 < q³ + 7q² − 49q + 49` at
   `q = 3317667207395 / 10^12` (direct `hp` certificate for
   `lovaszThetaC7_lt_of_cubic_pos`).
5. `UpperArithmetic.cubic_numerator_eq` — exact cleared numerator
   `N³ + 7N²D − 49ND² + 49D³ = 27561653810580127043154875` for
   `N = 3317667207395`, `D = 10^12`.
6. `UpperArithmetic.cubic_numerator_pos` — positivity of that integer numerator.
7. `UpperArithmetic.lovasz_cubic_change_of_variables` — the cleared Möbius
   substitution identity `t = 7c/(1+c)` mapping `8c³ − 4c² − 4c + 1` to
   `t³ + 7t² − 49t + 49`, with exact factor 49.
8. `UpperArithmetic.lovasz_cubic_discriminant` — cubic discriminant
   `7²(−49)² − 4(−49)³ − 4·7³·49 − 27·49² + 18·7·(−49)·49 = 392²`.
9. `UpperArithmetic.lovasz_cubic_ivt_bracket` — exact values `f(−12) = −83` and
   `f(−11) = 104`, the sign bracket for `exists_lovaszCubic_root_lt_neg_eleven`.
10. `UpperArithmetic.cubic_mod_three_only_trivial_zero` — the homogeneous mod-3
    cubic form has only the trivial zero over `ZMod 3` (the finite-field engine
    behind rational-root-freeness).
11. `UpperArithmetic.haemers_rank_square_threshold` — `10 ≤ r² → 4 ≤ r` for
    `r : ℕ` (arithmetic endgame of `haemers_minrank_c7_ge_four`).

### Compile evidence

Run from the lead-owned `pod5_lean/staging`:

```
$ lake env lean .../workers/p5-w02/UpperArithmetic.lean
```

The captured log `UpperArithmetic.lean.compile.log` ends in `exit_code=0` and
prints `#print axioms` for all 11 theorems. Every dependency is contained in
`{propext, Classical.choice, Quot.sound}`; in particular there is no `sorryAx`.
An initial draft used `decide` on the mod-3 statement with free variables `x y` in
the conclusion; Lean rejected it (`Expected type must not contain free variables`).
The final statement quantifies `∀ x y : ZMod 3` inside the goal, matching the
source proof, and compiles cleanly.

### What is proved vs. what is only documented

- **Proved (Lean):** the 11 exact arithmetic statements above, by kernel-checked
  `norm_num` / `ring` / `decide` / `omega` / `Nat.mul_le_mul` proof terms.
- **Documented only (inventory):** signatures, counts, dependency structure and
  reuse notes for the 77 declarations of the five source modules. These cite
  existing compiled declarations; no new graph-theoretic theorem is proved in
  this worker directory.
- **Not claimed:** no improvement to the Θ(C₇) corridor, no new upper-bound
  engine, no gate-passing candidate. No closed bucket is re-proposed; the
  nearest map buckets are 3 (PSD/ϑ) and 16 (Haemers/submodular rank), which these
  modules already record as proved barriers/endpoints rather than new candidates.

## Prior-art / search notes

- `grep` over `ShannonC7/` confirmed the declarations are used across
  `ComplementDuality`, `FinitePowerUpper`, `StructuralBounds`, `ConicSubmultCollapse`,
  `AsymptoticSpectrumProbe`, `ContinuousTorusAndCatalytic`, `MinrankLower`,
  `HigherOrderPartitionRank`, `Stage21Records`, `Stage21C2Records`, and
  `Tests/UpperTests.lean`; the same grep confirmed no duplicate public names for
  the declarations extracted into `UpperArithmetic.lean`.
- `scripts/archive_search.py` is broken in this macOS workspace because
  `scripts/archive_search.py` and `scripts/archive_index.py` hardcode
  `/home/callard/shannon`. A path-patched in-process invocation against the local
  workspace index returned 8 prior-art hits (source modules, `Tests/UpperTests.lean`,
  `verify/e2e_audit.lean`, `research/02_discovery_stages/stage20/lean_proto/Stage20C1.lean`),
  consistent with the grep results. Environment note: the first patched
  `archive_index.ensure_synced` call rebuilt the gitignored
  `memory/ARCHIVE_INDEX.sqlite` with the stale hardcoded scan roots (0 files);
  I immediately re-ran `full_rebuild` with the corrected workspace roots, restoring
  it to 6,870 files / 135,216 chunks / 384.88 MB. No source or protected files
  were modified.

## Hygiene

All deliverables were written only under
`runs/round1/pod5_lean/workers/p5-w02/`. No `ShannonC7/`, `lakefile.toml`,
`lake-manifest.json`, `memory/WORKING_STATE.md`, or other protected paths were
edited; no git commit/push/switch/restore was run; `scratch/` was not used and
no `__pycache__` was created. The only out-of-worker write was the accidental
gitignored archive-index rebuild described above, immediately restored.
