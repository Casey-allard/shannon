# Pod 5 (Lean 4 formalizer & lemma library) — Round-1 report

- Timeline `tree=c5f2cc0dd3e255de`; tasks `pod5-lean`; shared task `task-5`.
- Pod lead: `pod5-lean`; members: 24 = lead + exactly 23 spawned direct workers
  `p5-w01`..`p5-w23` (roster in `ROSTER.json` / `ROSTER.md`). No worker spawned
  any further agent. No cross-pod reads before the hard sync.
- Round-1 deliverables complete at 2026-12-20 18:43 EST (well before 21:43 EST).

## Deliverable checklist

- [x] Unique worker directories for all 24 members under `workers/<name>/`, each
  with `submission.json`, `README.md`, and at least one `.lean` file plus its
  exact `<file>.compile.log`.
- [x] `LEAN_INVENTORY.json` and `LEAN_INVENTORY.md` at pod root: 25 compiled
  Lean files, declaration names, 262 `#print axioms` checks (all allowed
  `{propext, Classical.choice, Quot.sound}`), 437 reusable existing definitions
  and 764 reusable existing theorems extracted from the 8 inventory workers
  (`p5-w01`..`p5-w08`), exact log paths, staging build logs, hygiene scan.
- [x] Scratch staging tree `staging/` under the pod directory only; repository
  `ShannonC7/`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`,
  `papers/`, `RESULTS.md`, `memory/`, and other pods untouched.
- [x] Concise report to root with compiled lemmas and blockers (this file +
  final agent message).
- [x] No commits/pushes; no `__pycache__`; no ELF binaries outside `.lake`;
  repository `scratch/` contains only `.gitkeep`.

## Compiled staging build

- `staging/` is a scratch copy of `lakefile.toml`, `lake-manifest.json`,
  `lean-toolchain`, and the read-only `ShannonC7/*.lean` sources.
- `lake exe cache get` fetched the Mathlib v4.32.2 olean cache: 8,639 files,
  `cache_exit=0` (`logs/mathlib_cache_get.log`).
- Lead-built staged read-only modules (13): `Defs`, `CycleC7`, `Decimal`,
  `TrieVerifier`, `Fekete`, `Lovasz`, `LovaszC7`, `CubicBounds`, `Haemers`,
  `NonPerronBarrier`, `SmallPowers`, `StructuralBounds`, `ComplementDuality`.
  Logs: `logs/staging_build_defs_cycle.log` (2046 jobs),
  `logs/staging_build_upper_fekete.log` (2740 jobs),
  `logs/staging_build_structural_complement.log` (2746 jobs), all `build_exit=0`.
- `staging/.gitignore` excludes generated `.lake/` (~7.5 GB) and `.tmp/` from git;
  staging is retained for post-sync formalization. The repository-root `scratch/`
  stays empty (`.gitkeep` only).
- Lead `LeadRepoAxiomAudit.lean` imports 9 staged repository modules and confirms
  all 16 audited public repository theorems depend only on
  `{propext, Classical.choice, Quot.sound}`.

## Compiled lemmas (25 files, all exit_code=0, all sorry-free)

All names below are declared in the named scratch module; full declaration lists,
axiom lines, and log paths are in `LEAN_INVENTORY.md` §1 and
`LEAN_INVENTORY.json` `compiled_files`.

- **p5-lead** `LeadAggregate.lean`: `lead_c7_indepSet`,
  `lead_c7_indepNum_ge_three : 3 ≤ C7.indepNum`,
  `lead_c7_indepNum_eq_cycleGraph_indepNum`. `LeadRepoAxiomAudit.lean`: axiom
  audit of 16 existing repository theorems.
- **p5-w01** `DefsSmoke.lean`: 7 new strong-product adjacency/slice theorems
  (`strongProd_adj_iff_of_fst_adj`, `strongProd_isClique_product`,
  `strongProd_isIndepSet_fst_slice`, …).
- **p5-w02** `UpperArithmetic.lean`: 11 exact-arithmetic theorems from the upper
  atlas (Lovász cubic, rational upper bound `3317667207395/10^12`, discriminant,
  mod-3 trivial-zero, Haemers rank threshold).
- **p5-w03** `StructuralScratch.lean`: `indepNum_strongPowPi_bot`,
  `shannonCapacity_le_card`, `shannonCapacity_bot_eq_card`,
  `shannonCapacity_top_eq_one`, plus helper lemmas.
- **p5-w04** `FinitePowerArithmetic.lean`: 46 exact integer/rational theorems
  certifying the finite-power record chain and root comparisons.
- **p5-w05** `LowerHierarchyArithmetic.lean`: the full exact rational strict chain
  `Frontier < Portfolio < Tandon < ParityPeak < W2B < S3b < w18 < … < w26`
  and complement baseline/`s20` comparisons (81 declarations).
- **p5-w06** `SchurProduct2x2.lean`: 2×2 determinant/Hadamard inequalities
  (`det_hadamard_two`, `det_mul_le_det_hadamard_two`,
  `hadamard_posSemidef_two`, correlation `corr2` Schur-square formulas).
- **p5-w07** `RecordArithmetic.lean`: 34 exact record arithmetic theorems
  (pow 8/9/18/19/20 improvements, lift arithmetic, complement `7^(1/3)` brackets).
- **p5-w08** `SandwichArithmetic.lean`: 15 exact-rational sandwich/threshold
  theorems (canonical lower, rational upper, √5 bracket, complement improvement).
- **p5-w09** `StrongProductAlgebra.lean`: new strong-product units/isos
  (`strongProdBotRightIso`, `strongProdBotLeftIso`, `strongProdPUnitLeft`,
  `strongProdPUnitBotRight`) and public `strongPowPiCongr` with 10 consequence
  theorems (provenance to `Fekete`/`Defs` documented).
- **p5-w10** `StrongPowPiBasic.lean`: `strongPowPiZeroIndepNum`,
  `strongPowPiOneIso`, `strongPowPiSuccIso`/`Right`,
  `strongPowPiSuccIndepNum`/`Right`, `strongPowPiCongr`,
  `strongPowPiBotIndepNum`.
- **p5-w11** `IndependenceMonotonicity.lean`: `indepNum_anti_mono`,
  `strongPow_anti_mono`, `strongPowPi_anti_mono`,
  `shannonCapacity_anti_mono` (+ finite-power variant).
- **p5-w12** `SubmultCapacityUpper.lean`:
  `shannonCapacity_le_of_submult`, `pow_indepNum_le_of_submult`,
  `shannonCapacity_le_of_scratchSubmult`,
  `shannonCapacity_le_of_functional` (abstract submultiplicative upper-bound
  reduction; no `ComplementDuality` import needed).
- **p5-w13** `ComplementDualityAbstract.lean`: diagonal independent set
  `diag_isIndepSet`, `card_le_prod_compl_indepNum`,
  `AbstractSubmultFunctional`, `card_le_mul_val_compl`,
  `complement_duality_squeeze`, plus finite-cardinality corollaries.
- **p5-w14** `AntiblockingBodyAxioms.lean`: local `AntiblockingBodyFamily`
  (validity/nonneg/Kronecker/co-homomorphism), `seven_mul_le_one : 7*c*c' ≤ 1`,
  `complement_uniform_le_inv`, `complement_uniform_lt_474` (clean Target-(b)
  implication from the five-axiom structure; existence not claimed).
- **p5-w15** `PowerLowerBound.lean`: `indepNum_pow_le_strongPow`,
  `exists_indepSet_card_pow`, `indepNum_le_strongPow_pow_root`,
  `shannonCapacity_ge_indepNum`, `indepNum_rpow_le_shannonCapacity`.
- **p5-w16** `GateThresholdArithmetic.lean`: 48 exact rational gate-threshold
  theorems (√5 brackets at 12/15/18 digits, `vartheta` rational brackets and
  squares/cubes, `1+sec` brackets, complement-squeeze arithmetic, Species-1
  `(3/7)^d` baselines); Python mirror 40/40 exact Fraction checks PASS.
- **p5-w17** `SchurProduct2x2.lean`: standalone `PSD2`/`QForm2` closure under
  Hadamard product (`hadamard_psd2`, `psd2_entrywisePow`,
  `psd2_hadamardSquare`, Gram corollaries).
- **p5-w18** `GibbsKL.lean`: finite KL/Gibbs development (`klDiv_nonneg`,
  `klDiv_ge_one_sub_sum`, `entropy_nonneg`,
  `spectralFunctional_eq_klDiv_add_entropy`, `spectralFunctional_nonneg`,
  `klDiv_bernoulli_nonneg`).
- **p5-w19** `OrthonormalRepBound.lean`: pairwise-orthogonal linear independence,
  `card_le_euclidean_of_pairwise_orthogonal`, `OrthonormalRep.indepNum_le` and
  real form (standalone core of `Lovasz.lean` results).
- **p5-w20** `HaemersFiniteBound.lean`: finite fitting-matrix rank bound
  (`card_le_rank_of_fitting`, `indepNum_le_rank_of_fitting`,
  `rank_kronecker_le`, `indepNum_strongProd_le_rank_mul`).
- **p5-w21** `FractionalCliqueCover.lean`: finite fractional clique-cover
  duality bound and C7 specialization
  `cycle7_indepNum_le_seven_halves : α(C7) ≤ 7/2`.
- **p5-w22** `OddCycleIndependence.lean`: standalone
  `c7_indepSet_card_le_three`, `c7_indepNum_eq_three`,
  `cycleGraph7_indepNum_eq_three`.
- **p5-w23** `GraphComplementBasics.lean`: complement involution,
  clique/independent-set duality, `cliqueNum_compl_eq_indepNum`, `complIso`,
  11 declarations.

Honest novelty: `p5-w11`, `p5-w13`, `p5-w15`, `p5-w19`, `p5-w20`, `p5-w21`,
`p5-w22`, `p5-w23` re-prove or package results already present in read-only
`ShannonC7/` as self-contained staging modules; their READMEs cite the exact
existing declaration names. No new Θ(C7) bound or gate candidate is claimed by
Pod 5. No unverified prose was formalized.

## Blockers and caveats

- **Post-sync candidate queue:** at the time of writing, the root had not sent
  Pod 6 survivors, so no survivor-specific lemma was formalized. The compiled
  staging tree and inventory are ready; `p5-lead` remains available to formalize
  qualifying lemmas/reductions exactly when the root sends them.
- **Tooling limitation:** `scripts/archive_search.py` fails in this macOS
  workspace because it hard-codes `/home/callard/shannon` (`.agents/state` path);
  workers used grep over `ShannonC7/` and, in some cases, read-only local FTS5
  queries on `memory/ARCHIVE_INDEX.sqlite` as prior-art checks. This is a
  tooling/path mismatch, not a mathematical blocker.
- **Scope incident (gitignored):** `p5-w02` reported that a path-patched
  in-process archive lookup rebuilt the gitignored `memory/ARCHIVE_INDEX.sqlite`
  with stale roots (0 files), then immediately full-rebuilt it with corrected
  workspace roots (6,870 files / 135,216 chunks). No tracked or protected source
  file was modified; `git status` shows no changes outside the new
  `runs/` artifact tree.
- **Staging size:** `staging/` is ~7.5 GB because of the Mathlib v4.32.2 olean
  cache. It is gitignored inside `staging/.gitignore` and should not be committed
  wholesale; if post-sync work no longer needs local compilation, the root can
  archive the logs/source copies and drop `staging/.lake`.
- **Worker-level failed attempts (resolved):** first-draft Lean errors in
  `p5-w03`, `p5-w12`, `p5-w19`, `p5-w20`, `p5-w23` were fixed; final logs all
  have `exit_code=0` and zero `sorryAx`. No final file contains `sorry`, `admit`,
  `native_decide`, `partial`, `unsafe`, or a custom axiom.

## Post-report root update

- Root announced Gate v4 committed (Species-2 now requires P3, C4, P6 and lower-bound
  checks) and confirmed Pod 5 Round-1 staged Lean deliverables stay on track.
- Verified `staging/.gitignore` ignores `staging/.lake/` for git: `git add -n` would add
  191 Pod-5 files (~2.5 MB including inventories/logs/worker artifacts) and **0** files
  under `.lake/`. The 7.5 GB staging cache remains only as untracked local scratch for
  post-sync compilation and must not be committed.
