# p5-w07 — Verifier engines, complement/Cayley, and Stage 20/21/21C2 records inventory

**Worker:** `p5-w07` (Pod 5, Lean 4 formalizer & lemma library)
**Status:** `proved (Lean)` for `RecordArithmetic.lean`; inventory is documentation citing existing compiled theorems.
**Candidate:** no (`is_candidate=false`, `gate_passed=false`).

## Deliverables

| File | Purpose |
| :--- | :--- |
| `inventory.json` | Machine-readable inventory of the 10 assigned `ShannonC7` modules: role, line counts, declaration counts, key definitions/theorems, reusable patterns, data formats, cross-module notes. |
| `RecordArithmetic.lean` | Mathlib-only Lean 4 module with 34 exact `ℕ`/`ℚ`/`ℝ` arithmetic theorems about the record constants. No `sorry`, `admit`, custom axiom, `native_decide`, or `partial`. |
| `RecordArithmetic.lean.compile.log` | Exact captured output of `lake env lean`, including command line, `#print axioms`, and `exit_code=0`. |
| `submission.json` | Machine-readable submission record with theorem names, files, status, falsifier, and closed-bucket check. |
| `README.md` | This note. |

## What is proved in Lean (new)

`RecordArithmetic.lean` is independent of `ShannonC7/` and imports only Mathlib. All 34 theorems
were first checked for truth in Python (`python3 -B -W error`) and then proved by pure kernel
`norm_num` (or rewritten to `Real.rpow_inv_lt_iff_of_pos` + `norm_num` for the real-root forms).

- **Finite-power record improvements/gaps (`d = 8, 9, 18, 19, 20`)**:
  - `record_pow8_improvement : 12119 < 12143`
  - `record_pow9_hierarchy : 39652 < 39676 ∧ 39676 < 39684`
  - `record_pow18_improvement : 1638223423 < 1643048719`, `record_pow18_gap : … = 4825296`
  - `record_pow19_improvement : 5352795852 < 5359696580`, `record_pow19_gap : … = 6900728`
  - `record_pow20_improvement : 18184254657 < 18184849857`, `record_pow20_gap : … = 595200`
- **Exact lift arithmetic (weight × fibre size = record)**:
  - `record_pow8_lift_arithmetic : 359*28 + 341*5 + 8*(10+22) + 26*5 = 12143`
  - `record_pow9_s21_lift_arithmetic : … = 39676`
  - `record_pow9_s21c2_lift_arithmetic : 359*95 + 341*13 + 8*(64+37) + 26*13 = 39684`
  - `record_pow18_lift_arithmetic : 46990439*28 + 41253285*5 + 2504616*(10+22) + 8180458*5 = 1643048719`
  - `record_pow19_lift_arithmetic : 46990439*95 + 41253285*13 + 2504616*(64+37) + 8180458*13 = 5359696580`
- **Complement lower bounds (`ComplementLower` vs `Stage20Records`)**:
  - `complement_lower_s20_numerator_improvement : 2036699207167477 < 2056599295491104`
  - `complement_lower_s20_gap : 2056599295491104 - 2036699207167477 = 19900088323627`
  - `complement_lower_rat_strict_improvement` (the same strict inequality in `ℚ`)
  - fourth/fifth-power certificates: `complement_baseline_gt_bh_pow4`, `complement_baseline_gt_35_pow5`, `complement_s20_gt_bh_pow4`, `complement_s20_gt_35_pow5`, `complement_35_beats_bh`
  - real-valued root comparisons `bh_root_lt_complement_baseline`, `thirtyfive_root_lt_complement_baseline`, `bh_root_lt_complement_s20`, `thirtyfive_root_lt_complement_s20`.
- **`7^(1/3)` (linear capacity of `C₇ᶜ`) via exact integer cubes**:
  - `seven_cuberoot_rational_bracket : 19^3 < 7*100^3 ∧ 7*1000^3 < 1913^3`
  - `seven_cuberoot_upper_two : 7 < 2^3`
  - `complement_baseline_cube_gt_seven`, `complement_s20_cube_gt_seven`
  - real-valued forms `seven_cuberoot_lt_complement_baseline`, `seven_cuberoot_lt_complement_s20`, `nineteen_tenths_lt_seven_cuberoot`, `seven_cuberoot_lt_1913_thousandths`.
- **Stage-21 dual clique-cover pincer constants**: `paley_clique_cover_pincer_arithmetic` (re-certifies the four inequalities of `Stage21Records.paley_pincer_below_1109` in Mathlib-only arithmetic).

Compile result: `exit_code=0`. The 19 `#print axioms` lines show only
`{propext, Classical.choice, Quot.sound}` (some lift-identity theorems depend only on `propext`).
No errors or warnings were emitted.

Command used (from `pod5_lean/staging`):

```bash
# from pod5_lean/staging
lake env lean ../workers/p5-w07/RecordArithmetic.lean
```

## Inventory highlights (documentation, not new proofs)

All counts were parsed directly from the current sources; `declaration_counts` includes private/modifier-prefixed declarations, while `grep_E_total` is the literal ORCHESTRATION `grep -cE '^(theorem|lemma|def|structure|abbrev)'` line-start count (which misses modifier-prefixed declarations).

| Module | Lines | Declarations (total) | Public / private | Role in one line |
| :--- | ---: | ---: | ---: | :--- |
| `TrieVerifier.lean` | 832 | 71 | 52 / 19 | Explicit 7-ary trie + pure-kernel Boolean reflection checkers/soundness (mem, card, indep, disjoint, closed-neighbor counts, allWords/countIf). |
| `ValidTuple.lean` | 2289 | 172 | 157 / 15 | General `ValidTuple`/`Profile.star` product engine, `SplitTree` exponentiation, Trie7 constructor, 5D 367-vertex base gadget. |
| `HeteroLayered.lean` | 3212 | 192 | 182 / 10 | Heterogeneous multi-role/multi-port engines: `PortCore`/`AuxCode`/`AsymProfile`/`HeteroTree`/`HeteroDAG`, `PortSystem`, `LayeredTuple`, Trie7 constructors. |
| `LayeredSubstLower.lean` | 1079 | 80 | 80 / 0 | Separation-system `Realisation`/`Subst`/`Code`, explicit 7-letter tables S2a/S3b/K4a, Tandon `hetGao` heterogeneous product. |
| `ComplementLower.lean` | 468 | 62 | 12 / 50 | Baseline `C₇ᶜ` lower bound 2036699207167477/10^15 via `PartGadget` chain at d=140; C7ᶜ closeness and list checkers. |
| `ContinuousTorusAndCatalytic.lean` | 855 | 56 | 28 / 28 | Continuous real 7-torus equivalence, rational-grid circulant `circ7m`, exact catalytic capacity Θ(C7⊠C7ᶜ)=7, product bounds. |
| `LinearPrimeCayley.lean` | 1161 | 76 | 66 / 10 | Linear subspace capacity over prime Cayley graphs; Chevalley–Warning degree bound; Θ_lin(C7ᶜ)=7^(1/3) and linear/nonlinear gap. |
| `Stage20Records.lean` | 1970 | 140 | 23 / 117 | Stage-20 records: complement 2056599295491104/10^15 via champR8+S2a^6+S3b+K4a to d=6144; product ladders (74, 236, 17, 40, 320, 1280, …). |
| `Stage21Records.lean` | 2870 | 174 | 64 / 110 | Vertex-transitive/fibre/Paley quadratic lifts, co-normal collapse, strict vector coloring, symmetry obstructions, baseR5 C5-fibre lift, d=8 (12143) and d=9 (39676) records, dual clique-cover pincer. |
| `Stage21C2Records.lean` | 4054 | 228 | 52 / 176 | C5FiberIndep/disjoint-port reduction, order-8 symmetry and forced-33 obstructions, universal oriented Haemers/tournament-zero bounds, Cay41 refutation of Conj B2.3, P7-SEAL, d=9 (39684), d=18 (1643048719), d=19 (5359696580) records. |

**Reusable patterns and formats**

- `Trie7` data format: explicit 7-child constructors (`empty`, `leaf`, `node c0..c6`); fields checked with `memBool`, `card`, `isIndep`, `disjoint`, `closedNbrCount`, `countIf`, `allWords`. Used by `ValidTuple.ofTrie7` and the `HeteroLayered` constructors; later stages store large `Trie7` literals.
- Raw witness lists: `Vec3N`/`Vec4N`/`Vec8N` (and `Vec3N2`/`Vec4N2` copies) with computable `c7CloseNat`/`c7cCloseNat`/`c5CloseNat`, `pairwiseNoClose`/`crossNoClose`, and `rfl`-checked `_ok` lemmas. Sizes: `wC5C7c4List` 40, `wC7c4M17List` 17, `c7pow3C5List` 74, `wC5C7_4List` 236 (slices 49,46,46,46,49), `lift320List` 320, `w8F0..4` 28/5/10/22/5, `w9F0..4` 101/7/60/46/7, `c2w8F0..4` 28/5/10/22/5, `c2w9F0..4` 95/13/64/37/13.
- Product/lift engines: `ValidTuple.star` (4-profile), `HeteroGadget.asymProfile` / `HeteroDAG.eval` (6-profile), `LayeredTuple.upgradeProd`/`prod`, `PortSystem.prod`, `Realisation.multiSubst`/`hetGao`, and C5-fibre lifts with weights `(359,341,8,8,26)` (baseR5) and `(46990439,41253285,2504616,2504616,8180458)` (s15SepP0).
- Exact capacity bridges: `num^d ≤ den^d * |S|` integer power inequality, then `le_shannonCapacity_of_indepSet` or `ValidTuple.le_shannonCapacity_cycleGraph7_of_evalTree`.

Full per-module key signature tables and caveats are in `inventory.json`.

## What is only documentation / numerical / killed

- The inventory records existing compiled theorems and data formats; it does not add new proofs beyond the arithmetic in `RecordArithmetic.lean`.
- No candidates were entered or gated. Nothing was killed/refuted in this assignment.
- `scripts/archive_search.py` is broken in this macOS workspace: it hard-codes `REPO_ROOT=/home/callard/shannon`, which does not exist here, and fails while creating `.agents/state`; the local `memory/ARCHIVE_INDEX.sqlite` also had an empty `chunks` table when queried read-only. Prior-art checking was therefore done with the `grep` tool over `ShannonC7/` (and exact source inspection), as also noted by the lead. `grep` confirms no prior `RecordArithmetic` module exists in `ShannonC7/`.
- All arithmetic was independently verified in Python before the Lean proof; see the identities listed above.

## Environment / hygiene

All work was confined to
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/workers/p5-w07/`.
No protected file (`ShannonC7/`, `lakefile.toml`, `lake-manifest.json`, `memory/`, other pods) was modified. No git commit/push was run. Python was invoked with `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; no `__pycache__` was created; staging `lake env lean` was run read-only per ORCHESTRATION.md.
