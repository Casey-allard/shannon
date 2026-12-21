# qd-p5-w07 (Round 2, task-45) — exact 9×9 quotient decomposition of d10 M=134753 + Lean rectangle-union/decomposition-reduction theorem

**Pod:** Pod 5 (Lean 4.32.2 certification), Round 2
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Witness:** `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`, sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94` (matches expected; campaign shared verifier v1.1.0 `verified`).
**Status:** complete. All lead-claimed structure verified exactly in Python; generic Lean theorem compiled with `#print axioms` audit and accepted by the campaign verifier (`--rerun-lean`).

## 1. Exact decomposition (independently recovered from the witness)

The witness has `d=10`, `M=134753`, all points distinct in `Z7^10`, lexicographically sorted. There are **710** distinct first-half values and **710** distinct second-half values; the row/column fiber histograms are `{367:32, 359:327, 348:3, 341:5, 26:5, 19:3, 8:335}` and `{367:32, 359:327, 348:5, 341:3, 26:3, 19:5, 8:335}`. Grouping rows by identical fiber (column set) gives **9 row classes**, grouping columns by identical fiber (row set) gives **9 column classes**; the two families of tuple sets coincide exactly.

**Nine disjoint column classes** `C0..C8` in `Z7^5`, total **710** points, partition both the 710 first-half and the 710 second-half values:

| class | C0 | C1 | C2 | C3 | C4 | C5 | C6 | C7 | C8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| size | 32 | 327 | 5 | 3 | 3 | 5 | 290 | 26 | 19 |

**Row classes** `RC_i = C_{σ(i)}` with `σ = [0,1,3,2,5,4,6,7,8]` (lead's `RC=[C0,C1,C3,C2,C5,C4,C6,C7,C8]`), sizes `[32,327,3,5,5,3,290,26,19]`.

**Row fibers** `F0..F8` (lead formulas verified exactly as unions of classes), sizes `[367,359,348,341,26,19,8,8,8]`:

```
F0 = C0+C1+C2+C3 = 367   F1 = C0+C1 = 359       F2 = C0+C6+C7 = 348
F3 = C0+C6+C8    = 341   F4 = C7    = 26        F5 = C8       = 19
F6 = C2+C3       = 8     F7 = C2+C4 = 8         F8 = C3+C5    = 8
```

**Witness = disjoint union of 9 rectangles** `S = ⊔_{i=0..8} RC_i × F_i`:

| i | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RC_i size | 32 | 327 | 3 | 5 | 5 | 3 | 290 | 26 | 19 |
| F_i size | 367 | 359 | 348 | 341 | 26 | 19 | 8 | 8 | 8 |
| rectangle size | 11744 | 117393 | 1044 | 1705 | 130 | 57 | 2320 | 208 | 152 |

Sum `= 134753 = M`; the sorted materialized union equals the witness point list exactly (`134753` distinct points, all in `Z7^10`). Every row in `RC_i` has row fiber exactly `F_i`.

## 2. Exact verification (all integer arithmetic, no floats)

- **18 factor sets are packings** (`RC0..RC8`, `F0..F8`): brute-force unordered cyclic-Chebyshev pair checks, **346,574** pairs total, 0 conflicts. (Pair counts: RC 496, 53301, 3, 10, 10, 3, 41905, 325, 171; F 67161, 64261, 60378, 57970, 325, 171, 28, 28, 28.) The 18 named sets contain 16 distinct sets (`F4 = RC7 = C7`, `F5 = RC8 = C8`).
- **All 36 rectangle-pair separations**: both row and column cross-conflict counts computed exactly for every pair `i<j`; each pair has exactly one separating side (never both): **26 row-separated, 10 column-separated**. Chosen-side pair checks total **75,977** (= minimum); total cached side-condition pair checks `346,574 + 75,977 = 422,551`. All 36 row/column tables (pairs, conflicts, chosen side) are in `certificate_data.json["pair_separation"]`.
- **Disjointness**: row classes `RC_i` are pairwise disjoint (0 intersections); column factors `F_i` intersect for 13 pairs, but all rectangles are disjoint via the row side. Each pair has a disjoint factor.
- **Containment relations** (verified; included in `certificate_data.json["containment"]`):
  - `RC_i ⊆ F_a`: RC0→{0,1,2,3}; RC1→{0,1}; RC2→{0,6,8}; RC3→{0,6,7}; RC4→{8}; RC5→{7}; RC6→{2,3}; RC7→{2,4}; RC8→{3,5}.
  - `F_i ⊆ F_a`: nontrivial strict containments are `F1 ⊂ F0`, `F4 ⊂ F2`, `F5 ⊂ F3`, `F6 ⊂ F0`; the rest only contain themselves (`F0→{0}`, `F2→{2}`, `F3→{3}`, `F7→{7}`, `F8→{8}`).
- **Index maps**: `point_to_rectangle`, `rectangle_left_index`, `rectangle_right_index` reconstruct all 134,753 witness points exactly; rectangle counts in witness order are `[11744,117393,1044,1705,130,57,2320,208,152]`; `class_index_of_value` covers all 710 class values.
- **Packings by rectangle lemma**: within each rectangle both factor sets are packings; between rectangles the chosen side is cross-independent; rectangles are disjoint. Hence the 134,753-point `d=10` set is an exact packing (no O(M²) `d=10` enumeration needed; the shared verifier's two independent `d=10` methods also report 0 conflicts).

**Evidence files**
- `analyze_d10_M134753_structure.py` exit 0, empty stderr → `analysis_output.txt`/`analyze_stdout.txt`, `structure_report.json`, `certificate_data.json` (sha256 `7bcd68ce38de391e8db487e8298cef8388e0b1d97824f72cbf17c483a90fcd77`, 1,300,990 bytes).
- `verify_M134753_certificate_standalone.py` exit 0, empty stderr, **490/490 checks, RESULT: VERIFIED** (`standalone_verification.json/.txt`); shares no code with the analyzer.
- Campaign shared verifier v1.1.0 on witness: `status: verified`, `accepted: true` (`shared_verifier_M134753.json/.log`).
- Campaign verifier on `lean_manifest.json --rerun-lean`: `lean_module verified`, 0 failed checks (`verifier_result_rerun.json/.log`).

## 3. Lean 4.32.2 deliverable

`qd-p5-w07.lean` (sha256 `2dccb3dc032a0cb9ff9a2659e71706010fa44344fe654ca603e55a0173302646`), standalone `import Init`, namespace `Pod5W07R2`, no `#eval`/`native_decide`/`sorry`/`admit`/custom axioms; static scan clean. **32 exported declarations**, compile command `/opt/homebrew/bin/lean qd-p5-w07.lean`, exit code **0**, `compile.log` holds all 32 `#print axioms` lines; axiom union over all declarations is exactly `{propext, Classical.choice, Quot.sound}` (four helper lemmas depend on no axioms; the rest subsets).

Main results:
- `Pod5W07R2.blocksPoints_packing` / `rectangleUnion_packing`: generic rectangle-union packing criterion for `Z7^(d1+d2)` — every factor is a packing, every distinct rectangle pair is separated in one half by cross-independence, every distinct pair has a disjoint factor, and the block list is `Nodup`; then `blocksPoints bs` is a `Packing (d1+d2)` of length `blocksWeight bs = ∑ |A_i|·|B_i|`.
- **Round-2 decomposition reduction**: `decomposition_packing` and `decomposition_packing_length` — a duplicate-free point list `S : List (Z7Point (d1+d2))` with the same members as `blocksPoints bs` is itself a packing (with the exact length count).
- Helper reductions: `packing_subset`, `packing_of_mem_iff`, `crossIndep_mono_left/right`, `crossIndep_append_left/right` (useful with the `RC_i ⊆ F_a` / union-of-classes containments above).
- Supporting product lemmas: `cat`, `conflict_cat_iff`, `prodZ7_packing`, `prodZ7_cross`, `prodZ7_disjoint`, `prodZ7_length`, `prodZ7_nodup`, `blocksPoints_length`, `blocksPoints_mem_iff`.

Scope note: `M=134753` is below the certified-baseline threshold (`root ≈ 3.258020737`, threshold `135093`); this is a structural/Lean-certification result, not a lower-bound improvement.

## 4. Files

| File | sha256 | Purpose |
|---|---|---|
| `qd-p5-w07.lean` | `2dccb3dc...` | Lean module, 32 theorems |
| `compile.log` / `compile.stderr` | `e8a5701b...` / empty | compile output incl. `#print axioms` |
| `axioms.log` | `361c1d55...` | parsed axiom audit |
| `exit_code.txt` | `9a271f2a...` | `0` |
| `lean_manifest.json` | `b2d717af...` | strict v1.1.0 `lean_module` manifest |
| `analyze_d10_M134753_structure.py` | `c62afa4b...` | exact structural analysis |
| `certificate_data.json` | `7bcd68ce...` | classes, formulas, pair table, containments, index maps |
| `structure_report.json` | `a0dc6a66...` | census + verification booleans |
| `analysis_output.txt` | `64a6bd9d...` | captured analyzer output |
| `verify_M134753_certificate_standalone.py` | `52b7510d...` | independent re-verifier |
| `standalone_verification.json/.txt` | `50c2419e...` / `a0c63fe0...` | 490 checks, VERIFIED |
| `shared_verifier_M134753.json/.log` | `473a4b19...` | shared verifier accepted witness |
| `verifier_result_rerun.json/.log` | `0931a010...` | manifest replay verified |
| `build_manifest.py` | `424cf385...` | regenerates manifest/axioms from `compile.log` |
| `README.md`, `submission.json` | — | this report / machine-readable summary |

## 5. Recommendation / next use

- For a concrete Lean certificate, instantiate `Pod5W07R2.rectangleUnion_packing` (or `decomposition_packing`) with `d1=d2=5` and the 9 rectangles `[(RC_i,F_i)]` from `certificate_data.json` (`row_classes`, `f_sets`; 9+9 sets, 346,574 factor pair checks + 75,977 chosen cross checks). `bs.Nodup` follows from the 9 distinct ordered length pairs `(32,367),(327,359),(3,348),(5,341),(5,26),(3,19),(290,8),(26,8),(19,8)` without comparing point values. Use a verified bucket/prefix `decide` checker for the 18 factor packings and the 36 chosen cross facts; keep `Init`-only, no `native_decide`.
- Minimal data: the 9 classes `C0..C8` (710 points) plus `σ` and the `F_i` formulas; `RC_i` and `F_i` are derived.
- Reproduce: run the two Python scripts with pinned Python (`-B -W error`, `CUDA_VISIBLE_DEVICES=""`), compile with `/opt/homebrew/bin/lean qd-p5-w07.lean`, then `build_manifest.py` and the campaign verifier `--manifest ... --rerun-lean`.
