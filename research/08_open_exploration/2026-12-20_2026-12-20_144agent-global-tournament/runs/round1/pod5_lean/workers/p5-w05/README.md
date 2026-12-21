# p5-w05 — Lower-bound hierarchy arithmetic + 20-module inventory

**Worker:** `p5-w05` (Pod 5, Lean 4 formalizer & lemma library)
**Assignment:** asymptotic lower-bound hierarchy inventory of the 20 listed modules, plus a standalone Mathlib-only exact rational arithmetic module for the full `c7_lower_hierarchy`..`c7_lower_hierarchy_w26` chain and the `c7_compl_lower_s20` comparisons.

## Deliverables

| File | Purpose |
| :--- | :--- |
| `LowerHierarchyArithmetic.lean` | Standalone Mathlib-only Lean module: all 14 rational lower-bound values with denominator `10^15`, all 12 prefix hierarchy theorems mirroring `ShannonC7.Main`, and rational complement `c7_compl_lower_s20` comparisons. |
| `LowerHierarchyArithmetic.lean.compile.log` | Exact `lake env lean` log: `exit_code=0`, `#print axioms` evidence. |
| `inventory.json` | Machine-readable inventory (schema in `ORCHESTRATION.md`) of all 20 modules, with counts, key definitions/theorems, data-table types, reusable patterns, notes. |
| `build_inventory.py` | Deterministic generator for `inventory.json` (reads line/declaration counts from the read-only `ShannonC7` sources). |
| `verify_arithmetic.py`, `verify_arithmetic.out` | Independent Python exact-integer verification of the constants parsed from the Lean sources and of all strict comparisons. |
| `submission.json` | Machine-readable submission record. |
| `README.md` | This file. |

## What is proved in Lean (`proved (Lean)`)

`LowerHierarchyArithmetic.lean` compiles with **exit code 0** (see the compile log). It imports only
`Mathlib.Data.Rat.Defs` and `Mathlib.Tactic.NormNum`, and proves over `ℚ`:

- `all_den_eq_ten_pow_fifteen` — every one of the 14 C₇ denominators plus the two complement denominators equals `10^15` (`decide`).
- 13 adjacent strict comparisons (`norm_num`):
  `frontier_lt_portfolio`, `portfolio_lt_tandon`, `tandon_lt_parityPeak`,
  `parityPeak_lt_w2b`, `w2b_lt_s3b`, `s3b_lt_w18`, `w18_lt_w20`, `w20_lt_w21`,
  `w21_lt_w22`, `w22_lt_w23`, `w23_lt_w24`, `w24_lt_w25`, `w25_lt_w26`.
- All 12 prefix hierarchy theorems mirroring `ShannonC7.Main`:
  `c7_lower_hierarchy`, `c7_lower_hierarchy_extended`, `c7_lower_hierarchy_w2b`,
  `c7_lower_hierarchy_s3b`, `c7_lower_hierarchy_w18`, `c7_lower_hierarchy_w20`,
  `c7_lower_hierarchy_w21`, `c7_lower_hierarchy_w22`, `c7_lower_hierarchy_w23`,
  `c7_lower_hierarchy_w24`, `c7_lower_hierarchy_w25`, `c7_lower_hierarchy_w26`.
- Complement `c7_compl_lower_s20` comparisons:
  `c7_compl_lower_s20_gt_baseline` (`2036699207167477/10^15 < 2056599295491104/10^15`),
  `c7_compl_lower_s20_gt_two`, `c7_compl_lower_s20_gt_205`,
  `c7_compl_lower_s20_lt_206`, `c7_compl_lower_s20_lt_c7_frontier`,
  and exact rational root forms `c7_compl_lower_s20_pow4_gt_17` (`17 < s20^4`) and
  `c7_compl_lower_s20_pow5_gt_35` (`35 < s20^5`), corresponding to
  `17^(1/4), 35^(1/5) < s20`.

Compile log `#print axioms` output (all queried theorems):
`[propext, Classical.choice, Quot.sound]` — no additional axioms, no `sorry`, no
`admit`, no custom axiom, no `native_decide`, no `partial`. Raw log:

```
'LowerHierarchyArithmetic.c7_lower_hierarchy_w26' depends on axioms: [propext, Classical.choice, Quot.sound]
'LowerHierarchyArithmetic.frontier_lt_portfolio' depends on axioms: [propext, Classical.choice, Quot.sound]
'LowerHierarchyArithmetic.c7_compl_lower_s20_gt_baseline' depends on axioms: [propext, Classical.choice, Quot.sound]
'LowerHierarchyArithmetic.c7_compl_lower_s20_pow4_gt_17' depends on axioms: [propext, Classical.choice, Quot.sound]
'LowerHierarchyArithmetic.c7_compl_lower_s20_pow5_gt_35' depends on axioms: [propext, Classical.choice, Quot.sound]
exit_code=0
```

The exact rational values mirrored from `ShannonC7.Main`/the lower modules are:

| label | numerator / 10^15 | approx |
| :--- | :--- | ---: |
| frontier (`c7_lower_num`) | 3258822357711717 | 3.258822357712 |
| portfolio (`c7_portfolio_num`) | 3258827798879807 | 3.258827798880 |
| tandon_m1 (`c7_lower_num_m1`) | 3258835618853760 | 3.258835618854 |
| parity_peak | 3258838085571675 | 3.258838085572 |
| w2b | 3258838151461088 | 3.258838151461 |
| s3b | 3258838602444507 | 3.258838602445 |
| w18 | 3258838605574037 | 3.258838605574 |
| w20 | 3258838605588745 | 3.258838605589 |
| w21 | 3258838752429883 | 3.258838752430 |
| w22 | 3258838754499826 | 3.258838754500 |
| w23 | 3258838754551849 | 3.258838754552 |
| w24 | 3258839177505738 | 3.258839177506 |
| w25 | 3258839180620259 | 3.258839180620 |
| w26 | 3258840066218353 | 3.258840066218 |

Python independently parsed these constants from the read-only Lean sources and certified
all 13 strict adjacent inequalities by exact integer cross-multiplication
(`verify_arithmetic.out`, exit code 0). It also verified the complement constants and
`17 * s20^4 < s20_num^4`, `35 * s20^5 < s20_num^5`.

## Inventory summary (`inventory.json`)

- 20 modules, **46,316 total lines**.
- Public declaration counts across the 20 modules: **4,678 theorems**, **2,500 defs**,
  **7 abbrevs**, **3 structures**, **1 inductive** (`J10ppDataLower.MTrie7`), **0 lemmas**.
  In addition there are **7,566 private defs**, **7,488 private theorems**, and
  **1 private structure** (`Wave26Lower.Vec4`).
- `docs`/headers in each module were inspected with `read`; counts computed with grep/regex
  over `ShannonC7/`. No `ShannonC7/` file was modified.

### Module roles at a glance

- **Data modules** (explicit tries, weight/histogram tables, exact count sums):
  `TandonDataLower`, `J10ppDataLower`, `ParityPeakDataLower`, `W2BJ10Data`, `W2BJ15Data`, `Wave18Data`.
- **Lower-bound modules** (isomorphism/Realisation towers + final capacity theorem):
  `FrontierLower`, `PortfolioLower`, `TandonLower`, `ParityPeakLower`, `W2BLower`,
  `S3bJ45Lower`, `Wave18Lower`, `Wave20Lower`, `Wave21Lower`, `Wave22Lower`,
  `Wave23Lower`, `Wave24Lower`, `Wave25Lower`, `Wave26Lower`.

### Main reusable patterns found

1. **Seven-letter `Realisation` / `s2aProd` tower** (`TandonLower`): `Letter` classes
   `B,N,A,D,O,H,V` with `s2aFam` product formulas and weight law `w_s2aProd`; towers are
   repeatedly concatenated by `s2aProd`, reassociated by `strongProdIsoAdd`, and oriented by
   `T5_iso`/`T5_pi_iso`/`T4_pi_iso`/`T32_pi_iso`/`T10_*`/`T15_*`/`T30_*`/`T45_*`.
2. **Weighted `MTrie7` + key tries** (`J10ppDataLower`, reused by `ParityPeakDataLower`,
   `W2BJ10Data`, `Wave18Data`): 7-way trie with `Nat` payload, `getVal`/`allVals` soundness,
   memoized T5 key trie, sorted histogram merge and chunked precomputation for fast `decide`.
3. **`Vec16` 16-bin histograms** (`TandonDataLower`): `Vec16.add`, `addAt`, `get`,
   `vec16Eval`; distributions generated by `dist10_16_hist`/`dist10_16_hist_pre`,
   `lift15`, and avoid counts `countAvoid15`, `countAvoid30`, `countAvoid45`.
4. **C21List 21-word 3-letter code** (`S3bJ45Lower`): `C21List`, `word3Sep`,
   `c21PairwiseSep`, `block45_c21`; reused through all Wave modules, with generic
   `blockC21` and 30D/45D variants in Wave21-Wave26.
5. **Gadget-profile upgrade algebra** (`FrontierLower`, `PortfolioLower`):
   `AuxPartition`/`PartGadget`, `prodStd`/`prodXupg1`/`prodXupg2`,
   `AuxPartition.upg1FreeJ`, and Γ₆^⊠3/Γ₆^⊠4 pullbacks.
6. **Four-state signature monoid `Vec4`** (`Wave26Lower`): `Vec4.conv/eval/avoid`,
   `sigR_s2aProd`, `idx30Of4` compatibility; generic `blockC21` and `+baseR5` pumping
   ladder to `d=340` plus upgraded `d=20` record `alpha_c7_pow20_ge_18184849857`.
7. **Final rational step**: each lower module proves `mCard ≤ indepNum`, then
   `c7_lower_num^d ≤ c7_lower_den^d * mCard` and the capacity theorem via
   `le_shannonCapacity_of_nat_pow_pi`; each also proves a `*_sharp` bound
   `den^d * mCard < (num+1)^d` and a strict comparison `*_gt_*` to the previous module.

Full per-module `key_definitions`, `key_theorems`, `reusable_for`, and `notes` are in
`inventory.json`.

## What is only documented / verified numerically

- `inventory.json` is **documentation + machine-derived counts**, not new proofs. Where it
  cites a theorem name, the proof is the existing compiled `ShannonC7` theorem; the inventory
  itself does not re-prove any lower-bound capacity theorem.
- `verify_arithmetic.py` is exact integer arithmetic (not floating point) and is an
  independent check of the constants/chain only; the Lean module is the formal proof.
- No numerical approximations are used in any proof.

## Killed / failed / caveats

- `scripts/archive_search.py "<terms>" --lean` was attempted once as required and crashed on
  this macOS workspace because it hardcodes `/home/callard/shannon/.agents` (FileNotFoundError,
  exit 1). Per the lead's message, archive search was replaced by `grep`/`read` over the
  read-only `ShannonC7/` sources. No prior-art search result from the SQLite index is claimed.
- No Lean theorem from the 20 modules was re-compiled in this worker (they are already
  part of `ShannonC7`; the staging tree is read-only and the lead owns builds). The
  standalone arithmetic module was compiled via `lake env lean` in `staging`.

## Reproduction

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
W=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/workers/p5-w05
python3 -B -W error "$W/verify_arithmetic.py"
python3 -B -W error "$W/build_inventory.py"
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
(cd "$P/staging" && lake env lean "$P/workers/p5-w05/LowerHierarchyArithmetic.lean")
```
