# p6-w18 — Read-only Lean 4 inventory & static Lean-claim audit

**Agent:** `p6-w18` (Pod 6 red-team) · **Status:** `computer-assisted (exact arithmetic)` for the static inventory/audit; **not a mathematical candidate** (`is_candidate = false`, `gate_passed = false`).

**Snapshot:** git HEAD `995117330dd9dae5bc573e166dbbbf8eebd1b985` (captured at inventory time; read-only `git rev-parse HEAD`), Lean toolchain `leanprover/lean4:v4.32.2`, `lakefile.toml` mathlib input rev `v4.32.2` (manifest rev `905b95818eb32af7874a58b427f50c1711a5e96c`, 9 packages, lib glob `ShannonC7.+`).

## Static-only disclaimer (read first)

This deliverable is a **static source audit**. It never invokes `lean` or `lake`, never builds a module, and never checks kernel axioms. **Actual kernel compilation / axiom auditing of any staging Lean claim is Pod 5's responsibility.** A `passed: true` from `audit_lean_claim.py` means only: readable UTF-8 `.lean` file, not under protected `ShannonC7/`, claimed theorem/lemma names occur as declarations (simple regex), and no forbidden tokens occur in comment/string-stripped source. It does **not** certify that the file compiles, that the theorems are true, or that the kernel axioms are standard.

`ShannonC7/`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` were read only; `git diff HEAD` over those paths is empty. No `git commit/push/switch/restore` was run. Only files in this directory were written (plus cleaned-up temp dirs for the audit selftests).

## Deliverables

| File | Role |
|---|---|
| `script.py` | Runnable, deterministic inventory + bookkeeping + selftest driver. Prints JSON summary to stdout (captured verbatim in `output.json`) and writes `lean_inventory.json`. |
| `audit_lean_claim.py` | Static audit CLI for a proposed claiming `.lean` file. `--selftest` runs 11 synthetic cases in a cleaned-up temp dir. |
| `lean_inventory.json` | Full machine-readable inventory: per-module SHA256/bytes/lines/declaration counts, metadata SHA256s, git HEAD, 89 curated key declarations, 61 dynamic theta/spectrum/Vrana/Schrijver named declarations. |
| `output.json` | Exact captured stdout of `python3 -B -W error script.py` (byte-identical on same-HEAD rerun). |
| `submission.json` | Required capsule (agent, pod, subteam, claim, status, scripts, outputs, files, falsifier, closed-bucket check). |
| `README.md` | This file. |

### Exact artifact hashes (this snapshot)

| Artifact | SHA256 |
|---|---|
| `lean_inventory.json` | `f0e034437caa03674f41c16e98189d5271fbfdfd33c965668d1f7fe9ccf96548` |
| `output.json` | `cb20084888c4b8d4b3b7299b615c51c63a5fdc917b35d54efcf11bcf7b032dfc` |
| `script.py` | `dea5429081fa3981912d56a41271804abbf50590d8f27b65d38f9e8bac1ebec5` |
| `audit_lean_claim.py` | `bc3dbb24bb9fea7c6d3018b05c2f9eb9b37e78e8f98951ee200810cbb89c0a7e` |
| `lean-toolchain` | `2bdc48adfa58d0017e538a0ad117c5d73d35deec879978f909406a80c8037273` |
| `lakefile.toml` | `56bc79410fa490c48f455ff88a85270a3f718bd5f8d1edf6b8cc85df04a0930c` |
| `lake-manifest.json` | `d102a80335eed386f3a42c94a2334e620fe3f233863e492476276abcb81e5a8d` |

SHA256 of every one of the 74 `.lean` modules is in `lean_inventory.json["modules"]`.

## Inventory counts (exact static counts)

| Metric | Total | Library (59 modules) | Tests (15 modules) |
|---|---:|---:|---:|
| `.lean` modules | 74 | 59 | 15 |
| lines (`\n` count) | 122,573 | 118,956 | 3,617 |
| bytes | 34,367,782 | 34,201,354 | 166,428 |
| `theorem` | 13,596 | 13,544 | 52 |
| `lemma` | 6,434 | 6,430 | 4 |
| `theorem` + `lemma` | **20,030** | 19,974 | 56 |
| `def` (incl. `noncomputable def`) | 12,269 | 12,239 | 30 |
| `abbrev` / `structure` / `instance` / `inductive` | 32 / 52 / 16 / 22 | 32 / 52 / 16 / 22 | 0 |
| `class` / `axiom` / `opaque` | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| all declarations counted | **32,421** | 32,335 | 86 |
| distinct declared names | 30,200 | — | — |

Counts are a regex scan (`^[ \t]*(?:@\[...\])?(?:private|protected|noncomputable|unsafe|partial|local|scoped|nonrec)* (theorem|lemma|def|abbrev|structure|instance|inductive|class|axiom|opaque) NAME?`) on source with Lean comments (nested `/- -/`, `--`) and string/char literals blanked out first. They are not a Lean parser. Anonymous `instance` declarations are counted but have no name.

Largest modules: `AlphaC7Quad.lean` (29,208 lines, 22,126,403 bytes, 7,063 decls), `Wave18Data.lean` (7,977), `J10ppDataLower.lean` (6,379), `W2BJ10Data.lean` (6,056), `AlphaC7Cube.lean` (5,684).

### Red-team findings from the inventory

1. **Theorem count differs from the top-level docs.** `CLAUDE.md` says "74 files, 20,010 theorems"; this scanner finds **20,030** theorem+lemma declarations (13,596 `theorem` + 6,434 `lemma`; library-only 19,974, tests 56). The 20,010 figure is not reproduced by this convention and may use a different count (e.g. differently counted lemmas/private decls) or be stale. This is a documentation-consistency flag only; the inventory gives the exact convention and per-module counts.
2. **No code-level `sorry` / `admit` / `axiom` / `unsafe` / `native_decide` tokens** in any of the 74 modules after stripping comments and string literals (all five totals = 0). Raw text mentions exist only in docstrings/comments: `sorry` 12, `admit` 1, `native_decide` 16, `axiom` 0, `unsafe` 0 — which is why the audit strips comments/strings and records raw mentions separately. **This is lexical only, not an axiom audit**; claims such as "axioms within `{propext, Classical.choice, Quot.sound}`" in `Main.lean`'s docstring were not kernel-verified here.
3. **No Lean identifier literally named `vartheta`.** The formalization uses `lovaszThetaC7` for ϑ(C₇), `lovaszThetaC7Compl` for ϑ(C₇ᶜ), `lovaszTheta` for the primal SDP, `schrijverTheta` for ϑ′, and `shannonCapacity` for Θ. The gate's abstract `φ` is not formalized as a fixed Lean function; the closest object is the structure `SubmultGraphFunctional` (fields `val`, `ge_indepNum`, `submult`).
4. **Submultiplicativity direction.** `shannonCapacity_mul_le` / `indepNum_mul_le` are **super**multiplicativity of Θ / α (`Θ(G)Θ(H) ≤ Θ(G⊠H)`, `α(G)α(H) ≤ α(G⊠H)`). The gate's **upper-bound** submultiplicativity `φ(G⊠H) ≤ φ(G)φ(H)` appears (a) as the field `SubmultGraphFunctional.submult` (ComplementDuality.lean:36) and (b) for Lovász certificates as `LovaszCert.prod` (Lovasz.lean:172), where β₁,β₂ multiply so β⁻¹ is submultiplicative. No Lean theorem exhibits a concrete non-θ submultiplicative functional with `φ(C₇) < ϑ(C₇)`; that is the open problem `OpenQuestion_StrictGap`.

## Key declarations relevant to the gate and map

All 89 curated entries are in `lean_inventory.json["key_declarations_by_topic"]` (validated against the live scan: name, kind, file, and line must match or `script.py` aborts). Topic counts: vartheta_c7 19, lower_sandwich 17, complement_duality 13, finite_power_c7 12, spectrum_theta 9, theta_le_vartheta 8, strong_product 8, c5_sqrt5 3.

### Complement duality (`φ(C₇)φ(C̄₇) ≥ 7`, theta complement)

| Declaration | Location | Content |
|---|---|---|
| `SubmultGraphFunctional` (structure) | `ShannonC7/ComplementDuality.lean:33` | bundles `val`, `ge_indepNum : α(G) ≤ val G`, `submult : val(G⊠H) ≤ val G · val H` (field `submult` at :36) |
| `indepNum_c7_prod_compl_ge_seven` | `ShannonC7/ComplementDuality.lean:40` | `7 ≤ α(C₇ ⊠ C₇ᶜ)` via diagonal |
| `complement_duality_bottleneck` | `ShannonC7/ComplementDuality.lean:47` | `F(C₇) < lovaszThetaC7 → lovaszThetaC7Compl < F(C₇ᶜ)` |
| `c7_compl_lovaszTheta_le` | `ShannonC7/ComplementDuality.lean:81` | `lovaszTheta (cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl` |
| `no_functional_le_lovaszC7Compl_beats_c7` | `ShannonC7/ComplementDuality.lean:96` | `F(C₇ᶜ) ≤ lovaszThetaC7Compl → lovaszThetaC7 ≤ F(C₇)` |
| `no_functional_le_lovasz_beats_c7` | `ShannonC7/ComplementDuality.lean:106` | any submult `F ≤ lovaszTheta` everywhere cannot beat ϑ(C₇) on C₇ |
| `card_le_prod_compl_indepNum` | `ShannonC7/StructuralBounds.lean:1622` | `|V(G)| ≤ α(G ⊠ Gᶜ)` (general diagonal lower bound) |
| `c7_prod_compl_shannonCapacity_ge_seven` | `ShannonC7/StructuralBounds.lean:1642` | `7 ≤ Θ(C₇ ⊠ C₇ᶜ)` |
| `lovaszThetaC7Compl` (def) | `ShannonC7/StructuralBounds.lean:1288` | `1 + (cos(π/7))⁻¹` = `1 + sec(π/7)` |
| `lovaszThetaC7_mul_compl` | `ShannonC7/StructuralBounds.lean:1310` | `lovaszThetaC7 * lovaszThetaC7Compl = 7` |
| `c7_shannonCapacity_mul_compl_le` | `ShannonC7/StructuralBounds.lean:1330` | `Θ(C₇)·Θ(C₇ᶜ) ≤ 7` |
| `below_lovasz_forces_complement_gt` | `ShannonC7/ConvexCornerAndQuad113Reduction.lean:168` | `0 < f_c7`, `f_c7 < ϑ(C₇)`, `7 ≤ f_c7·f_comp` ⇒ `7/ϑ(C₇) < f_comp` |
| `c7_compl_upper_fracCliqueCover` | `ShannonC7/StructuralBounds.lean:1271` | `Θ(C₇ᶜ) ≤ 7/3` (non-theta calibration bound) |

### ϑ(C₇) definition/value, rational bounds, SDP

| Declaration | Location | Content |
|---|---|---|
| `lovaszThetaC7` (def) | `ShannonC7/LovaszC7.lean:21` | `(7 * cos(π/7)) / (1 + cos(π/7))` |
| `c7LovaszCert` (def) | `ShannonC7/LovaszC7.lean:409` | explicit `LovaszCert (cycleGraph 7) lovaszThetaC7⁻¹` |
| `lovaszThetaC7_cubic` | `ShannonC7/CubicBounds.lean:66` | `t³ + 7t² − 49t + 49 = 0` at `t = lovaszThetaC7` |
| `lovaszThetaC7_gt_three` | `ShannonC7/CubicBounds.lean:73` | `3 < lovaszThetaC7` |
| `lovaszThetaC7_lt_rational` | `ShannonC7/CubicBounds.lean:96` | `< 3317667207395 / 10¹²` (zero-π rational upper bound) |
| `c7_upper_rational` | `ShannonC7/CubicBounds.lean:101` | `Θ(C₇) < 3317667207395 / 10¹²` |
| `c7_lovasz_unattainable` | `ShannonC7/CubicBounds.lean:227` | every finite power: `α(C₇^⊠d)^(1/d) < lovaszThetaC7` strictly |
| `lovaszThetaC7_pow_ne_rat` | `ShannonC7/CubicBounds.lean:186` | no positive power of ϑ(C₇) is rational |
| `lovaszThetaC7_eq_poly_cos` | `ShannonC7/StructuralBounds.lean:1347` | polynomial-in-cos(π/7) identity |
| `lovaszThetaC7Compl_eq_poly_cos` | `ShannonC7/StructuralBounds.lean:1358` | same for complement |
| `lovaszThetaC7_sub_compl` | `ShannonC7/StructuralBounds.lean:1364` | `ϑ(C₇) − ϑ(C₇ᶜ) = 8cos(π/7) − 6` |
| `lovaszThetaC7Compl_cubic` | `ShannonC7/StructuralBounds.lean:1369` | cubic identity for complement value |
| `lovaszTheta` (def) | `ShannonC7/StructuralBounds.lean:2033` | primal SDP `sSup` definition of ϑ(G) |
| `schrijverTheta` (def) | `ShannonC7/StructuralBounds.lean:2039` | primal SDP ϑ′(G) with nonnegative X |
| `schrijverTheta_le_lovaszTheta` | `ShannonC7/StructuralBounds.lean:2246` | `ϑ′(G) ≤ ϑ(G)` |
| `lovaszTheta_le_of_cert` | `ShannonC7/StructuralBounds.lean:2252` | certificate ⇒ `ϑ(G) ≤ β⁻¹` |
| `indepNum_le_lovaszTheta` | `ShannonC7/StructuralBounds.lean:2322` | `α(G) ≤ ϑ(G)` |
| `indepNum_le_schrijverTheta` | `ShannonC7/StructuralBounds.lean:2278` | `α(G) ≤ ϑ′(G)` |
| `lovaszTheta_c7_eq` | `ShannonC7/ConicSubmultCollapse.lean:252` | `lovaszTheta (cycleGraph 7) = lovaszThetaC7` |

### Lower sandwich `3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇)`

`3258840066218353 / 10^15 = 3.258840066218353` (exact terminating decimal).

| Declaration | Location | Content |
|---|---|---|
| `c7_lower_num_w26` (def) | `ShannonC7/Wave26Lower.lean:2139` | `3258840066218353` |
| `c7_lower_den_w26` (def) | `ShannonC7/Wave26Lower.lean:2140` | `1000000000000000` (10¹⁵) |
| `c7_lower_w26_pow_le` | `ShannonC7/Wave26Lower.lean:2143` | exact integer certificate `num^340 ≤ den^340 · m340Card_w26` |
| `shannon_capacity_c7_lower_w26` | `ShannonC7/Wave26Lower.lean:2147` | `num/den ≤ shannonCapacity (cycleGraph 7)` (d = 340) |
| `c7_lower_w26_sharp` / `_gt_w25` / `_tight` | `ShannonC7/Wave26Lower.lean:2155` / `:2159` / `:2164` | sharpness, strict Wave25→Wave26 improvement, conjunction |
| `c7_shannonCapacity_sandwich` | `ShannonC7/Main.lean:183` | `c7_lower_num_w26 / c7_lower_den_w26 ≤ Θ(C₇) ≤ lovaszThetaC7` |
| `c7_lower_hierarchy_w26` | `ShannonC7/Main.lean:419` | strict chain of all pure-kernel lower bounds through Wave26 |
| `c7_shannonCapacity_tendsto` | `ShannonC7/Main.lean:173` | Fekete limit for C₇ |
| `shannonCapacity_tendsto` | `ShannonC7/Fekete.lean:91` | general Fekete limit |
| `OpenQuestion_StrictGap` (def) | `ShannonC7/Main.lean:605` | `Prop := Θ(C₇) < lovaszThetaC7` |
| `OpenQuestion_ExactValue` (def) | `ShannonC7/Main.lean:609` | `Prop := ∃ c, Θ(C₇) = c` |
| `c7_compl_lower_num` / `_den` / `_frontier` | `ShannonC7/ComplementLower.lean:425` / `:426` / `:436` | complement d=140 record `2036699207167477 / 10^15 ≤ Θ(C₇ᶜ)` |
| `c7_compl_sandwich` | `ShannonC7/Main.lean:453` | complement sandwich up to `1 + (cos(π/7))⁻¹` |

Finite-power records (context): `alpha_c7_pow1` (`SmallPowers.lean:76`), `alpha_c7_pow2` (`:97`), `alpha_c7_pow3` (`AlphaC7Cube.lean:5679`), `alpha_c7_pow4_ge` (`SmallPowers.lean:805`), `ShannonC7.alpha_c7_pow4_le_114` (`AlphaC7Quad.lean:29201`), `alpha_c7_pow5_ge_367` (`SmallPowers.lean:837`), `ShannonC7.alpha_c7_pow5_le_399` (`AlphaC7Quad.lean:29206`), `alpha_c7_pow6_ge_1109` (`Pow6Lower.lean:56`), `c7_pow4_sandwich`/`c7_pow5_sandwich`/`c7_pow6_lower` (`Main.lean:467`/`:473`/`:479`), `alpha_c7_pow_succ_le` (`FinitePowerUpper.lean:29`).

### C₅ = √5

| Declaration | Location | Content |
|---|---|---|
| `C5` (def) | `ShannonC7/CycleC7.lean:138` | `SimpleGraph.cycleGraph 5` on `Fin 5` |
| `c5LovaszCert` (def) | `ShannonC7/Lovasz.lean:299` | explicit rank-2 cosine `LovaszCert` with `β = cos(π/5)/(1+cos(π/5))` |
| `c5_shannonCapacity_eq_sqrt_five` | `ShannonC7/Lovasz.lean:366` | `shannonCapacity (cycleGraph 5) = Real.sqrt 5` |

### Θ ≤ ϑ and strong-product multiplicativity

| Declaration | Location | Content |
|---|---|---|
| `oddCycle_upper_lovasz` | `ShannonC7/LovaszC7.lean:418` | `Θ(C_{2k+1}) ≤ (2k+1)cos(π/(2k+1))/(1+cos(π/(2k+1)))` |
| `c7_upper_lovasz` | `ShannonC7/LovaszC7.lean:426` | `Θ(C₇) ≤ lovaszThetaC7` |
| `oddCycle_compl_upper_lovasz` | `ShannonC7/LovaszC7.lean:538` | `Θ(C_{2k+1}ᶜ) ≤ 1 + cos(π/(2k+1))⁻¹` |
| `c7_compl_upper_lovasz` | `ShannonC7/LovaszC7.lean:554` | `Θ(C₇ᶜ) ≤ 1 + (cos(π/7))⁻¹` |
| `LovaszCert` (structure) | `ShannonC7/Lovasz.lean:83` | SDP certificate `W` with `W_ii ≤ 1`, edge/non-edge zeros `W_ij = 0`, `W − β·1 ⪰ 0`, `β > 0` |
| `LovaszCert.prod` (def) | `ShannonC7/Lovasz.lean:172` | `cert G β₁ → cert H β₂ → cert (G⊠H) (β₁β₂)` (certificate-level upper-bound submultiplicativity) |
| `shannonCapacity_le_of_cert` | `ShannonC7/Lovasz.lean:215` | `LovaszCert G β → Θ(G) ≤ β⁻¹` |
| `alpha_c7_pow_le_lovasz_pow` | `ShannonC7/FinitePowerUpper.lean:48` | `α(C₇^⊠d) ≤ lovaszThetaC7^d` |
| `strongProd` (def) / `strongProd_adj` | `ShannonC7/Defs.lean:29` / `:42` | strong graph product and its adjacency characterization |
| `strongPowPi` (def) / `strongPowPi_adj` | `ShannonC7/Defs.lean:122` / `:130` | textbook d-fold strong power on `Fin d → V` |
| `indepNum_mul_le` | `ShannonC7/Defs.lean:249` | `α(G)·α(H) ≤ α(G⊠H)` (supermultiplicative) |
| `strongPow_indepNum_mul_le` / `strongPowPi_indepNum_mul_le` | `ShannonC7/Fekete.lean:69` / `:74` | exponent-version supermultiplicativity |
| `shannonCapacity_mul_le` | `ShannonC7/StructuralBounds.lean:1582` | `Θ(G)·Θ(H) ≤ Θ(G⊠H)` (supermultiplicative — opposite direction from gate `submult`) |

### Spectrum / Vrana / Schrijver named results

`lean_inventory.json["theta_spectrum_vrana_schrijver_named_declarations"]` lists all **61** declarations whose names contain theta/spectrum/Vrana/Schrijver. Highlights:

- `lovaszTheta_lexIndepBlowup` (`ShannonC7/AsymptoticSpectrumProbe.lean:184`), `projRank_c7_ge_seven_halves` (`:443`), `projRank_ge_lovaszTheta` (`:451`), `c7_pow_schrijverTheta_eq` (`:940`: `schrijverTheta (C₇^⊠d) = lovaszThetaC7^d`), `vrana_vt_simplex_collapse` (`:954`).
- `vrana_convex_interp_uniform_ge` (`ShannonC7/ConvexCornerAndQuad113Reduction.lean:111`), `vrana_log_interp_uniform_ge` (`:131`).
- `lovaszThetaC7_not_perron` (`ShannonC7/NonPerronBarrier.lean:184`), `gilbert32_schrijver_fails_submult` (`ShannonC7/StructuralBounds.lean:2424`).

## `audit_lean_claim.py` — the static claim gate

```bash
python3 -B -W error audit_lean_claim.py \
    --file runs/round1/pod5_lean/staging/MyClaim.lean \
    --claims "my_main_theorem,helper_lemma" \
    [--root /path/to/repo] [--json-out audit.json]

python3 -B -W error audit_lean_claim.py --selftest
```

Checks recorded as `checks[]` with `{id, passed, observed, required}`; exit code `0` iff all pass, `2` otherwise. Emitted JSON includes `static_gate_only: true`, `kernel_compiled: false`, `file.sha256`, `path_policy`, per-claim match records (keyword, declared name, line, column), forbidden-token hits with line/column/context, and `failed_checks`.

- **Path policy:** resolved path must NOT lie inside `<repo>/ShannonC7/` (symlinks resolved first). A path under a `runs/` tree inside the repo is flagged `staged_under_runs: true`; this is recorded and preferred for candidate claims, while any non-`ShannonC7/` readable `.lean` path is allowed for ad-hoc audits.
- **Claims:** every claimed name must occur as a `theorem`/`lemma` declaration in comment/string-stripped source. Namespace qualification is matched textually (not resolved by Lean).
- **Forbidden tokens:** `sorry`, `admit`, `axiom`, `unsafe`, `native_decide`, matched on token boundaries after stripping Lean comments and string/char literals. Raw-text mentions are counted separately for transparency. Fixed token list: `sorryAx`, `implemented_by`, `partial`, `extern`, or macro-generated escapes are out of scope of this static gate.

### Selftest results: **11 / 11 PASS** (in `output.json["audit_selftest"]`)

| Case | Expected | Observed |
|---|---|---|
| `clean_lemma__accept` (staged under `runs/…`) | accept (exit 0), SHA256 matches | PASS |
| `sorry_lemma__reject` | reject, `forbidden.sorry` | PASS (only that failure) |
| `admit_lemma__reject` | reject, `forbidden.admit` | PASS (only that failure) |
| `axiom_lemma__reject` | reject, `forbidden.axiom` | PASS (only that failure) |
| `unsafe_lemma__reject` | reject, `forbidden.unsafe` | PASS (only that failure) |
| `native_decide_lemma__reject` | reject, `forbidden.native_decide` | PASS (only that failure) |
| `nonexistent_file__reject` | reject, `file.exists` (and fail-closed downstream checks) | PASS |
| `protected_shannonc7_path__reject` (clean content inside `ShannonC7/`) | reject only on `path.not_protected_shannonc7` | PASS |
| `comment_mentions_forbidden_words__accept` | accept (docstring mentions all five words) | PASS |
| `missing_claimed_theorem__reject` | reject, `claims.all_present` | PASS |
| `non_lean_extension__reject` | reject, `file.lean_extension` | PASS |

All synthetic files live in a `tempfile.TemporaryDirectory` (temp root has its own `ShannonC7/` and `lakefile.toml`) and are deleted automatically; nothing is left in the repository `scratch/` or in `ShannonC7/`.

## Exact vs numerical vs not done

- **Exact:** SHA256 digests; byte/line/declaration counts; git HEAD; source literals (`c7_lower_num_w26 = 3258840066218353`, `c7_lower_den_w26 = 10¹⁵`, formula strings); decimal expansion `3258840066218353/10¹⁵ = 3.258840066218353`; selftest accept/reject decisions.
- **Numerical (labelled as such in `output.json`):** double-precision evaluations of `7cos(π/7)/(1+cos(π/7)) ≈ 3.3176672073940958`, `1+sec(π/7) ≈ 2.1099162641747427`, product ≈ 7.000000000000002, `√5 ≈ 2.236067977499790`; they agree with the map's quoted thresholds to 1e-12.
- **Not done here:** `lake build` / `lean` compilation, `#print axioms` or kernel axiom audit, proof-term inspection, any change to formal statements. Those are Pod 5's responsibility for any actual Lean claim.
- **Killed / found:** no mathematical candidate or mechanism was killed (this is not one). Static findings: zero forbidden tokens in code; count mismatch note (20,030 vs 20,010 in `CLAUDE.md`); no literal `vartheta` identifier; submultiplicativity is abstract/certificate-level while Θ/α formalizations state supermultiplicativity; `complement_duality_bottleneck` is conditional on `F(C₇) < lovaszThetaC7` and uses `lovaszThetaC7_mul_compl = 7`.

## Reproduction

From the repository root:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
BASE=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w18
python3 -B -W error "$BASE/audit_lean_claim.py" --selftest
python3 -B -W error "$BASE/script.py" > "$BASE/output.json"
```

`script.py` rewrites `lean_inventory.json` deterministically (sorted keys, no timestamps). Same git HEAD + same files ⇒ byte-identical `output.json` and `lean_inventory.json`. If the root agent commits while this is rerun, `repo_git_head` (and therefore the inventory/output hash) changes accordingly; all file hashes remain content-addressed.
