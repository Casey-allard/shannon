# Kernel audit of the dimension-700 shared-book min-cut witness

The unconditional theorem **Θ(C₇) > 3.258840750499006377651695167198** passed the full Lean 4.32.2 physical release, a direct post-build axiom audit and two standalone kernel replays. [Physical release record](physical_kernel_release.json) The exact numerator, mass, pinned source revisions and selected physical row mask appear in the [arithmetic source](MixedNumbers.lean), [witness](../../primal/mixed700/mincut_result.json) and [selection](../../primal/mixed700/mincut_masks.json).

## Checked locally

Lean 4.32.2 compiled four modules and `leanchecker` independently replayed all four. The most recent run took 32.74 seconds including generation. The recorded source digests and individual timings are in the [kernel report](kernel_report.json).

| Claim | Transitive axioms |
|---|---|
| `Mixed700.strictMass` proves `LVfa < X002 < H012 < M` in common dimension 700. | None |
| `Mixed700.strictRootBracket` encloses the 700th root of `M` between adjacent 30-place decimals by strict integer inequalities. | None |
| `Mixed700.strictCrossPower` proves `H012^700 < M^700` directly. | None |
| `Mixed700.Terminal.terminalMass` identifies the root size of the concrete terminal grammar. | `propext` |
| `Mixed700.Terminal.encoderOfTokens` maps `Fin M` to `Fin 700 → Fin 7`. Distinct messages have circular distance greater than one somewhere, provided the 87 token sets realize the specified sizes and positive separations at widths 40, 55, 80 and 175. | `propext`, `Quot.sound` |

The terminal generator starts from all 22,001 distinct terminal tuples. At each split, it groups prefixes with identical suffix sets into Cartesian rectangles. Recursive sharing gives 19 shapes, 332 states and 608 alternatives. Lean checks the weight of each union and sufficient coordinate separation for every within-union pair and every positive cross-union bit. The physical token inputs to the conditional encoder remain explicit in the theorem statement. Its arithmetic and terminal packing use an audited copy of Mustafa Ahmed’s `Geometry.lean` and the pinned LVfa terminal data. [Generic proof](TerminalGrammar.lean) · [Concrete terminal theorem](MixedTerminal.lean) · [Generator](generate_terminal.py)

## Stronger role-specific witness

The separately replayed role witness has strict root endpoint **3.258840750499041103495688991451**. Its exact integer claims and its terminal encoder conditional on the four physical token families passed the same four-module compile and independent kernel replay in 49.86 seconds. The namespace `Mixed700Role` distinguishes these declarations from the shared-book release. The two witnesses have separate token-weight tables. [Integer source](RoleMincutNumbers.lean) · [Conditional encoder](RoleMincutTerminal.lean) · [Axiom report](role_kernel_report.json) · [Selected role-specific books](../../primal/mixed700/role_mincut_masks.json)

The role-specific replay uses `mincut_result.json` for default side profiles and adds `--roles "$D/primal/mixed700/role_mincut_masks.json" --namespace Mixed700Role` to the compact replay invocation, with a separate build directory.

## Cycle 3 three-role witness

The three verified role overrides give the stronger strict root endpoint **3.258840750502150136322809799879**. The integer comparisons and conditional terminal encoder completed their separate four-module build and standalone replay in 32.05 seconds under `Mixed700Cycle3`. The arithmetic has no axioms. The terminal mass uses `propext` and the conditional encoder uses `propext` and `Quot.sound`. Reproduce it with `--roles "$D/primal/mixed700/cycle3_role_masks.json" --namespace Mixed700Cycle3` and a separate build directory. [Integer source](Cycle3Numbers.lean) · [Conditional encoder](Cycle3Terminal.lean) · [Kernel report](cycle3_kernel_report.json)

## Enlarged five-letter factor

The independently replayed physical extension enlarges a 26-point five-letter factor to 45 points. Its new strict root endpoint is **3.258840750502206068598886398565**. Lean verifies the three integer inequalities and the terminal encoder conditional on its updated token profiles. The four-module compile and separate kernel replay took 47.49 seconds. Add `--extension "$D/primal/mixed700/cycle3_physical_extension.json" --namespace Mixed700Extension` to the Cycle 3 replay, retaining its three-role selector. [Integer source](ExtensionNumbers.lean) · [Conditional encoder](ExtensionTerminal.lean) · [Axiom report](extension_kernel_report.json)

## Six appended product rows

The strongest physical replay has strict root endpoint **3.258840750512030026069398059684**. The three integer comparisons in namespace `Mixed700AppendedRows` compiled without axioms. The exact terminal mass uses `propext`, and the physical-token-conditional encoder uses `propext` and `Quot.sound`. All four modules passed standalone `leanchecker`. To reproduce it, keep the role selector and 45-word extension arguments above, add `--append "$D/primal/mixed700/cycle3_appended_rows.json" --namespace Mixed700AppendedRows`, and use a separate build directory. [Arithmetic](AppendedRowsNumbers.lean) · [Terminal encoder](AppendedRowsTerminal.lean) · [Kernel report](appended_rows_kernel_report.json) · [Independent physical replay](../mixed700/cycle3-appended-rows.json)

## Unconditional physical endpoint

The isolated project contains source for `FalsifaiC7.Mixed700.GeneratedDAG.c7LowerBound` and `FalsifaiC7.Mixed700.certifiedLowerBound` at the frozen endpoint. Its generation took 38.79 seconds on this machine. The 88-label representation preserves all used physical point sets and the 21 legacy factor lists. Two unused nonlegacy slots accept the additional factors. The generated checks cover 843,381 intra-factor pairs, 1,419 positive undirected factor edges, 264 physical gadgets and 496 directed terminal separation witnesses. The data and source fingerprints are recorded in the [physical preparation record](physical_preparation.json). The adapter instantiates Zach Sparks’ X002 generator from pinned proof commit `f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380`. That proof uses the physical and capacity machinery of Buys, Polak and Zuiddam at ShannonBounds revision `aa21eeb12b75b0413d3fa9fb4208b5d0bf2c4d65`.

The full build compiled the actual physical factor sets, histogram transports, flat books, recursive gadget realization and physical capacity bridge. The exact generated release target reaches 1,369 project sources, 11 ShannonBounds sources and 2,750 mathlib sources. This workspace initially held compiled artifacts for 137 of the reachable mathlib modules. The alternate cache at `https://cache.mathlib.org/mathlib4-master` served the pinned graph archive `acc746c1999b5e7a.ltar`. `leantar` verified the embedded mathlib revision `905b95818eb32af7874a58b427f50c1711a5e96c`. The direct Azure endpoint returned HTTP CONNECT 403. Sparks’ separate fresh X002 replay spent 45 minutes 25 seconds in the build-and-audit step. [Upstream run](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/actions/runs/47983962071)

The physical release completed all 4,410 jobs. A direct post-build import reported exactly `propext`, `Classical.choice` and `Quot.sound` for both unconditional theorems. Standalone `leanchecker` replayed `FalsifaiC7.Mixed700.GeneratedDAG.Final` and `FalsifaiC7.Mixed700.ReleaseGate`. The work took approximately 1 h 48 min from cache setup to the audited result, including the recoverable first-pass error. The incremental build and final checks took 665.77 s. The first build pass exposed an unused namespace opening in the upstream template for newly encountered histogram masks. The adapter omits it only in those modules. All 2,057 mixed Lean sources regenerated byte for byte from the corrected adapter. [Physical audit record](physical_kernel_release.json) · [Exact sources and build fingerprints](physical_preparation.json)

The repository-native endpoint `ShannonC7.mixed700_lower` then passed its direct axiom audit and the three-module standalone replay. Its bridge report binds the same physical release digest. [Repository bridge report](repository_bridge_report.json)

The first width-seven role replacement subsequently passed its complete physical compile, transitive axiom audit, standalone kernel replay, and repository endpoint check at 3.258840750499041103495688991451. The later three-role, 45-word factor and appended-row variants have independently checked physical geometry outside Lean and locally compiled conditional Lean encoders. [One-role full release](ROLE_EXTENSION.md) · [Role kernel record](role_physical_release_report.json)

## Reproduction

From a checkout of this repository, use Lean 4.32.2, Python 3.10 or later, Git, Node.js and Bash. The commands below use fresh directories under the ignored scratch directory. Set `BIN` to the directory containing the pinned `lean`, `leanchecker` and `lake` binaries. With elan installed, the repository’s lean-toolchain file selects this version.

```sh
D=research/05_exact_theta_stages/stage26_theta_c7
SRC="$D/scratch/kernel/inputs"
BIN="$(dirname "$(elan which lean)")"
mkdir -p "$SRC"
git clone https://github.com/mustafa-sec/shannon-capacity-c7.git "$SRC/ahmed"
git -C "$SRC/ahmed" checkout --detach 312ee77f931dfef8236a60d63e6828c9f71e71d8
git clone https://github.com/zpsparks2026/falsifai-c7-shannon-capacity.git "$SRC/sparks"
git -C "$SRC/sparks" checkout --detach 708730d9ba17032513c8e515c315d2201c7fe967
git -C "$SRC/sparks" worktree add --detach "$PWD/$SRC/sparks-proof" f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380
python3 "$D/synth/kernel700/replay.py" "$D/primal/mixed700/mincut_result.json" \
  "$SRC/ahmed" "$SRC/sparks" "$BIN" "$D/scratch/kernel/audit-mincut"
```

For the stronger role-specific witness, add `--roles "$D/primal/mixed700/role_mincut_masks.json" --namespace Mixed700Role` and choose a separate audit directory. For the full shared-book release, keep the shell variables above and generate an isolated project.

```sh
OUT="$D/scratch/kernel/mincut-reproduction"
python3 "$D/synth/kernel700/prepare_physical.py" "$D/primal/mixed700/mincut_result.json" \
  "$SRC/ahmed" "$SRC/sparks" "$SRC/sparks-proof" "$OUT" \
  --masks "$D/primal/mixed700/mincut_masks.json"
MATHLIB_CACHE_GET_URL=https://cache.mathlib.org/mathlib4-master LEAN_NUM_THREADS=3 \
  python3 "$D/synth/kernel700/full_build.py" "$OUT/formalization" "$BIN"
```

The full build fetches the mathlib roots used by the physical project, applies the pinned scalar proof overlay in the isolated local ShannonBounds dependency, builds `FalsifaiC7.Mixed700.ReleaseGate` and audits both transitive axiom lists. After an interrupted build, `--resume` keeps the initialized dependency checkout and cache, then reruns the scalar and final audits. A successful run writes `updates/stage26-mixed/kernel-release.json` in the isolated project. The `--source-only` option builds missing mathlib dependencies locally on machines without a cache. [Physical adapter](prepare_physical.py) · [Full build and audit driver](full_build.py)
