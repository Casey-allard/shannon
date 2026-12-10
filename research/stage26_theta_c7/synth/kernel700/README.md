# Kernel audit of the dimension-700 shared-book min-cut witness

The frozen result has strict root endpoint **3.258840750499006377651695167198**. The exact numerator, mass, pinned source revisions and selected physical row mask appear in the [arithmetic source](MixedNumbers.lean), [witness](../../primal/mixed700/mincut_result.json) and [selection](../../primal/mixed700/mincut_masks.json).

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

## Unconditional physical endpoint

The isolated project contains source for `FalsifaiC7.Mixed700.GeneratedDAG.c7LowerBound` and `FalsifaiC7.Mixed700.certifiedLowerBound` at the frozen endpoint. Its generation took 38.79 seconds on this machine. The 88-label representation preserves all used physical point sets and the 21 legacy factor lists. Two unused nonlegacy slots accept the additional factors. The generated checks cover 843,381 intra-factor pairs, 1,419 positive undirected factor edges, 264 physical gadgets and 496 directed terminal separation witnesses. The data and source fingerprints are recorded in the [physical preparation record](physical_preparation.json). The adapter instantiates Zach Sparks’ X002 generator from pinned proof commit `f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380`. That proof uses the physical and capacity machinery of Buys, Polak and Zuiddam at ShannonBounds revision `aa21eeb12b75b0413d3fa9fb4208b5d0bf2c4d65`.

A full release requires compiling the actual physical factor sets, histogram transports, flat books, recursive gadget realization and physical capacity bridge, then auditing both unconditional endpoint theorems. The exact generated release target reaches 1,369 project sources, 11 ShannonBounds sources and 2,750 mathlib sources. This workspace initially held compiled artifacts for 137 of the reachable mathlib modules. The alternate cache at `https://cache.mathlib.org/mathlib4-master` served the pinned graph archive `acc746c1999b5e7a.ltar`. `leantar` verified the embedded mathlib revision `905b95818eb32af7874a58b427f50c1711a5e96c`. The direct Azure endpoint returned HTTP CONNECT 403. Sparks’ separate fresh X002 replay spent 45 minutes 25 seconds in the build-and-audit step. [Upstream run](https://github.com/zpsparks2026/falsifai-c7-shannon-capacity/actions/runs/47983962071)

The full local min-cut build is in progress. Its result record is written only after both final theorem names print exactly the three standard axioms. The compact local kernel report above covers the integer claims and the terminal encoder conditional on physical tokens.

## Reproduction

From the Shannon workspace root, with the two pinned input checkouts used by the independent certificate replay, run the following to reproduce the compact proofs. Add `--roles path/to/role_masks.json` to specialize the terminal generator to a role-specific witness on top of the chosen shared-book default.

```sh
D=research/stage26_theta_c7
BIN="$PWD/.lake/onboarding/lean-4.32.2-linux/bin"
python3 "$D/synth/kernel700/replay.py" "$D/primal/mixed700/mincut_result.json" \
  /tmp/c7-literature-ahmed /tmp/c7-literature-sparks "$BIN" "$D/scratch/kernel/audit-mincut"
```

The physical adapter uses a fresh output checkout. Its source input is the separate Sparks proof checkout at `f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380`. The local generated project in `scratch/kernel/mincut-proof` already contains all inputs and outputs of source generation. For a new checkout and a full targeted build, run the following on a machine with cache/network access.

```sh
D=research/stage26_theta_c7
OUT="$D/scratch/kernel/mincut-reproduction"
BIN="$PWD/.lake/onboarding/lean-4.32.2-linux/bin"
python3 "$D/synth/kernel700/prepare_physical.py" "$D/primal/mixed700/mincut_result.json" \
  /tmp/c7-literature-ahmed /tmp/c7-literature-sparks "$D/scratch/kernel/sparks-proof" \
  "$OUT" --masks "$D/primal/mixed700/mincut_masks.json"
MATHLIB_CACHE_GET_URL=https://cache.mathlib.org/mathlib4-master LEAN_NUM_THREADS=3 \
  python3 "$D/synth/kernel700/full_build.py" "$OUT/formalization" "$BIN"
```

The full build fetches the mathlib roots used by the physical project, applies the pinned scalar proof overlay in the isolated local ShannonBounds dependency, builds `FalsifaiC7.Mixed700.ReleaseGate` and audits both transitive axiom lists. A successful run writes `updates/stage26-mixed/kernel-release.json` in the isolated project. The `--source-only` option builds missing mathlib dependencies locally on machines without a cache. [Physical adapter](prepare_physical.py) · [Full build and audit driver](full_build.py)
