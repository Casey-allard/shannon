# Independent physical replay

The frozen cycle-five certificate gives

\[
3.258840750758974434095161047464 < \Theta(C_7).
\]

Starting with the two pinned donor catalogs, the checker reconstructs the ten physical side books and applies the new packet's 82 retirements and 123 replacement or additional rectangles. It identifies factors by their actual five-coordinate point sets, checks each factor's independence, and counts its parity classes in the original neutral frame. For each of the 205,608,963 side-row pairs it finds a slot separating the physical factors. The recursive interpreter then checks all 242,011,000 terminal rectangle pairs and sums the cardinalities of the disjoint products in dimension 700. The resulting integer equals the packet's 360-digit mass. Integer 700th powers give the strict 30-place root bracket. [Certificate](../../primal/cycle5_physical/joint_physical.json) · [Independent verifier](check_physical.py) · [Complete result](result.json)

Set `SRC` to the absolute parent directory of the [pinned source checkouts](../kernel700/README.md). Run the following commands from the stage directory.

```sh
python3 -IB synth/cycle5_review/check_physical.py \
    "$SRC/ahmed" "$SRC/sparks" primal/cycle5_physical/joint_physical.json |
    cmp - synth/cycle5_review/result.json
```

The input SHA-256 is `435bda9fa308a84be036fb365ce34d2c0d14565a781fa90f327d68348557ca92`. The result SHA-256 is `c0dad8ccdb2cd8606e7eceb4e0bd70be7db59e43798bd7d144a44a2628ad45e9`.

## Optimal assignment of the current side profiles

Keep the cycle-five physical books and the remaining grammar fixed. At each of the 18 width-seven or width-nine flat role classes, choose its width's shared or exceptional profile. The two exceptional width-seven books have equal profile. The published assignment maximizes the exact terminal mass among all $2^{18}$ simultaneous choices of profiles.

For each class $i$, interpolate its two values of $(J-Q,Q)$ linearly in $t_i\in[0,1]$. The terminal cardinality recurrence is a polynomial in the 18 parameters. It uses nonnegative sums and products of the interpolated counts. The checker propagates integer enclosures for every intermediate value and one partial derivative through this recurrence, applying the product rule. It verifies the terminal mass at the published corner and determines all 18 derivative signs on the entire cube. The derivatives are positive for horizontal classes $(7,33,0)$, $(7,33,15)$ and $(9,155,15)$, where the entries denote width and ordered operand IDs. The two roles for $(9,19,43)$ have zero derivative everywhere. The 13 other derivatives are strictly negative. Thus four assignments of the two profiles per width attain the same maximum. [Exact interval checker](check_menu.py)

```sh
python3 -IB synth/cycle5_review/check_menu.py "$SRC/ahmed"
```

## Earlier six-book physical theorem

Lean 4.32.2 proved the earlier bound `3.258840750512030026069398059684 < Θ(C₇)` in the repository’s capacity definition as `ShannonC7.mixed700_appended_lower`. The physical endpoint and its capacity transport report exactly `propext`, `Classical.choice` and `Quot.sound`. Standalone `leanchecker` replayed both physical endpoint modules, the repository definitions, the definition bridge, and the repository endpoint. [Physical kernel report](terminal_kernel_report.json) · [Repository kernel report](repository_kernel_report.json)

The terminal integration adapter starts from the six physical side books. It generates 187 Lean sources by dispatching the recursive grammar to three augmented shared side books and three augmented horizontal-role books. Each dispatch supplies the actual physical set, independence, size, and outside-neighborhood cardinality to the grammar. The first two unchanged physical node modules come from the frozen release. [Terminal generator](prepare_terminal.py) · [Repository capacity transport](RepositoryAppendedEndpoint.lean)

For a reproducible build, set `FORMAL` to the [frozen physical project](../kernel700/README.md), `OLD_ROLE` to the compiled [width-seven extension](../kernel700/ROLE_EXTENSION.md), `FACTORS` to the compiled [92-label physical realization](../cycle4_kernel/README.md), and `BOOKS` to the compiled [remaining side books](../cycle5_kernel/README.md). Each of the last three paths denotes the directory containing its Lean object tree. Set `BIN` to the Lean 4.32.2 toolchain's bin directory. Set `OUT` to a fresh writable output path.

```sh
python3 -IB synth/cycle5_review/prepare_terminal.py "$FORMAL" "$OUT"
python3 -IB synth/kernel700/check_role_extension.py "$FORMAL" "$OUT" "$BIN" \
    --reuse-objects "$OLD_ROLE" --reuse-objects "$FACTORS" --reuse-objects "$BOOKS"
python3 -IB synth/cycle5_review/check_repository_endpoint.py "$FORMAL" "$BIN" \
    "$OUT/repository" "$OUT/objects" --reuse-objects "$OLD_ROLE" \
    --reuse-objects "$FACTORS" --reuse-objects "$BOOKS"
```

The terminal checker records the axioms and standalone kernel replays in `$OUT/kernel-release.json`. The repository checker records the capacity-definition transport in `$OUT/repository/appended-repository-report.json`.

## Independent three-use upper check

At observer weight $9/16$, 26 words fit in three coordinates and 27 do not. The standalone checker chooses a largest slice, enumerates all its quiet subsets up to square symmetries, and enumerates every possible seven-slice size profile with total 27 up to rotations and reflections. Two adjacent slices project to an ordinary independent square set, of size at most ten by the Lovász bound. The checker allows every profile subject to that bound and its computed one-slice maximum. For each profile and first slice, it tries every extension while maintaining exact loads on all 343 observers. All 141,008 starts were exhausted. [Standalone C++17 source](check_quiet_cube.cpp) · [26-word witness and independent slice proof](../../dual/cycle5_observers/RATIONAL_TEST.md)

From this directory run the following commands.

~~~sh
c++ -std=c++17 -O3 check_quiet_cube.cpp -o /tmp/check-quiet-cube
/tmp/check-quiet-cube
~~~
