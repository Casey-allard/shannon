# Physical proof extension for role-dependent side books

The one-role physical release proves `3.258840750499041103495688991451 < ShannonBounds.shannonCapacity (SimpleGraph.cycleGraph 7)`. Lean 4.32.2 checked the physical independence, cardinality and parity sum of the 1,413-row side book, the updated physical DAG and the terminal assembly. Both `FalsifaiC7.Mixed700.RoleSeven.GeneratedDAG.c7LowerBound` and `FalsifaiC7.Mixed700.RoleSeven.certifiedLowerBound` report exactly `propext`, `Classical.choice` and `Quot.sound`. Standalone `leanchecker` replayed both final modules. The 226 generated source files have a common SHA-256 manifest, and the report records the external import digests. [Physical release report](role_physical_release_report.json) · [Repository capacity theorem](CAPACITY_BRIDGE.md) · [Generator](prepare_role_extension.py) · [Build driver](check_role_extension.py)

The generator identifies factors by their complete point sets and maps each selected row into the frozen 88-label factor table. Horizontal and vertical ports dispatch on `(width,left operand,right operand,role)`. `own` ports keep their defined side. The same physical side term is used at every occurrence of a given key. The generated cross proofs check the specific side identities required by the `N/A` and `N/D` cases. A change in a count alone cannot provide a physical separation witness.

The extension reuses every frozen factor, separation matrix, histogram, default side book, terminal geometry and unmodified leading physical-DAG module. The two extra width-seven sides in the three-role construction are handled as distinct physical sets. The generator can reuse a side from an earlier extension after comparing its entire canonical row inventory, width and both counts. The source tree for each extension has its own top-level Lean module name. Its proof namespace remains inside `FalsifaiC7.Mixed700`.

Run the following from the repository root after the [pinned source checkout and shared physical build](README.md#reproduction). Keep its shell variables `SRC`, `OUT` and `BIN`. Its factor table and six source data hashes are pinned in the generators and independent physical verifier. Use a fresh output directory for each source generation. The build driver compiles only modules in that directory and polls any frozen dependencies that another process is still compiling.

```sh
STAGE=research/05_exact_theta_stages/stage26_theta_c7
KERNEL="$STAGE/synth/kernel700"
SHARED="$OUT/formalization"
ONE="$STAGE/scratch/cycle3/role-seven-reproduction"
THREE="$STAGE/scratch/cycle3/three-roles-reproduction"
python3 "$KERNEL/prepare_role_extension.py" "$SHARED" "$SRC/ahmed" \
  "$SRC/sparks" "$STAGE/primal/mixed700/role_mincut_masks.json" "$ONE"
python3 "$KERNEL/check_role_extension.py" "$SHARED" "$ONE" "$BIN" --wait
python3 "$KERNEL/prepare_role_extension.py" "$SHARED" "$SRC/ahmed" \
  "$SRC/sparks" "$STAGE/primal/mixed700/cycle3_role_masks.json" "$THREE" \
  --name ThreeRoles --reuse-extension "$ONE"
python3 "$KERNEL/check_role_extension.py" "$SHARED" "$THREE" "$BIN" \
  --reuse-objects "$ONE/objects" --wait
```

The one-role source generation creates 226 files and reuses the first 37 frozen node chunks. The three-role generation creates 830 files, imports the complete one-role width-seven book, and checks the selectors producing `3.258840750502150136322809799879`. The build driver follows actual imports and leaves unreferenced alternative proof implementations unbuilt. `compile-progress.json` and the release theorem’s transitive axiom report distinguish partial compilation from a finished endpoint. The first added physical factor in the later insertion construction requires a separate factor-table extension.

Cache stamps cover the source, fixed compiler version, local dependency stamps and the SHA-256 digests of every direct external object and available private, server, and IR companion. A changed input invalidates its dependents. Each successful release checks the transitive axiom inventories for both final theorems, replays both modules with standalone `leanchecker`, and records the exact external hashes in `kernel-release.json`. The `--audit-only` switch repeats the release checks from completed objects without creating reusable build stamps.
