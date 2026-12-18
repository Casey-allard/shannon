# Capacity definitions and the repository endpoint

`ShannonC7.shannonCapacity_eq_shannonBounds` identifies the two real-valued capacities for every finite simple graph. The repository’s `shannonSet_eq_pi` identifies its nested powers with their function-space versions. Those have definitionally equal adjacency predicates to `SimpleGraph.strongPower` in the pinned package. The positive integers are exactly the successors `n+1`, so the two suprema run over the same set of reals. [Bridge](CapacityBridge.lean)

Lean 4.32.2 compiled the repository’s unmodified `ShannonC7/Defs.lean` against the physical project's imported libraries and then compiled the bridge. `leanchecker` replayed both modules. The bridge reports exactly `propext`, `Classical.choice`, and `Quot.sound` as transitive axioms.

`RepositoryEndpoint.lean` transports `FalsifaiC7.Mixed700.certifiedLowerBound` to `ShannonC7.mixed700_lower`, which states `3.258840750499006377651695167198 < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)`. Lean 4.32.2 checked this theorem against the completed physical release and reported exactly `propext`, `Classical.choice`, and `Quot.sound`. Standalone `leanchecker` replayed `ShannonC7.Defs`, `CapacityBridge`, and `RepositoryEndpoint`. The report includes source and physical-import digests. [Repository endpoint](RepositoryEndpoint.lean) · [Completed bridge report](repository_bridge_report.json)

To reproduce the bridge check, use the pinned `OUT` and `BIN` variables from the [physical build recipe](README.md#reproduction) at the repository root. Add `--endpoint` to the command after compiling `FalsifaiC7.Mixed700.ReleaseGate`. The checker writes the objects and `bridge-report.json` in the output directory and reads the physical project's compiled dependencies.

```sh
STAGE=research/05_exact_theta_stages/stage26_theta_c7
python3 "$STAGE/synth/kernel700/check_bridge.py" \
  "$OUT/formalization" "$BIN" "$STAGE/scratch/referee/bridge"
```

The stronger width-seven role extension proves `3.258840750499041103495688991451 < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)` as `ShannonC7.mixed700_role_seven_lower`. It reports the same three standard axioms. Standalone `leanchecker` replayed `RepositoryRoleSevenEndpoint`, `CapacityBridge`, and `ShannonC7.Defs`. To reproduce this transport, add `--role-seven-objects <extension>/objects` to the bridge command after compiling the [physical role release](ROLE_EXTENSION.md). [Role endpoint](RepositoryRoleSevenEndpoint.lean) · [Completed role bridge report](repository_role_bridge_report.json)
