# Capacity definitions and the repository endpoint

`ShannonC7.shannonCapacity_eq_shannonBounds` identifies the two real-valued capacities for every finite simple graph. The repository’s `shannonSet_eq_pi` identifies its nested powers with their function-space versions. Those have definitionally equal adjacency predicates to `SimpleGraph.strongPower` in the pinned package. The positive integers are exactly the successors `n+1`, so the two suprema run over the same set of reals. [Bridge](CapacityBridge.lean)

Lean 4.32.2 compiled the repository’s unmodified `ShannonC7/Defs.lean` against the physical project's imported libraries and then compiled the bridge. `leanchecker` replayed both modules. The bridge reports exactly `propext`, `Classical.choice`, and `Quot.sound` as transitive axioms.

`RepositoryEndpoint.lean` transports `FalsifaiC7.Mixed700.certifiedLowerBound` to `ShannonC7.mixed700_lower`, which states `3.258840750499006377651695167198 < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)`. Checking this module requires the physical release gate. [Repository endpoint](RepositoryEndpoint.lean)

To reproduce the bridge check, run the following in the repository root. Add `--endpoint` to the command after compiling `FalsifaiC7.Mixed700.ReleaseGate`. The checker writes its own objects in the output directory and reads the physical project's compiled dependencies.

```sh
STAGE=research/stage26_theta_c7
python3 "$STAGE/synth/kernel700/check_bridge.py" \
  "$STAGE/scratch/kernel/mincut-proof/formalization" \
  .lake/onboarding/lean-4.32.2-linux/bin "$STAGE/scratch/referee/bridge"
```
