# Submission — c7-pod-s/c7-s-w4, Phase 49 (task-216)

**Scope:** `runs/phase49/pod_s_spectral/w4_independent_cycles/` only. Prior dirs read-only.

## Results

- Extracted row-type transition graph from eight crystals (n9base,Rphibest,n12 D171/D149/Rphibest/tensor,n15,n18): **85 row types,212 directed observed edges,22 types with h<0**. Trie Rphi values reproduce known exactly.
- h(R)=φ(C)−P_nz ln1/u1; min h=−.588862605762 at q=(0,0,1) deterministic nonzero. Karp min cycle mean **−.5888626057616761** (self-loop type6 q=(0,0,1)); explicit negative cycles: self-loop[6];2-cycle[6,8] q=(0,0,1)↔(0,.11557,.88443) mean −.409860690658; 3-cycle[6,4,31] mean−.175371320068. Negative-state examples & all edges in outputs.
- **No actual Rphi≤0:** negative cycle is type-graph abstraction artifact. Self-type edges occur finitely many times in finite-depth tries (counts n9base98,n9Rphibest139,D171468,D149570,Rphibest434,tensor276,n15 1096,n18 3920); negative rows have negative weighted contribution (−.884 n9base,−1.251 D171,−1.768 n18) but positive rows dominate; net Rphi positive all eight crystals (.516432,.429683,.638259,.661999,.573899,.593695,.843854,1.032863).
- Closure/realizability gap: cycles span incompatible prefixes/crystals and cannot be iterated infinitely under depth/K constraints; no counterexample Rphi≤0/R2≤0. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_cycles.py`, `scripts/02_cycle_audit.py`; `outputs/01_type_cycles.json`, `outputs/02_cycle_audit.json`.
