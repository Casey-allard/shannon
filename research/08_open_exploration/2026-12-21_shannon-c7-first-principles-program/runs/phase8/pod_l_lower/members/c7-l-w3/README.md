# c7-l-w3 — Phase 8: exact raw-pattern verification of known 90 orbits; custom B&B not completed

Worker `c7-l-w3` (Pod L, task-90), Phase 8. Target: custom exact raw-pattern
search/B&B over all `m∈{0,1,2}^49`, `sum m=22`, clique constraints
(`Σ_{v∈C}m_v≤4` for all 1379 maximal cliques of `Q`), to either find a new
feasible pattern beyond the canonical 90-orbit union or prove only those90
orbits exist (raw count 23912). All lifts of the90 known orbits are UNSAT.

## Exact result of this member

* **Verified exactly: the canonical 90 orbits expand to exactly 23912
  distinct raw integer patterns** (`outputs/known_raw_verification.json`):
  all90 reps and declared orbit sizes (`294×73,147×16,98×1`) reproduce the
  full image set, with per-orbit image counts matching the declared sizes;
  every one of the 23912 raw patterns satisfies `sum=22`, entries in
  `{0,1,2}`, and all clique constraints. Raw count `=23912` is exactly the
  known-union image count; **no new raw pattern was found**.
* **Custom exact B&B was not completed within the available time.** We wrote
  and benchmarked improved C++ search prototypes:
  - `scripts/m22_bb.cpp` — ternary `m∈{0,1,2}` DFS with per-vertex cap
    `min(2, min_{C∋v}(4−clsum_C))`, per-clique capacities, sum bound, MRV.
  - `scripts/binary_bb.cpp`, `binary_bb2.cpp`, `binary_bb_x0.cpp` —
    binary-support B&B with incremental zero-cap clique propagation,
    forced-exact handling, and `x0=1` normalization.
  These prototypes did **not** finish the raw enumeration: binary B&B found
  only12 solutions in first `10^6` nodes (~1.8 s) and did not terminate;
  the ternary DFS likewise did not reach a first solution within the short
  test timeout. Therefore **exhaustiveness / “only90 orbits” is NOT proved
  here**; no new pattern beyond known raw23912 was found either.
* No SAT lift, no22-set, no `M22_FOUND`. Rigorous interval remains
  **`21 <= alpha(Q^2) <= 22`** (`alpha(G')∈[20,21]`). No claim of
  `alpha(Q^2)<=21` or `=21` is made.

## Files

* `scripts/verify_known_raw.py` → `outputs/known_raw_verification.json`
  (exact image-count and validity verification: 90 orbits →23912 raw).
* `scripts/m22_bb.cpp`, `binary_bb.cpp`, `binary_bb2.cpp`, `binary_bb_x0.cpp`
  — custom B&B prototypes (source only; all compiled binaries removed).
* `outputs/max_cliques.txt` — 1379 maximal cliques (49 size8 +1330 size7)
  used by the C++ prototypes.
* `README.md`, `submission.json`.

**Status:** partial exact verification only. The raw count23912 equals the
known90-orbit image set; proving there are no others requires finishing the
custom B&B (or lead's symmetry-broken MILP). Lead's symmetry-broken run
remains the authoritative continuation. No binaries/scratch left.
