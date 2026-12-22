# c7-e-w4 — Phase 39: general 7D greedy cover construction did NOT converge; honest failure/partial

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 39; same roster) |
| Target | build general 7D hitting K≤F7^21 via greedy/random 21-column covers + local repair; evaluate R2/Rφ via MITM D-trie; seek below n9 or ≤0 |
| Status | **FAILED/PARTIAL: no general 7D hitting cover was constructed or evaluated before deadline.** Random 21 columns over F7^7 + single-column stochastic repair on the 823542-point uncovered mask did not reach zero uncovered; first deterministic repair returned None after 20 sweeps (stochastic repair killed at deadline with log only `points (823542,7)`). No R2/Rφ values for any general K; no drop/negative claim. EOH out of scope; corridor unchanged. |

## 1. What was attempted

- Enumerated all nonzero `k∈F7^7`: 823542 points; columns `c_i∈F7^7`,
  K columns `c_i`; hitting iff every nonzero k has some `k·c_i∈{3,4}`.
- `scripts/01_general7d_cover.py`: random21 columns; compute coverage mask
  over all823542 points; repair by removing one column, finding points whose
  only covering column is that one (plus currently uncovered), sampling400
  candidate replacement columns, choosing max coverage and accepting
  improvements/stochastic escapes. First deterministic sweep version
  returned no cover after20 sweeps; stochastic repair (`max_steps=6000`) was
  still running when killed at deadline. Log only `points (823542,7)`.
- MITM D-trie (9+12 split) and evaluator code were prepared in the same
  script but not reached because no cover was obtained.

## 2. Coverage / values

**General covers evaluated: 0.** No K rows/D/R2/Rφ for general 7D covers.
For reference only (Phase36, not recomputed here): n21 direct-sum minima
R2 `.050201623218` at n9best⊕2×n6R2min and Rφ `1.011856245252` at
2×n9Rphimin⊕line; both above n9 R2 `.006290758767` / Rφ `.429682791149`.
No R2/Rφ≤0 and no drop below n9 claimed in this member.

## 3. Missing work / obstruction

Greedy set cover over 823542 points needs either stronger multi-column
repair/bitmask algorithm or a direct-sum/shear seed with hitting-preserving
local moves; current single-column repair failed to converge. General
RREF/shear/local search and MITM evaluation remain unfinished. No uniform
proof; no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_general7d_cover.py` → `outputs/general7d_cover.json`, `.log`
Read-only inputs: none beyond built-in F7 point enumeration; Phase36 values
recorded as reference. Only this member dir written; no pycache; no git.
