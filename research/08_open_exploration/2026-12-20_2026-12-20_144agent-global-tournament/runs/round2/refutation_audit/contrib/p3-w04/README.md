# p3-w04 — Co-hom certificate verification I: `P3 <= Kbar_2`, `C4 <= Kbar_2`

**Status:** `computer-assisted (exact arithmetic)`; independent finite audit for
`runs/round2/refutation_audit/`. `is_candidate: false`, `gate_passed: false` (not a
candidate; refutation-audit certificate only). No `Theta(C7)` bound is claimed.

## Exact graph-order definition used by gate v7

`G <= H` iff there exists a graph homomorphism `bar(G) -> bar(H)` (Vrana's
co-homomorphism order; equivalently a map `f: V(G) -> V(H)` sending every independent
set of `G` to an independent set of `H`). Gate v7 source
`checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v7"`, sha256
`428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`) hard-codes the
pair list `(P3,Kbar_2), (C4,Kbar_2), (P6,Kbar_3), (P6,C7)` and checks
`v[lower_key] <= v[upper_key] + 1e-12`.

## Exhaustive search result

Graphs: `P3`: edges `{0,1},{1,2}`; `C4`: edges `{0,1},{1,2},{2,3},{3,0}`;
`Kbar_2`: empty graph on 2 vertices. Complements: `bar(P3)` edge `{0,2}`;
`bar(C4)` edges `{0,2},{1,3}`; `bar(Kbar_2) = K2` edge `{0,1}`.

| relation | maps enumerated | valid homomorphisms | witness on complements | edge-by-edge |
|---|---|---|---|---|
| `P3 <= Kbar_2` | 8 = 2^3 | 4 | `f=[0,0,1]` | `{0,2} -> {0,1}` edge of `K2` ✓ (1/1) |
| `C4 <= Kbar_2` | 16 = 2^4 | 4 | `f=[0,0,1,1]` | `{0,2} -> {0,1}`, `{1,3} -> {0,1}` ✓ (2/2) |

All valid maps (exhaustive):
- `P3 -> Kbar_2`: `[0,0,1]`, `[0,1,1]`, `[1,0,0]`, `[1,1,0]`.
- `C4 -> Kbar_2`: `[0,0,1,1]`, `[0,1,1,0]`, `[1,0,0,1]`, `[1,1,0,0]`.

The equivalent independent-set formulation was checked on every independent set of
the source (`P3`: `∅,{0},{1},{2},{0,2}`; `C4`: `∅,{0},{1},{2},{3},{0,2},{1,3}`);
it accepts exactly the same 4 maps for each relation, so the two formulations agree
map-for-map. All 24 maps were enumerated; existence is exact and exhaustive.

## Confirmation of gate monotonicity directions

Gate check ids: `gate0.monotonicity.P3_le_Kbar_2` and
`gate0.monotonicity.C4_le_Kbar_2` with required direction
`v[P3] <= v[Kbar_2] + 1e-12` and `v[C4] <= v[Kbar_2] + 1e-12` — exactly the two
relations verified above. Frozen Round-1 values (read-only, unchanged):
- `P2-W04-CLOSEDWALK-FCC`: `P3 = 2.4369773604518072 > 2.0 = Kbar_2` and
  `C4 = 2.068510089292281 > 2.0 = Kbar_2` → both directions **violated**.
- `P2-W22-MS-QUAD-47`: `P3 = C4 = 2.0` → these two directions are satisfied; that
  candidate is refuted by the other gate-v7 pairs `P6 <= Kbar_3`, `P6 <= C7`
  (outside this certificate's scope).

## Files and hashes

- `script.py` (sha256 `cdc41b99…32c97`) — stdlib-only, independent from any other
  worker's verifier; writes `certificate.json` and prints the same JSON to stdout.
- `certificate.json` and `output.json` (identical, sha256 `0bf9be6f…f6f1b`) — exact
  machine-checkable certificate: order definition, gate source lines/hashes,
  exhaustive map lists, edge-by-edge witness checks, independent-set checks,
  direction confirmation and frozen-value comparisons.
- `submission.json` — evidence-contract submission.
- `README.md` — this file.

Run (hygiene): `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`.
Falsifier: any failed edge check, any missing map among all 8/16 maps, an error in the
order definition, or mismatch with the gate inequality refutes this certificate.
