# Independent exact verification of the four P4 co-homomorphism witness maps

**Agent:** `pod4-witness` (Pod 4 witness lab), Round-2 support for PO-1 / task-20.
**Status:** `computer-assisted (exact arithmetic)` (maps); phi values are float LP cross-checks.
**Scope:** the lead's Round-2 reassignment: check the four co-homomorphism witness maps
used to refute `P2-W04-CLOSEDWALK-FCC` by Vrana P4 monotonicity under gate v7.

## Convention
Vrana order: `G ≤ H` iff there is a graph homomorphism `Ḡ → H̄`. A map
`f: V(G) → V(H)` is such a homomorphism iff for every edge `{u,v}` of `Ḡ`, the pair
`{f(u), f(v)}` is an edge of `H̄` (so in particular `f(u) ≠ f(v)` on every `Ḡ`-edge;
non-edges of `Ḡ` impose no constraint).

## Exact edge-by-edge map verification (`verify_cohom_maps.py`)

| relation | map `f: V(G)→V(H)` | `|E(Ḡ)|` edges checked | bad images | verdict |
|---|---|---:|---:|---|
| `P3 ≤ Kbar_2` | `[0,0,1]` | 1 | 0 | **PASS** |
| `C4 ≤ Kbar_2` | `[0,0,1,1]` | 2 | 0 | **PASS** |
| `P6 ≤ Kbar_3` | `[0,0,2,2,1,1]` | 10 | 0 | **PASS** |
| `P6 ≤ C7` | `[0,0,4,4,2,2]` | 10 | 0 | **PASS** |

Complement graphs used: `P3̄` has unique edge `{0,2}`; `C4̄` edges `{0,2},{1,3}`;
`P6̄` all non-consecutive pairs (10 edges); `C7̄` edges at cyclic distance 2 or 3;
`Kbar_m` is edgeless so `Kbar_m̄ = K_m`. The script prints the full edge-by-edge
table in `output.json → homomorphism_checks[*].edge_by_edge`.

## Independent recomputation of the P2-W04 corner values (float LP)

Weights `w_v = c4(v)^3 * c5(v)^(-2.23)` with `c_j(v)=((I+A)^j)_{vv}` and
`phi(G)=1/max_{b∈C(G)} min_v b_v`, recomputed with HiGHS LP from the manifest definition
(`output.json → p2w04_phi_values`). Values agree with the published Round-2 p1f-w2 values
to ≤2e-15.

| violation | required | phi(G) | phi(H) | excess | confirmed |
|---|---|---:|---:|---:|:---:|
| `P3 ≤ Kbar_2` | `phi(P3) ≤ 2` | 2.436977360452 | 2 | +0.436977360452 | yes |
| `C4 ≤ Kbar_2` | `phi(C4) ≤ 2` | 2.068510089292 | 2 | +0.068510089292 | yes |
| `P6 ≤ Kbar_3` | `phi(P6) ≤ 3` | 3.373720863911 | 3 | +0.373720863911 | yes |
| `P6 ≤ C7` | `phi(P6) ≤ phi(C7)` | 3.373720863911 | 3.278602262107 | +0.095118601804 | yes |

`phi(Kbar_2)=2` and `phi(Kbar_3)=3` are exact (C(Kbar_m) has b_i≥r, Σ_i b_i≤1).
The map verification is exact discrete combinatorics; the phi values are numerical
LP cross-checks (weights involve `c5^(-2.23)`), not needed for exactness of the maps.

## Reproduce
```
cd runs/round2/pod4_witness/cohom_maps
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error verify_cohom_maps.py > captured_output.txt
```
No new upper bound or Θ(C7) corridor claim is made. No protected path modified.
