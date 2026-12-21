# p3-w05 — Co-hom certificate verification II: P6 ≤ Kbar_3 and P6 ≤ C7

**Status: `computer-assisted (exact arithmetic)`.** Independent verification for the gate-v7
refutation audit. Not a candidate (`is_candidate: false`). All work is in this directory.

## Exact graph order used by gate v7 (determined)

Gate v7 (`checks/verify_candidate.py`, `GATE_VERSION = "2026-12-20-v7"`, sha256
`428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`) uses the
**co-homomorphism order** (Vrana C3/P4 order):

> `X <= Y` iff there exists a map `f : V(X) -> V(Y)` such that for all distinct `u,v ∈ V(X)`:
> `uv ∉ E(X)` implies `f(u) ≠ f(v)` and `f(u)f(v) ∉ E(Y)`.
> Equivalently, `f` is a graph homomorphism of complements `bar(X) -> bar(Y)`
> (every edge of `bar(X)` maps to an edge of `bar(Y)`).

This is the order under which gate v7 asserts the four small-graph co-homomorphisms
`P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7` (source lines 296–301) and
compares values with `v[lower_key] <= v[upper_key] + 1e-12` (source line 305); i.e. the
gate checks **`v[P6] <= v[Kbar_3]`** and **`v[P6] <= v[C7]`** (lower-graph value ≤
upper-graph value). The same order explains the Round-1 kill note "Vrana C3/P4 co-hom
contravariance on K2 <= Cbar7 (hom bar(K2)=empty2 -> bar(Cbar7)=C7 constant)" in
`SYNC_01.json`: `K2 <= Cbar7` holds by the constant homomorphism `empty2 -> C7`.

### Order disambiguation (exhaustive counts)

| relation | maps enumerated | count |
|---|---:|---:|
| co-hom `P6 -> Kbar_3` | `3^6 = 729` | **6** |
| co-hom `P6 -> C7` | `7^6 = 117,649` | **168** |
| co-hom reverse `Kbar_3 -> P6` | `6^3 = 216` | 24 |
| co-hom reverse `C7 -> P6` | `6^7 = 279,936` | **0** |
| ordinary hom `P6 -> Kbar_3` (edges→edges) | 729 | **0** |
| ordinary hom `P6 -> C7` (edges→edges) | 117,649 | 224 |
| co-hom `P3 -> Kbar_2` (other v7 pair) | `2^3 = 8` | 4 |
| co-hom `C4 -> Kbar_2` (other v7 pair) | `2^4 = 16` | 2 |

The ordinary homomorphism order fails for `P6 -> Kbar_3` (0 maps), whereas co-homomorphisms
exist; the direction matters (`C7 -> P6` has 0 co-homomorphisms). Note `P6` and `Kbar_3`
are actually co-hom-equivalent (both directions exist: 6 and 24 maps).

## Explicit certificates

### 1. `P6 <= Kbar_3` (Kbar_3 = empty graph on 3 vertices)

- Exhaustive enumeration: 729 maps, **6 co-homomorphisms**.
- Lexicographically first map: **`f = (0, 0, 1, 1, 2, 2)`**, i.e. `0→0, 1→0, 2→1, 3→1, 4→2, 5→2`.
- Edge-by-edge check on all 10 non-edges of P6 (all pairs at distance ≥2):
  `(0,2),(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5)` map respectively to
  `(0,1),(0,1),(0,2),(0,2),(0,1),(0,2),(0,2),(1,2),(1,2),(1,2)` — every image pair is
  distinct and is a non-edge of `Kbar_3` (as `Kbar_3` has no edges). All 10/10 checks pass.

### 2. `P6 <= C7`

- Exhaustive enumeration: 117,649 maps, **168 co-homomorphisms**.
- Lexicographically first map: **`f = (0, 0, 2, 2, 4, 4)`** (0→0, 1→0, 2→2, 3→2, 4→4, 5→4).
- Edge-by-edge check on the same 10 non-edges of P6 maps to
  `(0,2),(0,2),(0,4),(0,4),(0,2),(0,4),(0,4),(2,4),(2,4),(2,4)`. In `C7` (edges are cyclic
  differences ±1), each pair has cyclic difference 2, 3, or 4 — always distinct and
  non-adjacent. All 10/10 checks pass.

Both certificates are in `certificate.json` / `output.json` under `certificates`, including
the full per-pair lists (`nonedge_edge_checks` with `images_distinct`, `target_is_edge`,
`co_homomorphism_condition_holds`) and the complement-homomorphism view
(`complement_homomorphism_edge_checks`, every edge of `bar(P6)` maps to an edge of
`bar(target)`). `certificate.json` is byte-identical to `output.json` (both exact captured
script stdout; sha256 `e4d34dc19ef93fd395e56accbda364a9e144e9fd7c06445ef9745a50c9fe9d11`).

## Gate monotonicity direction confirmation

The two verified co-homomorphisms require exactly the two directions the gate enforces:
`v[P6] <= v[Kbar_3]` and `v[P6] <= v[C7]`.

Frozen Round-1 candidate outputs (read from
`runs/round1/pod2_vrana/candidates/<id>/output.json`):

| candidate | v[P6] | v[Kbar_3] | v[C7] | P6 − Kbar_3 | P6 − C7 | P6≤Kbar_3 | P6≤C7 |
|---|---:|---:|---:|---:|---:|:---:|:---:|
| P2-W04-CLOSEDWALK-FCC | 3.373720863910995 | 3.0 | 3.278602262107158 | 0.3737208639109948 | 0.0951186018038368 | **FAIL** | **FAIL** |
| P2-W22-MS-QUAD-47 | 3.295081967213115 | 3.0 | 3.295081967213115 | 0.2950819672131151 | 0.0 | **FAIL** | pass (equality) |

Fresh gate-v7 runs (saved here as `gate_v7_P2-W04-CLOSEDWALK-FCC.json` and
`gate_v7_P2-W22-MS-QUAD-47.json`, both exit code 2, `gate_version: "2026-12-20-v7"`):
- P2-W04-CLOSEDWALK-FCC: `passed: false`; failed checks
  `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`,
  `gate0.monotonicity.P6_le_Kbar_3`, `gate0.monotonicity.P6_le_C7`.
- P2-W22-MS-QUAD-47: `passed: false`; failed check
  `gate0.monotonicity.P6_le_Kbar_3` only (P6 and C7 are equal at 201/61).

These match `SYNC_01`/Round-2 redirect: gate v7 refutes both Round-1 provisional Species-2
candidates by co-homomorphism monotonicity.

## Reproduce

From this directory (`runs/round2/refutation_audit/contrib/p3-w05/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
cmp output.json certificate.json
```

Runtime ≈ 1.4 s. The script reads only `checks/verify_candidate.py` and the two frozen
Round-1 `output.json` files, plus the two saved gate-v7 JSONs when present; it writes nothing
and prints a single JSON certificate. Fresh gate runs, from the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json \
  --json-out runs/round2/refutation_audit/contrib/p3-w05/gate_v7_P2-W04-CLOSEDWALK-FCC.json
```

(and analogously for P2-W22-MS-QUAD-47).

## Files

- `script.py` — exhaustive co-homomorphism search + edge-by-edge certificate builder + gate
  source/direction confirmation (sha256 `799892f04df2b38958006c0512944f9e3ae5df4c8e638bba6f5a17df674799c4`).
- `output.json`, `certificate.json` — exact captured certificate output (identical).
- `gate_v7_P2-W04-CLOSEDWALK-FCC.json`, `gate_v7_P2-W22-MS-QUAD-47.json` — fresh gate-v7
  result records for the two refuted provisional candidates.
- `submission.json` — evidence-contract metadata (`is_candidate: false`).

## Scope / honesty

The co-homomorphism existence statements are exact finite combinatorics: explicit maps are
checked on every source non-edge, and exhaustive enumeration over all maps confirms the
counts. No floating-point tolerance is used for these checks. The monotonicity inequality
`phi(X) <= phi(Y)` for co-homomorphism-monotone upper-bound functionals is the Vrana axiom
being tested by gate v7; the gate itself enforces it numerically with a `1e-12` additive
tolerance. This note does not itself prove any Θ(C₇) bound or corridor movement.
