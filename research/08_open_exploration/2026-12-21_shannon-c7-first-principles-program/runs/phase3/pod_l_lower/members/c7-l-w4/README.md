# c7-l-w4 — Phase 3: independent certification/audit for α(Q²) and G′

**Worker:** `c7-l-w4` (Pod L, task `task-64`). **Target:** independent
importable exact verification for `Q=Q_(1,2,3)`, `Q²`, the 1672-vertex
reduced graph `G'`, and audit of phase-3 sibling candidates.

## Files

- `scripts/01_audit_phase3.py` — independent reconstruction of Q/Q²/G′,
  stabilizer orbits, w1 21-set audit, w5 20-set audit, w3 fibre certificate
  audit, w2 irrep consistency, w1 meta/edge audit.
- `scripts/max_clique_bnb.cpp` — Tomita-style greedy-colouring bitset maximum
  clique branch-and-bound on the complement of G′ (C++ source; binary was
  compiled only in `scratch/` and deleted).
- `outputs/phase3_audit.json/.txt`, `outputs/01_run.log`,
  `outputs/test_bnb_25s.*`, `outputs/test_bnb_seed30.*` (honest timeouts).

## 1. Q, Q², and G′ structure (independently recomputed)

Use `S = π_H({-1,0,1}³\{0})` for `H=<(1,2,3)>`, `|S|=26`.

- `Q = Cay(Z7²,S)`: 49 vertices, 26-regular, α(Q)=**4** exact; exact
  independent-set counts k=0..5 are `1,49,539,1372,735,0`; 735 max 4-sets.
- `Q² = Q ⊠ Q`: 2401 vertices, degree `27²−1 = 728`.
- Fix vertex 0. `G' = Q²[N̄(0)]` has **1672 vertices**, **444,588 conflict
  edges**, complement 952,368 edges, degrees **215..648** (not regular).
- Stabilizer `K` of 0 in `Aut(Q²) = (Aut Q)² ⋊ S2` has order **72**
  (`GL` linear stabilizer of S has order 6; `|Aut(Q)|=294` affine).
  It has **45 orbits** on G′ with sizes
  `[4^4, 8^3, 12^3, 24^17, 36^3, 72^15]`, and **42,816 orbits on ordered
  pairs** (Burnside; fixed-point histogram over K: 0:27, 4:24, 22:12,
  40:4, 262:4, 1672:1). These match w3's `gprime_structure.json` exactly.

## 2. Certified α(Q²) bounds: **21 ≤ α(Q²) ≤ 24**

### Upper bound α(Q²) ≤ 24 (independently audited w3 row-fibre certificate)

Verified in this run:

- Explicit 8-clique in Q:
  `C=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]`; all 28 pairs are
  Q-edges.
- All 294 affine images `A(C)` (`A∈Aut(Q)`, |Aut(Q)|=294 with
  multiplicity) are 8-cliques; there are 49 distinct images and **every
  vertex is covered exactly 48 times**.
- For any independent `T⊂Q²` and `x∈V(Q)`, row fibre `T_x` is independent
  in Q; for clique C, `∪_{x∈C}T_x` is independent in Q (cross pairs cannot
  be equal/related), hence `Σ_{x∈C}|T_x| ≤ α(Q)=4`. Averaging all 294
  images with weight 1/48:
  `|T| = Σ_x |T_x| ≤ (294/48)·4 = 49/2 = 24.5`, so integer `|T|≤24`.
- Exact arithmetic: bound `49/2`, floor **24**.

This independently certifies α(Q²)≤24 (and α(G′)≤23). It also answers the
Phase-3 question: **α(Q²)≤26 is certified (indeed ≤24).**

### Lower bound α(Q²) ≥ 21 (w1 21-set audited exactly)

`c7-l-w1/outputs/q2_ils_cpp.json` reports `best_Gprime=20, best_total_Q2=21`
with 20 indices into its `allowed` list. That list is exactly our Gp ordering
(verified `w1 q2_meta.json allowed == our Gp`). Decoding `{origin} ∪ 20
G′-vertices` gives **21 vertices with 210 pairs, 0 conflicts**; exact
independent set in Q². Thus **α(Q²)≥21**, and after translating a maximum
set to contain 0, **α(G′)≥20**.

The phase-2/phase-3 w5 20-set (`outputs/q2_ils.json`, 20 indices) was also
decoded and exactly verified (190 pairs, 0 conflicts).

### Bottom line intervals

```
21 <= alpha(Q^2) <= 24,      20 <= alpha(G') <= 23.
```

Exact α(Q²) in `{21,22,23,24}` remains open.

## 3. Exact/MILP/B&B attempts and theta(G′)

- Our C++ bitset max-clique B&B on the complement of G′ (Tomita MCS-style
  greedy colouring, 1672 vertices) was run with a hard time limit. With the
  verified G′-size-19 seed (from the phase-2 20-set) the 30 s run found no
  improvement and reports `timed_out=true` (`outputs/test_bnb_seed30.*`);
  the seed-20 extension from w1's 21-set was not re-run after the update.
  **No upper bound is claimed from the B&B**; the rigorous upper 24 is the
  exact algebraic row-fibre certificate.
- w1's own `q2_bb_result.json` is empty (B&B pending/no result); w5's
  `q2_milp_status.txt` reports HiGHS MILP on Q² did not return within the
  limit, no incumbent/bound.
- **θ(G′) upper bounds:** induced-subgraph monotonicity gives
  `θ(G′) ≤ θ(Q²) = θ(Q)² = 27.214530150240957`; trivial lower `θ(G′)≥α(G′)≥20`.
  The symmetry-reduced full K-invariant theta SDP has **42,816 ordered-pair
  variables** (computed by Burnside), so it is not tractable here; no exact
  θ(G′) value or residual claim is made. Thus θ(G′) alone is looser than the
  exact row-fibre 24 bound; α(Q²)≤26 follows already from the fibre bound.
- No exact α(Q²) certificate beyond `[21,24]` is claimed; no capacity claim.

## 4. Cross-worker Phase-3 audit

- **w1:** `q2_meta.json` allowed list/order and edge counts match ours
  (1672; 444588; complement 952368). 21-set verified (210 pairs, 0
  conflicts). `q2_bb_result.json` empty (pending).
- **w3:** G′ data (edges, 45 orbits, orbit-size list, degree range,
  42,816 pair orbits, fixed-point counts) match independently; fibre
  clique certificate verified exact (clique8, 294 images, coverage48,
  `49/2`→24). w3's 20-set/defect is consistent; no error found.
- **w5:** phase-3 20-set verified (190 pairs, 0 conflicts); MILP status
  honestly reports timeout/no bound; no overclaim.
- **w2:** `g0_irrep_multiplicities.json` dimension sum = 1672 (consistency
  check); no theta(G′) SDP value was present to audit.
- **Lead Delsarte integer outputs:** not used in any bound here (the M26
  output reports negative minimum Fourier value; deferred).

## 5. Deliverable status

All scripts run with `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. The compiled C++
binary was removed from `scratch/`; source remains in `scripts/`.
