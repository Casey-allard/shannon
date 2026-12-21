# c7-pod-l — Phase 4 lead member: rigorous `21 ≤ α(Q²) ≤ 22`

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-66` (`solve-p4-l`).
**Phase-4 dir:** `runs/phase4/pod_l_lower/`.

## Objective

Decide exact `α(Q²) ∈ {21,22,23}` (Phase 3 interval), using symmetry /
`G′=Q²[N̄(0)]` (1672 vertices), advanced exact max-clique/MILP, targeted
22/23 search or 23 upper; continue theta-tightness. No finite-only Θ claim.

## Lead results (new UPPER bound `α(Q²) ≤ 22`)

Chain (also independently established by `c7-l-w3`):

1. **Row-fibre integer relaxation max 23** (Pod V / lead reproduced):
   maximal cliques of `Q` = 1379 (49 size8 + 1330 size7); `m_x=|S_x|∈[0,4]`,
   `Σ_{x∈C}m_x≤4`; LP 24.5, integer max 23.
2. **Every size-23 solution has `m_x∈{0,1}`.** By vertex-transitivity of
   `Aut(Q)` on `Z7²`, if any optimal `m` had `m_x≥2` then some optimal `m`
   would have `m_0≥2`. Lead MILP:
   `m_0≥0 → max 23`, `m_0≥1 → 23`, `m_0≥2 → 22`, `m_0≥3 → 19`,
   `m_0≥4 → 16`. Hence no size-23 integer solution has any `m_x≥2`; all are
   0/1 supports `S0⊂Z7²`, `|S0|=23`, `|S0∩C|≤4` for all maximal cliques `C`.
3. **All 0/1 supports form one `Aut(Q)`-orbit of size 147.**
   Lead reproduced the 147 images of representative
   `S0=(0,1,2,3,5,11,13,15,16,18,20,21,24,26,28,31,33,36,37,39,41,46,48)`,
   verified every image satisfies clique constraints, added no-good cuts
   `Σ_{x∈S0}m_x≤22` for all 147 with binary `m`, `Σm=23` and clique
   constraints → HiGHS **infeasible** (`verify_support_orbit.json/.txt`).
   w3 obtained the same (initial orbit147 then infeasible).
4. **No support lifts to a 23-code.** A 23-code with 0/1 row support `S0`
   is exactly a graph homomorphism `f:Q[S0]→complement(Q)` (for every edge
   `xx'` of `Q[S0]`, `f(x)−f(x')` must be a distinct non-adjacent
   difference, i.e. one of the 22 nonedges `A=Z7²\(S∪{0})`; non-adjacent rows
   unconstrained). Lead C++ arc-consistency/backtracking and independent
   Python implementation both report **INFEASIBLE** for the representative
   `S0` (1128 nodes; `Q[S0]`: 23 vertices, 128 edges, max degree12). w3
   independent search (WLOG `f(S0[0])=0`) infeasible in 23 nodes; w1
   `csp_fast_rep` UNSAT nodes24.
5. Therefore no size-23 independent set exists; with w1's verified 21-set,
   **`21 ≤ α(Q²) ≤ 22`**; equivalently `α(G′)∈[20,21]`. Exact value open in
   `{21,22}` (no 22-set found).

Other checks:
- Finite defect update (w3): `δ₂ ≥ 1−22/27.21453015=0.1916083108`,
  `φ₂ ≥ 0.00421115351` via positive dual max `μ_max2=1238.266…` (finite only).
- Theta-tightness: still no multiplicative upper bound below
  `θ(Q)=5.216754752740535` and no theta-rate family. w2 completed order-72
  isotypic bases for `G′` (27 irreps, 1672 columns, `max|BᴴB−I|=6.36e−14`)
  and edge-orbit cache (6759 orbits), but the matrix-free barrier for
  `θ(G′)` stalled at useless dual y≈1915; no `θ(G′)` bound beyond
  `≤θ(Q²)=27.21453`. Fractional Haemers: `√21≤Θ(Q)≤H_f≤6.125`, no
  `d/s<5.21675` representation.
- `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` (one-way only; see BLOCKER/LEDGER).

## Files

`scripts/rowfibre_solutions.py` (no m_x≥2 probe; plus m0 test inline),
`scripts/rowfibre_enum.py`, `scripts/verify_support_orbit.py`,
`scripts/realize_support.py`, `scripts/csp_hom.cpp` (source only; binary
deleted), `scripts/csp_local.py`, `scripts/fetch_phase3?` no.
Outputs: `rowfibre_probe.txt`, `rowfibre_enum.txt`, `verify_support_orbit.*`,
`csp_hom_result.txt`, `csp_hom_log.txt`, `rowfibre_enum.json`.

All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`, pinned python); no installs/git/
protected paths; binary deleted.
