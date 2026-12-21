# c7-pod-t — Phase 2 lead (task-59)

Same 6 roster (no new agents). Phase-2 writes under `runs/phase2/pod_t_tensor/`.

**Lead work / scripts (`scripts/`, outputs in `outputs/`).**
- `coord_blocking.py` — min hitting set of the 35 coordinate 4-subsets `W`
  inside the 56 P3 off-diagonal triples = **7**; explicit minimal escape support
  O7 blocking all W while escaping P3 (7952) and F357 (3752) monomial hyperedges
  (`outputs/coord_blocking_P3.json`, `coord_blocking_escape_P3.json`).
- `block_ansatz_O7.py` + exact rational solve — block-ansatz `A=B` partition
  search for O7; found exact certificate blocks `[(0,1,2,5),(3,),(4,),(6,)]`
  with C rows `[0,1/2,0,0,0,0,0]`, `[0,-1,1,0,0,0,0]`, `[0,0,0,0,1,0,0]`,
  `[1,-1/2,0,0,0,0,0]`; `(A⊗B⊗C)T = D4` exactly over Q
  (`outputs/block_ansatz_O7_cert.json`); independently verified by w4/w5.
- `test_O7_candidate.py` — O7 all-ones ranks `(7,7,7)`, cliqued support, LS D4
  residual `4.5e-16` (diagnostic).
- `jacobian_sparse_strata.py` — at the 16 exact phase-1 rational D4 points:
  maps-only Jacobian ranks 40..56 (never 64); combined `[δT in support|maps]`
  equals maps-only (δT directions in the maps image); thus no dominance.
- `numeric_o34_rank.py` — general (non-symmetric) numeric LS solutions for O34
  all-ones; maps-only numeric ranks 56..61 (<64), residual ~1e-15.
- `pair_block_O34.py` — random ordered pairs of block partitions for O34: no
  certificate in 3000 pairs (partial).
- `scan_hard_candidates.py` — LS D4 residual scan on hard w4 sparse candidates
  (background; see output if finished).

**Conclusions:** no corridor move; no `Q=3` tensor / `Q~<theta` / new `H<theta`.
Retractions recorded (w3 36-row Krawczyk; w5 tangent stratum dominance); Phase-1
generic full-77 dominance stands; new all-T coordinate-sealed strata bounds and
O7/block/weighted exact certificates added. Details `../PHASE2_RESULTS.md`,
`../BLOCKER.md`, `../LEDGER.md`.
