# c7-pod-t — Phase 1 lead (task-52)

Same 6-member roster as Phase 0 (no new agents). Phase-1 writes confined to
`runs/phase1/pod_t_tensor/`; Phase-0 files were read-only references.

**Lead work / scripts (`scripts/`, outputs in `outputs/`).**
- `jacobian_d4.py` — exact Jacobian rank at `T_cover`: maps-only rank 40/64
  (not a submersion); including δT directions in K3/P3/77 only 40/42/44.
- `dominance_fast.py` — modular search for a nondegenerate `D4`-restriction
  base point on the 77-support family `{3,5,7}`; found seed 6 trial 188
  (integer maps A,B,C, maps-only Jacobian rank 64).
- `lift_dominance.py` — exact rational lift: solves `(A⊗B⊗C)T1=D4` over Q,
  finds T1 with 64 nonzero entries, nonzero diagonals, lcm denominator
  253562400; verifies maps-only Jacobian rank 64 mod 1000003
  (`outputs/dominance_fast.json`, `outputs/dominance_lift.json`).
- `dominance_t4.py` — reconstructs w4 sparse rank-4 tensor maps (coordinate
  projection {0,2,4,6}) and checks its maps-only Jacobian rank is 40/64
  (singular; dominance does not cover sparse points).
- `f77_structure.py` — constructs the three 77-support families and support
  counts (77 = 49 clique + 14 + 14).
- `sparse_maps_lead.py` — numeric least-squares D4 maps for the lead minimal
  O20 all-ones support (residual 1.4e-16; later made exact by w3 block ansatz).

**Key lead conclusions:** generic `Q(T)≥4` on a nonempty Zariski-open dense
subset of each maximal 77-support space (two independent exact witnesses, maps
only Jacobian rank 64; mode-permutation symmetry; caveat singular sparse
points); verified 77-family structure; sparse candidates remain open.
Details in `../PHASE1_RESULTS.md`, `../BLOCKER.md`, `../LEDGER.md`.
