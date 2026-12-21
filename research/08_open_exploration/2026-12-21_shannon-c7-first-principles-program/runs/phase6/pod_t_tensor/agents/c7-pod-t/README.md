# c7-pod-t — Phase 6 lead (task-82)

Same 6 roster (no new agents). Phase-6 writes under `runs/phase6/pod_t_tensor/`.

**Lead work.**
- `scripts/symmetry_automorphisms.py` + `outputs/symmetry_automorphisms.json`:
  computed automorphisms of the nine remaining hard supports. Found **all nine
  have a mode-swap symmetry** (E77_0,6,10,11,13,16,24,28: swap modes 0↔1;
  F567_O34: swap modes 1↔2), each with 2 vertex dihedral autos; the 64 target
  equations collapse to 40 distinct orbits (16 fixed + 24 pairs).
- `scripts/sym_rank_probe.py` + `outputs/sym_rank_probe.json`: symmetric
  56-var rank probe; found symmetric distinct-equation rank 40 points for
  E77_0, E77_10, E77_11 (passed to w3/w1), E77_13 (unconverged), max 39 for
  E77_6, E77_16 (partial run stopped).
- Coordination: routed symmetric Krawczyk40 passes to w1/w5/Pod V exact-rational
  audits; reconciled F2-slice bonus (substantiated F2-only), stray `.npy`
  removal, w4 full-screen numbers; compiled root deliverables.

**Phase-6 outcome:** no corridor move. Symmetric Krawczyk40 sealed four more
hard 77 candidates: **E77_0, E77_10, E77_11, E77_24** (Pod V + w1 + w5 exact
rational audits; full 64×84 maps-only rank 64 at centers too). w2 found an
exact rational symmetric certificate for E77_10. Remaining certificate-less
hard set is **5: E77_6, E77_13, E77_16, E77_28 (the four rank-(7,7,5)
supports), F567_O34_allones**. Full 594-candidate D4-failure screen complete:
no confirmed D4 failure, no `Q=3` signal. Details `../PHASE6_RESULTS.md`,
`../BLOCKER.md`, `../LEDGER.md`.
