# Prior state inherited from base `a5a45703`

Read-only source campaign:
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`
(its `SYNC_01.md`, `SYNC_02.md`, and `runs/round1`, `runs/round2` reports are
the authoritative previous state). Do not write there.

## Certified facts at the base

- `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`; no corridor move.
- `10 <= alpha*(C7⊠²) <= 11`; still open.
- New exact intermediate d6 records M=1119 and M=1120 (seed was 1118; the
  baseline-beating d6 threshold is M=1198). Both are below baseline.
- Half-grid rounding lemma proved and independently checked:
  `M_torus(d) = alpha(C7^⊠d)`. Continuous-torus packings have no finite-d
  advantage over discrete codes.
- Pinned verifier: `checks/verify_lower_and_quantum.py` v1.1.0, sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`,
  selftest 64/64. The exact base copy is reproduced in this campaign's
  `checks/` and should be used.

## Pod-4 upper state to fix

Prior `runs/round2/pod4_upper_round2/ROUPER_REPORT_R2.md` (and
`UPPER_REPORT.md`) records:

- full-K degree-4 lift: 4,957 vars, 22 blocks, 53 equality rows (rank 27),
  44 inequalities (rank 21), A matrix 19,593×4,957;
- CLARABEL full-K m=10/m=11 `MaxTime` after 1 iteration (~577/589 s) with
  non-PSD primal/dual garbage; modes X/E `NumericalError`/non-PSD; no
  certificate or Gap proof;
- the exported A had 749,500 stored nnz versus 269,877 true; 552 valid zero rows
  missing in orbits X=3, E+177, T+186=372 cols; 23/44 inequalities rank-redundant;
  `max p` is not alpha* directly; stricter suggested model is 4,954 vars / 17-X
  lift with zero rows and sum-rule equalities restored;
- explicit `2×2` clique master localizer `K_i(Q)` has 4,957 variables originally;
  the quadratically constrained form must be modelled carefully;
- a complete `npa_degree4` test manifest was rejected by the v1.1.0 verifier
  (solver status non-decisive, primal/dual objective disagreement, residual/PSD
  bounds fail; only synthetic selftest fixtures accepted).
- Sub-track: Gap strip inequality `Tr V_P <= 3`, `S_a >=1`, `sum d >=9` for d>=4
  remains open; d<=3 projection rank result and uniform-H commuting reductions
  were only partial.

## Pod-4 lower state

Prior `runs/round2/pod4_lower_round2/ROUND2_REPORT.md` records no m=11 code.
Best polished residual 2.5093e-6 at r=36 (min eig beta -8.2e-19, min eig rho
+3.5e-17); corrected `Gc` site-dependent GNS extraction residual 3.2636e-5
(min eig beta 2.58e-6, rho 0.0188, site variation 1.53e-3). A wrong collapsed
`Gu` formula was found; `Gc = invsqrt(E^T L0 E) E^T L0 E invsqrt(E^T L0 E)` is
the corrected conjugate. W09 observed `Gc` non-stationary under projected
gradient. No candidate came within 7 orders of 1e-12. Prior d=5 r=5 residual
4.86e-5 etc. were worse.

## Pod-3 lower-bound state

- Prior BPZ d10 reconstruction already reached **M=134753** (367^2+8^2 via the 8-private-pair gadget; reproduced in prior Pod3 w08/w09, generator/materialized in-run; not a new record in this campaign).
- Best prior saved materialized discrete lift: d10 `M=134705`, sha256
  `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`,
  from a Gao binary product of a d5 gadget (367^2 + 16). d10 threshold is
  135,093, so only 388 short. Source witness copied to `seeds/d10_M134705.json`.
- d8 seed M=12143 (threshold 12721); d9 best prior explicit 39636 (threshold
  41455); d10 threshold 135093. Non-K5 twisted constructions from prior rounds
  found nothing above baseline. Broad lift sweeps were sub-baseline.
- Prior reports: `runs/round1/pod3_blowup/POD_REPORT.md`,
  `runs/round2/pod3_d6_support/ROUND2_REPORT.md`,
  `runs/round1/pod3_blowup/agents/lq-p3-w07/README.md`.

## Pod-5 Lean state

- 24/24 strict v1.1.0 manifests accepted after Round 2 cleanup; 391 declarations,
  axiom union `{propext, Classical.choice, Quot.sound}`, zero forbidden
  static tokens, zero primary `#eval`, zero non-Init imports.
- Master torus packing → Theta blow-up theorem retained:
  `Pod5.p5Master_torus_to_thetaGe` and `_Rat` in
  `runs/round2/pod5_lean_round2/agents/lq-pod5/Pod5Master.lean` (same proof in
  other files). w18 only claimed 100-point subset packing; full 367 `decide`
  was NOT done. d6 M1119/M1120 Lean certificate was NOT completed; timing notes
  record naive decide ~1.75 ms/pair (~18 min for 626,640 pairs) and prefix
  bucket idea (334 buckets / 47,672 candidate pairs for M1120).
- Goal for new Pod 5: O(M) spatial-bucket checker for d5 M367, d6 M1120, d10
  M134705, and exact rational PSD/Cholesky Farkas verifier.

## Guardrails inherited and tightened by the new brief

See `COMMON_BRIEF.md`:
explicitly DO NOT re-run:
- d5 M=367 or d6 M=1120 local/LNS/SA/tabu/quotient polishing inside the K5
  Bragg frame;
- pure/defected circulant or skew-circulant Bragg lattices d=6..9;
- non-symmetric Haemers minrank on C7^2;
- single-copy CLP slice rank; Bukh–Cox k=2;
- unreduced 4,957-var CLARABEL K-lift with max-p objective.

Protected paths: `ShannonC7/`, `papers/`, `RESULTS.md`,
`research/02_discovery_stages/`, `research/05_exact_theta_stages/`, and the
concurrent `2026-12-20_..._144agent-global-tournament/` directory. The prior
2026-12-21 campaign is also read-only for this new campaign.
