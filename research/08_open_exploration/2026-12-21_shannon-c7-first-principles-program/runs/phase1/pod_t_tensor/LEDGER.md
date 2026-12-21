# LEDGER.md (updated Phase 1) — Pod T task-52

Status key: **PROVED**, **EXACT-COMP**, **KILLED**, **OPEN**, **DIAGNOSTIC**.

## A. Scope / definitions

| id | item | status | exact reason / evidence |
|---|---|---|---|
| P1-A1 | three maximal 77-support sound families `{3,5,7}`, `{3,6,7}`, `{5,6,7}` | PROVED / EXACT | w1 exact twin-partition enumeration over subsets containing K3: 7 sound, 3 maximal; each 77 = 49 clique + 14 + 14; mode-permutation isomorphic. Corrects Phase-0 "P3 unique maximal". |
| P1-A2 | `P3`-star (63) not maximal among sound families | PROVED | contained in all three 77 families; `{3,5,6,7}` not sound. |
| P1-A3 | capacity implication, Facts A/B, Stage-34 seals | PROVED (carried) | Phase-0 OBJECT/CALIBRATION; Pod V corrections adopted (S30 only all-ones/dense; B9 dual only). |
| P1-A4 | all-`H` seal theorem `H(T)≥Q~(T)≥Q(T)` | PROVED | w3/w5; no additivity needed; `Q(T)≥4` seals every admissible H at `≥4>theta`. |

## B. Lower bounds obtained (Phase 1)

| id | bound | status | evidence |
|---|---|---|---|
| P1-B1 | generic `Q(T)≥4` on Zariski-open dense subset of each 77-support space | PROVED (computer-assisted exact) | two independent submersion witnesses maps-only Jacobian rank 64: lead `dominance_lift.json` (F357), w5 `exact_dominance_witness.json` (F567); w1 third witness + verification; mode permutations. Caveat: sparse special points singular (maps-only rank 40 at T_cover/T4). |
| P1-B2 | exact `Q(T)≥4` for 16 sparse/structured sound tensors | EXACT-COMP | w3 `p1_d4_certificates.json`, coordinate projection & block ansatz; independently re-verified (w4 lead O20, w5 coordinate certs). |
| P1-B3 | `T_w4_rank4` has `Q=Q~=4` exactly; fits all three 77 families | PROVED | D4≤T via projection {0,2,4,6}; flattening cut rank 4 gives Q~≤4; ranks (7,7,4); tensor rank 7 exact. |
| P1-B4 | 77-support dense monomial seal: ≥35 nonzero off-diag ⇒ `⟨4⟩≤_deg T` ⇒ `H(T)≥4` | EXACT-COMP | 3,864 feasible D, 3,752 hyperedges, min hitting 36/70 (w2,w4,w5); escape ≤34 nonzero off-diag. |
| P1-B5 | P3-support dense seal: ≥21 nonzero off-diag ⇒ `⟨4⟩≤_deg T` | EXACT-COMP (Phase 0, reaudited) | 8,470 matchings, 56 offdiag, min hitting 36; escape ≤20. |
| P1-B6 | generic P4 `⟨4⟩≤_deg` via exact weights | EXACT-COMP | w4 Phase-0/1 weights, unique minimisers D. |
| P1-B7 | certified `F_theta` intervals all with upper ≥4 | EXACT-INTERVAL | w3 `p1_scan.json`; none in window; T_cover=4; T_w4 [5.3061,5.8088]. |
| P1-B8 | `T_lead_minO_allones` (support 27) exact `Q≥4` | EXACT | w3 block ansatz blocks {[0,2,3,5],[1],[4],[6]}; w4 re-verified; resolves Phase-0 LS residual. |
| P1-B9 | `T_sparse_edge01` ranks (6,6,6) exact, `Q≥4` | EXACT | w3 coordinate W=(0,2,3,4). |
| P1-B10 | `T_O20_extraheavy_allones_357/367/567` exact `Q≥4` | EXACT | w3 coordinate W; w2/w4 candidates. |
| P1-B11 | tensors supported on true diagonals + one of the four size-7 escape orbits `((x,x,x±1),(x,x±1,x))` have `Q(T)≥4` over any field | PROVED | w5 OBSTRUCTION_P1.md §4 triangular shift-submatrix argument. |

## C. Open / not found

| id | item | status | note |
|---|---|---|---|
| P1-C1 | `Q(T)=3` sound C7-fitting tensor | NOT FOUND | all tested sparse candidates exact `Q≥4`; no infeasibility certificate for D4 for any candidate. |
| P1-C2 | `Q~(T)<theta` or explicit `H(T)∈(3.2588,3.3177)` | NOT FOUND | no new admissible H; all known H floors ≥3.5/≥4. |
| P1-C3 | exact `D4≤T` for `O34_allones` (support 41) | OPEN / DIAGNOSTIC | ranks (7,7,6)/(7,7,7)/(5,7,7); numeric residual ~1e-16; not exact-certified; no coordinate/block ansatz found. |
| P1-C4 | `Q(T)≥4` for ALL sound C7-fitting tensors | OPEN | generic 77 + 16 sparse exact + dense P3/77/P4 seals; sparse class open; would close tensor route. |
| P1-C5 | non-monomial degenerations / >4-minimizer weighted leading tensors | NOT CLASSIFIED | only 4-minimizer coordinate-weight class enumerated. |
| P1-C6 | higher-order sparse escape classification (P4/P5) | OPEN | only generic P4 seal known. |
| P1-C7 | arithmetic-paper individual compatible systems below cut integral | OPEN / not evaluable | cut-integral valuation ≥4; no explicit system evaluated below. |
| P1-C8 | exact `Q≥4` for dense all-ones `T_clique/T_P3/77 all-ones` | cited seals | dense P3/77/P4 via monomial degenerations; T_clique S30-3C.1; w3 numeric residual ~1e-15 only but seals cover. |

## D. Dead ends / falsifiers (Phase 1 additions)

- New `H` candidates: `H_env^inf` collapses to `F_theta`; `H_env^sup`
  supermultiplicative (not capacity-valid); monotone convex homogeneous
  moment-polytope functionals = sup of `F_theta` ⇒ `≥3.5`; fixed-basis support
  entropy not monotone; analytic rank fails (M3), Rényi fails (M2).
- No `Q=3` witness among: lead minimal O20, w4 T4, edge/cycle/extra sparse
  supports, random sparse P3/77 supports (8–20 offdiag), O20 extraheavy,
  O34 all-ones (numeric only).
- Cut integral / cut-rank / two-cluster collapse / envelope U: `≥4` on every
  sound tensor/placement (Phase-0 + w1 `arithmetic_sparse.json`).
- Trying to extend Phase-0 hitting-set numbers to 77 without enumeration:
  done exactly now (36/70; different threshold: escape ≤34 not ≤20).

## E. Open handoff to next round

1. Prove `Q(T)≥4` for all sparse `P3`/77 escape tensors (or all sound C7
   tensors); the only unproved sparse members are `O34_allones` and untested
   supports. A uniform structural argument (e.g. block-ansatz family covering
   all sparse supports) would close the route.
2. Alternatively find a sound `T` with `Q(T)=3` and then a certified
   `Q~(T)<theta` / explicit spectral point; the missing object is the
   sub-slice-rank / sub-partition-rank asymptotic-subrank point
   (`W1-TENSOR-03`, Stage-41).
3. Higher-order sparse escape classification (P4/P5) + non-monomial
   degenerations.
4. Arithmetic-paper individual compatible systems: whether any can be bounded
   strictly below the cut integral on non-code tensors (unknown).
