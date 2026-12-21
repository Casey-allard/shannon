# LEDGER.md (Phase 2 update) — Pod T task-59

Status key: **PROVED**, **EXACT-COMP**, **CLAIMED-PENDING-AUDIT**, **RETRACTED**,
**OPEN**, **DIAGNOSTIC**, **KILLED**.

## A. Corrections / retractions (Phase 2)

| id | item | status | reason / evidence |
|---|---|---|---|
| P2-X1 | w3 original 36×36 Krawczyk proving O34_allones Q≥4 | **RETRACTED** | square subsystem of 36/64 equations, 20/56 vars fixed; omitted rows/residuals ~1e-6; PodV + w5 + lead audit; p2_krawczyk.json now retracted/invalid. |
| P2-X2 | w5 stratum dominance via `im(L_T)⊆im(J_maps)` / `rank([L_T|J])=rank(J)` | **RETRACTED** | first-order/tangent necessary only; counterexample h(T,w)=T²; maps-only ranks 40..56<64 at all 16 exact points; stratum_dominance_exact.json generic_on_stratum_proved:false; Phase-1 full-77 maps-only rank64 dominance stands. |
| P2-X3 | "all tested sparse candidates exact Q≥4" | corrected | three O34_allones were numeric-only initially; Pod V exact-rational audit now ACCEPTS w3 repaired 40×40 Krawczyk for F357/F367 (Q≥4 exact); F567 remains numeric-only. |
| P2-X4 | combined `[δT|maps]` rank 64 as dominance criterion | not sufficient | only smoothness; correct sufficient criterion maps-only rank64 (or full64 combined); ranks equal maps-only at 16 points. |

## B. New Phase-2 results

| id | item | status | evidence |
|---|---|---|---|
| P2-B1 | coordinate-W blocking: min hitting set of 35 four-subsets in P3 offdiag = 7 | EXACT-COMP | lead `coord_blocking.py` (HiGHS); w5 independent MILP=7. |
| P2-B2 | O7 support: 7 offdiag triples, blocks all 35 W, inclusion-minimal; P3+F357 escape; clique-supported; fits all 3 77 families; ranks (7,7,7) | EXACT-COMP | lead `coord_blocking_escape_P3.json`, `test_O7_candidate.py`; w5 `audit_O7_escape_krawczyk.json`. |
| P2-B3 | O7 all-ones exact rational block-ansatz `D4≤T` (blocks [(0,1,2,5),(3),(4),(6)], C rows [0,1/2,0,0,0,0,0],[0,-1,1,0,0,0,0],[0,0,0,0,1,0,0],[1,-1/2,0,0,0,0,0]) => Q≥4 exact | EXACT | lead `block_ansatz_O7_cert.json`; w4,w5 independently verified. |
| P2-B4 | 11 of 16 Phase-1 exact certificate supports are coordinate-sealed: ALL T on those strata with nonzero diagonal have Q(T)≥4 | PROVED | w5 §3; coordinate projection onto W with no off-diag support in W³. Includes T_cover, T_Q4, edge01, p3_extra14, random P3 8/12, random77 S357/S367_20, O20extra 357/367/567. |
| P2-B5 | exact Jacobian ranks at 16 exact points: maps-only 40..56<64; combined=maps-only | EXACT-COMP | lead `jacobian_sparse_strata.json`, w1 `phase2_strata.json`, w5 `stratum_dominance_exact.json`. |
| P2-B6 | w1 special weighted T0 points on O20/O34 supports (W=[0,2,4,6]) exact D4; maps-only ranks 47/54/48/56<64 | EXACT-COMP | w1 `phase2_strata.json`; special points only, not all-T. |
| P2-B7 | w3 repaired 40×40 interval Krawczyk (all 40 distinct symmetric equations, 16 fixed vars): PASS F357/F367; NO_RANK40 F567 | **ACCEPTED (F357,F367) / numeric-only (F567)** | Pod V `c7-v-w1` exact-rational Fraction interval audit `runs/phase2/pod_v_verify/c7-v-w1/outputs/krawczyk40_exact_audit.json`: 40 distinct equations cover all orbits, rank40, exact Krawczyk margins 2.1469446492e-6 / 3.3665207693e-6 ⇒ real D4 restriction ⇒ Q(T)≥4 computer-assisted exact for O34_allones F357/F367; F567 numeric-only. Original 36×36 retracted. |
| P2-B8 | w4 60 P3 maximal escape supports (sizes15-20; 12 rank6; 7 (7,6,7)+4 (7,7,7) no coord/block cert) | EXACT-COMP / OPEN certs | w4 `escape_search_p3.json`; w5 audit partial. |
| P2-B9 | w4 31 77 MILP escape supports (sizes31-34; 16 rank7,11 rank6,4 rank(7,7,5)); 15/31 no coord/block cert incl. all 4 rank5 | EXACT-COMP / OPEN certs | w4 `escape77_milp.json`; w5 verified all escape-free/maximal. |
| P2-B10 | circulant escape: P3 9 supports; F357 25; all ranks (7,7,7) | EXACT-COMP | w4; w5 Phase1-related. |
| P2-B11 | Koszul border-rank LBs: T_Q4 7 (border rank 7 exact), O20 8, O34 9, O7 8, new rank5/rank6 8 | EXACT-COMP (w4; partly re-audited w5) | w4 `koszul_candidates.json`. |
| P2-B12 | algebraic families: T_Q4-support coeff poly_ijk/legendre_sum give new exact rank (7,7,6) tensors with coordinate certs W∈...; no rank<4 | EXACT-COMP | w4 `algebraic_families.json`. |
| P2-B13 | new functional candidates refuted: flattening entropy fails M1; F2 analytic rank fails M3 (ar(<2>)=log2(16/9)); Koszul-ratio fails M2 | KILLED | w4 `functionals_probe.json`. |
| P2-B14 | w2 exhaustive A=B 4-block-partition ansatz (8,400 partitions/family) negative for all 3 O34; hard candidates partial 17/26 no C-linear certificate, LS residual tiny (no Q=3 flag) | EXACT-COMP negative / DIAGNOSTIC | w2 `block_ansatz_scan.json`; README. |
| P2-B15 | w3 hard screen: P3rec0/1/5/7 coordinate certs, P3rec2/3/4 block certs; P3rec6/8/9 numeric-only residual ~1e-16; P3rec10-15 & 15 hard 77 not done | EXACT-COMP / OPEN | w3 `p2_hard_screen.log`, `p2_summary.json`. |
| P2-B16 | w3 degen search 4-matching F357 reported but weights/D not persisted | unverified/withdrawn | w3 README; not a certificate. |

## C. Open / live

| id | item | status | note |
|---|---|---|---|
| P2-C1 | `Q(T)=3` sound C7-fitting tensor | NOT FOUND | all exact-certified candidates Q≥4; hard candidates numeric residual ~1e-16 (no flag). |
| P2-C2 | `Q~(T)<theta` or explicit `H(T)` in window | NOT FOUND | no new admissible H; all known floors ≥3.5/≥4. |
| P2-C3 | exact rational `D4` maps for hard rank-(7,7,5) 77 and P3 (7,6,7) supports (and F567 O34) | OPEN | O34 F357/F367 accepted via repaired Krawczyk (computer-assisted exact); F567 numeric-only; hard candidates partial. |
| P2-C4 | `Q(T)≥4` for ALL sparse escape tensors / all sound C7 tensors | OPEN | generic full-77 + 11 all-T coordinate-sealed strata + exact points; sparse hard locus open. |
| P2-C5 | generic `Q≥4` on sparse strata (maps-only rank64 point in a sparse lattice) | OPEN | maps-only ranks at 16 exact points 40..56<64; random numeric points up to 60/59/61/63. |
| P2-C6 | non-monomial / 2-parameter border degenerations; higher-order sparse escape | OPEN | only coordinate-weight 4-minimizer class fully enumerated. |

## D. Dead ends added

- Coordinate-W certificate as universal sparse tool: refuted by O7 (all 35 W
  blocked) though block ansatz certifies O7.
- Containment/combined-rank as dominance criterion: tangent-only, not valid.
- 36-row symmetric Krawczyk: incomplete.
- Flattening entropy / analytic rank / Koszul-ratio / fixed-basis support entropy
  as H: fail M1/M2/M3.
- Arithmetic-paper cut integral / directional chain / two-cluster / envelope U:
  all ≥4 or supermultiplicative.
