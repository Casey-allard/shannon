# MASTER_OBSTRUCTION_MAP_APPEND_02 — Round-2 reviewed impossibilities / errata candidates (proposed, NOT applied)

Round-2 hard-sync output of Pod 6 (`pod6-redteam`, task-21). The root integrates this append; **Pod 6 did not edit `MASTER_OBSTRUCTION_MAP_2026-12-20.md`**. Gate v7 (`checks/verify_candidate.py`, sha256 `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`, selftest 17/17). Every entry below was independently recomputed from definitions/witness files by Pod 6 (`round2_math_results.json`, `sync2_audit_results.json`); unverified/reported-only claims are explicitly excluded.

## A. Gate v7 monotonicity addendum (verified)

Gate v7 (sha256 428ac551..., selftest 17/17) adds four verified co-homomorphism monotonicity checks: P3<=Kbar_2 via [0,0,1], C4<=Kbar_2 via [0,0,1,1], P6<=Kbar_3 via [0,0,1,1,2,2] (also [0,0,2,2,1,1]), P6<=C7 via [0,0,2,2,4,4] (also [0,0,4,4,2,2]). Together with Kbar_m anchors and independent sets {0,2} in P3/C4 and {0,2,4} in P6, every spectral point is forced to phi(P3)=phi(C4)=2 and phi(P6)=3. All maps verified edge-by-edge on complements; corner values independently reproduced by an LP for the P2-W04 object.

Evidence: `checks/verify_candidate.py`; `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round1/pod6_redteam/sync2_audit_results.json`; `runs/round2/pod4_witness/cohom_maps/output.json`.

## B. Refuted Round-1 provisional candidates (verified)

### E2_PO1 — `P2-W04-CLOSEDWALK-FCC` is not a Vrana spectral point

P2-W04-CLOSEDWALK-FCC REFUTED. Independent LP reproduces phi(P3)=2.4369773604518072, phi(C4)=2.068510089292281, phi(P6)=3.373720863910995, phi(C7)=3.278602262107158, phi(Kbar_2)=2, phi(Kbar_3)=3: violates P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7. Tensor closure C(G)xC(H) subset C(G boxtimes H) is false: exact C7xC7 rational witness weight 40729/40000=1.018225>1 (J size 10); algebraic witness 1+4(W-1)^2>1 with W=19^3/51^(223/100)>427/400; C9xC9 uniform witness (8/9)w0^2=1.01299219...>1 (J size 18); C17xC17 uniform witness 17/16=1.0625>1 (J size 68). All four J are exact zero-conflict independent sets.

Evidence: `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round2/po1_closedwalk_fcc/KILL_ADDENDUM.md`; `runs/round2/po1_closedwalk_fcc/contrib/p1a-w3/witness_C7xC7.json`; `runs/round2/po1_closedwalk_fcc/contrib/p2-w04/output_c17.json`; `runs/round2/po1_closedwalk_fcc/contrib/p1f-w2/output.json`.

### E3_PO2 — `P2-W22-MS-QUAD-47` is not a Vrana spectral point

P2-W22-MS-QUAD-47 REFUTED by Vrana co-homomorphism monotonicity: P6 and Kbar_3 are co-homomorphism equivalent (hom complement(P6)->K3 maps [0,0,1,1,2,2]/[0,0,2,2,1,1]; independent set {0,2,4} gives Kbar_3<=P6), forcing phi(P6)=phi(Kbar_3)=3, but exact KKT/support enumeration gives q(P6)=61/201 so phi(P6)=201/61=3.2950819672131146, margin 18/61>0. Exact witnesses x=(61,0,49,21,21,49)/201 and x=(49,21,21,49,0,61)/201 both give objective 61/201. Validity phi>=alpha is intact; the failed axiom is monotonicity.

Evidence: `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round2/po2_msquad/KILL_ADDENDUM.md`; `runs/round2/po2_msquad/contrib/p2-w22/script.py`.

## C. T-1 / T-3 reviewed no-gos (verified subset)

### E4_T1 — auxiliary-polynomial no-gos

T-1 verified no-gos: (a) matrix-valued auxiliary polynomials give an explicit F7 design with d=1 block-convolution matrix rank 7 (rank/r=7/2=3.5), hence all-d rate (7/2)^d=3.5^d > vartheta(C7); the exact optimum equals closed fractional Haemers H_f^F(C7^d)=(7/2)^d (Bucket 16). (b) k-variable total-degree slice-rank for k<=5 has rate >= Gamma_7(4/5)=3.431078214893738 > vartheta(C7) (verified minimization), so no such certificate can beat vartheta. The p1b-w1 'Theorem 1' partition-rank floor has a flagged proof gap and is NOT certified or appended.

Evidence: `runs/round2/t1_auxpoly/ROUND2_REPORT.md`; `runs/round1/pod6_redteam/round2_math_results.json` (rank check + Gamma_7 minimization).

### E5_T3 — positive hard-core / annealed monotonicity no-go

T-3 verified no-go: I_Cbar7(lambda)=1+7lambda+7lambda^2 and I_C5(lambda)=1+5lambda+5lambda^2, so I_Cbar7-I_C5=2lambda+2lambda^2>0 for every lambda>0; positive hard-core / annealed log-partition functionals violate monotonicity Cbar7<=C5 for all lambda>0. All 18 T-3 candidate manifests fail gate v7 (0/18); no T-3 survivor.

Evidence: `runs/round2/t3_statmech/ROUND2_REPORT.md`; `runs/round1/pod6_redteam/round2_math_results.json`; `runs/round1/pod6_redteam/sync2_audit_results.json`.

## D. Not appended (reported only / open / uncertified)

- T-2 quantum/non-signaling: all 6 candidate records fail v7 (0/6); no theorem with independently re-derived proof was certified by Pod 6; retained as a workstream kill record in `SYNC_02.json`.
- T-3 algebraic family kills beyond the positive hard-core/annealed identity (complex single-fugacity resultant, matching/monomer-dimer/fermionic/Ihara/vertex-determinant anchor kills) were reported by T-3 but not independently re-derived by Pod 6; not appended as theorems.
- T-4: three finite d=4..7 Species-1 diagnostics pass v7 (`T4-BOHR-LINF-1118`, `T4-ENTROPY-FOURIER`, `T4-SHEARER-TC-1118`) but are not all-d certificates or Θ bounds; gate-only, not appended as theorems.
- PO-1b (`POD1C-FINITE-POSET-ANSATZ`): passes v7 42/42 formally but remains blocked/open; no global C(G) definition, no Kronecker closure/contravariance proof, no counterexample witness; 8 co-hom tests inconclusive. Not a survivor.
- `p1b-w1` Theorem 1 (`srank >= prank >= ... >= (7/2)^d`): proof gap flagged by T-1 lead; the step `rank(M) <= prank(T)` is not valid in general. Excluded from certification; do not cite.
- d8 M=12127: already rejected in SYNC_01 (prose only). Corrected d6 M=1118 and d8 M=12143 remain Round-1 verified records; Round-2 d6 copies match verified hashes (44dc8835…, e66ea058…).

## E. Verification trail

- Gate v7 fresh reruns: `runs/round1/pod6_redteam/sync_audit_v7.py` → `sync2_audit_results.json` / `sync2_audit_v7.stdout.txt` (50 manifests, 32 unique candidates; independent agreement 50/50; deterministic 50/50; formal v7 passes = T4 3 + P3-BOHR-LINF recheck + POD1C recheck).
- Independent math: `runs/round1/pod6_redteam/round2_math_verify.py` → `round2_math_results.json` (10/10 assertions pass).
- Snapshot: `runs/round1/pod6_redteam/round2_snapshot.json` (962 files under `runs/round2`).
- Workstream reports: `runs/round2/*/ROUND2_REPORT.{md,json}`, `po1_closedwalk_fcc/KILL_ADDENDUM.md`, `po2_msquad/KILL_ADDENDUM.md`, `runs/round2/pod4_witness/cohom_maps/`.

