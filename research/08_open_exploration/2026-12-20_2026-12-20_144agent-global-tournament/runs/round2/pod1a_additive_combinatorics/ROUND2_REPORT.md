# ROUND2_REPORT — additive_combinatorics subteam (ORD-1)

- tree: c5f2cc0dd3e255de; tasks: r2-po1, r2-po2, reallocate; order: ORD-1
- headcount: 4; generated_at_utc: 2026-12-21T00:28:55.962114+00:00
- survivors: **none** (no candidates proposed; PO-1 and PO-2 both refuted)

## Outcome

- **PO-1:** REFUTED. Official: shared gate v7 monotonicity failures P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 for P2-W04-CLOSEDWALK-FCC. Additional independent refutations: explicit exact tensor-closure counterexamples on C7 x C7 (p1a-addcomb mass 1.018240169987>1; p1a-w3 rational mass 40729/40000=1.018225>1) and a co-homomorphism contravariance counterexample Cbar7<=C5 (p1a-w3 pullback mass 979/500).
- **PO-2:** REFUTED. Official: shared gate v7 failure P6<=Kbar_3 for P2-W22-MS-QUAD-47 (phi(P6)=201/61 > 3=phi(Kbar_3)). Additional independent refutation: strong-product submultiplicativity also fails exactly on G=C5[Kbar_2] (q(G)=1/4, G boxtimes G contains independent set size 20, so q(G^2)<=1/20<1/16=q(G)^2); recorded as partial PO-2 artifact by p1a-w1.
- **survivors:** none; no candidate was proposed or gate-passed by this subteam in Round 2
- **round1_impact:** Round-1 artifacts untouched; no commits; no new Theta(C7) bound. Gate version used in refutation audits: 2026-12-20-v7.

## Members and exact paths

### p1a-addcomb — ORD-1: -> PO-1 (lead, with p1a-w3)

Exact tensor-closure counterexample on C7 x C7: b=(2W-2 on 0..4, 5-4W on 5,6), W=19^3*51^-2.23; weight 4W^2-8W+5 = 1+4(W-1)^2 = 1.018240169987... > 1 on an independent 10-set J of C7 boxtimes C7. Also independently re-verified the v7 monotonicity refutations of PO-1 and PO-2 (explicit co-homomorphism maps, fresh gate v7 runs).

- workstream dir: `runs/round2/po1_closedwalk_fcc/contrib/p1a-addcomb`
- files: README.md, output.json, submission.json, verify_po1_counterexample.py
- refutation audit dir: `runs/round2/refutation_audit/p1a-addcomb`
- audit files: README.md, gate_v7_po1_P2-W04-CLOSEDWALK-FCC.json, gate_v7_po2_P2-W22-MS-QUAD-47.json, output.json, submission.json, verify_refutations.py
- workstream_submission: `runs/round2/po1_closedwalk_fcc/contrib/p1a-addcomb/submission.json` status=computer-assisted (exact arithmetic) is_candidate=False gate_passed=False
- audit_submission: `runs/round2/refutation_audit/p1a-addcomb/submission.json` status=computer-assisted (exact arithmetic) is_candidate=False gate_passed=False

### p1a-w1 — ORD-1: -> PO-2 (with p1a-w2)

Independently verified PO-2 refutation: explicit co-homomorphism P6<=Kbar_3 map (0,0,1,1,2,2), exact phi(P6)=201/61>3=phi(Kbar_3), gate v7 passes=false with sole failure gate0.monotonicity.P6_le_Kbar_3. Partial exact PO-2 artifact: submultiplicativity ALSO fails on G=C5[Kbar_2]: q(G)=1/4 (phi=4), G boxtimes G has independent set of size 20 -> q(G^2)<=1/20<1/16=q(G)^2. Search stopped per lead; partial artifacts kept in contrib dir with README_PARTIAL.md.

- workstream dir: `runs/round2/po2_msquad/contrib/p1a-w1`
- files: README_PARTIAL.md, explore_small.py, explore_small_out.txt, partial_counterexample.json, probe_exact.py, probe_n6.py, probe_n6_out.txt, probe_tight_pairs.py, probe_tight_pairs_out.txt
- refutation audit dir: `runs/round2/refutation_audit/p1a-w1`
- audit files: README.md, cohomomorphism_witness.json, gate_v7_result.json, output.json, script.py, submission.json
- audit_submission: `runs/round2/refutation_audit/p1a-w1/submission.json` status=refuted is_candidate=False gate_passed=False

### p1a-w2 — ORD-1: -> PO-2 (with p1a-w1)

Independently verified PO-2 refutation: explicit P6<=Kbar_3 co-homomorphism, exact rational KKT support enumeration (63 supports) q(P6)=61/201, phi(P6)=201/61>3=phi(Kbar_3), exact x=(49,21,21,49,0,61)/201 with x^T M x=61/201; gate v7 fails exactly gate0.monotonicity.P6_le_Kbar_3. Stand-down note filed (STANDDOWN.md) with partial structural lemmas; all PO-2 search stopped.

- workstream dir: `runs/round2/po2_msquad/contrib/p1a-w2`
- files: STANDDOWN.md
- refutation audit dir: `runs/round2/refutation_audit/p1a-w2`
- audit files: README.md, gate_result_v7_P2-W22-MS-QUAD-47.json, gate_stdout_v7.txt, output.json, script.py, submission.json
- audit_submission: `runs/round2/refutation_audit/p1a-w2/submission.json` status=refuted is_candidate=False gate_passed=False

### p1a-w3 — ORD-1: -> PO-1 (with p1a-addcomb)

Independent exact rational tensor-closure counterexample on C7 x C7: b=(27/200 x5, 73/100 x2), c=shift by 2, independent 10-set J, sum b_u c_v = 40729/40000 = 1.018225 > 1. Also exact co-homomorphism contravariance counterexample Cbar7<=C5 with pullback mass 979/500 = 1.958 > 1 on independent pair {5,6}. Stand-down note filed; search stopped per lead.

- workstream dir: `runs/round2/po1_closedwalk_fcc/contrib/p1a-w3`
- files: README.md, STAND_DOWN.md, explore.py, explore_round2.out, output.json, script.py, submission.json, verify_output.json, verify_witnesses.py, witness_C7xC7.json, witness_cohom_Cbar7_C5.json
- refutation audit dir: `runs/round2/refutation_audit/p1a-w3`
- audit files: P2-W04-CLOSEDWALK-FCC_gate_v7_result.json, README.md, output.json, script.py, submission.json
- workstream_submission: `runs/round2/po1_closedwalk_fcc/contrib/p1a-w3/submission.json` status=proved (written proof) + computer-assisted (exact arithmetic) is_candidate=False gate_passed=False
- audit_submission: `runs/round2/refutation_audit/p1a-w3/submission.json` status=proved (written proof) + computer-assisted (exact arithmetic) is_candidate=False gate_passed=False

## Exact paths

- subteam_root: `runs/round2/pod1a_additive_combinatorics`
- report_json: `runs/round2/pod1a_additive_combinatorics/ROUND2_REPORT.json`
- report_md: `runs/round2/pod1a_additive_combinatorics/ROUND2_REPORT.md`
- PO-1: `runs/round2/po1_closedwalk_fcc/contrib/{p1a-addcomb,p1a-w3}`
- PO-2: `runs/round2/po2_msquad/contrib/{p1a-w1,p1a-w2}`
- refutation_audit: `runs/round2/refutation_audit/{p1a-addcomb,p1a-w1,p1a-w2,p1a-w3}`
