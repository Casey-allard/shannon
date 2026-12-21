# Round-2 final independent audit — PO-1 / PO-2 refutations and refutation-audit contributions

**Auditor:** `p2-w23` (pod2_vrana, `audit_kill_ledger`). **Gate mirrored:** `2026-12-20-v7`. **Status:** `final_audit_complete`.

## Checkpoint verdict

BOTH Round-1 provisional tables are proof-level refuted. P2-W04-CLOSEDWALK-FCC fails gate v7 co-homomorphism monotonicity on 4 checks and has explicit C7/C9/C17 tensor-closure counterexamples; P2-W22-MS-QUAD-47 fails gate v7 P6<=Kbar_3 (phi(P6)=201/61>3) and exact support enumeration.

## 1. Gate v7 on independently copied Round-1 candidates

### P2-W04-CLOSEDWALK-FCC

- copied dir: `pod2_vrana/contrib/p2-w23/copies/P2-W04-CLOSEDWALK-FCC`
- clean-room v7: audit_passed=False, gate_equivalent_passed=False
- failed checks (clean-room): ['gate0.monotonicity.C4_le_Kbar_2', 'gate0.monotonicity.P3_le_Kbar_2', 'gate0.monotonicity.P6_le_C7', 'gate0.monotonicity.P6_le_Kbar_3']
- expected failure set: ['gate0.monotonicity.C4_le_Kbar_2', 'gate0.monotonicity.P3_le_Kbar_2', 'gate0.monotonicity.P6_le_C7', 'gate0.monotonicity.P6_le_Kbar_3'] -> matches=True
- shared v7: {'gate_version': '2026-12-20-v7', 'passed': False, 'failed_checks': ['gate0.monotonicity.C4_le_Kbar_2', 'gate0.monotonicity.P3_le_Kbar_2', 'gate0.monotonicity.P6_le_C7', 'gate0.monotonicity.P6_le_Kbar_3']} (matches=True)
- values: C7=3.278602262107158, Cbar7=2.4062548822006633, P3=2.4369773604518072, C4=2.068510089292281, P6=3.373720863910995, Kbar_3=3.0
  - `gate0.monotonicity.Cbar7_le_C5`: excess=-0.14535570239495232 (exact -163655971785521/1125899906842624)
  - `gate0.monotonicity.C5_le_C7`: excess=-0.7269916775115424 (exact -1637039723971217/2251799813685248)
  - `gate0.monotonicity.P3_le_Kbar_2`: excess=0.43697736045180724 (exact 983985538850051/2251799813685248)
  - `gate0.monotonicity.C4_le_Kbar_2`: excess=0.06851008929228097 (exact 77135503151959/1125899906842624)
  - `gate0.monotonicity.P6_le_Kbar_3`: excess=0.3737208639109948 (exact 210386142931267/562949953421312)
  - `gate0.monotonicity.P6_le_C7`: excess=0.0951186018038368 (exact 214188049819881/2251799813685248)

### P2-W22-MS-QUAD-47

- copied dir: `pod2_vrana/contrib/p2-w23/copies/P2-W22-MS-QUAD-47`
- clean-room v7: audit_passed=False, gate_equivalent_passed=False
- failed checks (clean-room): ['gate0.monotonicity.P6_le_Kbar_3']
- expected failure set: ['gate0.monotonicity.P6_le_Kbar_3'] -> matches=True
- shared v7: {'gate_version': '2026-12-20-v7', 'passed': False, 'failed_checks': ['gate0.monotonicity.P6_le_Kbar_3']} (matches=True)
- values: C7=3.295081967213115, Cbar7=2.295081967213115, P3=2.0, C4=2.0, P6=3.295081967213115, Kbar_3=3.0
  - `gate0.monotonicity.Cbar7_le_C5`: excess=-0.038251366120218844 (exact -86134419102715/2251799813685248)
  - `gate0.monotonicity.C5_le_C7`: excess=-0.9617486338797812 (exact -2165665394582533/2251799813685248)
  - `gate0.monotonicity.P3_le_Kbar_2`: excess=0.0 (exact 0/1)
  - `gate0.monotonicity.C4_le_Kbar_2`: excess=0.0 (exact 0/1)
  - `gate0.monotonicity.P6_le_Kbar_3`: excess=0.2950819672131151 (exact 664465518792369/2251799813685248)
  - `gate0.monotonicity.P6_le_C7`: excess=0.0 (exact 0/1)

## 2. Independent proof-level verifications

### po1.pod1limits.cohom_monotonicity_refutation — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified proof-level refutation of PO-1 as a Vrana spectral point: co-homomorphism monotonicity P4 fails on the gate graphs
- Contributor evidence: `po1_closedwalk_fcc/contrib/pod1-limits/submission.json`, `po1_closedwalk_fcc/contrib/pod1-limits/output.json`, `po1_closedwalk_fcc/contrib/pod1-limits/README.md`, `po1_closedwalk_fcc/contrib/pod1-limits/script.py`
- Note: Independent auditor recomputation: complement-homomorphism edge checks, own LP from the frozen PO-1 definition (reproduces P3=2.4369773605, C4=2.0685100893, P6=3.3737208639, C7=3.2786022621), and exact integer inequalities. P3<=Kbar_2 forces phi(P3)<=2 for any spectral point; phi(P3)>2 is an exact contradiction.
- cohom maps verified: `{'P3<=Kbar_2': [0, 0, 1], 'C4<=Kbar_2': [0, 0, 1, 1], 'P6<=Kbar_3': [0, 0, 2, 2, 1, 1], 'P6<=C7': [0, 0, 4, 4, 2, 2]}`
- own LP values: `{'P3': 2.4369773604518072, 'C4': 2.068510089292281, 'P6': 3.373720863910996, 'C7': 3.2786022621071593}`
- exact integer certs: {'phi(P3)>2': '21^223 > 729^100 (True)', 'phi(C4)>2': '61^223 > 21^300 (True)'}

### po1.p2w11.tensor_closure_counterexample — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified counterexample: C(C7) tensor C(C7) is NOT a subset of C(C7 boxtimes C7)
- Contributor evidence: `po1_closedwalk_fcc/contrib/p2-w11/output_counterexample.json`, `po1_closedwalk_fcc/contrib/p2-w11/verify_counterexample.py`
- Note: Independent auditor recomputation: exact integer matrix powers for c4,c5; exact 100th-power rational bracket for w; exact Fraction/symbolic-linear-in-w checks. This directly refutes PO-1 global tensor closure.
- b=c = (H,L,L,L,L,L,H), H=5-4w, L=2w-2; w bracket=['133441/125000', '1067529/1000000']; J size=10, 1 + 71250481/3906250000 = 1.018240123136 > 1

### po1.p2w06.rational_tensor_closure_counterexample — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified rational counterexample: C(C7) tensor C(C7) is NOT a subset of C(C7 boxtimes C7)
- Contributor evidence: `po1_closedwalk_fcc/contrib/p2-w06/submission.json`, `po1_closedwalk_fcc/contrib/p2-w06/output.json`, `po1_closedwalk_fcc/contrib/p2-w06/script.py`, `po1_closedwalk_fcc/contrib/p2-w06/README.md`
- Note: Independent exact-rational recomputation: STAB^o max sum = 1; explicit edge-cover certificate total 427/400 = 1.0675 < w (certified by the 100th-power integer inequality); 10-set I independent in C7 boxtimes C7 with weight 40729/40000 = 1.018225 > 1.
- b=['27/200', '27/200', '27/200', '27/200', '27/200', '73/100', '73/100']; STAB max=1; clique-cover total=427/400
- I=[3, 6, 8, 17, 21, 26, 30, 39, 41, 43]; weight=40729/40000 (excess 729/40000)

### po1.p2w08.tensor_closure_counterexample — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified counterexample: C(C7) tensor C(C7) is NOT a subset of C(C7 boxtimes C7)
- Contributor evidence: `po1_closedwalk_fcc/contrib/p2-w08/submission.json`, `po1_closedwalk_fcc/contrib/p2-w08/output.json`, `po1_closedwalk_fcc/contrib/p2-w08/script.py`, `po1_closedwalk_fcc/contrib/p2-w08/README.md`
- Note: Independent symbolic-in-w / exact-bracket verification of the swapped high-vertex placement variant.
- b=b_v=2(w-1) for v in {0,1,2,3,4}; b_v=5-4w for v in {5,6}; J=[(0, 0), (0, 5), (1, 2), (2, 5), (3, 0), (3, 2), (4, 4), (5, 1), (5, 6), (6, 3)]; weight formula=1+4(w-1)^2; margin 71250481/3906250000

### po1.p1fw2.C9xC9_tensor_closure_and_cohom_refutation — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified proof-level refutation: C9xC9 tensor-closure counterexample + six co-homomorphism P4 violations
- Contributor evidence: `po1_closedwalk_fcc/contrib/p1f-w2/submission.json`, `po1_closedwalk_fcc/contrib/p1f-w2/output.json`, `po1_closedwalk_fcc/contrib/p1f-w2/script.py`, `po1_closedwalk_fcc/contrib/p1f-w2/README.md`, `po1_closedwalk_fcc/contrib/p2-w02/output.json`
- Note: Independent exact verification of the C9 x C9 counterexample plus the extra Kbar_2<=C4, Kbar_2<=P3, Kbar_3<=P6 co-homomorphisms. p2-w02's exact integer certificate also evaluates True.
- G=H=C9, b=b=(2 w0/9)*1_9, w0=19^3*51^(-2.23); J size=18; (8/9)w0^2 > 1; exact cert 8^50*6859^100 > 9^50*51^223 (True)
- extra cohom maps: `{'Kbar_2<=C4': [0, 2], 'Kbar_2<=P3': [0, 2], 'Kbar_3<=P6': [0, 2, 4]}`; p2-w02 integer cert True=True

### po1.p2w04.C17xC17_uniform_counterexample — ALL CHECKS OK

- Workstream: PO-1; status: `refuted`; proof-level: True
- Verdict: verified uniform counterexample on C17 x C17: b=(1/8)1 in C(C17) but weight 17/16>1
- Contributor evidence: `po1_closedwalk_fcc/contrib/p2-w04/submission.json`, `po1_closedwalk_fcc/contrib/p2-w04/output_c17.json`, `po1_closedwalk_fcc/contrib/p2-w04/counterexample_c17.py`, `po1_closedwalk_fcc/contrib/p2-w04/README.md`
- Note: Independent exact verification of alpha(C17)=8, the edge-cover membership condition, integer certificate, and the 68-set independence/weight.
- G=H=C17, b=c=(1/8,...,1/8) in R^17; alpha(C17)=8; w >= 17/16 certified by (16*19^3)^100 >= 17^100*51^223 (True)
- I size=68; weight=68/64 = 17/16 > 1

### po2.p1fw1_p1fw3.msquad_cohom_P6_le_Kbar3_refutation — ALL CHECKS OK

- Workstream: PO-2; status: `refuted`; proof-level: True
- Verdict: verified proof-level refutation of P2-W22-MS-QUAD-47 as a Vrana spectral point: P6<=Kbar_3 but phi(P6)=201/61 > 3=phi(Kbar_3)
- Contributor evidence: `po2_msquad/contrib/p1f-w1/submission.json`, `po2_msquad/contrib/p1f-w1/output.json`, `po2_msquad/contrib/p1f-w1/script.py`, `po2_msquad/contrib/p1f-w3/submission.json`, `po2_msquad/contrib/p1f-w3/output.json`, `po2_msquad/contrib/p1f-w3/script.py`
- Note: Independent exact Fraction support-enumeration KKT solver (witness_verify.po2_q): q(P6)=61/201, q(Kbar_3)=1/3, q(C7)=61/201, q(C5)=3/7. P6<=Kbar_3 and Kbar_3<=P6 are both verified co-homomorphisms, forcing equality phi(P6)=3; the object gives 201/61.
- q(P6)=61/201, phi(P6)=201/61; q(Kbar3)=1/3, phi(Kbar3)=3
- excess=18/61 = 0.29508196721311475; maps: hom bar(P6)->K3 = [0, 0, 1, 1, 2, 2], Kbar3->bar(P6) via [0, 2, 4]

### gate_v7.both_round1_candidates_refuted — ALL CHECKS OK

- Workstream: PO-1 + PO-2; status: `refuted`; proof-level: True
- Verdict: verified gate v7 on independent copies: W04 fails exactly 4 co-hom checks; P2-W22-MS-QUAD-47 fails exactly P6_le_Kbar_3 (201/61 > 3)
- Contributor evidence: `pod2_vrana/contrib/p2-w23/copies/P2-W04-CLOSEDWALK-FCC`, `pod2_vrana/contrib/p2-w23/copies/P2-W22-MS-QUAD-47`, `pod2_vrana/contrib/p2-w23/v7_shared_P2-W04-CLOSEDWALK-FCC.json`, `pod2_vrana/contrib/p2-w23/v7_shared_P2-W22-MS-QUAD-47.json`
- Note: Clean-room v7 verifier + shared checks/verify_candidate.py v7 both run on copies in this contrib dir.
- W04 failed: `['gate0.monotonicity.C4_le_Kbar_2', 'gate0.monotonicity.P3_le_Kbar_2', 'gate0.monotonicity.P6_le_C7', 'gate0.monotonicity.P6_le_Kbar_3']`
- MSQUAD failed: `['gate0.monotonicity.P6_le_Kbar_3']`; P6=3.295081967213115 vs Kbar3=3.0, excess=0.2950819672131151

## 3. Refutation-audit contributions (`runs/round2/refutation_audit/contrib/*`)

Worker dirs: 33; with submission: 32; complete deliverables: 32; consistent reproductions: 32.

| Worker | Complete | Status | Reported v7 failure sets match | Audit status |
|---|---|---|---|---|
| p1f-w2 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w01 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w02 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w03 | True | refuted | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK; :N/A; :N/A | verified_reproduction_consistent |
| p2-w04 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w05 | True | computer-assisted (exact arithmetic) | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p2-w06 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w07 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w08 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w09 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w10 | True | refuted | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK; :N/A; :N/A; :N/A; :N/A | verified_reproduction_consistent |
| p2-w11 | True | refuted | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p2-w12 | True | proved (written proof) | none reported | verified_reproduction_consistent |
| p2-w13 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w14 | True | computer-assisted (exact arithmetic) | :N/A; :N/A | verified_reproduction_consistent |
| p2-w15 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w16 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w17 | True | computer-assisted (exact arithmetic) | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK; :N/A; :N/A | verified_reproduction_consistent |
| p2-w18 | True | computer-assisted (exact arithmetic) | :N/A; :N/A | verified_reproduction_consistent |
| p2-w19 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p2-w20 | True | proved (written proof) | none reported | verified_reproduction_consistent |
| p2-w21 | True | refuted | none reported | verified_reproduction_consistent |
| p2-w22 | True | refuted | P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p3-w04 | True | computer-assisted (exact arithmetic) | none reported | verified_reproduction_consistent |
| p3-w05 | True | computer-assisted (exact arithmetic) | :N/A; :N/A; P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p3-w07 | True | refuted | :N/A; :N/A; P2-W04-CLOSEDWALK-FCC:OK | verified_reproduction_consistent |
| p3-w09 | True | refuted | :N/A; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p3-w10 | True | proved (written proof) | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p3-w11 | True | computer-assisted (exact arithmetic) | :N/A; :N/A; :N/A; :N/A; :N/A; :N/A; :N/A | verified_reproduction_consistent |
| p3-w13 | True | numerical | :N/A; :N/A; P2-W04-CLOSEDWALK-FCC:OK; P2-W06-LOOPED-HOM-MONOMIAL-V6-04:N/A; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| p3-w16 | False | None | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | in_progress_no_submission |
| pod1-limits | True | computer-assisted (exact arithmetic) | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK | verified_reproduction_consistent |
| pod2-vrana | True | refuted | P2-W04-CLOSEDWALK-FCC:OK; P2-W22-MS-QUAD-47:OK; :N/A; :N/A | verified_reproduction_consistent |

## 4. PO-1 / PO-2 contrib submissions

| Workstream | Worker | Submission | Audit status | Proof level | Verdict |
|---|---|---|---|---|---|
| PO-1 | p1a-addcomb | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p1a-w3 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p1f-w2 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p2-w01 | False | in_progress_no_submission | False | pending |
| PO-1 | p2-w03 | False | in_progress_no_submission | False | pending |
| PO-1 | p2-w04 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p2-w05 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p2-w06 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p2-w07 | False | in_progress_no_submission | False | pending |
| PO-1 | p2-w08 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p2-w09 | True | consistent_refutation_claim | True | consistent refutation claim (primary witness independently verified; secondary P1-P4 witnesses not all re-derived here) |
| PO-1 | p2-w10 | False | in_progress_no_submission | False | pending |
| PO-1 | p2-w11 | True | verified_refutation | True | verified proof-level refutation |
| PO-1 | p3-w04 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w05 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w07 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w09 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w11 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w13 | False | in_progress_no_submission | False | pending |
| PO-1 | p3-w16 | False | in_progress_no_submission | False | pending |
| PO-1 | pod1-limits | True | verified_refutation | True | verified proof-level refutation |
| PO-2 | p1a-w1 | False | in_progress_no_submission | False | pending |
| PO-2 | p1a-w2 | False | in_progress_no_submission | False | pending |
| PO-2 | p1c-w2 | True | killed_stop_note | False | stopped on lead order; no proof claim to verify |
| PO-2 | p1f-w1 | True | verified_refutation | True | verified proof-level refutation |
| PO-2 | p1f-w3 | True | verified_refutation | True | verified proof-level refutation |
| PO-2 | p2-w12 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w13 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w14 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w15 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w16 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w17 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w20 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w21 | False | in_progress_no_submission | False | pending |
| PO-2 | p2-w22 | True | verified_refutation | True | verified proof-level refutation |
| PO-2 | p3-w06 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w08 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w14 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w15 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w17 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w19 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w21 | False | in_progress_no_submission | False | pending |
| PO-2 | p3-w22 | False | in_progress_no_submission | False | pending |

## 5. Counts

- proof_level_verification_entries: 8
- proof_level_verification_entries_all_checks_ok: 8
- distinct_po1_refutation_mechanisms_verified: 6
- distinct_po2_refutation_mechanism_verified: 1
- po1_contrib_workers: 21
- po2_contrib_workers: 22
- po1_po2_submissions_found: 14
- po1_po2_submissions_verified_refutation: 12
- po1_po2_submissions_pending: 0
- refutation_audit_worker_dirs: 33
- refutation_audit_submissions: 32
- refutation_audit_complete_deliverables: 32
- refutation_audit_consistent_reproductions: 32
- v7_copied_candidates_tested: 2
- v7_copied_candidates_failing: 2
- v7_w04_failed_check_count: 4
- v7_msquad_failed_check_count: 1

## 6. Files
- [`audit_gate_v7.py`](audit_gate_v7.py) — clean-room gate v7 verifier (14 keys + gate0 lower bounds + 6 monotonicity checks).
- [`witness_verify.py`](witness_verify.py) — exact PO-1/PO-2 witness helpers.
- [`round2_audit.py`](round2_audit.py) — audit logic and markdown writer.
- [`script.py`](script.py) — runnable entry point.
- [`copies/`](copies/) — independent copies of both frozen Round-1 candidates.
- [`v7_shared_P2-W04-CLOSEDWALK-FCC.json`](v7_shared_P2-W04-CLOSEDWALK-FCC.json), [`v7_shared_P2-W22-MS-QUAD-47.json`](v7_shared_P2-W22-MS-QUAD-47.json) — shared v7 results.
- [`ROUND2_AUDIT.json`](ROUND2_AUDIT.json), [`ROUND2_AUDIT.md`](ROUND2_AUDIT.md), [`output.json`](output.json).

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --write > output.json`
