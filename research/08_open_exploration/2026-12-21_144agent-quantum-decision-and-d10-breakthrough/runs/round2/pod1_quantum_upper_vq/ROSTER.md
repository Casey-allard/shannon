# Pod 1 Round-2 Roster — qd-pod1 (headcount 24)

Tree `tree-a7e8c2de89848c9d`; task `task-41`; write scope `runs/round2/pod1_quantum_upper_vq/`.

| seat | agent | assignment | status | dir |
|---:|---|---|---|---|
| 0 | `qd-pod1` | Lead: VQ model interface/export, corrected-sign solvediagnostics, M3 localizer, reports | complete_honest_negative_with_new_strengthening | `agents/qd-pod1/` |
| 1 | `qd-p1-w01` | VQ model validity/correctness audit; interface doc corrections (K_V Gram proof, non-implication, compressions) | complete | `agents/qd-p1-w01/` |
| 2 | `qd-p1-w02` | Independent first-principles rebuild of the 10 V_Q blocks; sign/slack verification on corrected export | proved (exact finite arithmetic / float64 independent rebuild); all checks PASS; | `agents/qd-p1-w02/` |
| 3 | `qd-p1-w03` | Exact rational/integer VQ-strengthened model in Round-1 w03 isotypic basis (Gaussian-integer congruent blocks) | exact-rational 32-block VQ model export COMPLETE; no SDP solve and no certificat | `agents/qd-p1-w03/` |
| 4 | `qd-p1-w04` | Exact equality system: 793->749 rank, T_4208 exact, search for additional valid identities | computer-assisted (exact arithmetic) | `agents/qd-p1-w04/` |
| 5 | `qd-p1-w05` | Inequality analysis on VQ model: 19 essential / 25 implied witnesses, sound minimal subset | computer-assisted exact rational | `agents/qd-p1-w05/` |
| 6 | `qd-p1-w06` | Exact Farkas formulation + Pod-6 rational_farkas encoding for VQ model + selftests | complete_exact_formulation_and_verifier_selftests_no_certificate | `agents/qd-p1-w06/` |
| 7 | `qd-p1-w07` | Long SCS on corrected VQ model (full and reduced); trajectory + receipts | diagnostic-only, no certificate, no exclusion; honest outcome: corrected-sign VQ | `agents/qd-p1-w07/` |
| 8 | `qd-p1-w08` | High-precision CLARABEL (COLUMN-major) on corrected VQ model: timing, conditioning, no solution | diagnostics_only_no_certificate | `agents/qd-p1-w08/` |
| 9 | `qd-p1-w09` | Rationalization/certification pipeline adapted to VQ model (no valid dual candidate) | pipeline_and_adapters_ready_validated_no_valid_dual_no_exact_certificate | `agents/qd-p1-w09/` |
| 10 | `qd-p1-w10` | Pod-6 rational_farkas manifest/system packaging + binding doc + format tests | numerical | `agents/qd-p1-w10/` |
| 11 | `qd-p1-w11` | Independent structural audit of corrected VQ model (hashes, dims, signs, T, ranks) | PASS_WITH_FLAGGED_DISCREPANCIES | `agents/qd-p1-w11/` |
| 12 | `qd-p1-w12` | Calibration of VQ model: K_V PSD on explicit protocols, m=10 feasibility, m=11 honest | numerical | `agents/qd-p1-w12/` |
| 13 | `qd-p1-w13` | VQ semantics proof: K_V validity, exclusion theorem, homogeneous cone, Pod6 binding checklist, sign erratum | proved (written mathematical proof note for VQ semantics) + exact read-only hash | `agents/qd-p1-w13/` |
| 14 | `qd-p1-w14` | Structure of VQ model: exact ranks, facial reduction, diagonal/invariant dual LP, symmetry/irreducibility | exact ranks/nullspace/trivial-dual + numerical facial reduction, symmetry/irredu | `agents/qd-p1-w14/` |
| 15 | `qd-p1-w15` | Exact rational PSD/factorization tooling for VQ dual blocks (up to real dim 96); no dual to certify | tooling_extended_selftested_candidate_checked_no_certificate | `agents/qd-p1-w15/` |
| 16 | `qd-p1-w16` | Independent red-team audit of corrected VQ artifacts (sign, hashes, validity, hygiene) | complete_honest_negative | `agents/qd-p1-w16/` |
| 17 | `qd-p1-w17` | Independent cross-solver/dual-Farkas feasibility on corrected VQ model (SCS, CLARABEL elastic, Farkas margin) | numerical_diagnostic | `agents/qd-p1-w17/` |
| 18 | `qd-p1-w18` | Gap: whether K_V / V_Q scalar consequences imply Gap strip inequality; exact obstruction | partial/no-proof: K_V and all extracted scalar trace consequences do NOT imply G | `agents/qd-p1-w18/` |
| 19 | `qd-p1-w19` | Gap: sharp subspace-dimension constant f(d)=floor(7d/2) proved; exact integer attainments d=1..12 | complete_sharp_theorem | `agents/qd-p1-w19/` |
| 20 | `qd-p1-w20` | Gap: projection rank theorem proof note; operator counterexamples; exact constructions | rank theorem PROVED all d>=1 (exact inertia); operator bound sum P_b<=3I REFUTED | `agents/qd-p1-w20/` |
| 21 | `qd-p1-w21` | Gap: numerical counterexample search for strip inequality; negative results + exact T=3 evidence | negative numerical counterexample search + exact rational T=3 witnesses; no stri | `agents/qd-p1-w21/` |
| 22 | `qd-p1-w22` | Gap: corrected trace inequality (CTI), trace bounds, operator/linear-SOS obstructions, VQ scalar limits | partial: corrected trace reformulation (CTI, equivalent to Local-S) + new proved | `agents/qd-p1-w22/` |
| 23 | `qd-p1-w23` | Round-2 auditor/evidence ledger: corrected hashes, erratum, per-worker claim audit, overclaim/hygiene | complete_audit_with_incomplete_24_deliverable_snapshot: VQ model audit 5/5 PASS; | `agents/qd-p1-w23/` |
