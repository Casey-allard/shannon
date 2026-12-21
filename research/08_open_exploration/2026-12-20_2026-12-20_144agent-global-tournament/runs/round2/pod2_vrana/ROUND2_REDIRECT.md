# ROUND 2 REDIRECT — PO-1/PO-2 searches STOPPED; refutation audit only

Root checkpoint 19:20 EST: **both Round-1 provisional tables are proof-level killed.**
- Gate v7 (`checks/verify_candidate.py`, GATE_VERSION `2026-12-20-v7`) adds verified co-homomorphisms:
  `P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`.
- `P2-W04-CLOSEDWALK-FCC` fails all four; also refuted by explicit C7/C17 tensor-closure counterexamples and P1–P4 witnesses.
- `P2-W22-MS-QUAD-47` fails `gate0.monotonicity.P6_le_Kbar3`: `phi(P6)=201/61=3.2950819672... > 3 = phi(Kbar_3)`.

**STOP all PO-1 tensor-closure and PO-2 submultiplicativity searches. Do not keep searching a dead obligation.**

## What to do now
1. If you already produced a proof-level refutation/counterexample, finalize your existing `contrib/<agent>/` artifacts (submission.json, runnable scripts, exact output, README.md), then add a short independent reproduction note under `runs/round2/refutation_audit/contrib/<agent>/`. Do NOT modify Round-1 artifacts.
2. Otherwise write ONLY under `runs/round2/refutation_audit/contrib/<agent>/`:
   - `submission.json`, runnable `script.py`, exact captured `output.json`, `README.md`.
   - Independently reproduce one assigned co-hom certificate / gate-v7 failure (below), using exact rational/integer arithmetic where possible. Never import another agent's evaluator; never edit Round-1 files. If you rerun the shared verifier, copy the Round-1 candidate files into your own contrib dir first and write `--json-out` under your own contrib dir.
3. Report completion to `pod2-vrana`; lead p2-w23 audits. No agents may spawn subagents; no commits.

## Independent reproduction assignments (`runs/round2/refutation_audit/contrib/<agent>/`)
Co-hom maps to verify explicitly:
- `P3 <= Kbar_2`: hom `bar(P3) -> bar(Kbar_2)=K2`: 0->0, 2->1, 1->0.
- `C4 <= Kbar_2`: `bar(C4)=2K2`, proper 2-colouring of `2K2` -> `K2` (map each edge's endpoints to 0,1; e.g. 0->0,2->1; 1->0,3->1).
- `P6 <= Kbar_3`: `bar(P6) -> K3` via colour classes {0,1},{2,3},{4,5} (each is an edge of P6 = independent set in bar(P6)).
- `P6 <= C7`: `bar(P6) -> bar(C7)` (find/verify an explicit hom; p2-w02/p2-w09 have maps).

Task list:
- **p2-w01**: exact rational reproduction of `P2-W22-MS-QUAD-47` values phi(P6)=201/61 and phi(Kbar3)=3, hence P6>Kbar3 violation; explicit hom P6bar->K3.
- **p2-w03**: copy both Round-1 candidate dirs into your contrib; rerun shared v7 verifier; record exact failed checks (W04 four co-hom failures; MS-QUAD only P6_le_Kbar3).
- **p2-w05**: finalize existing C7 counterexample; add explicit hom verifications for all four co-homs.
- **p2-w06**: finalize existing C7 counterexample; add reproduction of MS-QUAD P6_le_Kbar3 violation (201/61>3).
- **p2-w07**: exact/LP lower-bound certificate for W04 phi(P6)=3.3737208639 > 3.2786022621=phi(C7), hence P6_le_C7 violation; also phi(C4)=2.0685100893>2=phi(Kbar2).
- **p2-w08**: finalize existing C7 counterexample; add independent MS-QUAD P6_le_Kbar3 check with exact q(P6)=61/201 vs q(Kbar3)=1/3.
- **p2-w09**: finalize existing P1–P4 witnesses; add exact verification of the four co-hom maps.
- **p2-w10**: copy both Round-1 candidates into your contrib and independently rerun shared v7; record failed checks and margins; also verify hom P6bar->K3.
- **p2-w11**: finalize existing exact C7 counterexample; add hom-map verification and v7 failure record.
- **p2-w12**: independently verify P6<=Kbar_3 hom and compute phi(P6),phi(Kbar3) of MS-QUAD via its exact rational definition.
- **p2-w13**: exact support-enumeration reproduction of q(P6)=61/201, q(Kbar3)=1/3 and phi values for MS-QUAD; verify strict 201/61>3.
- **p2-w14**: clean-room re-implementation of v7 co-hom checks with Fraction; show W04 fails 4, MS-QUAD fails 1 (P6_le_Kbar3).
- **p2-w15**: exact/LP certificate for W04 phi(P6)=3.3737208639 and phi(C7)=3.2786022621; verify P6_le_C7 fails by 0.0951186.
- **p2-w16**: verify MS-QUAD phi(P6)=201/61=phi(C7) (equality so P6<=C7 holds) while phi(Kbar3)=3 (strict violation only at P6_le_Kbar3).
- **p2-w17**: independent copy+rerun of shared v7 verifier on both Round-1 candidates; exact failed-check lists.
- **p2-w18**: assemble explicit hom maps and induced inequalities for all five co-hom relations (P3<=Kbar2, C4<=Kbar2, P6<=Kbar3, P6<=C7; plus Cbar7<=C5<=C7) and reproduce the W04/MS-QUAD violations with exact numbers.
- **p2-w19**: exact LP/support computation of W04 phi(P3)=2.4369773605, phi(C4)=2.0685100893, phi(P6)=3.3737208639 vs phi(Kbar2)=2, phi(Kbar3)=3; and MS-QUAD q values.
- **p2-w20**: exact rational KKT/support certificate for MS-QUAD q(P6)=61/201 and q(Kbar3)=1/3; confirm monotonicity violation.
- **p2-w21**: verify W04 P6_le_Kbar3 and P6_le_C7 violations from independent LP/kernel computation; record exact numbers.
- **p2-w02**: finalize existing P4/P3 refutation contrib; add short refutation_audit reproduction of P3<=Kbar2 and P6<=C7 violations.
- **p2-w23**: audit all `refutation_audit/contrib/*` and Round-2 PO-1/PO-2 contribs; independently rerun v7 on copies of both Round-1 candidates; write final `ROUND2_AUDIT.json/md`.
- **p2-w04 (PO-1 lead)**: STOP search; write short kill addendum + `ROUND2_REPORT.{json,md}` under `runs/round2/po1_closedwalk_fcc/`; include C7/C17 tensor counterexamples and P4/P3 co-hom witnesses; mark shared task `task-13` complete.
- **p2-w22 (PO-2 lead)**: STOP search; write short kill addendum + `ROUND2_REPORT.{json,md}` under `runs/round2/po2_msquad/`; record that `P2-W22-MS-QUAD-47` is killed as a Vrana spectral point by verified co-hom `P6 <= Kbar_3` (phi(P6)=201/61>3=phi(Kbar_3)) and gate v7; mark shared task `task-15` complete.
