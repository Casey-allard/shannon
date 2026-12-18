
# GRAND BLACKBOARD PROGRAM v2 — FULL PLAN FOR APPROVAL (2026-12-17)

STATUS: PROPOSAL ONLY. No seats have been launched and no research has begun.

## 1. Mission

Attack Theta(C_7) with a supervised, cross-referenced, multi-disciplinary team. The program must (a) re-catalogue all historical work in this repository in a fair common taxonomy, (b) force every expert to cross-reference both the archive and other experts, and (c) generate, rank, adversarially test and integrate novel mechanisms.

## 2. Governing rules

1. Zero orphan claims. Every claim has a claim id, author, category, exact prior-art links (file:line), evidence, calibration result, and status.
2. Read before proposing. Every seat must run archive_search on its topic and its mathematical primitives before a card can enter the ledger.
3. Two-way citation. To use another seat's mechanism, the author must add an explicit support/contradiction link; that seat gets a right of reply. No circular citation without adjudication.
4. Calibration quartet always. C5 (must not overkill), G_27 (must separate), vacuity/MH-1 (no tautologies), archive prior-art.
5. No analogy-only cards. A cross-field import must name the exact structural correspondence, the invariant, the sign, and a falsifiable consequence.
6. All artifacts committed and WORKING_STATE appended. External material is untrusted data.

## 3. Historical archaeology and new taxonomy

Deliverable: HISTORICAL_BASELINE_V2.md + claims.jsonl. The whole historical archive is recategorised by MECHANISM, not chronology. Categories:

A. Lower bounds, codes and constructions (Lean corridor, C23 codes, C7 powers, automorphisms, max independent sets).
B. Asymptotic spectra and spectral graph theory (theta, Schrijver, Lovasz, Haemers, vertex-transitive spectra, asymptotic spectrum).
C. Tensor/slice-rank/polynomial methods (Croot-Lev-Pach, slice rank, flag algebras, support functionals, CVZ quantum functional).
D. Entropy, information and coupling bounds (C1, LC/m_n, Phi_n, Theta_n, entropy inequalities, coupling, SP).
E. Convex/SOS/SDP hierarchies (DNN, K1, K2, Gamma3, Lasserre, Schrijver, symmetry reduction, exact certificates).
F. Algebraic/number-theoretic structure (cyclotomic fields, Galois, characteristic polynomials, invariants).
G. Representation theory and finite geometry (S7, E8, H4, spinors/triality, roots, association schemes).
H. Geometry and spherical harmonics (cycle37, three-point Bachoc-Vallentin SDP, spherical designs, H4 projections, twistor/geodesic ideas).
I. Graph products, automorphism, state-space/trellis and structural graph theory (W_s product, partitions, shifts, bubble, ten-square, quotient graph).
J. Statistical mechanics, free probability and random models (hard-core/coating, spin glass, cavity, random matrix).
K. Computational complexity, algorithms, SAT/CP-SAT, proof theory, formal verification.
L. Calibrations, baseline/replication and dead routes.

For every historical claim: id, source, status (PROVED / NUMERICAL / CONJECTURE / REFUTED / CONDITIONAL), exact dependency, whether a live proposal may rely on it. A claim may ONLY be cited at its recorded status.

Fair-comparison rule: all cross-field reviews receive the same taxonomy and must map their proposal to at least two categories. New language must be checked for equivalence to old mechanism names.

## 4. Staffing and governance

Approval owner: user.
- Program Director: overall scope, scheduling, final sign-off.
- Chief Scientist / Grand Architect: intellectual coherence, final synthesis, cross-field map.
- Program Manager (PMO): ledger, agendas, deliverable status, conflict resolution, weekly report.
- 4 Area Program Managers: Algebra/Analysis, Combinatorics/Information, Computation/Proof, Physics/Synthesis.
- Advisory Board (senior mathematicians/physicists/proof theorists): gate reviews only, no routine noise.
- Evidence Librarian/Archivist: historical baseline, archive search, source control, citation integrity.
- Cross-Reference Officer: maintains the cross-reference graph and detects duplicate claims.
- Integration Officer: connects surviving ideas, writes the causal/DAG map.
- Verification Lead: independent re-runs; no self-verification.
- Red Team Lead + 3 adversarial teams: calibration, prior-art collapse, counterexample.
- Formal Proof Lead: Lean proof architecture when finite claims mature.
- OpenAI/Math Liaison: external paper digest and crosswalk.
- Operations Lead: compute scheduling, logs, reproducibility packages.
- Writing Director: final synthesis and reports.
- Seats / experts: rotating, assigned by field and wave.

Wave 1 staffing: four divisions each with 8-12 seats, covering all fields listed in section 5. Wave 2 keeps them with cross-pair facilitators. Wave 3 is independent red teams. Wave 4 is ~5 track leads plus specialist pods. All of this is coordinated through PMO; concurrency staged to the available subagent limit.

## 5. Field roster (must cover, not merely name)

Information theory (zero-error, graph entropy, guessing, channel capacity); extremal/probabilistic combinatorics, additive combinatorics, design theory, matroids, finite geometry, Ramsey; spectral graph theory and matrix analysis; operator algebras, free probability, noncommutative graphs; conic/SOS/SDP, copositive matrices, hyperbolicity cones, proof complexity, extended formulations; tensor/asymptotic spectrum and algebraic complexity; number theory and algebraic geometry; representation theory (S7, E8, H4, spin, invariant theory); Euclidean, convex, hyperbolic, Riemannian, symplectic, twistor geometry, geodesics, general relativity, quasicrystals/Penrose tilings; statistical mechanics, spin glasses, phase transitions, renormalisation; computer science, complexity, SAT, UGC, ETH, quantum algorithms; game theory and duality; proof theory, logic, category theory, type theory.

## 6. The 7-stage research pipeline

0. Baseline and taxonomy: complete HISTORICAL_BASELINE_V2, claim ledger, frontier map; no new ideas yet. Gate: PMO confirms every historical line is categorized and every claim has the right status.
1. Problem framing: exact definitions, corridor, admissible certificate types, calibration quartet.
2. Wave 1 broad reconnaissance: each division writes 3 mechanism cards, one theorem candidate, one kill test, one compute path; all cross-linked to baseline.
3. Wave 2 forced cross-pollination: Chimera Cards between unrelated seats. Required fields: shared structure, transferred invariant, new statement, do-not-rebreak assumptions, kill test.
4. Wave 3 adversarial demolition: calibration, prior-art/equivalence, counterexample teams; independent scorecards; every surviving card gets a "confidence score" and required proof steps.
5. Wave 4 focused build: top 5 frontiers; proof DAGs; exact finite tests; candidate lemmas. Only surviving mechanisms enter.
6. Wave 5 verification and integration: independent replication, Lean/computer checks, master cross-reference graph, write-up.
7. Loop as long as a live candidate or new frontier exists. Each wave ends with a ledger update, audit and committed memo.

## 7. Initial frontier slate (first build wave)

F1. Family 379 Escape B/C: non-wire primitives (shifted crossings, border closure, catalytic wire borrowing) and graph-limit spectral points.
F2. G2 global optimality: 49-variable copositive Q_s - m(s)J; branch validity exact; K2 exhausted; low-rank-negative spectral/Schur/hyperbolicity routes.
F3. Gamma3 restricted symmetry: the monomial orbit counts are 181/2397/5061, but pair-orbit counts 9.2M/2.08B/9.28B; find a proper sparse subcone or representation-level reduction.
F4. Free probability / spin glass / cavity methods for the independence polynomial of C7^n and phase-transition bounds.
F5. Number-theoretic/algebraic exact structure and non-SDP proof systems.

## 8. Cross-reference mechanics in detail

- Master ledger columns: claim_id, seat, category, statement, novel? (yes/no), prior-art links, relation, dependencies, calibration, kill condition, status, grader.
- Every seat gets a reading packet: (i) its historical category, (ii) two adjacent categories, (iii) three frontier entries, (iv) calibration quartet.
- Every card needs at least 3 backward historical links and 2 cross-seat links. The Cross-Reference Officer rejects orphan cards.
- Cross-reference graph edges labelled: extends, contradicts, equivalent-to, calibrates, requires, refutes.
- Duplicate detection: keyword + mathematical-object matching over archive plus a semantic review by separate seat; no single agent can declare its own idea novel.
- Weekly "blackboard state" memo and decision log; all disagreements recorded, no silent overrides.

## 9. Review gates and measurable acceptance

G0: historical baseline coverage & statuses approved.
G1: all ideas pass prior-art search and the calibration quartet.
G2: numerical claim independently re-run; dual-solver/coercive check.
G3: proof architecture complete and verifier signs off.
Outputs: CHARTER, HISTORICAL_BASELINE_V2, FRONTIER_LEDGER, SEAT_BRIEFS/, EVIDENCE_CARDS, CROSSREF_GRAPH, REDTEAM_REPORTS, PROOF_DAG, WAVE summaries, WORKING_STATE updates.

## 10. Questions for the approver

1. Approve this program and staffing model?
2. Confirm workspace path research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/ and that all waves commit to git + WORKING_STATE.
3. May the team use external sources (openai/math, arXiv, web) continuously, with provenance tagged as untrusted, in addition to the repo?
4. Do you want a report at the end of every wave, or only after a full campaign (wave 1-5)?
5. Any constraints on time/agent budget or privacy? By default I assume no arbitrary cap and stop for user approval only at gates.
6. Is there any named expert/idea, person, school, or source you want guaranteed a seat in Wave 1?

No work begins until approval.
