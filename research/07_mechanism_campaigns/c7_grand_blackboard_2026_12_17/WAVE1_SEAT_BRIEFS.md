# WAVE 1 SEAT BRIEFS — C7 GRAND BLACKBOARD v2

**Status:** Wave 1 dispatch (Phase 0-D), 2026-12-17. **Owner:** Cross-Reference Officer.  
**Authority:** `GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md` §4–§9; `CHARTER.md`; `STAFFING_MATRIX.md`; `CROSSREF_PROTOCOL.md`.  
**Campaign root:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/`.

## 0. The Wave 1 contract (every seat)

**Question.** Decide Θ(C₇): is Θ(C₇) < ϑ(C₇), or Θ(C₇) = ϑ(C₇)?  
**Corridor:** `3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954`; audited d=700 lower checkpoint `3.2588407547461085`. Both branches are open.

**Wave 1 objective — broad reconnaissance, no premature pruning.** Each field seat covers its own roster and produces **3 mechanism cards, 1 theorem candidate, 1 pre-registered kill test, and 1 small reproducible compute path**. A sharp no-go is a result; an honest kill is first-class. A claim that cannot move the corridor or rule out a family must say so and name the exact missing lemma.

**Required reading packet (all seats):**

1. The approved plan, `CHARTER.md`, `STAFFING_MATRIX.md`, and `CROSSREF_PROTOCOL.md`.
2. `HISTORICAL_BASELINE_V2.md`: your primary category and the two adjacent categories in your seat row; `claim_ledger.seed.jsonl` + `CLAIM_LEDGER_SCHEMA.md`.
3. Your three frontier anchors from the slate below (the other two are context).
4. The calibration quartet: C5 (must not over-kill), G27 (must separate), vacuity/MH-1 (no tautology), archive prior-art; plus W32.3 and G0/A38-3 when triggered (`CROSSREF_PROTOCOL.md` §6).
5. Run `scripts/archive_search.py` on your topic and its mathematical primitives before writing any card. Prior hits are diagnostic, not a ban. Consult the relevant `research/07_mechanism_campaigns/c7_discovery_lab/seats/` memo and `WALL_AUTOPSY.md` for what is already closed.

### Frontier slate (common context; your three anchors are in the seat table)

- **F1 — Family 379 Escape B/C.** Non-wire primitives (shifted crossings, border closure, catalytic wire borrowing) and graph-limit spectral points.
- **F2 — G2 global optimality.** 49-variable copositive Q_s − m(s)J; exact branch validity; K2 exhausted; low-rank-negative spectral/Schur/hyperbolicity routes.
- **F3 — Γ3 restricted symmetry.** Monomial orbit counts 181/2397/5061 but pair-orbit counts 9.2M/2.08B/9.28B; find a proper sparse subcone or representation-level reduction.
- **F4 — Free probability / spin glass / cavity.** Independence polynomial of C₇ⁿ and phase-transition bounds.
- **F5 — Number-theoretic/algebraic exact structure and non-SDP proof systems.**

### Mandatory Wave 1 outputs

Write your seat memo at the PMO-assigned path (default `SEATS/W1_<SEAT>.md`) and include:

1. **3 mechanism cards** with IDs `W1-<SEAT>-01`, `-02`, `-03`. Each is an Evidence Card (`CROSSREF_PROTOCOL.md` §5): exact statement + quantifiers, type/sign, assumption broken, mechanism, formal correspondence (OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE) where cross-field, falsifiable consequence, falsifier/kill condition, minimal test, compute path, prior art, cross links, calibration quartet, dependencies, independent grader, status, `dup_check`.
2. **1 theorem candidate** — exact quantifiers, hypotheses, proof-obligation/DAG sketch, missing lemma, dependency list. It may be one of the 3 cards; if separately minted, it is a claim and must satisfy the same link contract.
3. **1 pre-registered kill test** — exact command/test, pass and fail thresholds, what it kills, cost; run it if cheap and record the result even when negative.
4. **1 small reproducible compute path** — exact command, input, artifact path, expected output; CPU only; independent re-run.
5. **Short report to lead** — seat code, card IDs + one-line claims, theorem candidate, first test + number, link counts, unresolved blockers, next step or kill.

**Admission (CRO).** Per card: ≥3 exact historical backlinks, ≥2 two-way cross-seat links (distinct, verified), all four calibration gates, independent `dup_check`, complete Evidence Card, no orphan (`CROSSREF_PROTOCOL.md` §2–§7). A card missing any requirement is returned as an orphan and is not citable.

### Rules that apply to every seat

- **Read before proposing.** Run `archive_search` on the candidate phrase and its underlying primitives; record queries in `dup_check`; cite exact `path:line`. Re-opening a closed lane requires naming the exact assumption broken (use `WALL_AUTOPSY.md` H1–H6 / W1–W19 or a ledger id).
- **No analogy-only cards.** Cross-field imports must state exact structural correspondence, invariant, sign, and falsifiable consequence.
- **Status honesty.** Use only `PROVED` / `NUMERICAL` / `CONJECTURE` / `CONDITIONAL` / `REFUTED`. Never upgrade a finite-n datum to an asymptotic claim; cite prior claims at their recorded status; `requires` on an unproved claim makes the card conditional.
- **No self-verification, no self-novelty.** Another seat or the Verification Lead reproduces numeric claims (dual solver/coercive check); a different seat performs the duplicate review; CRO records verdicts.
- **Two-way citation.** A cross-seat link counts only after the cited seat's reply is recorded. Reply to inbound link requests in the same wave. Record disagreement; never smooth it.
- **Fair comparison.** Use taxonomy A–L for every field; every cross-field claim maps to ≥2 categories. Every seat also performs at least one independent duplicate review for another seat and reports the verdict to the CRO.
- **Write boundary.** Write only your seat memo and artifacts (PMO names the paths); do not edit ledgers, other seats' files, `memory/WORKING_STATE.md`, or commit. Lead/PMO integrates.
- **Operations.** CPU only; never the RTX 4090. Record commands, artifacts and solver settings. No arbitrary caps or quit language. If a mechanism dies at its first test, record the kill and move to the next card.
- **Calibration quartet is mandatory, not advisory.** C5 must not be over-killed; G27 must separate; vacuity must fail a trivial null; prior-art must be searched. W32.3 and G0/A38-3 apply when triggered.

### Taxonomy key (from the plan §3; baseline owns the detail)

`A` lower bounds, codes, constructions · `B` asymptotic spectra, spectral graph theory · `C` tensor/slice-rank/polynomial methods · `D` entropy, information, coupling bounds · `E` convex/SOS/SDP hierarchies · `F` algebraic/number-theoretic structure · `G` representation theory, finite geometry · `H` geometry, spherical harmonics · `I` graph products, automorphism, state-space/trellis · `J` statistical mechanics, free probability, random models · `K` complexity, algorithms, SAT, proof theory, formal verification · `L` calibrations, baseline, dead routes.

## 1. Field seat index and reading packets

| Seat | Field roster (v2 plan §5) | Read: primary → adjacent | Frontier anchors |
|---|---|---|---|
| **W1-IT** | Information theory: zero-error, graph entropy, guessing, channel capacity | D → B, J | F1, F2, F4 |
| **W1-COMB** | Extremal/probabilistic combinatorics, additive combinatorics, design theory, matroids, finite geometry, Ramsey | A → C, G | F2, F3, F5 |
| **W1-SPEC** | Spectral graph theory and matrix analysis | B → E, G | F1, F2, F4 |
| **W1-OPALG** | Operator algebras, free probability, noncommutative graphs | J → D, B | F4, F1, F2 |
| **W1-CONIC** | Conic/SOS/SDP, copositive matrices, hyperbolicity cones, proof complexity, extended formulations | E → K, C | F2, F3, F5 |
| **W1-TENSOR** | Tensor/asymptotic spectrum and algebraic complexity | C → B, E | F1, F2, F5 |
| **W1-NUM** | Number theory and algebraic geometry | F → G, B | F5, F2, F1 |
| **W1-REP** | Representation theory (S7, E8, H4, spin, invariant theory) | G → F, H | F3, F1, F2 |
| **W1-GEOM** | Euclidean, convex, hyperbolic, Riemannian, symplectic, twistor geometry; quasicrystals/Penrose tilings | H → G, E | F1, F3, F5 |
| **W1-STAT** | Statistical mechanics, spin glasses, phase transitions, renormalisation | J → D, B | F4, F1, F2 |
| **W1-TCS** | Computer science, complexity, SAT, UGC, ETH, quantum algorithms | K → E, C | F2, F3, F5 |
| **W1-GAME** | Game theory and duality | E → B, D | F1, F2, F4 |
| **W1-LOGIC** | Proof theory, logic, category theory, type theory | K → E, C | F5, F2, F3 |
| **W1-WILD** | Wild-card: geodesics, general relativity, causal structure, holography/duality | H → F, J | F1, F4, F5 |

**Coverage note.** The plan's geometry line also names geodesics and general relativity; those are covered jointly by **W1-GEOM** (geometric structures) and **W1-WILD** (spacetime, causality, holography). The 14 field seats cover every item of plan §5 plus the wild-card roster. APM seat assignments are in §3.

## 2. Field briefs

### W1-IT — Information theory
- **Own:** zero-error coding/channel capacity, graph entropy, guessing, entropy/coupling inequalities, LC/Φ_n/Θ_n, SP.
- **Live:** all-n response–Dirichlet LC budget (C₁(n,s)≥0 for KKT minimisers; Φ_n≥E_q[a]; SP entropy floor; exact n=2 C₁ certificate is conditional on G2); nonlinear SDPI/entropy-power never executed (H4/W13); FI-4 fractional-cover block-Marton (θ-strength only); F1 graph-limit spectral points.
- **Closed / do not re-run:** linear entropy / Han–Shearer inequalities (θ-tight), Witsenhausen reformulation alone, Arikan list bound (1-uniform channel), block-Marton/type-LP points that evaluate to θ, MH-1.
- **First probes:** evaluate the nonlinear SDPI on the exact n=2 optimiser (C5 must be equality); compute Θ_n and SP at a recorded minimiser; stress C₁ on the n=3 33-code branch; state one exact kill number.

### W1-COMB — Extremal, probabilistic, additive combinatorics; design theory; matroids; finite geometry; Ramsey
- **Own:** extremal/probabilistic and additive combinatorics, design theory, matroids, finite geometry, Ramsey; flag algebras, containers, Turán.
- **Live:** Q-ψ strength-blindness beyond d=12 (H3/W3); θ-ceiling beyond d=4 (H2/W2); K-flat design obstruction (FC-1); ≥3-point flag-algebra/Turán inequalities; F1 graph-limit spectral points; F3 orbit counts.
- **Closed / do not re-run:** Delsarte LP (=θⁿ), plain two-point OA/design LP, Q-ψ d≤12, support-conditioned bias and the uniform bias dichotomy (d=3 numeric), difference-shell/Turán type-union (no cut), naive containers/slice-rank.
- **First probes:** one boundary (d=13, T) Q-ψ LP cell; a d=5 scalar-profile θ-ceiling; a three-point flag-algebra inequality at n=2; a design-support test for the 33-code orbit. Record exact statuses.

### W1-SPEC — Spectral graph theory and matrix analysis
- **Own:** Lovász θ, Schrijver θ, Haemers, vertex-transitive spectra, asymptotic spectrum, eigenvalues, matrix invariants.
- **Live:** a new multiplicative spectral point (Face I; F1 graph-limit spectral points); catalog completeness is only an inventory (W4/W19); low-rank-negative spectral/Schur routes for G2 (F2); spectral-gap equivalence needs a uniform gap (none: λ_max<1 is .9886 at .60).
- **Closed / do not re-run:** Lovász/Schrijver θ, fractional Haemers, projective rank, θ_α, Vrana, fcc; plain two-point Delsarte; the existing known spectral-point list.
- **First probes:** propose a concrete new multiplicative matrix functional; compute Φ(C₇), Φ(C̄₇), C5, G27; if Φ(C₇)<θ it must pass the W32.3 window; kill if every tested value coincides with θ or a known bound.

### W1-OPALG — Operator algebras, free probability, noncommutative graphs
- **Own:** operator algebras, free probability, noncommutative graphs, tracial/quantum graph parameters, free entropy.
- **Live:** tracial/noncommutative moment hierarchies (n=4 value 121.148858 vs θ⁴=121.152193; θ⁴ ceiling not a theorem, W8); noncommutative/quantum functionals; F4 free-probability model of the independence polynomial; F1 graph-limit spectral points.
- **Closed / do not re-run:** abelian Fourier; finite tracial n≤4 alone; quantum/NC parameters that coincide with θ or collapse to Delsarte; “noncommutative = improvement” without an all-n bound.
- **First probes:** free-cumulant expansion of the independence polynomial of C₇ⁿ; compute n=2–3; a noncommutative moment bound with an exact dual; test C5/G27 and state whether it is strict beyond θ.

### W1-CONIC — Conic/SOS/SDP, copositive matrices, hyperbolicity cones, proof complexity, extended formulations
- **Own:** conic/SOS/SDP hierarchies, copositive matrices, hyperbolicity cones, Lasserre, proof complexity, extended formulations.
- **Live:** F2 G2 global optimality — 49-variable copositive Q_s − m(s)J, exact branch validity, K2 exhausted, low-rank-negative spectral/Schur/hyperbolicity; F3 Γ3 sparse subcone (monomial orbits 181/2397/5061 vs pair orbits 9.2M/2.08B/9.28B) and τ(3) (blocked by the 15,444² block; τ=(2,3,≥3,≥3)); fixed-level Lasserre L₂≥3.27208497, Conj L∞ open (W1/W7); F5 non-SDP certificates.
- **Closed / do not re-run:** K2 (exhausted), DNN for mixed-LM, θ-ceiling d≤4, fixed-level Lasserre n≤4; generic “SDP lifts are exponential” (OAI 117/126/095 warning, not a C₇ bound).
- **First probes:** certify G2 globally or find a low-rank-negative/Schur/hyperbolicity certificate; build a Γ3 orbit-block/sparse SDP; verify exact duals and residuals.

### W1-TENSOR — Tensor/asymptotic spectrum and algebraic complexity
- **Own:** tensor/asymptotic spectrum, algebraic complexity, slice rank, flattenings, border rank, support functionals; Family 379.
- **Live:** F1 only — Escape B (shifted crossings, border closure, catalytic wire borrowing) and Escape C (graph-limit spectral points). Audit: on 3-site wire tensors the 379 functional equals the CVZ quantum functional; Theorem 9 closes all T-fitting slice-rank/ρ^θ/F_θ at H_f(C₇)=3.5.
- **Closed / do not re-run:** wire-tensor formulations, the CVZ quantum functional on 3-site wires, T-fitting slice-rank/ρ^θ/F_θ imports.
- **First probes:** instantiate one non-wire primitive on C₇^k (k=2,3); test multiplicativity and C5/G27/W32.3; compute the value and check it is not just θ; state the exact invariant and kill threshold.

### W1-NUM — Number theory and algebraic geometry
- **Own:** cyclotomic/Galois structure, p-adic/valuation/height, local-global (Hasse norm), arithmetic codes, characteristic 7.
- **Live:** F5; D_int(7,3)∈{35,36}, D_pc(7,3)∈{33,…,36} (W10); L_pc<θ open; NT-1 Hasse-norm relaxation (partial, face dim 8); characteristic-7 M2 open (W11); F2/F1.
- **Closed / do not re-run:** finite valuation/height/Galois/7-adic teeth, n=2 D_int/D_pc, the weight/height-gap exponent argument (3.65 vs needed 1.20), any Hasse/local-global test without local conditions.
- **First probes:** exact D_int(7,3) and D_pc(7,3); define/test L_pc<θ; a Galois-covariant Hasse-norm feasibility test; characteristic-7 rank (M2); a construction matters only if it yields a multiplicative lower bound.

### W1-REP — Representation theory (S7, E8, H4, spin, invariant theory)
- **Own:** representation theory (S7, E8, H4, spinors/triality, roots, invariant theory), finite geometry, association schemes.
- **Live:** F3 pair-orbit blow-up (9.2M/2.08B/9.28B) → representation-level reduction or sparse subcone; D₇≀Sₙ or S7 block decompositions; association-scheme/design constraints beyond two-point; F1 graph-limit; F2.
- **Closed / do not re-run:** monomial-orbit count alone; a symmetric ansatz where symmetry-losslessness is untested or false (A31 false for mixed-LM); finite-group spectral values already θ.
- **First probes:** decompose the Γ3 pair-orbit space at n=2–3; produce an invariant-block/sparse SDP that could reach m₂(s); a spinor/H4/exotic-representation candidate spectral point; calibrate it.

### W1-GEOM — Geometry and spherical harmonics
- **Own:** Euclidean/convex/hyperbolic/Riemannian/symplectic/twistor geometry; quasicrystals/Penrose tilings; spherical harmonics and designs; three-point Bachoc–Vallentin SDP.
- **Live:** category H baseline (cycle37, three-point BV SDP, spherical designs, H4 projections, twistor/geodesic ideas); F1 graph-limit; F3 representation; F5 algebraic.
- **Closed / do not re-run:** two-point spherical harmonic/Delsarte LP (θ); free geometry analogies; bubble analogies without an invariant.
- **First probes:** next-level three-point spherical SDP; H4/Penrose projection invariant; a geometric candidate functional on C₇^k; check C5/G27/W32.3 and not θ.

### W1-STAT — Statistical mechanics, spin glasses, phase transitions, renormalisation
- **Own:** statistical mechanics, spin glasses, phase transitions, renormalisation; hard-core/coating, cavity, replica.
- **Live:** F4 — independence polynomial of C₇ⁿ and phase-transition bounds; hard-core model; 1RSB only n≤3 finite; RG only 4-parameter symmetric-circulant; Lee–Yang numeric; symmetry breaking (A31).
- **Closed / do not re-run:** finite 1RSB/symmetric RG/Lee–Yang as all-n evidence; annealed Prékopa–Leindler (refuted); conditional real-rootedness (refuted); naive low-temperature expansions.
- **First probes:** exact transfer-matrix/hard-core Z_n(z) for n=2–4 and phase-transition scaling; cavity recursion on C₇ⁿ; a non-perturbative or symmetry-broken ansatz; C5 equality check.

### W1-TCS — Computer science, complexity, SAT, UGC, ETH, quantum algorithms
- **Own:** computer science, complexity, SAT, UGC, ETH, quantum algorithms; CP-SAT; proof complexity; extended formulations.
- **Live:** F2 exact G2 (49-variable) certification; F3 symmetry/orbit computation; F5 proof systems; exact small-n feasibility (α₄∈[108,112], code bounds) via SAT/CP-SAT; OAI 102/117/126/095/380 as constraints on complexity and lifts.
- **Closed / do not re-run:** complexity folklore or UGC/ETH slogans; brute force without a structural output; extended-formulation claims not tied to a specific hierarchy; “SDP lifts exponential” as a C₇ proof.
- **First probes:** CP-SAT feasibility for a candidate counterexample; SAT-encode a candidate inequality/kill; test one d=13 boundary LP cell; report exact sat/unsat certificate and the contract.

### W1-GAME — Game theory and duality
- **Own:** zero-sum, semidefinite/nonlocal/quantum games, equilibria, minimax, convex duality.
- **Live:** duality formulations of a new spectral point (F1); G2 (F2); F4; correlation/strategy polytopes; a quantum/entanglement-assisted value as a multiplicative invariant.
- **Closed / do not re-run:** LP-duality restatement, the standard θ game, any “value = θ” reformulation only, generic minimax identity.
- **First probes:** define a finite two-player game on C₇^k whose value is a candidate bound; solve LP/SDP; if it coincides with α/θ on all tests it has no new content; give primal/dual strategies and calibration.

### W1-LOGIC — Proof theory, logic, category theory, type theory
- **Own:** proof theory, logic, category theory, type theory, formal verification, proof complexity.
- **Live:** F5 non-SDP proof systems (e.g. cutting planes), proof-complexity barriers for SDP lifts, formal proof architecture (C₁≥0, G2, τ(3)), categorical/functorial invariants with numeric content.
- **Closed / do not re-run:** formalising the known θ proof; abstract category restatement; notation-only types; structural claims with no invariant difference on C5.
- **First probes:** encode a candidate lemma as a proof obligation in Lean or a small checker and search; define a functor graph product → category, compute its invariant on C5² and C7³; state exact success/kill.

### W1-WILD — Wild-card: geodesics, general relativity, causal structure, holography/duality
- **Own:** geodesics, general relativity, causal structure, holography/duality; boundary imports from physics/geometry.
- **Live:** exact structural transfer from geodesic/causal/holographic structure to a multiplicative graph parameter; F1 graph-limit; F4; F5. Prior wild-card: co-homomorphisms into G27^k have only a narrow arithmetic window; DHJ line-free is expected dead; topology is blind.
- **Closed / do not re-run:** bubble/trellis analogies; twistor/geodesic analogies without an invariant; the G27 co-homomorphism window; DHJ line-free.
- **First probes:** state operational object + invariant + sign + falsifiable consequence; compute on C5² and C7³; if it does not reproduce known values, kill it; propose one cheap test.

## 3. Programme roles

**Role rule.** The 14 field seats in §1–§2 are the seats/experts. Programme roles coordinate them; a role output that is a claim is a claim and follows `CROSSREF_PROTOCOL.md`. No role grades its own claim; role owners do not edit seat memos or the claim ledger (CRO/PMO merge). Seat coverage for the four Area PMs is a CRO proposal; the PD may reassign.

### Direction and governance
- **PD — Program Director (lead).** Owns scope, gate sequence G0–G3, final sign-off, and the user-facing result. Wave 1: lock the task board with PMO, declare G0, open Wave 1, convene G1, decide escalations, and sign the wave memo; keep all decisions in the log. No silent overrides; no arbitrary limits.
- **CS — Chief Scientist / Grand Architect.** Owns the frontier slate, intellectual coherence, final synthesis and proof-DAG strategy with the Integration Officer. Wave 1: freeze the F1–F5 framing, sponsor any `frontier:NEW`, rank field mechanisms, and resolve equivalence disputes with the Red Team Lead.
- **PMO — Program Manager.** Owns the shared task board, deliverable tracking, wave agenda, decision log, conflict register, and G0/G1 paperwork. Wave 1: confirm every seat/task has an owner and write scope, collect seat packets, track orphan/pending-reply lists from the CRO, and publish the Wave 1 status memo. Does not alter claim content.
- **APM-AA — Area Program Manager: Algebra/Analysis.** Covers NUM, REP, OPALG. Wave 1: send reading packets, ensure each area seat has 3 cards, read all area cards, nominate cross-area links, consolidate an area memo and flag gaps/duplicates to CRO and CS.
- **APM-CI — Area Program Manager: Combinatorics/Information.** Covers IT, COMB, SPEC, GAME. Same duties: coverage, cross-area links, area memo, gap/duplicate flags.
- **APM-CP — Area Program Manager: Computation/Proof.** Covers CONIC, TENSOR, TCS, LOGIC. Same duties; also check that every computational claim has a reusable compute path and an independent verifier.
- **APM-PS — Area Program Manager: Physics/Synthesis.** Covers STAT, GEOM, WILD. Same duties; also surface cross-field fusions that need a Wave 2 Chimera Card.
- **Advisory Board.** Senior gate reviewers (gate-only, no routine noise). Wave 1: review the frontier slate, baseline, and top Wave 1 candidates at G1; give written verdict/dissent to PD. Does not author routine claims or micro-manage seats.

### Evidence, cross-reference, integration
- **ARCH — Evidence Librarian / Archivist.** Owns `HISTORICAL_BASELINE_V2.md`, `claim_ledger.seed.jsonl`, source/citation integrity, and archive-search support. Wave 1: deliver baseline + seed ledger; verify exact `path:line` and quotes for CRO; maintain source statuses and alias list; resolve citation conflicts. Does not author new claims.
- **CRO — Cross-Reference Officer.** Owns this brief, `CROSSREF_PROTOCOL.md`, `crossref_graph.jsonl`, duplicate verdicts, orphan queue, reply tracking and cycle checks. Wave 1: issue protocol + briefs; intake all cards; reject orphans; merge duplicates; publish the CRO state memo to PMO. Does not author substantive claims.
- **INT — Integration Officer.** Owns the concept/causal DAG and the merge of equivalent mechanisms; connects frontier → claims → tests → proof obligations with CS and the Formal Proof Lead. Wave 1: build the initial integration map from admitted claims, mark shared lemmas and missing links; do not invent statuses.

### Verification and adversarial review
- **VER — Verification Lead.** Owns independent re-runs, dual-solver/coercive checks, and G2 sign-off. Wave 1: queue every numeric claim, assign verifiers distinct from authors, reproduce tests, record solver/tolerance/residual/artifacts. Does not verify its own claims.
- **RTL — Red Team Lead.** Owns adversarial demolition and independent scorecards; leads the three red teams; cannot author a claim it reviews. Wave 1: assign every admitted card to the calibration, prior-art and counterexample teams; publish reports and verdicts to PD/PMO.
- **RT-CAL — Calibration Red Team.** Independent: tests C5 (linear + keyed-flat C5⁴), G27 separation, W32.3 window, vacuity/MH-1, G0/A38-3 nulls. Wave 1: own the calibration controls and run them on every candidate; report exact numbers and PASS/FAIL/N/A.
- **RT-PA — Prior-Art Collapse Red Team.** Independent archive search on phrase + primitives; semantic equivalence via OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE; names nearest prior, hidden assumption, old dead route. Wave 1: collapse review on all cards; send duplicate/merge candidates to CRO.
- **RT-CX — Counterexample Red Team.** Tries the smallest counterexample/finite falsification: small n, SAT/CP-SAT, explicit objects; checks quantifier scope (finite vs all-n) and boundaries. Wave 1: attempt to kill every top claim; record exact reproducible tests and surviving ranges.
- **FPL — Formal Proof Lead.** Owns formal proof architecture when finite claims mature: exact Lean statements/definitions, kernel/axiom checks, proof obligations; no status upgrade without verification. Wave 1: take 1–2 top theorem candidates and write proof-obligation skeletons; coordinate G3 with VER.

### External, operations, writing
- **OAI — OpenAI/Math Liaison.** Owns the external digest (`OAI_EVIDENCE_CARDS.md`), URL/provenance tagging as untrusted, and mechanism-transfer notes. Wave 1: complete evidence cards for the listed families; state what each does NOT imply for C7 and give a kill test; monitor relevance only.
- **OPS — Operations Lead.** Owns CPU-only compute scheduling, run/log/artifact template, reproducibility packages, and scratch hygiene. Wave 1: stand up the run template and artifact paths; track jobs; ensure G2 reruns are reproducible. Never the RTX 4090; no arbitrary caps.
- **WRITE — Writing Director.** Owns the final synthesis and reports: consistent notation/glossary, wave summaries, final user report; consolidates admitted claims only and preserves dissent. Wave 1: publish the glossary and wave-report skeleton; no status promotion.

**All 14 field seats (above) plus these programme roles satisfy the v2 plan §4–§5 roster.** A seat/role with no deliverable by the wave deadline is reported by PMO as missing, not silently dropped.
