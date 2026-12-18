
# OPENAI/MATH CROSSWALK + THE C7 GRAND BLACKBOARD PLAN (2026-12-17)

Scope: scout github.com/openai/math as of the 2026-12-14 update; crosswalk it against the Shannon/C7 archive; define the next-generation multi-field blackboard that attacks all remaining frontiers.

## 1. What is in openai/math

- 752 manuscripts, 380 result families, ~42% of top-line results Lean-formalised. The README itself calls these raw research data, not polished papers; some unformalised results may have issues.
- Latest additions in the repo history:
  - Dec 14 (family 385): Beal's conjecture, Erdos-Mollin-Walsh powerful progressions, arithmetic tensor geometry.
  - Dec 12: 382 transcendence/Schanuel/Mumford-Tate/Leopoldt, 383 abc/Vojta/Zilber-Pink, 384 extended RH for Dedekind zeta.
  - Dec 4 (381): exotic four-spheres / smooth Poincare.
  - Nov 24: 379 Euclidean tensor geometry (tensor prices, matrix multiplication exponent 9/4, sunflower bound, VP!=VNP), 380 strongly polynomial LP + superpolynomial polytope diameter.
  - Nov 23 (VP!=VNP); Oct 26 (local smoothing, ETH false); Sept 8 (forced Navier-Stokes blow-up and Lean).

## 2. Crosswalk to our Shannon/C7 repository

| OAI family | OAI claim | Our existing status | Verdict |
|---|---|---|---|
| 379 Euclidean tensor geometry / asymptotic spectrum | mean-width tensor prices; additive under direct sum, multiplicative under tensor; 9/4 matrix-mult exponent; sunflowers | audited in research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md: on 3-site wire tensors it equals CVZ quantum functional; Theorem 9 closes all T-fitting slice-rank/rho^theta/F_theta at H_f(C7)=3.5; only Escape B (non-wire primitives: shifted crossing, border closure, catalytic wire borrowing) and Escape C (graph-limit spectral points) live | MAIN FRONTIER, not a result transfer |
| 102 Unique Games / optimal approximation thresholds | proves UGC | no C7-specific use yet | complexity landscape only; no direct bound |
| 117 uniform sparsest cut SDP gaps; 126 exponential SDP lift; 095 hyperbolicity cones without SDP lifts | exact SDP lifts can be exponentially large / not exist | matches our K2/Γ3 symmetry blow-up and 3-point SDP nonmultiplicativity | warning, not an engine |
| 380 strongly polynomial LP, convex QP, short paths | deterministic poly LP and convex QP; bounds polytope diameter | our G2 is a nonconvex 49-var copositivity problem | tool for future convex subproblems only |
| 159 quasipolynomial AP; 160 superexp van der Waerden; 184 AJK independence; 170 Ramsey; 171 hypercube Ramsey; 172 Euclidean Ramsey | new extremal/additive methods | independent-set/polynomial/slice-rank line was closed at >=3.5 | candidate methods only via the underlying container/flag-algebra mechanisms |
| 221 Mezard-Parisi diluted spin glasses; 271 quantum Heisenberg; 287 free group factors; 362 Vlasov-Maxwell | new exact statistical-mechanics/free-probability/analysis theorems | no direct C7 import yet | cross-pollination leads, speculative |
| 385 / 382-384 / 381 | latest large claims (Beal, RH, abc, exotic 4-spheres) | no direct C7 graph content | canonical examples of cross-field mechanisms only |

No OAI result says "Shannon capacity", zero-error, theta, or independent-set. This is a mechanism source, not a direct proof.

## 3. The exact live residue after the scout

1. Family 379 Escape B/C methods: shifted-crossing sums, Zariski/border closure, catalytic wire borrowing, graph-limit spectral points.
2. G2 global optimality: 49-variable copositive Q_s - m(s)J. Branch validity done by exact modular/Sturm; K2 exhausted; Γ3 symmetry quotient has monomial orbit counts 181/2397/5061 but pair-orbits 9.2M/2.08B/9.28B.
3. Γ3 structural sparsity: find a non-full Gram subcone/lift that reaches m_2(s).
4. New non-SDP certificate for G2: hyperbolicity / low-rank negative spectral / branch-and-bound.
5. Tensor-price and graph-limit spectral points on C7^k: only the escape classes above remain.

## 4. The C7 Grand Blackboard plan

Directory: research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/
Files: CHARTER.md, FRONTIER_LEDGER.md, SEATS/, CHIMERAS/, REDTEAM/, PROOFS/, COMPUTE/, SYNTHESIS.md.

### Phase 0 — Canon and evidence base
- Snapshot memory/WORKING_STATE.md and final commit.
- Register every known corridor number, exact certificate, dead route and calibration quartet.
- Give every seat: the C7 problem definition, current corridor, C1/G2 status, 3-point mismatch, Family 379 audit summary, and four hard tests (C5, G27, vacuous/MH-1, prior-art).
- All claims must fill an Evidence Card: statement | novelty | mechanism | exact prior art | falsifier | minimal test | sign.

### Phase 1 — Wide field rosters (broad first pass, no premature pruning)
Seats (2-3 per field):
- Information theory: zero-error, entropy, guessing, graph entropy, zero-rate.
- Extremal/probabilistic combinatorics: concentration, containers, regularity, flag algebras, Turan.
- Spectral graph theory: adjacency, theta, eigenvalues, Lovasz theta duality, Schrijver.
- Operator algebras/free probability: noncommutative graphs, graph products, quantum theta.
- Conic/proof optimization: SDP, SOS, copositive, hyperbolicity cones, proof complexity, extended formulations.
- Tensor/strassen asymptotic spectrum: Family 379, flattenings, border rank, support functionals.
- Algebra/number theory: cyclotomic fields, Galois, invariants, local-global, p-adic.
- Representation theory: S7, E8/H4, spinors, root systems, representation categories.
- Geometry: convex, hyperbolic, Riemannian, symplectic, twistor, discrete/quasicrystal/Penrose.
- Statistical mechanics: Ising/hard-core models, replica/cavity, phase transitions, RG.
- Computer science: complexity, SAT, UGC, ETH, quantum algorithms.
- Game theory and convex duality: zero-sum, semidefinite games, equilibria.
- Proof theory/logic/category theory: formal proof, functorial invariants, text encodings.
- Wild-card: geodesics, general relativity, causal structure, holography/duality.

### Phase 2 — Forced cross-pollination (the central novelty engine)
Each seat pairs with two seats from unrelated fields. The deliverable is a Chimera Card, not vague analogy:
- the shared formal structure (e.g. direct sum = disjoint union; tensor = strong product; local map = homomorphism; norm = ???);
- the exact invariant transferred;
- one falsifiable new theorem candidate;
- a 5-minute kill test.
Coordinate through a shared ontology: OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE.
Cross-links are recorded as "uses mechanism M from field F" so two seats cannot merely rename the same idea.

### Phase 3 — Adversarial demolition
Three red teams per wave:
- C5/C27 calibration team: does it overkill or vacuous?
- prior-art / collapse team: archive_search every card, prove equivalence.
- counterexample/computation team: test small n, false claims.
Every card needs a stated kill condition. Cards failing are archived with exact reason.

### Phase 4 — Deep build on the top 5 chimeras
For each: formal statement, proof architecture DAG, first numerical test, dependence on the corridor. 
Priority ranking:
- B1: Family 379 Escape B/C graph-limit/asymptotic-spectrum points (highest conceptual novelty).
- B2: G2 via low-rank-negative spectral/copositive and face-reduction.
- B3: Γ3 restricted symmetry/sparsity; only if a non-full Gram subcone can reach m_2.
- B4: Free-probability / spin-glass / cavity phase-transition mechanisms.
- B5: Proof-systems/hyperbolicity alternatives to SDP.
All frontier candidates must beat the calibration quartet before any claim enters the ledger.

### Phase 5 — Integration architecture
- One master ledger: each candidate has status (idea | theorem | refuted | calibrates).
- Every round adds either a proved lemma, a refutation, or a new finite test result.
- Integration architect writes the causal map; proof theorist writes dependency graph; verifier redoes all finite claims.
- Every finding appended to memory/WORKING_STATE.md, commit+push.

### Phase 6 — Final synthesis and sprint loop
- Round summary: consensus, open questions, next frontier.
- Repeat until a live candidate enters the corridor or a route is proved impossible without vacuity.
- No arbitrary time cap: each wave ends on a concrete ledger artifact.

## 5. Immediate first wave (to run after this plan)

1. Family 379 Escape B/C teardown (three papers, exact statements; prior audit ensures no repeated wire path).
2. Copositive feasibility: list all known scalar monotones (theta, Schrijver, Lovasz theta variants, tensorization) and where the 49-var G2 gap sits; test hyperbolicity cone/S-lemma alternatives.
3. Γ3 restricted Gram: can any proper sign-character block reach m_2? Build 181-orbit |O|=1 block first.
4. Free-probability/free-entropy/cavity: a rigorous question about the independence polynomial of C7^n as n→∞.
5. Geometry/number theory: cyclotomic eigenvalue structure, vertex-transitive spectra, C7 polynomial identities.

Each first-wave seat returns: 3 mechanism cards, 1 theorem candidate, 1 kill test, 1 small reproducible calculation path.

## 6. Why this plan fits the user's request
- It is global: all disciplines explicitly roster, not one lens.
- It is mechanical: shared ontology + cross-pollination + adversarial red teams.
- It is honest: everything keeps the exact corridor, calibration, prior-art lookup.
- It is actionable: each wave has ledger entries and reproducible computations.
