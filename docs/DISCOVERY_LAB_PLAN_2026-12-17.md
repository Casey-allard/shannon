# C7 DISCOVERY LAB — PLAN (2026-12-17)

**Purpose.** After the 2026-12-17 reassessment the corridor is unchanged (3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954) and no currently named route has a credible short path to a proof. The lab exists to **find a genuinely new idea/object/mechanism** that can decide Θ(C₇).

## A. What the lab is for — and what it is not

- **Not** another relaxation sweep, another finite-n computation, or another summary. Those have saturated.
- **Success** = a new mechanism that survives adversarial review and has a concrete path (a new spectral point with f(C₇)<θ, an all-n inequality, a contradiction from Θ=θ, or a construction); or a decisive no-go that permanently removes a live major direction.
- A lab that only sharpens the map is still useful, but it must not be presented as a solution.

## B. Design principles

1. **Anti-anchoring first.** Fresh eyes generate before reading the ledger; then compare to the record. Do not let the huge no-go map kill ideas before they exist.
2. **Mechanism or nothing.** Every proposal must state a closure shape: S (all-n sequence bound), W (new spectral witness), D (θ-rank dichotomy), R (contradiction from Θ=θ), or A (construction). A finite-n invariant is not a mechanism.
3. **Heterogeneous fields.** Number theory, algebraic geometry, representation theory, topology, combinatorics, probability/stat-mech, information theory, theoretical CS, analysis, dynamical systems, math history, physics. Not just optimization.
4. **Adversarial survival.** Every idea faces a red team and a pre-registered falsifier before resources go in.
5. **Fast empirical loop.** Prefer a cheap decisive test over a beautiful paragraph.
6. **Audit everything.** The record has had many errors. Re-verify numbers, citations, quantifiers; keep corrections.

## C. The five sprints

- **Sprint 0 — Fresh-eyes forge (anti-anchoring).** A small group works only from the problem statement, not the ledgers; writes 10–20 raw ideas, naive questions, "what would make it easy?". Then reads the reassessment; classifies as new / old / useful restatement.
- **Sprint 1 — Wall autopsy.** Systematically list what has been closed and *which shared assumption* each closure relies on. Produce an "assumption → possible escape" map. Look for assumptions never tested (symmetry, convexity, product structure, fixed level, abelian, two-point, etc.).
- **Sprint 2 — Cross-field translation (3 schools + wild).** Three schools (arithmetic; geometry/topology/representation; probability/stat-mech/information) plus a wildcard historian. Each must answer: "what would a proof from my field look like?" and "what is the isomorphic pattern elsewhere?" Deliver 30–60 mechanism cards.
- **Sprint 3 — Idea tournament / adversarial review.** Red teams attack each card: exact quantifiers, nearest prior, hidden assumption, whether the first test is real, calibration, kill criterion. Fast computations allowed. Select top 3–5 survivors.
- **Sprint 4 — Deep dive and decisive tests.** Top 3–5 get proof architects and experimenters; write the missing lemma; attempt the proof; run the first decisive test; kill honestly.
- **Sprint 5 — Synthesis and iteration.** Report; update state anchors/ledgers; decide whether to loop on the strongest residue. Do not force the lab to conclude.

## D. Roles

- **Director** (lead agent): agenda, integrate, write final output.
- **Cartographer**: owns the no-go/assumption map and the synthesis matrix.
- **Fresh eyes** (2): first-principles, no prior reading in Sprint 0.
- **Field scouts** (5–8): one per field; produce mechanism cards.
- **Conjecturer**: states bold falsifiable guesses and bets.
- **Proof architect**: turns cards into exact proof obligations; hunts hidden assumptions.
- **Experimenter**: runs the cheap decisive tests; checks calibration.
- **Red team** (2): tries to destroy every candidate and every claimed number.
- **Historian / archivist**: prior art, forgotten results, exact citations.
- **Scribe**: maintains the lab ledger and the GitHub record.

## E. Systematic idea sources

1. **Anomaly-first:** list every numerical surprise in the record; ask what mechanism could explain it.
2. **Failure inversion:** for each major kill, name its load-bearing assumption; ask what happens if it is false.
3. **"What object would make this easy?":** design the missing object first, then look for it.
4. **Reverse-engineer the theorem:** write the theorem statements that would imply Θ<θ (or Θ=θ), then find their weakest missing condition.
5. **Cross-field analogy:** identify isomorphic structures in other fields; import their proof techniques.
6. **Old mathematics:** pull classical/forgotten machinery from before the recent arXiv.
7. **Computational pattern mining:** search small-n data for a new invariant that separates exact optima from relaxations; require an all-n story.
8. **Alien simplification:** imagine a civilization that solved it first; what did they notice?
9. **Subtle contradiction:** assume Θ=θ and derive consequences; look for an inconsistency.

## F. Idea card template

- ID / one-sentence claim.
- Field / analogy source.
- Exact claim and quantifiers.
- Old no-go it escapes; hidden assumption broken.
- Closure shape (S/W/D/R/A); path to Θ(C₇).
- Nearest prior (archive_search + web).
- First decisive test (budget, calibration, expected outcome).
- Kill criterion (pre-registered).
- Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## G. Scoring

- **Novelty** vs the whole ledger (not just this conversation).
- **Mechanism**: does it have an all-n quantifier? Or is it another finite fact?
- **Specificity**: exact statement, exact test.
- **Testability**: cheap decisive computation / counterexample.
- **Calibration**: C5, G27, complement window (W32.3), random-MIS null; any candidate must not over-kill C5.
- **Risk**: what is the most likely way it is wrong?

## H. Deliverables

Under research/c7_discovery_lab/ (or the lab directory chosen by the director):
- IDEAS.md (all raw ideas, tagged), WALL_AUTOPSY.md, MECHANISM_CARDS.md, TEST_LOG.md, KILL_LOG.md, FINAL_REPORT.md, and a one-page BEST_BET.md.
- Update memory/WORKING_STATE.md and the ledgers; commit and push everything.

## I. Seeded targets after the reassessment (not exclusive)

- **LC/IT-GAP all-n inequality** (without P1; C₁, Φ_n, Θ_n, CS form). No counterexample; no proof. The leading bet, weakened.
- **New spectral point** (Face I) — a genuinely new multiplicative graph parameter/point below θ.
- **MH-1 exchangeable local-limit consistency** — recover the E5 Λ definition; finite-k consistency as a possible contradiction to Θ=θ.
- **θ-rank / τ(3)** — representation-reduced idea; 15,444² block is the obstacle.
- **Branch A / marginal realizability** — any construction or obstruction with a new engine.
- **Anything from outside** — the lab is allowed to replace this list.

## J. Falsification and stopping

- No arbitrary time or compute caps.
- A predetermined "phase decision" is allowed: after Sprint 3, invest only in cards with a valid closure shape and a real test.
- Negative results are first-class; record exactly what they teach.
- Never present a finite-n datum as an asymptotic proof; never quote an uncertified bound without its bracket; use dual solvers and independent verification.
