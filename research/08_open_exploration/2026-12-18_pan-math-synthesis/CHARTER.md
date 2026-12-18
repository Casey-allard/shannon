# CHARTER — Pan-Mathematics Synthesis Swarm for Θ(C₇)

**Status:** active session, first wave launched 2026-12-18.
**Mission.** Run a genuinely open-ended, field-wide synthesis session that imports the
sharpest objects of many branches of mathematics into the Θ(C₇) problem, forces them to
collide, tries to kill every proposal, and returns a small honest portfolio of new
mathematical objects / missing lemmas / falsifiers.

**Truth anchor.** `3.258840066218353 <= 3.2588407547461085 < Θ(C7) <= vartheta(C7) =
3.3176672073940954`.  Both branches are open.  No finite-level quantity is quoted as a
Θ-bound.  The output is a map of *candidate objects*, not a claim of solution.

## 0. Why a field-wide swarm

The obstruction map of 2026-12-17 is dense within the familiar conic/SDP/entropy/rank
worlds.  The remaining frontier is not "one more computation"; it needs a new object or
a new all-n inequality (00_REEXAMINATION.md §2–§3).  Broad re-import from outside the
loop is the only systematic generator of unknown unknowns we have not exhausted.

## 1. The architecture as a message-passing network

The agents are arranged as a layered network.  **Nodes** are mathematical field seats
(and later fusion/red-team/integration seats).  **Edges** carry structured messages.
**Weights** are evidential scores (novelty, formal precision, calibration, falsifiability,
feasibility).  **Activations** are mechanism cards that survive the gates.

| layer | node type | count in first wave | input → output | analogy |
|---|---|---:|---|---|
| L−1 | repository atlas + local archive | 80 campaigns / 92,406 chunks | registry + FTS index → `REPO_ATLAS.md`; read-only query tool | long-term memory |
| L0 | research gatherers | 24 | repository + field literature → FieldPassport | afferent sensors |
| L1 | field experts | 24 | own FieldPassport + mission → 2 MechanismCards + inverse question + interfaces | feature extractors |
| L2 | cross-pollination (synapse) agents | 12 | two field passports/cards → FusionCards | mixing / convolution |
| L3 | adversarial red team | 8 | fusion cards + selected field cards + record → verdicts | inhibitory / error correction |
| L4 | integration agents | 4 | all cards + verdicts → ranked portfolio, missing lemma, probes | readout |
| L5 | feedback revision (if run) | — | red-team verdicts → field experts | back-propagation of kills |

**Repository memory (layer −1).** The session is fed by the project's own long-term
memory, not only by recent summaries: `REPO_ATLAS.md` is generated from the 80-campaign
registry, and every gatherer must query the 92,406-chunk local FTS archive
(`tools/archive_local.py`, which reads `memory/ARCHIVE_INDEX.sqlite` read-only and
translates pre-migration paths).  Every passport records the queries it ran and the exact
paths it read.  There is no "outside inspiration" without first saying exactly what the
existing project already did and why the import is not a rerun.

Messages are never free prose only: each has a fixed schema (`MESSAGE_SCHEMA.md`) and
an explicit **closest dead ancestor**, **hidden assumption broken**, **falsifier** and
**calibration**.  A card may be deep, but it must be *checkable*.

The graph is deliberately not fully connected: L2 pairs fields with different types of
structure (algebraic ↔ analytic, discrete ↔ continuous, constructive ↔ obstruction,
finite ↔ asymptotic); L4 sees the whole ledger and is expected to find the common missing
lemma.  The final readout is a portfolio of at most ~6 surviving objects plus a revision
queue.

## 2. Roles (full prompt templates in `BRIEFS.md`)

### L0 Research gatherer — *archaeology, not advocacy*
- Reads the current short state docs and the relevant archive through `archive_search`.
- Produces a FieldPassport: what the field owns, prior uses in this repo (with
  path:line and outcome), importable tools, blind spots, external standard references,
  query log.
- Must not pitch a solution; must flag uncertainty.  **No fabricated citations.**

### L1 Field expert — *a formal object, not an analogy*
- Reads its FieldPassport (and may query the record).
- Produces exactly **two mechanism cards**.  A card must include: exact formal object,
  theorem schema with quantifiers, why it is not already in the record, which hidden
  assumption it breaks, the closest dead ancestor, the minimal falsifier, a calibration
  note (C5/G27/W32.3/ghost-null as applicable), and a first cheap probe.
- Also answers the **inverse question**: "What would Θ(C7)=theta imply about this field,
  and which standard theorem would have to fail?"
- Lists **cross-interfaces**: which other fields could complete the object.
- Status is always one of: definition, conjecture, test, obstruction (see schema).

### L2 Cross-pollination (synapse) — *what neither field can do alone*
- Receives two field seats (their passports and top cards).
- Produces up to two FusionCards.  Each must name the bridge (a shared formal operation:
  transport, dualise, tensor, quotient, valuation, functor, inequality), define the
  hybrid object, and state exactly why field A alone and field B alone cannot supply it.
- Forced analogy is allowed only if there is a dictionary table and a falsifiable
  consequence.  A fusion card is not a metaphor.

### L3 Adversarial red team — *default to kill*
- Receives a bundle of cards.  For each card: find the closest dead ancestor in the
  record, try to refute it with a standard theorem or a small calibration example,
  check the calibration quartet, check that the proposed object has an all-n arrow.
- Verdicts: KILLED (with reason), WEAKENED (scope survives but must be fixed),
  SURVIVES (no known obstruction; needs the named probe), NEEDS_COMPUTATION.
- Also reports **new no-go observations** (local, not global).

### L4 Integration — *readout, no new claims*
- Clusters cards by mechanism, removes duplicates, ranks by evidential state.
- Produces: a ranked portfolio (≤6), the single **common missing lemma** if one exists,
  the list of **decisive next probes**, and a **revision queue** for field experts.
- Records dissents; does not smooth contradictions.

## 3. Gates (every card passes through)

| gate | criterion | failure action |
|---|---|---|
| S0 source-grounded | at least one exact path/line in the record or a precise external theorem; query log present | return to gatherer |
| G-novelty | not a known dead family; names the hidden assumption it breaks | red-team KILLED |
| G-calibration | C5 not over-killed; G27 positive control; W32.3 window for a multiplicative spectral point; ghost/null where applicable | red-team KILLED |
| G-alln | a clear implication to an all-n statement or a construction; not a finite-level number | WEAKENED / NEEDS_COMPUTATION |
| G-falsifier | at least one cheap, decisive kill test or a counterexample test | return to expert |
| G-integration | survives clustering and the final portfolio screen | parked |

The calibration quartet is the standing one: C5 (√5), W32.3 complement window
`(2.109916264, √5]`, G27 `≤7<9=theta(G27)`, exact-zero-conflict vs ghost/null.
Nothing here replaces an actual proof.

## 4. "Neural network" protocol and scoring

- Forward pass: L0 → L1 → L2 → L3 → L4.  The full message ledger is saved in `wave1/`.
- Optional backward pass (next round): send each red-team verdict back to the relevant
  field expert; experts revise or withdraw; re-submit to a second adversarial screen.
- **Scores** (0–3 each, qualitative only):
  - **N** novelty vs record; **F** formal precision; **A** all-n reach (does it have a
    path to a theorem, not just a number?); **C** calibration viability; **K**
    falsifiability; **P** practical first-probe cost.
  - A card survives only if `A>0`, `C>0`, `K>0`.  Scores drive the integration ranking,
    not truth.
- **Weights** are updated only by evidence (a kill, a proof, a reproduced computation),
  never by rhetoric.

## 5. Non-negotiables (inherited from AGENTS.md / the research runbook)

1. Proved means proved (Lean or independently reviewed written proof); computer-assisted
   means exact arithmetic; numerical means solver; everything else is conjecture.
2. No finite-level relaxation is quoted as a Θ-bound.  No arbitrary time/compute caps;
   logical falsifiers only.
3. Read-only directories (`ShannonC7/`, `papers/`, `RESULTS.md`, read-only campaigns)
   are never modified.  Campaign folders are never renamed.
4. Prior-art search before any mechanism; these first-wave agents do synthesis, not
   heavy solver work.
5. Keep `memory/WORKING_STATE.md` short; campaign diaries belong in campaign READMEs.
6. Every claim in the campaign README carries one of the allowed statuses and an
   independent check where relevant.

## 6. What counts as success for the first wave

- at least one **new formal object** that is not a known θ-tight relaxation and has a
  precise theorem schema and falsifier;
- at least one **hard adversarial kill** of an apparently attractive field import;
- a clear statement of what remained open and which field pairs deserve a second pass;
- a complete, reproducible record (message ledger, prompts, verdicts, synthesis).
- No corridor movement is claimed unless a real theorem is proved.
