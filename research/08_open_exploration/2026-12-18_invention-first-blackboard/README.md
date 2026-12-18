# Invention-first blackboard — the session design we should have run

| Field | Value |
| :--- | :--- |
| Status | **active — Session 1 complete (Rounds 0–4); no agents currently running** |
| Started | 2026-12-18 |
| Question | How should a small persistent blackboard session generate and develop new mathematics for Θ(C₇), rather than audit fields and rule them out? |
| Supersedes | the 24-field pan-math synthesis wave (`2026-12-18_pan-math-synthesis`, closed as an audit-only negative screen). |
| Assumption it breaks | That a mathematical session is a literature filter.  The previous wave was 99 one-shot agents with prior art and “closest dead ancestor” as mandatory fields, and a red team told to default to kill.  It produced a negative screen, not a new object.  This design reverses the order: generate → develop → only then test and compare to the record. |

## 0. The failure this design fixes

The previous wave answered “what has already been tried in each field?”.  Even its best
“survivor” was a WEAKENED flag cone and its top “decider” was a reversed inequality that
had to be withdrawn.  An audit-first design reliably produces a negative screen.  You
asked for invention: new definitions, new objects, small new theorems, new conjectures to
develop.  This plan is built around that output and removes the gates that killed it.

## 1. The three laws

1. **Generate before judging.**  The first phase has no prior-art search, no
   “closest dead ancestor”, no falsifier/calibration fields.  The only question is:
   *what new object/definition/picture could be true here?*
2. **Develop before filtering.**  A lead gets real time and real work — derivations,
   small exact computations, attempts at proofs, a theorem schema, attempts to
   strengthen it.  A one-shot card is not a mathematical attempt.
3. **Reviews must be constructive.**  A red-team seat may close a lead only with an
   explicit counterexample, proof obstruction, or exact reduction to a known closed
   theorem.  “This resembles something once tried” is not a kill.  For each objection it
   must also attempt a repair.  Prior-art lookup is a librarian function, not a veto
   before creation.

## 2. The room — small, persistent, multi-turn

**Six to eight seats per session, not 99 one-shot cards.**  The same seats stay alive
across rounds and read/write one blackboard file.

| seat | count | job |
| :--- | ---: | :--- |
| **Chair** | 1 | owns the blackboard and the question list; records all candidates without pruning; calls the next round; prevents audit creep |
| **Inventors** | 2–3 | fresh eyes; see only the clean-room problem statement, not the no-go map; produce many definitions, pictures, identities, conjectures |
| **Calculator / formalizer** | 1 | takes proposed objects and computes small cases exactly, checks identities, hunts for a formal statement |
| **Librarian / historian** | on call | exact prior-art lookup **after** a lead exists; returns nearest prior theorem and the exact difference; never injects “dead field” verdicts into generation |
| **Adversarial examiner** | on call, only after development | genuine kill attempts; must give a concrete witness or proof and a repair hypothesis |
| **Field consultant** | on call, one object at a time | brought in only for a specific proposed object, not for a field survey |

No “24 field gatherers” are dispatched up front.  A field becomes relevant only because a
concrete object needs its tools.  The record is available to the chair, but not poured into
the inventors’ context before they generate.

## 3. The blackboard loop

Write one `BLACKBOARD.md` with sections **Objects**, **Claims**, **Questions**,
**Next moves**, **Closed**.  Every message is appended; nothing is silently rewritten.

### Round 0 — clean room (no archive)
Input to inventors: the definition of Θ(C7), the graph C7, the exact small values
(α(C7)=3, α(C7²)=10, α(C7³)=33), the Lovász θ value, and the C5–Lovász proof as a
**positive** example of a success.  No no-go map, no list of failed fields.  Each
inventor writes, without filtering:
- 10 restatements of the problem in different languages;
- 10 new definitions/objects/invariants (any object with a precise definition);
- 5 conjectures/identities (even unlikely ones);
- 3 “if I had a genie” requests;
- 3 pictures or analogies with a possible formal translation.

**No “why not already”, no falsifier, no calibration column in Round 0.**

### Round 1 — collisions and incubation
Pair inventors and/or the calculator.  For each promising blackboard object, ask two
questions: *what can we derive from this definition?* and *what would it be good for?*
Not yet “is it new?”.  Output: a short dossier per object — definition, examples/small
cases, consequences if true, variants, and one proposed next calculation.

### Round 2 — development (multiple turns)
Choose at most three leads by **fertility** (can we make non-trivial statements and do
small computations?), not by whether they are already in the record.  Assign an owner, a
calculator, and a sceptic.  The team works on:
- a theorem schema with exact quantifiers;
- the two or three special cases it should imply;
- exact computations at n=2,3 (two independent implementations);
- the strongest obstruction it faces **inside its own terms**;
- a repaired or strengthened version.

This phase is iterative.  A lead is not dropped because one sub-lemma fails; the team
must say whether the failure is local or structural.

### Round 3 — adversarial and prior-art check (after development)
Only now:
- the adversarial examiner tries a concrete counterexample, proof of failure, or exact
  reduction to a known closed object;
- the librarian reports the nearest prior art **with its exact statement** and the precise
  difference from our object — not a vibe;
- if the lead is an old object, the team writes what added hypothesis would make it new,
  and the examiner must test that amendment.

### Round 4 — board decision
The chair records for each lead: new object? new small theorem? new exact data? new
conjecture? new reduction? new obstruction?  Continue, split, or retire.  Then loop to
Round 1 with the descendants.

## 4. What counts as an output (success metrics)

- A **new formal object/definition** with at least one non-trivial property.
- A **new exact computation or identity** at small n that can be checked.
- A **conditional theorem/fragment** with an explicit hypothesis, or a new reduction to a
  concrete open problem other than Θ(C7) itself.
- A **sharp conjecture** with a meaningful test.
- A **proved** obstruction that closes a class (not a literature summary).

“Checked 24 fields and listed what is closed” does **not** count.  A failed construction is
still useful if it leaves a precise object or a proved obstruction; a list of names is not.

## 5. Forbidden patterns (the anti-audit checklist)

- No mandatory `why_not_already` / `closest dead ancestor` in generation rounds.
- No 24-field gatherer fan-out before an object exists.
- No “red team default to kill”; no red team until Round 3; kills require a witness and a
  repair attempt.
- No one-shot “expert cards” as the unit of work; seats are persistent and multi-turn.
- No scoring by number of fields covered, number of kills, or length of literature review.
- No prior-art reading list in the inventors’ prompt.  The no-go map is reference only
  and is consulted when a concrete lead is on the table.
- No claim promoted as a result without independent check.

## 6. How the existing record is used (properly this time)

- The repository is a **library**, consulted by the librarian when a lead exists.  It is
  not a gate at the start and it is not the generator's prompt.
- `REPO_ATLAS.md`, `HANDOFF.md`, `PLAN.md`, and the campaign READMEs remain the canonical
  factual record and can answer specific questions (“has this exact definition been
  tried?”, “what is the exact fractional-Haemers bound?”).
- The two negative lessons already learned remain in force: no finite-level number is a
  Θ bound, and every claim has a status.  They are constraints on claims, not on
  imagination.

## 7. First clean-room inputs (for when the session starts)

Only these:
- `Θ(C7) = lim_n α(C7^{⊠n})^{1/n}`; C7 is the 7-cycle.
- `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954` (certified corridor).
- `α(C7)=3`, `α(C7²)=10`, `α(C7³)=33`; the Lovász θ(C7) value and its cubic.
- Lovász's C5 proof as a positive template (θ(C5)=√5=Θ(C5)).
- The bare problem statement: two words in `{0,...,6}^n` are confusable iff every
  coordinate is equal or adjacent mod 7; α is the largest pairwise non-confusable set.

Everything else — the no-go map, all 80 campaigns, all field verdicts — stays outside the
inventors’ first-round context.  If a lead needs a specific fact, the librarian fetches it.

## 8. Session 1 — completed 2026-12-18 (Rounds 0–4)

Session 1 ran with the chair + three persistent inventor seats, one calculator, one
librarian and one independent examiner.  It followed the rounds above (clean-room
generation → collisions → three-lead development → late adversarial/prior-art check →
board decision).

**What came out (details in `session1/round4/BOARD_DECISION.md`):**

- Three leads were selected by fertility: umbrella/Bessel defect (U),
  proximity–Fourier/separation density (P), critical-edge census/slicing (X).
- New small results: the normalized proximity polynomial and its diagonal Fourier
  transform; a sharp refutation of the literal real-rootedness proposal (A-I3) at n=2
  and by a maximum 33-code at n=3; the separation-density bound `p_i<=2/3`; the sharp
  n=2 threshold theorem; explicit `q=(16,16)` for all 980 maximum n=2 10-codes and
  `q=(73,70,81)` for a 33-code; the U(C)=1 nonuniform-umbrella premium and the
  localization obstruction (`U({(0,2)})=1/4`); 179 P-vectors / 420 q-vectors across
  the 1,016 33-code orbits.
- Prior-art check: the 5D umbrella, uniform maximality, the 980-code/33-code censuses,
  the row profile and the slicing identity are prior work; the prior `q_i>=alpha_n`
  is stronger than A-I1.  `W7=TH(C7^c)` convention clarified.
- No lead was promoted; no corridor movement.  The three leads are retired as θ-routes
  and kept as recorded small results / diagnostics.  Best remaining leaves: orbit
  variability of the 1,016 33-code orbits, and localization-resistant umbrella
  profiles.

**Files:** `session1/README.md` (map), `session1/BLACKBOARD.md` (30 objects),
`session1/round0/` (clean-room notes), `session1/round1/` (collisions, calculator),
`session1/round2/` (lead reports, RESULTS.md), `session1/round3/` (examiner.md,
librarian.md), `session1/round4/` (BOARD_DECISION.md, orbit_check.py/json).

No agents are currently running.  The campaign remains active for a possible next loop;
see `session1/round4/BOARD_DECISION.md` §4 for the three best leaves.
