# MESSAGE_SCHEMA — structured messages in the synthesis network

All agents return **one JSON object** (no Markdown fences) matching the schema named in
their brief.  IDs are stable: field `F04`, gatherer `F04-G`, expert cards `F04-C1`,
`F04-C2`, fusion cards `X01`..`X12`, verdicts `RT-F04-C1` (or `RT-X01`), integration
`INT-1`.  Paths are repository-relative.  Line ranges are optional but preferred.
Every statement carries a **type** (not a claim of truth): `definition`, `conjecture`,
`test`, `obstruction`, `observation`.  Claims are never silently upgraded.

## 1. FieldPassport — L0 gatherer

```json
{
  "field_id": "F04",
  "field": "spectral graph theory / matrix analysis",
  "owns": "<=80-word summary of the field's deepest structures and theorems",
  "prior_uses": [
    {"path": "relative/path.md#Lx-Ly", "what": "what was tried", "outcome": "killed | open | parked | numerical"}
  ],
  "importable_tools": ["<=4 tools with exact theorem/definition names and why relevant"],
  "blind_spots": ["<=3 things the record or field literature leaves untouched/misapplied"],
  "outside_refs": ["<=3 standard references (authors/year/name); mark uncertain ones"],
  "queries": ["the archive_search queries actually run"],
  "verdict": "<=60-word bottom line for the expert"
}
```

**Rules:** at most 4 `prior_uses`; every path must be one you read or a search hit; if the
archive has no useful hit, say so in `verdict` rather than inventing one.  The local
read-only search is `python3 -B tools/archive_local.py "<terms>" --limit 8` (run from the
campaign directory).  Do not dump large files; read only the matched ranges.

## 2. MechanismCard — L1 field expert (two per field)

```json
{
  "field_id": "F04",
  "expert_summary": "<=80-word synthesis after reading the passport",
  "cards": [
    {
      "id": "F04-C1",
      "title": "short name",
      "formal_object": "definition-level precise object; if it is a number say so",
      "statement_schema": "the theorem schema with quantifiers; what would be proved",
      "why_not_already": "closest dead ancestor in the record + the hidden assumption broken",
      "breaks": "which hidden assumption (convexity, fixed level, abelian, product, ...)",
      "falsifier": "the cheapest decisive kill/counterexample test",
      "calibration": "C5 / G27 / W32.3 / ghost-null consequences; don't over-claim",
      "first_probe": "a concrete small computation or proof step, ideally exact/rational",
      "type": "definition | conjecture | test | obstruction"
    }
  ],
  "inverse_question": "What would Theta(C7)=theta imply about this field; which standard theorem would have to fail?",
  "interfaces": ["which other fields could supply the missing piece and why"]
}
```

**Rules:** exactly two cards; each card must contain the hidden-assumption break and a
concrete falsifier; no card may rely on a finite-level number as a Θ-bound.  A card that is
only an analogy is invalid; a card may be a precise open definition.

## 3. FusionCard — L2 cross-pollination

```json
{
  "pair": ["F09", "F18"],
  "pair_assessment": "<=60 words: is there a real bridge or only vocabulary?",
  "cards": [
    {
      "id": "X01",
      "parents": ["F09", "F18"],
      "title": "short name",
      "bridge_operation": "transport | dualise | tensor | quotient | valuation | functor | inequality | other",
      "new_object": "definition-level object produced by combining the two fields",
      "claim_or_schema": "the theorem schema / implication to Theta(C7)",
      "why_neither_alone": "exactly what neither parent field can supply",
      "falsifier": "cheapest kill test",
      "first_probe": "concrete small computation or proof step",
      "type": "definition | conjecture | test | obstruction"
    }
  ]
}
```

**Rules:** up to two fusion cards.  A fusion must name an actual formal operation, not a
metaphor.  If the pair has no real bridge, return an empty `cards` list and say so.

## 4. RedTeamVerdict — L3 adversarial

```json
{
  "targets": [
    {
      "target_id": "F04-C1",
      "verdict": "KILLED | WEAKENED | SURVIVES | NEEDS_COMPUTATION",
      "closest_dead_ancestor": "path/line or known closed family",
      "kill_or_fix_reason": "concrete mathematical reason (theorem, counterexample, or calibration)",
      "surviving_scope": "what part, if any, survives; state the exact revised claim",
      "required_fix": "the minimal repair or the next decisive check",
      "new_no_go": "optional local no-go observation; never a global claim without proof"
    }
  ],
  "summary": "<=60-word bottom line"
}
```

**Rules:** default to kill; an analogy is not a survival.  Check: closest dead
ancestor, the calibration quartet, all-n implication, and whether the object is already in
the record.  For a SURVIVES verdict name the exact missing probe.

## 5. IntegrationReadout — L4

```json
{
  "ranked_portfolio": [
    {"id": "F04-C1", "title": "", "score": "N/F/A/C/K/P short vector", "why": "", "next_probe": "", "kill_condition": ""}
  ],
  "common_missing_lemma": "the single lemma / object that would unlock the portfolio, or 'none yet'",
  "decisive_probes": ["ordered cheap tests"],
  "revision_queue": ["cards to send back to field experts after red-team"],
  "dissents": ["unresolved disagreements"],
  "one_screen": "the bottom line for the project"
}
```

**Rules:** no new claims; only cluster, rank, and specify.  At most 6 portfolio entries.

## Status vocabulary for the campaign README's claim table

`proved (Lean)`, `proved (written proof, independently reviewed)`,
`computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`.
Anything else is a `definition` or `test`, not a proof.  Nothing in this session may be
called a proof except a Lean theorem or an independently reviewed written proof.
