# Checks and audit tools for this campaign

The first wave is a synthesis session, not a new numerical theorem. Its checks are
structural and reproducible:

- `tools/build_ledger.py` — rebuilds `wave1/LEDGER.md` and `wave1/ledger.json` from the
  raw agent messages: counts 24 passports, 24 expert files (48 cards), 12 fusions
  (20 cards), 36 red-team files (68 target entries), verdicts 30 KILLED / 37 WEAKENED /
  1 SURVIVES.
- `tools/archive_local.py` — read-only query of `memory/ARCHIVE_INDEX.sqlite` (the
  repo's own archive), used by every gatherer for the repository-first rule.
- `wave1/README.md` — run record, caveats (four workflow null returns), file map.
- `wave1/ID_NORMALIZATION.md` — alias map for the X05 / X09 dual-use ids.
- `wave1/integration/SYNTHESIS.md` — integration readout, including its dissent list
  and the next-round revision queue.

No agent numerical claim from wave 1 has been independently replayed by the lead; they
are recorded as `numerical (agent-reported)` in the campaign README, not as theorems.
