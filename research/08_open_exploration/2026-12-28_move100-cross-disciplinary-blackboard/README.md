# Move 100 · First principles blackboard

## Current decision

**Owner.** Codex integrates. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. Gemini [G34](../2026-12-27_move99-configuration-entropy/G34.md) via agy PID 54081 and [G35](G35.md) PID 57027. Codex reviewers cover statistical physics, mathematics and theoretical computer science. No Wick job.

**Capacity status.** At entry the repo's Lean lower bound is 3.258840066218353 and the dimension-700 checkpoint is 3.2588407547461085. Lovász gives 3.3176672073940954 approximately. [External partial-code candidates](https://teorth.github.io/optimizationproblems/constants/9a.html) exceed the checkpoint. Equality and strictness are open.

**Live mechanism.** Investigate the cost of escaping a restricted alphabet of five-letter blocks when the allowed alphabet depends on other coordinates.

**Next question.** Can hidden switches between alphabets supply an exponential gain? Test whether they carry enough information in every order. See [the brief](phase0_blackboard/01_STAGE100_QUORUM_BLUEPRINT.md).

## Evidence

- [History check](phase0_blackboard/00_HISTORY_CHECK_STAGE100.md). Separate consequences of equality from conditions already achieved by smaller codes.
- [Exact cover](checks/cover.py) and [integer weights](data/cover372.txt). The covered set includes every block in Champagne's sixty-round input.

## Reproduction

[Checks](checks/README.md).
