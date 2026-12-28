# Move 97 · Localized mixed pairs and occupied sets

Started 2026-12-27 local time. Active. Codex leads. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Move 96 theorem](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#localizing-all-two-step-differences).

## Current decision

**Owner.** Codex. No Wick job. G02 complete. G01 was dispatched through agy (local PID 73927, execution session 66054). Verify status before reuse. Its original extraction question has been resolved independently. No redispatch. G03 prepared, unsent.

**Result.** [Exact avoidance](AVOIDANCE.md) rules out cheap deletion on every maximum code, for every linear block. B53 closes that target. Keep the code intact.

**Next question.** Can a valid seven-cycle code force the mean fraction of occupied points on full lines to be at least 0.65292997… under *every* coordinate order? Use the exact threshold in [EXPANSION.md](EXPANSION.md). Codex should derive a relation between successive partial expansions. Use [G03](G03.md) for a competing construction with dependent blocks and an all-orders argument. The test is on the minimum over orders. A single bad order cannot refute it.

**Decisions.** A finite counterexample extends by products. Close the all-code claim and identify the feature an optimizer would have to exclude, or use the independent S4 quotient route if no such distinction survives. A dimension-uniform margin on maximizers would imply strictness and needs independent proof review. If only a partial inequality is obtained, record precisely which distributions of line sizes remain feasible. Never infer a margin from a finite list.

## Results and evidence

- **2026-12-28 UTC, M97.1.** [G01](G01.md) asks whether a 367-word product obstructs extraction. The [matching certificate](checks/verify_avoidance.py) gives at least 155 disjoint edges per singleton graph. Changing the permutation or grouping of independent factors cannot rescue rate-free extraction.
- **M97.2, written proof independently reviewed.** The [sharp theorem](AVOIDANCE.md) counts actual observers on complementary fibers, unavailable in B51. [G02](G02.md) via Gemini Neon High checked the argument from the definitions. Codex verified the quantifiers separately. For any maximum code, $3^k/A_k$ bounds the retained fraction even if the block is chosen after seeing the code. A zero-cost example for one prescribed block in a nonmaximum code answers a different question. The narrower exclusion replaces the proposed extraction target. It leaves unrestricted capacity open.
- **M97.3, open.** [Sequential expansion](EXPANSION.md) charges actual overlap as each coordinate is expanded. B01's fixed nonnegative volume weights cannot detect full lines in a changing union of cells. Stage 26 already excludes adding initial entropy gains. The new inequalities concern the intermediate sets. The finite values in [the exact calculation](checks/lines.py) are controls only.

## Reproduction

From here run `python3 -B -W error checks/verify_avoidance.py` and `python3 -B -W error checks/lines.py` with the project environment. The proofs, control scope and source paths are in the linked notes. No Lean or capacity claim has been changed.
