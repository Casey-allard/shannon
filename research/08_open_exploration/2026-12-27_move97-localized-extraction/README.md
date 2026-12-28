# Move 97 · Localized mixed pairs and occupied sets

Started 2026-12-27 local time. Active. Codex leads. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Move 96 theorem](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#localizing-all-two-step-differences).

## Current decision

**Owner.** Codex. No pending Gemini or Wick jobs. Start with the [GitHub main history](https://github.com/Casey-allard/shannon/commits/main/) and the [workflow](../../../docs/SHANNON_WORKFLOW.md). Do not rerun G01–G03.

**Last result.** [Exact avoidance](AVOIDANCE.md) excludes cheap mixed-pair deletion on optimizers (B53). [Feedback trees](EXPANSION.md#a-construction-that-defeats-the-proposed-margin) defeat a low full-line fraction for arbitrary capacity-approaching codes, [even after retaining a subcode of fraction $e^{-o(n)}$](SUBCODES.md) (B54). Exact maximum size is the remaining distinction.

**Next question.** Can the [Stage 26 replacement condition](../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_ANCHORED_MOTIF.md#a-maximality-test-and-its-limitation) force a low full-line fraction on *one choice of exact maximizers*? Codex should test a replacement on a common partially expanded set, preserving identities of conflicting words across two different coordinate choices. Give Gemini the competing task of constructing a family passing that precise replacement condition despite high occupancy, after searching both indexes for the specified replacement. Stage 26 already shows that averaging separate marginal constraints admits the uniform distribution. A new test must couple the actual conflicts. Assuming all Hall inequalities would simply assume optimality.

**Decisions.** Require an explicit replacement whose size and conflict count can be compared without knowing the unknown maximum. If that gives a uniform order bound below the [threshold](EXPANSION.md), audit it independently on the pentagon controls and on C7. If the proposed constraint also holds for the high-occupancy trees, retain the witness and move to the [independent S4 quotient lift](../2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md). No more arbitrary-code occupancy sweeps or repetitions of the quotient square.

## Results and evidence

- **2026-12-28 UTC, M97.1.** [G01](G01.md) asks whether a 367-word product obstructs extraction. The [matching certificate](checks/verify_avoidance.py) gives at least 155 disjoint edges per singleton graph. The direct product proof covers adaptive coordinate choice. The G01 CLI run was withdrawn after G02 settled the stronger question. No G01 response is used as evidence.
- **M97.2, written proof independently reviewed.** The [sharp theorem](AVOIDANCE.md) counts actual observers on complementary fibers, unavailable in B51. [G02](G02.md) via Gemini Neon High checked the argument from the definitions. Codex verified the quantifiers separately. For any maximum code, $3^k/A_k$ bounds the retained fraction even if the block is chosen after seeing the code. A zero-cost example for one prescribed block in a nonmaximum code answers a different question. The narrower exclusion replaces the proposed extraction target. It leaves unrestricted capacity open.
- **M97.3, refuted for capacity-approaching codes.** [Sequential expansion](EXPANSION.md) charges actual overlap as each coordinate is expanded. B01's fixed nonnegative volume weights cannot detect full lines in a changing union of cells. Stage 26 already excludes adding initial entropy gains. The new inequalities concern the intermediate sets. The finite values in [the exact calculation](checks/lines.py) are controls only.

- **M97.4, written proofs independently reviewed.** [G03](G03.md) via Gemini Neon High audited the all-orders feedback construction. The proof specifies the block witness, rotation order, empty prefix, diagonal term and qualifying sequence of lengths. A separate Codex reviewer checked the extension to simultaneously retained subcodes. The good tree may depend on both the mark set and retained subcode after the family has been fixed. The capacity corridor is unchanged.

## Reproduction

From here run `python3 -B -W error checks/verify_avoidance.py`, `python3 -B -W error checks/lines.py` and `python3 -B -W error checks/feedback.py` with the project environment. The proofs, control scope and source paths are in the linked notes. No Lean or capacity claim has been changed.
