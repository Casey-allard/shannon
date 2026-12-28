# Move 97 · Localized mixed pairs and occupied sets

Started 2026-12-27 local time. Closed in the stated scope. Codex leads. [Board](../../../docs/RESEARCH_BOARD.md) · [Workflow](../../../docs/SHANNON_WORKFLOW.md) · [Move 96 theorem](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#localizing-all-two-step-differences).

## Closing decision

[Exact avoidance](AVOIDANCE.md) rules out cheap extraction (B53). [Feedback trees](EXPANSION.md) defeat the full-line margin on near-rate codes, [even under subexponential thinning](SUBCODES.md) (B54). [Coupled replacements](REPLACEMENT.md) still allow high occupancy on near-rate codes (B55). The exact optimizer case remains open. Reopen this line only with a mechanism distinguishing the exhibited trees. The [next campaign](../2026-12-27_move98-quotient-fibers/README.md) takes the independent S4 route.

## Results and evidence

- **2026-12-28 UTC, M97.1.** [G01](G01.md) asks whether a 367-word product obstructs extraction. The [matching certificate](checks/verify_avoidance.py) gives at least 155 disjoint edges per singleton graph. The direct product proof covers adaptive coordinate choice. The G01 CLI run was withdrawn after G02 settled the stronger question. No G01 response is used as evidence.
- **M97.2, written proof independently reviewed.** The [sharp theorem](AVOIDANCE.md) counts actual observers on complementary fibers, unavailable in B51. [G02](G02.md) via Gemini Neon High checked the argument from the definitions. Codex verified the quantifiers separately. For any maximum code, $3^k/A_k$ bounds the retained fraction even if the block is chosen after seeing the code. A zero-cost example for one prescribed block in a nonmaximum code answers a different question. The narrower exclusion replaces the proposed extraction target. It leaves unrestricted capacity open.
- **M97.3, refuted for capacity-approaching codes.** [Sequential expansion](EXPANSION.md) charges actual overlap as each coordinate is expanded. B01's fixed nonnegative volume weights cannot detect full lines in a changing union of cells. Stage 26 already excludes adding initial entropy gains. The new inequalities concern the intermediate sets. The finite values in [the exact calculation](checks/lines.py) are controls only.

- **M97.4, written proofs independently reviewed.** [G03](G03.md) via Gemini Neon High audited the all-orders feedback construction. The proof specifies the block witness, rotation order, empty prefix, diagonal term and qualifying sequence of lengths. A separate Codex reviewer checked the extension to simultaneously retained subcodes. The good tree may depend on both the mark set and retained subcode after the family has been fixed. The capacity corridor is unchanged.

- **M97.5, written proof with an exact finite certificate.** Gemini Neon High via agy [G04](G04.md) independently derived box matching and identified the obstruction to arbitrary cross-block square matching. Codex used the nine-word product counterexample and constructed the 33-word routing certificate. [G05](G05.md) checked the two inductions under that finite hypothesis and questioned the transfer of the full-line score to a different header. [The proof](REPLACEMENT.md) supplies the missing argument directly. Volume of the union after bulk coverage bounds remaining growth. No monotonicity of the score or uniformity over codewords is assumed. All 147 edge contexts were checked. Neither review establishes a statement about exact optimizers.

## Reproduction

From here run `python3 -B -W error checks/verify_avoidance.py`, `python3 -B -W error checks/lines.py`, `python3 -B -W error checks/feedback.py` and `python3 -B -W error checks/verify_edges.py` with the project environment. The proofs, control scope and source paths are in the linked notes. No Lean or capacity claim has been changed.
