# Move 100 · First principles blackboard

## Current decision

**Owner.** Codex integrates. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. Gemini [G34](../2026-12-27_move99-configuration-entropy/G34.md) returned. [G35](G35.md) returned and [reviewed](phase3_audit/REVIEW.md). No active Gemini or Wick assignment.

**Capacity status.** At entry the project used 3.2588407547461085 as its lower checkpoint. [Exact replay of Jason Champagne's partial code](phase1_moves/EXTERNAL.md) establishes **3.2588576710968** as a strict lower bound. Credit belongs to Champagne. Higher [public candidates](https://teorth.github.io/optimizationproblems/constants/9a.html) remain outside this audit. The repository's Lean bound remains 3.258840066218353. The Lovász upper bound $T\approx3.3176672073940954$ is unchanged. Equality and strictness remain open.

**Live mechanism.** [Two-sided prefix certificates](phase1_moves/FACTOR.md). For actual prefix graphs before and after a letter, exhibit a new primal vector $s$ and old complementary vector $t$ with $\sum_i p_{ui}/s_{ui}\le M t_u$ for each parent. Charge $\log(T/M)$. In every order the optimal total $D$ satisfies $D\le\Delta\le 2\sqrt{TnD}$ for $\Delta=n\log T-H(X)$. The proof works at arbitrary width. No universal positive lower bound on $D/n$ is known. Keep the [quotient route](../2026-12-27_move98-quotient-fibers/SUPPORT.md) independent.

**Next question.** Can a code-dependent choice of large blocks or of side information costing $o(n)$ force a positive density of [split steps](phase1_moves/SPLIT.md) or their weighted generalizations? At a split, separated parents and confusable children must both admit the independent-set mixtures in SPLIT. Aim to exploit which adjacent letters were already separated. Track the change of $F(U,H)-F(U)-F(H)$ across cuts explicitly. The seven-word extension shows that dropping it can erase the entire gain. B92 defeats unconditional disjoint projections on every prescribed sublinear scale. A command to Gemini should test a specific gluing inequality against correlated extensions and the pentagon. Do not repeat a signed row test using only first separations.

## Evidence

- [History check](phase0_blackboard/00_HISTORY_CHECK_STAGE100.md) and [session design](phase0_blackboard/01_STAGE100_QUORUM_BLUEPRINT.md). [Prior journal](../2026-12-27_move99-configuration-entropy/README.md#evidence).
- **M100.1.** [External replay and original alphabet ceiling](phase1_moves/EXTERNAL.md). The [integer cover](data/cover372.txt) includes all 1,017 input blocks and covers 6,163 in total. Any partial family over that fixed alphabet has rate at most $372^{1/5}$. [G34 review](phase3_audit/REVIEW.md) rules out a universal isolated addition on this input.
- **M100.2.** Mathematics. [Fourier certificate](phase1_moves/BAND.md). Equality requires more than 43.1% outside the specific 1,017 blocks, even with the stated moving translations. The estimate concerns sequences approaching $T$.
- **M100.3.** Statistical physics. [Feedback trace](phase1_moves/TRACE.md). Closing a cycle has a normalization cost. Dropping it would exclude the pentagon. Random translations defeat extending the specific switch rule to a subexponential partition.
- **M100.4, B91.** Computer science. [Hidden information and nonperiodic switching](phase1_moves/SWITCH.md). Bounded continuation width at a positive density of cuts in even one ordering excludes equality. [Entropy extension](phase1_moves/OCCUPIED.md) covers partial words at positive occupied cut density. Written arguments independently reviewed.
- **M100.5.** [Synthesis](phase1_moves/PREDICTION.md) gives a width-independent upper estimate for predictability. The reverse estimate needed for strictness has not been established. [Audit and scope](phase3_audit/REVIEW.md).
- **M100.6.** [Two orders on one code](phase1_moves/ORDERS.md). The reviewer found a hidden deterministic jump on 49 words. Extending it to a shared letter hides linearly many jumps. Moving one letter exposes the whole loss. A masked variation defeats every preselected subexponential menu but still admits a successful order chosen from the code. [Finite checks](checks/prediction.py).
- **M100.7.** [Two-sided transport](phase1_moves/TRANSPORT.md) requires at least $(0.88929-o(1))n$ signed imbalance between different old prefixes at theta rate, after summing absolute values. [Both masked orientations](phase1_moves/MASKED.md) now expose the leading loss in every order with sublinear dual slack.
- **M100.8.** [Local certificate and converse](phase1_moves/FACTOR.md). The largest singular value gives a width-independent inverse estimate. [Review including G35](phase3_audit/REVIEW.md). Gemini's rank-three measurement recovers the endpoint of the Move 99 kernel family. Its sector identity does not give a gap.
- **M100.9, B92.** [Seven-word separation and scope](phase1_moves/SPLIT.md). All 126 nontrivial cycle splits pass the earlier signed row test at one step yet cost at least $\log(T/3)$. Correlated extensions can undo the gain. All prescribed sublinear block sizes can be hidden from disjoint projected tests. [Exact finite checks](checks/transport.py).

## Reproduction

[Run the checks](checks/README.md). Keep the downloaded input outside the repository.
