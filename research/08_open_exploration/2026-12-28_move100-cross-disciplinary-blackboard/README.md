# Move 100 · First principles blackboard

## Current decision

**Owner.** Codex integrates. [GitHub main](https://github.com/Casey-allard/shannon/tree/main) is authoritative. Gemini [G34](../2026-12-27_move99-configuration-entropy/G34.md) returned. [G35](G35.md) via agy PID 57027 on synthesis. No Wick assignment.

**Capacity status.** At entry the project used 3.2588407547461085 as its lower checkpoint. [Exact replay of Jason Champagne's partial code](phase1_moves/EXTERNAL.md) establishes **3.2588576710968** as a strict lower bound. Credit belongs to Champagne. Higher [public candidates](https://teorth.github.io/optimizationproblems/constants/9a.html) remain outside this audit. The repository's Lean bound remains 3.258840066218353. The Lovász upper bound $T\approx3.3176672073940954$ is unchanged. Equality and strictness remain open.

**Live mechanism.** [Prefix prediction](phase1_moves/PREDICTION.md) uses the entropy loss of [actual transitions](phase1_moves/OCCUPIED.md) to bound correlation with the next letter. It applies to arbitrarily many states. On every order the sum of squared correlations is at most a constant times $n\log T-\log|C|$. The code may influence the order, the sampled message may not. Keep the [quotient route](../2026-12-27_move98-quotient-fibers/SUPPORT.md) independent.

**Next question.** Can the prefix pair formula force a positive mean squared correlation in some order on every putative equality sequence? Start with one letter at a time. Test the sum across cuts, since [a family in every even length from four](phase1_moves/ORDERS.md) can hide an extensive loss even from a subexponential menu of prescribed orders and in expectation under a random order. The [conditional test](phase1_moves/PREDICTION.md#conditional-test-after-the-masked-obstruction) defeats that family with at most three edge queries in expectation. Seek a policy maximizing score above query cost. Use the actual optimal prefix Gram and the fact that two confusable prefixes cannot have a common suffix. Prove a bound independent of width or find a family hiding every order with a positive rate deficit. Repeating longer optimal blocks achieves capacity with arbitrarily slowly growing width.

## Evidence

- [History check](phase0_blackboard/00_HISTORY_CHECK_STAGE100.md) and [session design](phase0_blackboard/01_STAGE100_QUORUM_BLUEPRINT.md). [Prior journal](../2026-12-27_move99-configuration-entropy/README.md#evidence).
- **M100.1.** [External replay and original alphabet ceiling](phase1_moves/EXTERNAL.md). The [integer cover](data/cover372.txt) includes all 1,017 input blocks and covers 6,163 in total. Any partial family over that fixed alphabet has rate at most $372^{1/5}$. [G34 review](phase3_audit/REVIEW.md) rules out a universal isolated addition on this input.
- **M100.2.** Mathematics. [Fourier certificate](phase1_moves/BAND.md). Equality requires more than 43.1% outside the specific 1,017 blocks, even with the stated moving translations. The estimate concerns sequences approaching $T$.
- **M100.3.** Statistical physics. [Feedback trace](phase1_moves/TRACE.md). Closing a cycle has a normalization cost. Dropping it would exclude the pentagon. Random translations defeat extending the specific switch rule to a subexponential partition.
- **M100.4, B91.** Computer science. [Hidden information and nonperiodic switching](phase1_moves/SWITCH.md). Bounded continuation width at a positive density of cuts in even one ordering excludes equality. [Entropy extension](phase1_moves/OCCUPIED.md) covers partial words at positive occupied cut density. Written arguments independently reviewed.
- **M100.5.** [Synthesis](phase1_moves/PREDICTION.md) gives a width-independent upper estimate for predictability. The reverse estimate needed for strictness has not been established. [Audit and scope](phase3_audit/REVIEW.md).
- **M100.6.** [Two orders on one code](phase1_moves/ORDERS.md). The reviewer found a hidden deterministic jump on 49 words. Extending it to a shared letter hides linearly many jumps. Moving one letter exposes the whole loss. A masked variation defeats every preselected subexponential menu but still admits a successful order chosen from the code. [Finite checks](checks/prediction.py).

## Reproduction

[Run the checks](checks/README.md). Keep the downloaded input outside the repository.
