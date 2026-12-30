# How we test a discovery before scaling it

[Live assignment](RESEARCH_BOARD.md) · [Operating procedure](SHANNON_WORKFLOW.md#decide-what-would-change-the-mathematics)

**30 December 2026.** Four fresh AI consultants covered research
operations, mathematics, discovery systems and statistical physics.
[Gemini](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G222.md)
independently challenged the process. Codex checked the recommendations.
These are model-assisted reviews, not outside human peer review.

## What failed

[The standup](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G221.md)
found 58 commits and unchanged endpoints in twelve hours. That is a
warning, not a productivity measure. The workflow already required a
rate implication. A theorem expressing the rate in another unknown
could pass that test repeatedly, while the next assignment changed
neither the set of feasible codes nor our ability to bound it.
The default handoff also repeated an obsolete list of returned reviews.

**Decision.** Keep the same mathematical question visible until
something changes the feasible solutions, the bound, or a required
premise. The author and a fresh solver can use different mathematics.
The referee compares both on the same difficult example and on a
case where success is known. Record the first disagreement and its
resolution in the existing journal. Keep a failed proof's useful
lemma when a downstream argument actually uses it. A surprising idea
can enter through a short exploratory calculation without a new campaign.

## External evidence and its limits

| Source | What to use here | What the evidence does not establish |
|---|---|---|
| Google [AlphaEvolve](https://arxiv.org/abs/2506.13131) and [Co-Scientist](https://arxiv.org/abs/2502.18864) | Compare different candidates against an explicit evaluator. Have a critic propose a repair or a rival construction. | A preference vote cannot certify a theorem. Many open problems lack an automatic evaluator. |
| NVIDIA and collaborators [Eureka](https://arxiv.org/abs/2310.12931) | Return the separate terms where a trial earned or lost its advantage. For S1 return the linear insertion cost and signed quadratic term separately. | Robotics reward optimization is an analogy. Never optimize the number of lemmas, agent votes or citations. |
| OpenAI [Early science acceleration experiments](https://arxiv.org/abs/2511.16072) and [Ryu case study](https://openai.com/index/gpt-5-mathematical-discovery/) | Salvage an independently checkable idea from a mistaken proposed solution. Check the calculation in its original domain. | Selected case studies cannot predict discovery speed here. |
| Anthropic [multi-agent research report](https://www.anthropic.com/engineering/multi-agent-research-system) | Split tasks that are genuinely independent, such as a blind derivation and an archive search. Keep the dependent proof chain with one integrator. | Search and synthesis evaluations are not benchmarks for proving open conjectures. |
| Meta FAIR [HyperTree Proof Search](https://arxiv.org/abs/2205.11491) | Track which premises must all hold and which are alternative proofs. Start at the first unsupported premise of the most promising path. | Informal mathematics lacks the automatic proof assistant feedback of the paper. |
| [FIRE-Bench](https://proceedings.mlr.press/v306/wang26d.html) | Replay known discoveries and mistakes with outcomes withheld from the solver. Evaluate the recovered evidence. | Rediscovery of ML findings is not novel mathematics. These project replays are retrospective, not a controlled experiment. |

## Replays against this repository

| Prior case | Decision under the revised procedure |
|---|---|
| [G219](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G219.md) | The opposite phase looks exponentially weak on the product law. The hierarchical pair law passes. Reject necessity from pair constraints only. Keep the actual minimum over outputs open. |
| [Two-stage reslicing](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAIR_MEMORY.md) | A stage below 355 is compatible with geometric mean 367 when its partner is included. Reject the single-stage threshold. Preserve the recurrent comparison. |
| [G218](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G218.md) | The transition depends on unknown capacity. Retain its multiplicity proof because [All cuts](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ALL_CUTS.md) uses many simultaneous suffix matches. |
| [S1 pilot](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TEMPERATURE.md) | One solver used six consecutive sites, an independent solver the seventh-root cosine. Both found the same minimum donor count. The result rules out a class of perturbations. Feasibility and the first-order term are still required for a gain. |

For the next review report the decision these tests changed, which
objection survived and the actual compute or attention spent where
measurable. If the new split merely duplicates work, assign just
the contested step. No estimate of time saved is claimed.
