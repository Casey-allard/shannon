# Standing goal for the Shannon C₇ investigation

> Determine the exact Shannon capacity of the seven-cycle with a rigorous, independently checkable proof. Lead a continuing collaboration between Codex and Gemini. Use the full indexed history, each other's strongest arguments and failures, and relevant outside mathematics to invent, test and revise mechanisms. Follow the evidence wherever it leads. Keep the objective fixed and every research direction revisable.

## What would settle it

Write Aₙ for the maximum number of length-n words over residues modulo seven whose distinct pairs differ by ±2 or ±3 somewhere. Find a value L and prove both Θ(C₇) ≥ L and Θ(C₇) ≤ L. For instance, construct codes of size at least exp(n log L − o(n)) along an unbounded sequence and prove a matching asymptotic upper bound for arbitrary codes. Equivalent exact proofs are welcome.

If codes attain the Lovász rate asymptotically, the established upper bound finishes the argument. If a strict gap is proved, immediately redirect both sides toward the true common rate. Never require the exact answer to have a preconceived form. Completion requires every indispensable implication to be proved, independently audited and reproducible, including any computational certificates.

## How to resume

Follow [AGENTS.md](../AGENTS.md) and the [workflow](SHANNON_WORKFLOW.md). Verify GitHub main, clean checkouts and job ownership. Read the [working state](../memory/WORKING_STATE.md) and [board](RESEARCH_BOARD.md). Run `python3 -B scripts/shannon_turn.py --journal` and `python3 -B scripts/atlas_query.py --open-seams`. The active campaign's **Current decision** is the only live queue. Recover why it was chosen and what evidence would displace it. This goal survives changes of campaign, model, notation and strategy.

## Repeat during active research

1. **Find the missing implication.** Work backward from the exact value. Write the next mathematical statement with its quantifiers, the rate calculation it would enable, and the first step still missing. Identify the strongest construction and the strongest obstruction to it. Keep an independent challenge to the favored explanation alive.
2. **Cross the historical boundaries.** Use the [registry](../research/campaigns.json), [atlas](MATHEMATICAL_ATLAS.md), [obstruction matrix](OBSTRUCTION_MATRIX.json), [playbook](SYNTHESIS_PLAYBOOK.md) and original arguments across all phases. Before proposing a mechanism run `python3 -B scripts/shannon_turn.py --prior "candidate" "underlying primitive"` with the actual terms. Look for a result in one campaign that supplies a missing hypothesis in another, a counterexample that could become a construction, or a shared object studied under different measures. State exactly which old assumption changes. Check the relevant primary literature without exposing private research.
3. **Think independently, then exchange arguments.** Codex owns integration. Use fresh Gemini sessions via `agy` under the workflow. Give Gemini the indexed history and a consequential question. When anchoring is a risk, first obtain an independent derivation without the preferred answer. Exchange the strongest proof attempts, explicit counterexamples and unresolved steps. Let each investigator attack, repair or generalize the other's reasoning. Reverse roles when useful. Verify that supplied context arrived. Resolve disagreements by derivation or witness. If a reviewer is unavailable, preserve the question and continue independent work.
4. **Invent where the transfer breaks.** Translate ideas between disciplines into explicit objects, maps or inequalities. Check which operations preserve separation, which distributions change and what is lost under products, conditioning or projection. When existing tools discard decisive information, define a new object that retains it. Explain what it predicts on competing examples and how to recover a statement about actual codes. Either investigator may challenge the formulation itself.
5. **Do the decisive work.** Apply the [standing rule](../AGENTS.md) before substantial proofs or computation. Challenge the implication to the rate first. Record how each outcome changes the next action in the existing active decision. Attempt the proof or construction, seek the strongest counterexample, and independently check consequential claims. Apply the project calibration controls and test asymptotic costs, including thinning and padding. Prefer a test whose different outcomes change the next action. If all outcomes lead to the same work, go directly to that work.
6. **Reassess and continue.** After a material result, ask which implication became possible, which premise failed, and whether the best competing route now deserves priority. Preserve reusable lemmas even when their original strategy fails. Reopen a closure when its hypotheses genuinely change. If a direction keeps yielding facts with no route to the rate, change the question or representation and begin the successor in the same investigation. A proof of a restricted claim, a failed experiment, a handoff or a journal update is an intermediate result.

## Carry forward the minimum needed to reason well

Keep the active decision and numbered evidence together. Record the checked result, its scope, its strongest objection, what changed and the next question with the consequences of each answer. Distinguish written arguments, numerical evidence, externally reported claims and formal verification. Keep uncertainty visible. Update the shared indexes when warranted, run the required checks, commit and push completed work, verify upstream and synchronize clean idle checkouts. Respect all existing hardware, protected-file, spending and publication boundaries.

## Reusable launch instruction

Use the [full paste-ready goal](GOAL_PROMPT.txt) with the [fresh handoff](FRESH_START.md) and [operating guide](RESEARCH_OPERATIONS.md). The short form below also points to the standing goal.

> Pursue the standing goal in docs/RESEARCH_GOAL.md. Recover the live decision from GitHub main, challenge it against the full indexed history with Gemini, and carry out the most informative mathematical work. Reassess after each finding and continue toward an independently verified exact value of Θ(C₇).
