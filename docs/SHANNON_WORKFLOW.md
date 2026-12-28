# How to continue Shannon research

Codex owns the proof strategy, integration and job coordination. Casey retains acceptance, publication and material spending decisions. The goal is an exact, independently checkable value of $\Theta(C_7)$. A strict gap settles Lovász sharpness and still needs matching rates. An equality construction must have an asymptotic proof. Preserve the independent S4 route.

## Start from the last decision

Run `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/shannon_turn.py`. It reads the [board](RESEARCH_BOARD.md) and registry and displays the active campaign's **Current decision**. That section is the only live queue. The command is read-only and starts no jobs. If a pointer disagrees, reconcile the campaign proof, Git history and board directly. Check the [live state](../memory/WORKING_STATE.md), [atlas](MATHEMATICAL_ATLAS.md), [playbook](SYNTHESIS_PLAYBOOK.md) and project rules. Older plans and transcripts supply evidence.

Check local changes and compare the upstream head with `git ls-remote origin refs/heads/main`. Before assigning remote work, inspect Wick's head, dirty files, existing job identifiers and actual processes in /home/callard/shannon. Reattach to work already owned. A stale registry status, an idle CLI, or a missing output file alone proves nothing about a running job. Keep other writers' work intact. No concurrent coordinators, duplicate schedules or unattended automatic submissions.

## Decide what would change the mathematics

1. Read the current claim and the nearest counterexample. Identify the quantifiers, normalization, assumptions, proposed conclusion and the exact implication still missing. Check that the hypotheses can hold at a known rate. Examine product powers, thinning, padding and the distinction between a prescribed block and an adaptively chosen block.
2. Run `python3 -B scripts/shannon_turn.py --prior "candidate" "underlying primitive"` with the actual terms. Read matching passages. State the old obstruction and the premise now changed. Compare the mathematical objects even when names differ.
3. State what each possible answer changes. If both lead to the same next work, do that work directly. Prefer a proof, counterexample or discriminating exact calculation. Run the calibration suite and explain which controls the proposed inference actually addresses. An empirical trend needs its matched null.
4. For a failed claim, retain the smallest witness or exact failure step, its scope and what would justify reopening. A new agent, dimension, solver, scalar parameter or notation alone changes no premise. If the premise failed, update the decision and start the distinct successor in the same session. If a whole technique fails, return to an independent open route on the board.
5. Verify the evidence personally. Label numerical results, exact checks, written arguments, independently checked proofs and Lean results separately. Check the direction of every asymptotic implication. A queue entry, a successful run or a solver status is never a proof.

## Direct Gemini via agy

Use Gemini for an independent derivation, a competing construction, a specific unresolved step or an adversarial audit. Match the task to the decision. Avoid asking the same reviewer to certify its own proposal. Codex remains responsible for accepting and correcting the result.

Write a fresh short brief in the campaign for each new question. Include its ID, source revision or self-contained excerpt, role, notation, admissible objects, quantifiers, relevant failure, permitted actions, exact question and the output that could change the decision. Ask for a checkable derivation or a concrete witness, the first missing implication and any control that fails. For a blind derivation withhold the proposed solution. Give the proposed proof to an adversarial reviewer.

For an inline, read-only review, use an empty temporary directory and a fresh print session. Check `agy models` for availability. Example for a newly assigned brief whose absolute path is in `brief`:

```sh
review_dir=$(mktemp -d)
(cd "$review_dir" && agy --mode plan --model gemini-4-neon-high -p "$(cat "$brief")")
```

Record the active brief and its own process or conversation identifier while pending. Verify identity before resuming or acting on a process. Avoid resuming an unrelated desktop or R4 conversation. If the CLI fails, distinguish tool failure from mathematical evidence, preserve the brief and proceed independently. Do not dispatch the same prompt again while its first run is active. Retain the checked argument or objection and resulting decision, not raw transcripts. Clear stale ownership after verifying completion.

## Leave one actionable handoff

Replace the active campaign's **Current decision** on each real change. Include the owner, live jobs, last result and link, the next precise question, what has already failed, and the different actions for a proof or a counterexample. Keep older evidence under separate headings. Update the board link when the campaign changes and the compact live state when its criteria apply. Use the project checks in [CONTRIBUTING.md](../CONTRIBUTING.md). Keep changes local until publication is authorized.

If a turn ends mid-proof, preserve the partial derivation, last verified step and unresolved implication. Continue from that step without replaying the setup. Escalate only decisions requiring Casey, with the reason and the work that can still proceed.
