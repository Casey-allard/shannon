# How to continue Shannon research

[GitHub main](https://github.com/Casey-allard/shannon/tree/main) is the source of truth for Shannon results, instructions and [project history](https://github.com/Casey-allard/shannon/commits/main/). The coordinator publishes all completed research work there. A local commit alone is unfinished.

Codex owns the proof strategy, integration and job coordination. Casey retains acceptance, external publication beyond this repository and material spending decisions. The goal is an exact, independently checkable value of $\Theta(C_7)$. A strict gap settles Lovász sharpness and still needs matching rates. An equality construction must have an asymptotic proof. Preserve the independent S4 route.

The [standing research goal](RESEARCH_GOAL.md) defines the objective and the repeatable Codex–Gemini research process.

## Start from the last decision

Run `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/shannon_turn.py`. It reads the [board](RESEARCH_BOARD.md) and registry and displays the active campaign's **Current decision**. That section is the only live queue. The command is read-only and starts no jobs. If a pointer disagrees, reconcile the campaign proof, Git history and board directly. Check the [live state](../memory/WORKING_STATE.md), [atlas](MATHEMATICAL_ATLAS.md), [playbook](SYNTHESIS_PLAYBOOK.md) and project rules. Older plans and transcripts supply evidence.

Check local changes and compare the upstream head with `git ls-remote origin refs/heads/main`. Before assigning remote work, inspect Wick's head, dirty files, existing job identifiers and actual processes in /home/callard/shannon. Reattach to work already owned. A stale registry status, an idle CLI, or a missing output file alone proves nothing about a running job. Keep other writers' work intact. No concurrent coordinators, duplicate schedules or unattended automatic submissions.

## Decide what would change the mathematics

1. Read the current claim and the nearest counterexample. Identify the quantifiers, normalization, assumptions, proposed conclusion and the exact implication still missing. Check that the hypotheses can hold at a known rate. Examine product powers, thinning, padding and the distinction between a prescribed block and an adaptively chosen block.
2. Run `python3 -B scripts/shannon_turn.py --prior "candidate" "underlying primitive"` with the actual terms. Read matching passages. State the old obstruction and the premise now changed. Compare the mathematical objects even when names differ.
3. State what each possible answer changes. If both lead to the same next work, do that work directly. Prefer a proof, counterexample or discriminating exact calculation. Run the calibration suite and explain which controls the proposed inference actually addresses. An empirical trend needs its matched null.
4. For a failed claim, retain the smallest witness or exact failure step, its scope and what would justify reopening. A new agent, dimension, solver, scalar parameter or notation alone changes no premise. If the premise failed, update the decision and start the distinct successor in the same session. If a whole technique fails, return to an independent open route on the board.
5. Verify the evidence personally. Label numerical results, exact checks, written arguments, independently checked proofs and Lean results separately. Check the direction of every asymptotic implication. A queue entry, a successful run or a solver status is never a proof.

### Independent discovery and challenge

Use the current decision as the shared problem. Keep the root claim,
its first missing implication and the strongest competing construction
there. Distinguish a necessary premise from one possible sufficient
route. A reformulation needs an independent estimate or a named use
for its lemma before it becomes the next assignment.

For an independent derivation, after normal upstream verification,
run `python3 -B scripts/shannon_turn.py --blind`. It prints just the
optional **Independent question** subsection. Give that to a fresh
solver without the preferred answer. This is a prompt excerpt, not
an access restriction. The coordinator and strategic Gemini review
still check the indexed history. The solver can decline the premise
or supply a different construction. Use separate agents only for
independent questions. Reuse the current brief for replies on the
same question. Do not run a fresh review just to change notation.

Before expanding a proposal, the referee applies its claimed inference
to the strongest opposing witness, with a proof link, and one known
positive control. Ask which step breaks, what rate survives all costs
and whether the surviving lemma helps the other direction. Return the
first disputed inequality or exact witness. Resolve it before starting
dependent work. If an idea fails, retain the smallest failure and any
actual downstream use. Keep one active decision and the existing
journal. [Source review and historical replays](DISCOVERY_REVIEW.md).

## Direct Gemini via agy

At each strategic decision, have Gemini synthesize across the full indexed history on GitHub main. Include every campaign summary, the obstruction matrix with failed assumptions, and the live decision. Trace relevant hits to their proofs with the atlas and archive tools. Ask for a connection between strictness and equality, a premise that changes, and a test that distinguishes a real code or rate implication from another relaxation. Check that test independently. When an idea fails, record the counterexample and change the premise before assigning more work.

Keep using specialist agents and Gemini via agy for focused subproblems to conserve quota. Divide the work by mathematical question, provide the relevant evidence and reserve independent review for consequential claims. Codex checks proofs and computations before integration. Quality takes priority over quota savings.

Use Gemini for an independent derivation, a competing construction, a specific unresolved step or an adversarial audit. Match the task to the decision. Avoid asking the same reviewer to certify its own proposal. Codex remains responsible for accepting and correcting the result.

Write a fresh short brief in the campaign for each new question. Include its ID, source revision or self-contained excerpt, role, notation, admissible objects, quantifiers, relevant failure, permitted actions, exact question and the output that could change the decision. Ask for a checkable derivation or a concrete witness, the first missing implication and any control that fails. For a blind derivation withhold the proposed solution. Give the proposed proof to an adversarial reviewer.

For an inline, read-only review, use an empty temporary directory and a fresh print session. Check `agy models` for availability. Example for a newly assigned brief whose absolute path is in `brief`:

```sh
review_dir=$(mktemp -d)
(cd "$review_dir" && agy --mode plan --model gemini-4-neon-high -p "$(cat "$brief")")
```

Record the active brief and its own process or conversation identifier while pending. Verify identity before resuming or acting on a process. Avoid resuming an unrelated desktop or R4 conversation. If the CLI fails, distinguish tool failure from mathematical evidence, preserve the brief and proceed independently. Do not dispatch the same prompt again while its first run is active. Retain the checked argument or objection and resulting decision, not raw transcripts. Clear stale ownership after verifying completion.

## Leave one actionable handoff

### Live mechanism and research journal

Keep these in the active campaign README. Use `python3 -B scripts/shannon_turn.py` for the live decision and `python3 -B scripts/shannon_turn.py --journal` for that decision with its evidence and Git history command. Both follow the board's active campaign. When switching campaigns, update the active link and journal link on the board together.

- **Capacity status** compares both endpoints with the start of the campaign and separates formal results from numerical checkpoints. Lead progress reports with any change in the interval or resolution of equality. If neither changed, say so and identify the missing implication. Count a restatement of an existing bound in new variables only once.
- **Current decision** names the owner and live assignments, the last verified result, the mechanism in use, one open question and the different actions its answers would justify. Replace outdated decisions here. An optional `### Independent question` at the end contains only a self-contained problem with its quantifiers and requested evidence.
- **Evidence** is the campaign journal. Keep the numbered results in order. For each advance or failure link the proof, witness or check, label its status, name the failed premise if applicable and record the consequence. Correct a superseded entry with a pointer to the result that resolves it.
- **Reproduction** holds the commands for the checks. Put longer proofs in linked campaign files. Keep the board, atlas and live state as pointers and summaries. Search the historical chronicle through the archive index. GitHub main preserves earlier decisions.

### Integration

Update the compact live state when its criteria apply. Use the project checks in [CONTRIBUTING.md](../CONTRIBUTING.md). Publish verified project work using the procedure below.

If a turn ends mid-proof, preserve the partial derivation, last verified step and unresolved implication. Continue from that step without replaying the setup. Escalate only decisions requiring Casey, with the reason and the work that can still proceed.

## Sync and verify

1. Confirm the remote is Casey-allard/shannon. Run `git fetch origin main`, `git status -sb` and `git rev-list --left-right --count HEAD...origin/main`. On clean main with only upstream changes use `git merge --ff-only origin/main`. If there is concurrent work, preserve it, inspect both histories and coordinate integration. No force push, reset, automatic stash or destructive cleanup. If offline, label the snapshot unverified and retry when available.
2. Read the board, working state and campaign at the verified revision. To trace a result, use `git log --oneline origin/main -- <path>`, `git show <revision>:<path>` and both project indexes. A CLI transcript, model memory, ignored data or a remote worker checkout cannot supersede the evidence on GitHub. Give each reviewer the source revision. Codex integrates delegated work so agents never race to push.
3. Keep proofs, decision-changing failures, reproducible checks and concise pointers. Exclude secrets, raw logs, caches, binaries and unrelated files. Run the relevant checks and repository health, stage explicit paths and review `git diff --cached --stat` and `git diff --cached --check`.
4. Commit every completed result or workflow change and push with `git push origin HEAD:refs/heads/main` from the integrated main branch. A non-fast-forward requires a fresh fetch, reconciliation and rechecking the merged work. Verify `git rev-parse HEAD` against `git ls-remote origin refs/heads/main`. Fetch again and inspect `git status -sb`. Report an actual push failure, outstanding paths or remote mismatch explicitly.
5. Fast-forward a clean, idle Wick main checkout after checking job ownership. A worker running an assigned snapshot keeps that revision until its job completes. Report any remaining drift. Never erase another writer's changes to make status look clean.
