# Shannon C₇ · Fresh-window handoff

## Start a fresh window

Open this repository and paste the entire [reusable /goal prompt](GOAL_PROMPT.txt). On macOS, `pbcopy < docs/GOAL_PROMPT.txt` copies it from the checkout. Read the [operating guide](RESEARCH_OPERATIONS.md) for startup recovery, platform discovery, subagent roles, Gemini brief generation, Wick resource inspection and verification. The prompt follows the current board at every launch.

## Where to resume

Snapshot 2026-12-30 UTC through [2678a532c](https://github.com/Casey-allard/shannon/commit/2678a532c1f21157800504b1319fe98cfa190f2b).
The [current decision](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/README.md#current-decision) on [GitHub main](https://github.com/Casey-allard/shannon/tree/main) supersedes this snapshot. The project goal remains open. The window change follows two response-stream interruptions. No mathematical premise changed because of them. No prior window transcripts, temporary files or agent sessions are required.

At handoff Gemini G247 and the independent review had finished. No new brief was running and no Shannon compute job was found on Wick. Verify ownership again before launching. Keep R4 training untouched. Use one coordinator and check for work committed since this snapshot. The [earlier handoff](https://github.com/Casey-allard/shannon/blob/2678a532c/docs/FRESH_START.md) is historical.

## Recover the project without replaying it

Use the shared iCloud folder `~/Library/Mobile Documents/com~apple~CloudDocs/shannon` on the Mac. The stable identity is the Git remote. [Rules](../AGENTS.md), [contribution policy](../CONTRIBUTING.md), [workflow](SHANNON_WORKFLOW.md), [live state](../memory/WORKING_STATE.md), [research board](RESEARCH_BOARD.md). Read the local `shannon-c7-research` and `shannon-c7-swarm` skills for their respective work and `shannon-c7-lean` before formal work.

```sh
git remote get-url origin
git fetch origin main
git status -sb
git rev-list --left-right --count HEAD...origin/main
# Only on clean main with no local divergence
if [ "$(git branch --show-current)" = main ] && [ -z "$(git status --porcelain)" ] && git merge-base --is-ancestor HEAD origin/main; then
  git merge --ff-only origin/main
fi
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=""
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B scripts/shannon_turn.py
python3 -B scripts/atlas_query.py --open-seams
python3 -B scripts/shannon_turn.py --journal | grep -E '^[-*] \*\*M[0-9]+\.[0-9]+' | tail -5
```

Read the current decision before opening the journal. Filter the journal to the relevant entries, M100.476–479 at this snapshot. Use [campaign summaries](CAMPAIGN_EVIDENCE.md), [atlas](MATHEMATICAL_ATLAS.md), [obstructions](OBSTRUCTION_MATRIX.json), [playbook](SYNTHESIS_PLAYBOOK.md) and the archive index. Run both searches via `python3 -B scripts/shannon_turn.py --prior "candidate" "underlying primitive"` before each proposal. Identify the failed assumption that changes. Avoid importing the entire previous conversation.

## What would count as solving it

Two distinct words over residues mod 7 must differ by ±2 or ±3 somewhere. For maximum code size Aₙ the goal is the exact limit of Aₙ^(1/n). The [interpolated Ocean lower bound](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md) and Lovász upper bound leave

**3.258858884021 < Θ(C₇) ≤ T = 7 cos(π/7)/(1+cos(π/7)) ≈ 3.3176672073940954.**

A strict upper improvement still needs a matching lower bound. Keep equality open. The [hard conflict minimum](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EVERY_GUARD.md#direct-target-after-the-counterexample) over probability laws is 1/Aₙ. A construction at energy T⁻ⁿ exp(o(n)) along unbounded lengths would prove equality.

## First independent review

Begin with [phase loss](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/PHASE_LOSS.md). It quantifies the common-product condition in item 4 below. The signed lift preserves the exponential gap. Avoid reoptimizing the equivalent suffix independence problem.


1. [Priority](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRIORITY.md) gives the transfer. For an actual code of size M let F be its unnormalized Fourier transform and β = max over nonzero k of |F(k)|/M. A strict asymptotic root ceiling below √(7T/3) ≈ 2.782305426 for β ≤ (3/7)^(n/4) exp(o(n)) would force Θ < T. The transfer is proved. That ceiling is open. A construction meeting the midpoint alone would defeat this particular test.
2. [Seed volume](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SEED_VOLUME.md) limits the guarantee from seeds omitting a symbol at every site. It does not exclude arbitrary placements. Pairwise data already pass every proposed bias cap.
3. Read [Common sum](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/COMMON_SUM.md) and [G247](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G247.md) in full. With N = 7ⁿ and M = floor(Tⁿ/2), the relaxed products B satisfy the exact shifted sums over j of B(j,k−j) χ_d(j) equal to N F(k) for d = 0 and zero for every other ternary displacement. Yet B(j,l) can differ from F(j)F(l) by pair-dependent angles of at most 0.81ⁿ. The proof has independent mathematical review and numerical controls, no Lean verification. It constructs no code.
4. The first missing implication is exact simultaneous multiplication across sums. For a real code M B(j,l) = B(j,0) B(0,l) for all j,l. Test whether enforcing this across the same frequencies forces a rate loss, or find a globally consistent construction. Merely imposing the equations separately or allowing the preceding phase tolerance cannot resolve it. Challenge the route itself if it loses the rate implication.

Use `python3 -B scripts/shannon_turn.py --blind` for an independent question. The later G275 review and M100.525 update supersede the G247 snapshot above. Check main before numbering. Give Gemini the competing construction and the full indexed strategic context per [workflow](SHANNON_WORKFLOW.md). Delegate distinct checks to economical specialist agents. Codex verifies, synthesizes and updates the decision with evidence. Prefer a test whose outcomes change the next mathematical action. Avoid duplicate or marginal numerical searches.

## Operating agreement

Keep the hardware, protected-file, spending and publication boundaries in the project rules. Check the actual processes and repository state on Wick before remote work. From the active campaign, `python3 -I -B checks/common_sum.py`, `python3 -I -B checks/priority.py` and `python3 -I -B checks/seed_volume.py` check selected calculations. Apply the project calibration suite and proof-specific controls. Follow [sync and verification](SHANNON_WORKFLOW.md#sync-and-verify) for completed work, preserving concurrent edits.
